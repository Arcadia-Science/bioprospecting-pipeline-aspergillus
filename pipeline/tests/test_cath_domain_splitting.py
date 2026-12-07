"""Unit tests for the ported fold-CATH algorithm (lib/cath_domain_splitting.py).

Covers the pure logic (CATH resolution, greedy tiling, clustering, MDS) and the
alntmscore clamp, with foldseek mocked so no binary/DB is required.
"""

from __future__ import annotations
import shutil
import tempfile
import types
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import cath_domain_splitting as cath

P = cath.Params()


# ---------------------------------------------------------------------------
# CATH resolution
# ---------------------------------------------------------------------------


def test_cath_from_theader_af_suffix():
    assert cath.cath_from_theader("af_I1J5Y9_241_478_3.40.50.720", {}) == "3.40.50.720"


def test_cath_from_theader_classic_via_map():
    assert cath.cath_from_theader("3itkA01", {"3itkA01": "3.40.50.720"}) == "3.40.50.720"


def test_cath_from_theader_malformed_af_returns_none():
    assert cath.cath_from_theader("af_SOMETHING_nocode", {}) is None


def test_resolve_cath_raises_on_unresolved():
    hits = pd.DataFrame({"theader": ["3itkA01", "unknownXYZ"]})
    with pytest.raises(ValueError, match="did not resolve"):
        cath.resolve_cath(hits, {"3itkA01": "3.40.50.720"})


# ---------------------------------------------------------------------------
# Tiling (assign)
# ---------------------------------------------------------------------------


def _hit(qs, qe, bits, ts, te, tl, theader="t", c="1.10.10.10"):
    return {
        "query": "A",
        "qstart": qs,
        "qend": qe,
        "bits": bits,
        "tstart": ts,
        "tend": te,
        "tlen": tl,
        "theader": theader,
        "cath": c,
    }


def test_tile_paints_two_nonoverlapping():
    hits = pd.DataFrame([_hit(1, 140, 900, 1, 140, 145), _hit(160, 295, 800, 1, 136, 140)])
    segs = cath.tile_domains(hits, length=300, params=P)
    assert [(s.start, s.end) for s in segs] == [(1, 140), (160, 295)]


def test_tile_rejects_large_overlap():
    # Best hit paints 1-140; second overlaps by 91 aa (> max_overlap=30) -> rejected.
    hits = pd.DataFrame([_hit(1, 140, 900, 1, 140, 145), _hit(50, 200, 700, 1, 151, 155)])
    segs = cath.tile_domains(hits, length=300, params=P)
    assert [(s.start, s.end) for s in segs] == [(1, 140)]


def test_tile_trims_small_overlap():
    # Best hit 1-140; second (125-280) overlaps by 16 aa (<=30) -> trimmed to 141-280.
    hits = pd.DataFrame([_hit(1, 140, 900, 1, 140, 145), _hit(125, 280, 600, 1, 156, 160)])
    segs = cath.tile_domains(hits, length=300, params=P)
    trimmed = [s for s in segs if s.start != 1][0]
    assert (trimmed.start, trimmed.end) == (141, 280)
    assert (trimmed.raw_start, trimmed.raw_end) == (125, 280)


def test_tile_target_coverage_gate_drops_fragment():
    # tcov = 50/100 = 0.5 < 0.75 -> dropped, no segments.
    hits = pd.DataFrame([_hit(1, 100, 900, 1, 50, 100)])
    segs = cath.tile_domains(hits, length=300, params=P)
    assert segs == []


def test_tile_drops_hits_below_min_hit_length():
    hits = pd.DataFrame([_hit(1, 30, 900, 1, 30, 30)])  # 30 aa < min_hit_length 40
    assert cath.tile_domains(hits, length=300, params=P) == []


# ---------------------------------------------------------------------------
# Competing-superfamily merge
# ---------------------------------------------------------------------------


def _mh(query, qs, qe, bits, c):
    return {**_hit(qs, qe, bits, 1, qe - qs + 1, qe - qs + 1, c=c), "query": query}


def _seg(acc, c, start, end, source_bits=300):
    return {
        "accession": acc,
        "target": "t",
        "cath": c,
        "start": start,
        "end": end,
        "raw_start": start,
        "raw_end": end,
        "source_bits": source_bits,
    }


def test_merge_competes_within_threshold():
    domains = pd.DataFrame([_seg("A", "3.40.605.10", 1, 200)])
    hits = pd.DataFrame(
        [
            _mh("A", 1, 200, 300, "3.40.605.10"),
            _mh("A", 1, 200, 270, "3.30.300.30"),  # 30 below max, contained -> competes
        ]
    )
    out = cath.merge_competing_superfamilies(domains, hits, cath.Params())
    assert out["cath"].tolist() == ["3.30.300.30-3.40.605.10"]  # sorted, joined


def test_merge_ignores_beyond_threshold():
    domains = pd.DataFrame([_seg("A", "3.40.605.10", 1, 200)])
    hits = pd.DataFrame(
        [
            _mh("A", 1, 200, 300, "3.40.605.10"),
            _mh("A", 1, 200, 200, "3.30.300.30"),  # 100 below -> no merge
        ]
    )
    out = cath.merge_competing_superfamilies(domains, hits, cath.Params())
    assert out["cath"].tolist() == ["3.40.605.10"]


def test_merge_rejects_insufficient_overlap():
    domains = pd.DataFrame([_seg("A", "3.40.605.10", 1, 200)])
    hits = pd.DataFrame(
        [
            _mh("A", 1, 200, 300, "3.40.605.10"),
            _mh("A", 150, 350, 290, "3.30.300.30"),  # only 51 overlapping residues
        ]
    )
    out = cath.merge_competing_superfamilies(domains, hits, cath.Params())
    assert out["cath"].tolist() == ["3.40.605.10"]


@pytest.mark.parametrize(
    "tile_span,hit_span,merges",
    [
        ((2, 84), (2, 85), True),  # extends beyond tile by one residue
        ((2, 84), (1, 84), True),  # extension at the other end
        ((1, 200), (41, 240), True),  # exactly 80% of both spans
        ((1, 200), (42, 241), False),  # 79.5% of both spans
        ((1, 200), (1, 160), True),  # exactly 80% of tile, 100% of hit
        ((1, 200), (1, 159), False),  # tile coverage fails
        ((1, 160), (1, 200), True),  # 100% of tile, exactly 80% of hit
        ((1, 159), (1, 200), False),  # hit coverage fails
        ((2, 84), (2, 305), False),  # whole-region hit against short tile
        ((2, 305), (2, 84), False),  # short hit inside whole-region tile
        ((1, 200), (201, 400), False),  # adjacent, zero overlap
    ],
)
def test_merge_requires_reciprocal_overlap(tile_span, hit_span, merges):
    domains = pd.DataFrame([_seg("A", "1.10.510.10", *tile_span)])
    hits = pd.DataFrame([_mh("A", *hit_span, 280, "3.30.200.20")])
    out = cath.merge_competing_superfamilies(domains, hits, P)
    expected = "1.10.510.10-3.30.200.20" if merges else "1.10.510.10"
    assert out["cath"].tolist() == [expected]


@pytest.mark.parametrize("threshold,merges", [(None, True), (0.9, False)])
def test_merge_overlap_threshold_flows_from_config(tmp_path, threshold, merges):
    raw = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    domain_cfg = raw["analysis"]["domain_splitting"]
    if threshold is None:
        domain_cfg.pop("min_reciprocal_overlap")  # older config defaults to 80%
    else:
        domain_cfg["min_reciprocal_overlap"] = threshold
    path = tmp_path / "pipeline.yaml"
    path.write_text(yaml.safe_dump(raw))
    params = cath._params_from_cfg(load_config(path))
    domains = pd.DataFrame([_seg("A", "1.10.510.10", 1, 200)])
    hits = pd.DataFrame([_mh("A", 36, 235, 280, "3.30.200.20")])  # 82.5% each
    out = cath.merge_competing_superfamilies(domains, hits, params)
    expected = "1.10.510.10-3.30.200.20" if merges else "1.10.510.10"
    assert out["cath"].tolist() == [expected]


def test_merge_transitive_across_segments():
    domains = pd.DataFrame([_seg("A", "1.20.1050.130", 1, 200), _seg("B", "3.40.50.1460", 1, 200)])
    hits = pd.DataFrame(
        [
            _mh("A", 1, 200, 300, "1.20.1050.130"),
            _mh("A", 1, 200, 270, "3.40.50.1460"),  # A: X vs Y
            _mh("B", 1, 200, 300, "3.40.50.1460"),
            _mh("B", 1, 200, 260, "3.40.50.2300"),  # B: Y vs Z -> chains to X-Y-Z
        ]
    )
    out = cath.merge_competing_superfamilies(domains, hits, cath.Params())
    assert set(out["cath"]) == {"1.20.1050.130-3.40.50.1460-3.40.50.2300"}


def test_merge_leaves_noncompeting_unchanged():
    domains = pd.DataFrame([_seg("A", "3.40.50.720", 1, 200, source_bits=500)])
    hits = pd.DataFrame([_mh("A", 1, 200, 500, "3.40.50.720")])  # sole superfamily
    out = cath.merge_competing_superfamilies(domains, hits, cath.Params())
    assert out["cath"].tolist() == ["3.40.50.720"]


def test_merge_does_not_lower_reference_score_after_trimming():
    # Real OG0001458 / A0A0F8V2Q4 hits: tiling trims the 304-bit hit to 2–84.
    # The old contained maximum was 258, admitting the 224-bit rival. Relative
    # to the defining hit, that rival is 80 bits weaker and must not merge.
    hits = pd.DataFrame(
        [
            _hit(85, 307, 804, 1, 195, 196, "1v0pA02", "1.10.510.10"),
            _hit(2, 86, 304, 24, 106, 106, "af_O61847_20_125_3.30.200.20", "3.30.200.20"),
            _hit(5, 84, 258, 1, 81, 83, "af_Q95YH0_45_127_3.30.200.20", "3.30.200.20"),
            _hit(8, 84, 224, 3, 78, 78, "af_A0A0R0GBI0_42_119_1.10.510.10", "1.10.510.10"),
        ]
    )
    domains = pd.DataFrame([asdict(s) for s in cath.tile_domains(hits, 323, P)])
    assert domains[["start", "end"]].values.tolist() == [[2, 84], [85, 307]]
    assert domains["source_bits"].tolist() == [304, 804]
    out = cath.merge_competing_superfamilies(domains, hits, P)
    assert out["cath"].tolist() == ["3.30.200.20", "1.10.510.10"]


@pytest.mark.parametrize("rival_bits,merges", [(250, True), (249, False)])
def test_merge_anchors_trimmed_tile_and_includes_score_boundary(rival_bits, merges):
    # A rival exactly 50 bits below the defining hit should still merge with
    # its CATH label when tiling has trimmed the defining span.
    seg = {**_seg("A", "3.30.200.20", 2, 84), "raw_end": 86}
    domains = pd.DataFrame([seg])
    hits = pd.DataFrame(
        [_mh("A.pdb", 2, 86, 300, "3.30.200.20"), _mh("A.pdb", 8, 84, rival_bits, "1.10.510.10")]
    )
    out = cath.merge_competing_superfamilies(domains, hits, P)
    expected = "1.10.510.10-3.30.200.20" if merges else "3.30.200.20"
    assert out["cath"].tolist() == [expected]


@pytest.mark.parametrize("short_hit", [False, True])
def test_merge_rejects_ineligible_high_scoring_competitor(short_hit):
    # Neither a short hit nor a partial-target match can re-enter as merge
    # evidence after being rejected by tiling, even with a higher bit score.
    tile_length = 40 if short_hit else 100
    rival = _mh("A", 1, 39 if short_hit else 100, 400, "3.30.200.20")
    if not short_hit:
        rival["tlen"] = 200  # only 50% of the target is covered
    # Geometry passes the reciprocal-overlap gate, isolating the eligibility gates.
    hits = pd.DataFrame([_mh("A", 1, tile_length, 300, "1.10.510.10"), rival])
    domains = pd.DataFrame([asdict(s) for s in cath.tile_domains(hits, tile_length, P)])
    out = cath.merge_competing_superfamilies(domains, hits, P)
    assert out["cath"].tolist() == ["1.10.510.10"]


# ---------------------------------------------------------------------------
# Clustering + MDS
# ---------------------------------------------------------------------------


def test_cluster_singleton():
    assert cath.cluster_average_linkage(np.array([[1.0]]), 0.5).tolist() == [1]


def test_cluster_separates_two_groups():
    # Two tight pairs (TM~0.9 within, ~0.1 between) -> 2 clusters at cut TM>=0.5.
    tm = np.array(
        [
            [1.0, 0.9, 0.1, 0.1],
            [0.9, 1.0, 0.1, 0.1],
            [0.1, 0.1, 1.0, 0.9],
            [0.1, 0.1, 0.9, 1.0],
        ]
    )
    clusters = cath.cluster_average_linkage(tm, 0.5)
    assert len(set(clusters.tolist())) == 2
    assert clusters[0] == clusters[1] and clusters[2] == clusters[3]
    assert clusters[0] != clusters[2]


def test_classical_mds_shape_and_variance():
    tm = np.array([[1.0, 0.9, 0.2], [0.9, 1.0, 0.2], [0.2, 0.2, 1.0]])
    coords, var = cath.classical_mds(1.0 - tm)
    assert coords.shape == (3, 2)
    assert 0.0 <= var <= 1.0


def test_match_seg_id():
    ids = {"A__1__100", "B__5__90"}
    assert cath.match_seg_id("A__1__100.pdb", ids) == "A__1__100"
    assert cath.match_seg_id("A__1__100_0", ids) == "A__1__100"
    assert cath.match_seg_id("nope", ids) is None


def test_segment_tm_matrix_clamps_overshoot(tmp_path, monkeypatch):
    """foldseek alntmscore > 1.0 must be clamped so 1 - TM stays non-negative
    (the bug fixed upstream; reproduced here with foldseek mocked)."""
    seg_dir = tmp_path / "h" / "grp"
    seg_dir.mkdir(parents=True)
    seg_ids = ["A__1__100", "B__5__90"]

    def fake_run(cmd, check=False, capture_output=False, **kwargs):
        aln_path = cmd[4]  # ["foldseek","easy-search",seg_dir,seg_dir,ALN,tmp,...]
        # self-hits and a cross-pair, both overshooting 1.0
        lines = [
            "A__1__100\tA__1__100\t1.007",
            "B__5__90\tB__5__90\t1.004",
            "A__1__100\tB__5__90\t1.006",
        ]
        with open(aln_path, "w") as fh:
            fh.write("\n".join(lines) + "\n")

        class _R:  # minimal CompletedProcess stand-in
            returncode = 0

        return _R()

    monkeypatch.setattr(cath.subprocess, "run", fake_run)
    tm = cath.segment_tm_matrix(seg_ids, seg_dir, threads=1)

    assert tm.max() <= 1.0
    assert (1.0 - tm).min() >= 0.0
    # clustering the clamped matrix must not raise (the original failure mode)
    clusters = cath.cluster_average_linkage(tm, 0.5)
    assert len(clusters) == 2


# ---------------------------------------------------------------------------
# Adapter: D1 label mapping + labelled schema
# ---------------------------------------------------------------------------


def _domains_frame():
    # subtype .1 (H 3.40.50.720): four segments -> largest total span -> domain1
    # subtype .1 (H 1.10.10.10): one segment (span 50) -> domain2
    # P2 has two .1 (3.40.50.720) segments -> tandem copies
    rows = [
        ("P1", "3.40.50.720", "3.40.50.720.1", 1, 100),
        ("P1", "1.10.10.10", "1.10.10.10.1", 110, 160),
        ("P2", "3.40.50.720", "3.40.50.720.1", 1, 100),
        ("P2", "3.40.50.720", "3.40.50.720.1", 110, 210),
        ("P3", "3.40.50.720", "3.40.50.720.1", 1, 100),
    ]
    return pd.DataFrame(rows, columns=["accession", "cath", "struct_subtype", "start", "end"])


def test_map_subtypes_ranks_by_span_and_handles_copies():
    out = cath.map_subtypes_to_labels(_domains_frame())

    def base(st):
        sel = out.loc[out["struct_subtype"] == st, "domain_label"]
        return sel.map(lambda s: s.split("_copy")[0]).unique().tolist()

    # biggest-span subtype -> domain1; the smaller -> domain2
    assert base("3.40.50.720.1") == ["domain1"]
    assert base("1.10.10.10.1") == ["domain2"]
    # P2's two same-subtype segments become tandem copies
    p2 = set(out.loc[out["accession"] == "P2", "domain_label"])
    assert p2 == {"domain1_copy1", "domain1_copy2"}
    # single-segment proteins get a bare label (no _copy)
    assert set(out.loc[out["accession"] == "P3", "domain_label"]) == {"domain1"}
    assert set(out.loc[out["accession"] == "P1", "domain_label"]) == {"domain1", "domain2"}


def test_to_labelled_schema():
    labelled = cath._to_labelled(cath.map_subtypes_to_labels(_domains_frame()))
    expected = {
        "query_name",
        "domain_label",
        "env_from",
        "env_to",
        "target_name",
        "cath",
        "struct_subtype",
        "is_multi_segment",
        "intersegment_gap",
    }
    assert expected <= set(labelled.columns)
    assert (labelled["target_name"] == cath.SOURCE).all()
    assert labelled["env_from"].dtype.kind == "i" and labelled["env_to"].dtype.kind == "i"
    assert not labelled["is_multi_segment"].any()


# ---------------------------------------------------------------------------
# Reference-data download-on-first-use (S3 mocked)
# ---------------------------------------------------------------------------


def _cath_cfg(ref: Path):
    return types.SimpleNamespace(
        cath_db_local=str(ref / "cath50"),
        cath_domain_list_local=str(ref / "cath-domain-list.txt"),
    )


def test_ensure_cath_reference_noop_when_present(tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "cath50").write_text("db")
    (ref / "cath-domain-list.txt").write_text("map")
    cath.ensure_cath_reference(_cath_cfg(ref))  # both present -> must not raise


def test_ensure_cath_reference_raises_when_missing(tmp_path):
    """CATH50 is provisioned locally up front; the per-OG step only validates it.

    A missing DB must fail fast with a clear, actionable error naming the absent
    file(s) and pointing at the acquire step — never a silent/partial state.
    """
    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "cath-domain-list.txt").write_text("map")  # domain list present, DB absent

    with pytest.raises(FileNotFoundError) as exc:
        cath.ensure_cath_reference(_cath_cfg(ref))
    msg = str(exc.value)
    assert str(ref / "cath50") in msg  # names the missing file
    assert "acquire_cath" in msg  # points at the provisioner


@pytest.mark.parametrize(("min_members", "gate_open"), [(2, True), (3, False)])
def test_summary_from_manifest_rebuilds_full_schema(monkeypatch, min_members, gate_open):
    """The skip-if-exists path must rebuild n_clusters etc. from the manifest so the
    aggregated domain_index.csv keeps its schema (regression: bare skip dict broke figures)."""
    import io as _io
    from contextlib import contextmanager

    manifest = (
        "accession\tdomain_label\tstart\tend\tlength\thas_structure\tsource\tcath\tstruct_subtype\n"
        "A\tdomain1\t1\t100\t100\tTrue\tfoldseek_cath\t3.40.50.720\t3.40.50.720.1\n"
        "B\tdomain1\t1\t100\t100\tTrue\tfoldseek_cath\t3.40.50.720\t3.40.50.720.1\n"
        "A\tdomain2\t110\t200\t91\tTrue\tfoldseek_cath\t1.10.10.10\t1.10.10.10.1\n"
    )

    @contextmanager
    def fake_open(uri, mode="r"):
        yield _io.StringIO(manifest)

    gate_calls = {}
    monkeypatch.setattr(
        cath.ds,
        "write_domain_gate",
        lambda og, **kw: gate_calls.update(kw) or "gate://x",
    )
    monkeypatch.setattr(cath.bio_io, "open_for_read", fake_open)
    cfg = load_config()
    cfg = replace(
        cfg, run=replace(cfg.run, gating=replace(cfg.run.gating, min_domain_members=min_members))
    )
    s = cath._summary_from_manifest("OG", "uri", cfg=cfg)
    assert s["n_clusters"] == 2
    assert s["n_with_structure"] == 2
    assert s["n_domain_rows"] == 3
    assert s["n_subtypes"] == 2
    assert s["skipped"] is True and s["status"] == "exists"
    assert s["annotation_source"] == cath.SOURCE
    # gate recomputed from the manifest: domain1 has 2 members, domain2 has 1 -> max 2.
    assert s["max_domain_members"] == 2
    assert s["gate_open"] is gate_open
    assert gate_calls["gate_open"] is gate_open
    assert gate_calls["min_members"] == min_members
    assert gate_calls["max_domain_members"] == 2
    assert gate_calls["per_domain_members"] == {"domain1": 2, "domain2": 1}


# ---------------------------------------------------------------------------
# Supersplit: slot assignment + ambiguity
# ---------------------------------------------------------------------------


def test_assign_slots_splits_lobes_and_flags_ambiguous():
    """Two proteins define two slots (lobe-A / lobe-B). A lone lobe-B segment placed
    EARLY in its protein must still go to slot B (structure beats position). A merged
    chunk matching both slots is flagged ambiguous."""
    # idx: 0=P1-A 1=P1-B 2=P2-A 3=P2-B 4=P3-loneB(early) 5=P4-merged
    accs = ["P1", "P1", "P2", "P2", "P3", "P4"]
    starts = [10, 200, 10, 200, 10, 10]  # P3's lone seg starts early (looks like slot A)
    tm = np.array(
        [
            [1.00, 0.30, 0.90, 0.30, 0.30, 0.55],
            [0.30, 1.00, 0.30, 0.90, 0.85, 0.55],
            [0.90, 0.30, 1.00, 0.30, 0.30, 0.55],
            [0.30, 0.90, 0.30, 1.00, 0.85, 0.55],
            [0.30, 0.85, 0.30, 0.85, 1.00, 0.55],
            [0.55, 0.55, 0.55, 0.55, 0.55, 1.00],
        ]
    )
    slot_of, ambiguous = cath._assign_slots(accs, starts, tm, k=2, ambig_margin=0.10)

    # the two complete proteins' lobes land in different slots
    assert slot_of[0] != slot_of[1]
    assert slot_of[2] != slot_of[3]
    # lobe-A segments share a slot; lobe-B segments share the other
    assert slot_of[0] == slot_of[2]
    assert slot_of[1] == slot_of[3]
    # lone lobe-B segment (idx 4) goes with the B slot despite starting early
    assert slot_of[4] == slot_of[1]
    # merged chunk matches both slots -> ambiguous; nothing else is
    assert ambiguous[5] is True
    assert not any(ambiguous[:5])


@pytest.mark.parametrize("order", [[0, 1, 2, 3], [3, 2, 1, 0]])
def test_assign_slots_does_not_swap_the_only_complete_seed(order):
    # A supplies the only two-slot seed; B and C match its first/second lobes.
    # Every TM is above the subtype threshold, so all can share one subtype.
    accs = ["A", "A", "B", "C"]
    starts = [10, 200, 10, 10]
    tm = np.array(
        [[1, 0.60, 0.95, 0.60], [0.60, 1, 0.60, 0.95], [0.95, 0.60, 1, 0.60], [0.60, 0.95, 0.60, 1]]
    )
    slots, ambiguous = cath._assign_slots(
        [accs[i] for i in order],
        [starts[i] for i in order],
        tm[np.ix_(order, order)],
        k=2,
        ambig_margin=0.10,
    )
    restored = {i: (slots[j], ambiguous[j]) for j, i in enumerate(order)}
    # Anchors retain their positions but are unscored without independent refs.
    # The lone homologs can still be assigned against the structural anchors.
    assert restored == {0: (0, True), 1: (1, True), 2: (0, False), 3: (1, False)}


def test_to_labelled_carries_ambiguous():
    dom = _domains_frame().assign(ambiguous=[False, False, True, False, False])
    dom = cath.map_subtypes_to_labels(dom)
    labelled = cath._to_labelled(dom)
    assert "ambiguous" in labelled.columns
    assert labelled["ambiguous"].sum() == 1


# ---------------------------------------------------------------------------
# Integration: process_orthogroup_cath end-to-end (foldseek / S3 / PDB mocked)
# ---------------------------------------------------------------------------


def _toy_pdb(n_res: int, chain: str = "A", plddt: float = 90.0) -> str:
    """A column-correct CA-only PDB so protein_features / excise_segment parse it."""
    lines = [
        f"ATOM  {i:>5}  CA  ALA {chain}{i:>4}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{plddt:6.2f}           C"
        for i in range(1, n_res + 1)
    ]
    return "\n".join(lines) + "\nEND\n"


# A 3-member OG, all hitting the same CATH-H over residues 1-150 → one domain.
# `query` carries the `.pdb` extension on purpose, to exercise the query-name
# normalization in assign_domains (else every match misses → no_clusters).
_HITS_TSV = (
    "\n".join(
        f"{acc}.pdb\taf_REF_1_150_3.40.50.720\t1\t150\t200\t1e-30\t900\t0.9\t0.9\t1\t150\t160"
        for acc in ("A", "B", "C")
    )
    + "\n"
)

# The OG FASTA and the PDB-chain sequences deliberately DIFFER in length so the
# test proves the per-domain FASTA is sourced from the PDB chain (fix #1), not
# the OG FASTA.
_CHAIN_SEQS = {"A": "A" * 200, "B": "C" * 200, "C": "D" * 200}
_OG_SEQS = {"A": "A" * 210, "B": "C" * 210, "C": "D" * 210}


def _wire_process_orthogroup(monkeypatch, hits_tsv: str) -> dict:
    """Patch every external boundary of process_orthogroup_cath and return a dict
    that captures the frames handed to the artifact writers."""
    captured: dict = {}

    monkeypatch.setattr(cath.paths, "domain_manifest", lambda og, cfg=None: f"manifest://{og}")
    monkeypatch.setattr(
        cath.paths,
        "domain_pdb",
        lambda og, acc, label, cfg=None: f"pdb://{og}/{acc}/{label}",
    )
    monkeypatch.setattr(cath, "ensure_cath_reference", lambda cfg: None)
    monkeypatch.setattr(cath, "load_cath_map", lambda p: {})

    def fake_load(og, *, cfg, write_to=None, species_out=None):
        if species_out is not None:
            species_out.update({a: f"sp_{a}" for a in _OG_SEQS})
        return dict(_OG_SEQS)

    monkeypatch.setattr(cath.ds, "load_og_full_sequences", fake_load)
    monkeypatch.setattr(cath.ds, "pdb_s3_key", lambda a, cfg=None: f"key/{a}")

    def fake_download(acc, dest, *, cfg):
        Path(dest).write_text(_toy_pdb(200))
        return Path(dest)

    monkeypatch.setattr(cath.ds, "download_pdb", fake_download)

    def fake_search(pdb_paths, db_path, out_hits, tmp_dir, *, evalue=0.001, threads=8):
        Path(out_hits).write_text(hits_tsv)
        return Path(out_hits)

    monkeypatch.setattr(cath, "run_foldseek_search", fake_search)

    def fake_tm(seg_ids, seg_dir, threads, *, sensitivity=None, max_evalue=None):
        m = np.full((len(seg_ids), len(seg_ids)), 0.9)
        np.fill_diagonal(m, 1.0)
        return m  # one tight cluster → one struct_subtype

    monkeypatch.setattr(cath, "segment_tm_matrix", fake_tm)
    monkeypatch.setattr(cath.ds, "chain_sequence_from_pdb", lambda p: _CHAIN_SEQS[Path(p).stem])

    def fake_slice(pdb, out_path, start, end):
        Path(out_path).write_text("ATOM stub\n")
        return True

    monkeypatch.setattr(cath.ds, "slice_pdb_local", fake_slice)
    uploads: dict[str, Path] = {}
    upload_dir = Path(tempfile.mkdtemp(prefix="cath_uploads_"))

    def fake_upload(local, uri):
        # Keep a readable copy: the tempdir the splitter works in is gone by the
        # time the test asserts on the surfaced hit table.
        dest = upload_dir / Path(local).name
        shutil.copyfile(local, dest)
        uploads[str(uri)] = dest

    monkeypatch.setattr(cath.ds, "_upload_local", fake_upload)
    captured["uploads"] = uploads

    def fake_wcf(og, df, seqs, *, cfg):
        captured["fasta_df"] = df.copy()
        captured["fasta_seqs"] = dict(seqs)
        return ["fasta://x"], {}

    def fake_wcm(og, df, *, cfg, with_pdb=None):
        captured["complete_df"] = df.copy()
        captured["with_pdb"] = with_pdb
        return "complete://x"

    def fake_wdm(og, df, *, cfg):
        captured["manifest_df"] = df.copy()
        return "manifest://x"

    def fake_wdg(og, *, gate_open, max_domain_members, per_domain_members, min_members, cfg):
        captured["gate"] = {
            "gate_open": gate_open,
            "max_domain_members": max_domain_members,
            "per_domain_members": per_domain_members,
            "min_members": min_members,
        }
        return "gate://x"

    monkeypatch.setattr(cath.ds, "write_combined_domain_fastas", fake_wcf)
    monkeypatch.setattr(cath.ds, "write_complete_members", fake_wcm)
    monkeypatch.setattr(cath.ds, "write_domain_manifest", fake_wdm)
    monkeypatch.setattr(cath.ds, "write_domain_gate", fake_wdg)
    return captured


@pytest.mark.parametrize(("min_members", "gate_open"), [(3, True), (10, False)])
def test_process_orthogroup_cath_end_to_end(monkeypatch, min_members, gate_open):
    """Happy path: 3 structured members, one CATH-H → one domain. Exercises the
    orchestration glue plus fixes #1 (FASTA sourced from PDB chain) and #2
    (query-name normalization in assign_domains)."""
    cfg = load_config()  # real nested run/analysis config (ensure_cath is monkeypatched)
    cfg = replace(
        cfg, run=replace(cfg.run, gating=replace(cfg.run.gating, min_domain_members=min_members))
    )
    captured = _wire_process_orthogroup(monkeypatch, _HITS_TSV)

    result = cath.process_orthogroup_cath("OG_TEST", cfg=cfg, force=True, threads=1)

    # fragment dict the aggregation + figures rely on
    assert result["status"] == "ok" and result["skipped"] is False
    assert result["n_members"] == 3
    assert result["n_with_structure"] == 3
    assert result["n_structureless"] == 0
    assert result["n_clusters"] == 1  # #2: query normalization worked (else no_clusters)
    assert result["n_domain_rows"] == 3
    assert result["annotation_source"] == cath.SOURCE

    # early-stop gate: one domain shared by all 3 members -> max_domain_members=3.
    assert result["max_domain_members"] == 3
    assert result["gate_open"] is gate_open
    assert captured["gate"]["gate_open"] is gate_open
    assert captured["gate"]["min_members"] == min_members
    assert captured["gate"]["max_domain_members"] == 3
    assert captured["gate"]["per_domain_members"] == {"domain1": 3}

    # manifest frame: right label convention + provenance columns, all 3 members
    man = captured["manifest_df"]
    assert set(man["query_name"]) == {"A", "B", "C"}
    assert set(man["domain_label"]) == {"domain1"}
    assert (man["target_name"] == cath.SOURCE).all()
    assert {"cath", "struct_subtype"} <= set(man.columns)

    # the raw CATH-resolved hit table is surfaced (one row per input hit) and
    # joins to the manifest on `accession`
    hits_uri = cath.paths.domain_hits("OG_TEST", cfg=cfg)
    assert hits_uri in result["paths_written"]
    surfaced = pd.read_csv(captured["uploads"][hits_uri], sep="\t")
    assert len(surfaced) == 3
    assert set(surfaced["accession"]) == set(man["query_name"])
    assert {"query", "theader", "cath", "bits", "qstart", "qend"} <= set(surfaced.columns)

    # #1: the per-domain FASTA sequences come from the PDB chains, not the OG FASTA
    assert captured["fasta_seqs"]["A"] == _CHAIN_SEQS["A"]
    assert captured["fasta_seqs"]["A"] != _OG_SEQS["A"]
    assert all(len(captured["fasta_seqs"][a]) == 200 for a in ("A", "B", "C"))


def test_process_orthogroup_cath_no_hits(monkeypatch):
    """Empty foldseek output → the no_hits skip path writes an empty manifest and
    returns a schema-complete skip summary (n_clusters present for the figures)."""
    cfg = load_config()  # real nested run/analysis config (ensure_cath is monkeypatched)
    captured = _wire_process_orthogroup(monkeypatch, "")  # zero foldseek hits

    result = cath.process_orthogroup_cath("OG_EMPTY", cfg=cfg, force=True, threads=1)

    assert result["status"] == "no_hits"
    assert result["skipped"] is False
    assert result["n_clusters"] == 0
    assert result["n_members"] == 3
    assert result["annotation_source"] == cath.SOURCE
    # an empty manifest is still written on the no-hits path
    assert captured["manifest_df"].empty
