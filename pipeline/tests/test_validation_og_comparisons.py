"""Browser-side rank and regression calculations checked against reference statistics."""

from __future__ import annotations
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import linregress, weightedtau

APP = Path(__file__).resolve().parents[2] / "scripts/validation_og_explorer/assets/app.js"


def calculate(expression):
    node = shutil.which("node")
    if not node:
        pytest.skip("Node is needed to exercise browser-side statistics")
    source = APP.read_text().split("// Pure comparison helpers", 1)[1]
    source = source.split("\n", 1)[1].split("// End pure comparison helpers.", 1)[0]
    output = subprocess.run(
        [node, "-e", source + "\nconsole.log(JSON.stringify(" + expression + "));"],
        check=True,
        capture_output=True,
        text=True,
    )
    return json.loads(output.stdout)


@pytest.mark.parametrize(
    "x,y",
    [
        ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [1, 2, 3, 5, 4, 6, 7, 8, 9, 10]),
        ([1, 1, 2, 3, 4, 5], [1, 2, 2, 4, 3, 5]),
        ([1, 2, 3, 4], [4, 3, 2, 1]),
        ([1, 1, 1, 2, 3], [1, 1, 2, 2, 3]),
    ],
)
def test_weighted_tau_matches_scipy_with_both_tails_and_ties(x, y):
    pairs = [dict(domain=a, full=b) for a, b in zip(x, y, strict=True)]
    result = calculate(f"compareRanks({json.dumps(pairs)})")
    ranks = np.array([0 if p["inTail"] else 1 for p in result["entries"]])
    expected = weightedtau(x, y, rank=ranks, weigher=lambda rank: 5 if rank == 0 else 1)
    assert result["tau"] == pytest.approx(expected.statistic)


def test_middle_reordering_matters_less_than_swapping_tails():
    middle = [dict(domain=i, full=11 - i if i in (5, 6) else i) for i in range(1, 11)]
    tails = [dict(domain=i, full=11 - i if i in (1, 10) else i) for i in range(1, 11)]
    a, b = calculate(f"[compareRanks({json.dumps(middle)}),compareRanks({json.dumps(tails)})]")
    assert a["tau"] > b["tau"]
    assert a["low"] == a["high"] == dict(total=1, kept=1)
    assert a["flips"] == 0
    assert b["flips"] == 2
    assert b["low"] == b["high"] == dict(total=1, kept=0)


def test_missing_pairs_are_excluded_before_ranking():
    result = calculate(
        "compareRanks([{domain:1,full:3},{domain:2,full:2},{domain:3,full:1},{domain:999,full:null}])"
    )
    assert len(result["entries"]) == 3
    assert [p["domainPercentile"] for p in result["entries"]] == [0, 50, 100]
    assert [p["shift"] for p in result["entries"]] == [100, 0, -100]
    assert result["tau"] == -1


def test_constant_and_singleton_rankings_are_not_falsely_extreme():
    constant, single = calculate(
        "[(compareRanks([{domain:2,full:3},{domain:2,full:3}])),compareRanks([{domain:1,full:1}])]"
    )
    assert constant["tau"] is None
    assert constant["flips"] == 0
    assert constant["low"] == constant["high"] == dict(total=0, kept=0)
    assert all(p["domainPercentile"] == p["fullPercentile"] == 50 for p in constant["entries"])
    assert single["tau"] is None


@pytest.mark.parametrize(
    "x,y",
    [
        ([1, 2, 3, 4], [5, 7, 9, 11]),
        ([1, 2, 3, 4, 5], [7, 2, 3, 0, -2]),
        ([1e9 + 1, 1e9 + 2, 1e9 + 3], [3, 6, 8]),
    ],
)
def test_linear_fit_matches_scipy(x, y):
    pairs = [dict(x=a, y=b) for a, b in zip(x, y, strict=True)]
    result = calculate(f"linearFit({json.dumps(pairs)})")
    expected = linregress(x, y)
    assert result["slope"] == pytest.approx(expected.slope)
    assert result["intercept"] == pytest.approx(expected.intercept)
    assert result["r2"] == pytest.approx(expected.rvalue**2)
    assert result["n"] == len(x)


def test_regression_handles_missing_constant_and_insufficient_data():
    fit, vertical, horizontal, single = calculate("""[
        linearFit([{x:1,y:3},{x:2,y:5},{x:3,y:7},{x:null,y:2}]),
        linearFit([{x:1,y:2},{x:1,y:3}]),
        linearFit([{x:1,y:5},{x:2,y:5}]),
        linearFit([{x:1,y:2}])
    ]""")
    assert fit["n"] == 3 and fit["slope"] == 2 and fit["intercept"] == 1
    assert "constant" in vertical["reason"]
    assert horizontal["slope"] == 0 and horizontal["r2"] is None
    assert horizontal["minY"] == horizontal["maxY"] == 5
    assert "two" in single["reason"]


def test_avoid_flag_removes_all_core_contexts_only_for_that_run_and_og():
    source = APP.read_text()
    keys = source[source.index("const rowKey=") : source.index("const stat=")]
    actions = source[source.index("function toggle(r){") : source.index("function renderCohort(){")]
    setup = """
      const r={accession:'P1',protein_id:'P1|domain1',values:{domain:{metric:1},full:{metric:3}}};
      const other={accession:'P2',protein_id:'P2|domain1',
        values:{domain:{metric:2},full:{metric:2}}};
      const D={run:'run1',og:'OG1',domain:'domain1',records:[r,other]};
      const F={metric:{label:'Example property'}};
      const cohort=new Map(),avoidFlags=new Map();
      const fields={feature:{value:'metric'},'rank-tail':{value:'10'},'export-scope':{value:'all'}};
      const $=id=>fields[id],render=()=>{},status=()=>{};
    """
    expression = (
        "(()=>{"
        + setup
        + keys
        + actions
        + """
      const copy={...r,protein_id:'P1|domain2'},copyData={...D,domain:'domain2'};
      const otherOG={...D,og:'OG2'},otherRun={...D,run:'run2'};
      for(const [record,data] of [[r,D],[other,D],[copy,copyData],[r,otherOG],[r,otherRun]])
        cohort.set(rowKey(record,data),{record,data});
      const original=JSON.stringify(D.records);
      toggleAvoid(r);
      const afterFlag={size:cohort.size,flagged:avoided(r),copyFlagged:avoided(copy,copyData),
        otherOG:avoided(r,otherOG),otherRun:avoided(r,otherRun),exported:exportRows().length};
      toggle(r);const blocked=cohort.size===3;
      cohort.set(rowKey(r),{record:r,data:D});const defensiveExport=exportRows().length;
      clearCurrent();const flagSurvives=avoided(r);
      toggleAvoid(r);const noAutoSelect=!selected(r);
      toggle(r);
      return {afterFlag,blocked,defensiveExport,flagSurvives,noAutoSelect,
        canSelectAfterClear:selected(r),unchanged:original===JSON.stringify(D.records)};
    })()"""
    )
    result = calculate(expression)
    assert result["afterFlag"] == dict(
        size=3, flagged=True, copyFlagged=True, otherOG=False, otherRun=False, exported=3
    )
    assert result["blocked"] and result["flagSurvives"] and result["noAutoSelect"]
    assert result["canSelectAfterClear"] and result["unchanged"]
    assert result["defensiveExport"] == 3


def test_avoid_markers_use_dragon_red_and_preserve_additional_diamond():
    source = APP.read_text()
    icons = source[source.index("const PATHS=") : source.index("let D=")]
    marker = source[source.index("function marker(") : source.index("function legend()")]
    result = calculate(
        "(()=>{"
        + icons
        + marker
        + """
        const DRAGON='#C85152',LIME='#84cc16',GRAY='#6E6763',ORANGE='#F28360';
        const THEME={card:'#fff',orangeStroke:'#8A4B2F'},esc=s=>s;
        return [marker([],false,true),marker(['pipeline','additional'],false,true),
                ...['pipeline','length','additional'].map(k=>marker([k],false,true))];
    })()"""
    )
    assert 'fill="#C85152"' in result[0]
    assert 'stroke="#C85152"' in result[1]
    assert "#84cc16" not in "".join(result)
    assert 'fill="#F28360"' in result[1]
    assert result[1].count("<rect") == 1
    for single in result[2:]:
        assert "<rect" not in single
        assert single.count("<path") == 1
        assert 'stroke="#C85152" stroke-width="3"' in single
    assert 'fill="#F28360"' in result[4]
