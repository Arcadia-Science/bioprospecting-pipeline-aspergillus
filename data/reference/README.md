# fold-CATH reference data

The CATH domain-splitting method (`foldseek_cath`) searches each
orthogroup's AlphaFold structures against the **CATH50** foldseek database and maps hits to
CATH superfamily codes via the CATH domain list.

These are large binary reference files (~1.9 GB) and are **git-ignored** (only this README is
tracked). Recreate them in this directory with the steps below. This mirrors the upstream
setup in `2026-aspergillus-domain-splitting` (the repo the method was ported from).

Config keys that point here (`pipeline/pipeline.yaml` → `cath:`):

- `db_local`          — default `data/reference/cath50` (foldseek DB basename; the `cath50*`
                        files sit alongside it)
- `domain_list_local` — default `data/reference/cath-domain-list.txt`

## Recreate from scratch

Requires `foldseek` (provided by the conda env, `envs/dev.yml`) and network access.

```bash
cd data/reference

# a) CATH50 foldseek database (the structural search target) -> ./cath50*
foldseek databases CATH50 cath50 tmp_foldseek_dl
rm -rf tmp_foldseek_dl

# b) CATH domain list (maps classic CATH domain ids like `3itkA01` -> C.A.T.H) -> ./cath-domain-list.txt
#    Pin to the SAME release the CATH50 DB was built from (see cath50.version, e.g. v4.3.0)
#    so the list never drifts ahead of the DB and strands classic ids the DB still references.
curl -fL -o cath-domain-list.txt \
  https://download.cathdb.info/cath/releases/all-releases/v4_3_0/cath-classification-data/cath-domain-list-v4_3_0.txt
```

`acquire_cath.py` does exactly this automatically: it reads `cath50.version` and pulls the
matching `cath-domain-list-<release>.txt`.

## Notes

- `foldseek databases CATH50` downloads the full ~1.9 GB set (which is what is kept here).
  Structural `easy-search` only actually needs the core structural components (~298 MB):
  `cath50{,.dbtype,.index,.lookup,.source,.version}`, `cath50_ca*`, `cath50_ss*`, `cath50_h*`.
  The large `cath50_seq*` / `cath50_taxonomy` files are for sequence/taxonomy modes and can be
  deleted if disk is tight (verified: identical search results). We keep the full set for
  robustness.
- The `af_*` CATH50 targets carry their `C.A.T.H` code in the header; classic CATH domain ids
  are resolved through `cath-domain-list.txt`, so both files are required.
- **Versions — pin the list to the DB release.** The foldseek CATH50 structural DB is
  **CATH v4.3.0** (`cath50.version`, what `foldseek databases CATH50` serves), so the list is
  pulled from the **v4.3.0** release path (above). Do **not** use `latest-release`: it was
  assumed to be a stable superset of v4.3.0, but v4.4.0 (`CathDomainList.v4.4.0`, 2024-12-16)
  actually *dropped/reclassified* 16 domain ids that the v4.3.0-built DB still lists as targets
  (`1zrtQ01`, `1ohfA01`, `2fbwP02`, …). Those are ~0.008% of the 195k DB targets, so short runs
  never hit them — but a hit strands the whole orthogroup, since `resolve_cath` (correctly)
  raises on any classic (non-`af_`) target it cannot map. The full-human-OG run tripped exactly
  this on `OG0000991` (a foldseek hit to `1zrtQ01`). `af_*` targets carry their code in the
  header and are unaffected regardless of list version; only classic ids use the lookup.
- Tested with **foldseek 9.427df8a** (pinned in `envs/dev.yml`).
