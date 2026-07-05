# fold-CATH reference data

The fold-CATH domain-splitting method (`domain_method=foldseek_cath`) searches each
orthogroup's AlphaFold structures against the **CATH50** foldseek database and maps hits to
CATH superfamily codes via the CATH domain list.

These are large binary reference files (~1.9 GB) and are **git-ignored** (only this README is
tracked). Recreate them in this directory with the steps below. This mirrors the upstream
setup in `2026-aspergillus-domain-splitting` (the repo the method was ported from).

Config keys that point here (`pipeline_refactor/pipeline.yaml` → `cath:`):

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
curl -L -o cath-domain-list.txt \
  http://download.cathdb.info/cath/releases/latest-release/cath-classification-data/cath-domain-list.txt
```

## Notes

- `foldseek databases CATH50` downloads the full ~1.9 GB set (which is what is kept here).
  Structural `easy-search` only actually needs the core structural components (~298 MB):
  `cath50{,.dbtype,.index,.lookup,.source,.version}`, `cath50_ca*`, `cath50_ss*`, `cath50_h*`.
  The large `cath50_seq*` / `cath50_taxonomy` files are for sequence/taxonomy modes and can be
  deleted if disk is tight (verified: identical search results). We keep the full set for
  robustness.
- The `af_*` CATH50 targets carry their `C.A.T.H` code in the header; classic CATH domain ids
  are resolved through `cath-domain-list.txt`, so both files are required.
- **Versions (note the skew):** the foldseek CATH50 structural DB is **CATH v4.3.0**
  (`cath50.version`, what `foldseek databases CATH50` serves); the `cath-domain-list.txt` is
  **v4.4.0** (`CathDomainList.v4.4.0`, 2024-12-16, from the README's `latest-release` curl).
  This pairing is what the upstream setup produces and is benign in practice — `af_*` targets
  need no lookup, and `resolve_cath` raises if any classic id fails to resolve (none have, on
  *Aspergillus* runs, since 4.4.0's ids are a stable superset of 4.3.0's). For strict version
  matching, pull `cath-domain-list.txt` from the v4.3.0 release path instead of `latest-release`.
- Tested with **foldseek 10.941cd33** (pinned in `envs/dev.yml`).
- **Auto-download:** the full DB + domain list are already staged on S3 at
  `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/reference/`
  (41 objects, ~3 GB). On a machine where these local files are absent,
  `cath_domain_splitting.ensure_cath_reference(cfg)` pulls them from S3 on first use (from
  `cath.bucket`/`cath.db_prefix`\*, `cath.domain_list_key`) — so the manual recreate steps
  above are only needed if you want to rebuild from source.
