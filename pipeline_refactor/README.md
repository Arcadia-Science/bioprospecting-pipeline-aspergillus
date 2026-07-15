# pipeline_refactor/

All work on the high-throughput pipeline lives here. The legacy notebook-based analysis stays untouched under the repo's top-level `data/` and `notebooks/` directories so the two can be compared side-by-side during the refactor.

See `../ARCHITECTURE.md` for the design and decisions log, and `../CHANGELOG.md` for delivery history.

## Layout

```
pipeline_refactor/
├── README.md                       # this file
├── pyproject.toml                  # makes `aspergillus_bioutility` installable
├── pipeline.yaml                   # canonical run config
├── Snakefile                       # orchestration — local (per-OG fan-out, mode-aware)
├── nextflow/                       # orchestration — AWS-scale (main.nf, acquire.nf, modules/, Dockerfile; see nextflow/README.md)
├── aspergillus_bioutility/         # the Python package
│   ├── __init__.py
│   ├── orthogroups.py              # OG resolver
│   ├── paths.py                    # S3/local URI abstraction
│   ├── io.py                       # fsspec + atomic-write helpers + listdir_cached
│   ├── config.py                   # pipeline.yaml loader + fingerprint
│   ├── lib/                        # importable processing functions
│   │   ├── aggregate.py            # shared fragment write/concat (Snakemake + Nextflow)
│   │   ├── peripherality_common.py # shared MAD-z helper + 3.5 threshold constant
│   │   ├── domain_splitting.py         # per-OG, in DAG (per_protein / TED method)
│   │   ├── cath_domain_splitting.py    # per-OG, in DAG (foldseek_cath method — the DEFAULT)
│   │   ├── domain_scoping.py       # per-OG, in DAG (conservation + divergent positions)
│   │   ├── og_structural_alignment.py  # per-OG, in DAG (whole-protein superposition)
│   │   ├── domain_properties.py    # per-OG, in DAG  (physchem peripherality)
│   │   ├── domain_rf.py            # per-OG, in DAG
│   │   ├── patristic_peripherality.py  # per-OG, in DAG  (tree peripherality)
│   │   ├── structural_peripherality.py # per-OG, in DAG  (TM-align peripherality)
│   │   ├── tm_scores.py            # per-OG, in DAG (full mode only)
│   │   ├── patristic_distances.py  # per-OG, in DAG (full mode only)
│   │   ├── properties_outliers.py  # per-OG, in DAG (full mode only)
│   │   ├── figures.py              # post-pipeline: PNG → S3 + HTML gallery
│   │   └── triage.py               # post-pipeline: outlier ranking + UniProt lookup
│   └── steps/                      # CLI entry points (per-OG steps, triage, Nextflow drivers)
│       ├── domain_splitting.py … properties_outliers.py   # one joblib CLI per per-OG step
│       ├── triage_outliers.py      # `make triage`
│       ├── run_step.py             # single-OG dispatcher (Nextflow per-OG task)
│       ├── aggregate_step.py       # fragment concat / discordance reduce (Nextflow)
│       ├── make_figures.py         # figures CLI (drives make_figures.ipynb)
│       └── acquire/                # reference/structure acquisition CLIs (acquire.nf)
├── notebooks/
│   └── make_figures.ipynb          # `make figures` runs this in-place
└── tests/                          # ~280 offline unit tests + 2 integration tests
```

The split between `lib/` and `steps/` is deliberate: `lib/*.py` is pure-Python and importable from notebooks, scripts, or tests; `steps/*.py` is the thin argparse driver that the Snakefile (or a human) invokes. The two post-pipeline modules (`lib/figures.py`, `lib/triage.py`) follow the same pattern — the notebook / `triage_outliers` CLI is the thin caller; the heavy lifting lives in `lib/`.

Two orchestrators drive the same `lib/*.process_orthogroup` layer: **Snakemake** (`Snakefile`, local) and **Nextflow** (`nextflow/`, AWS-scale). The Nextflow per-OG task is `steps/run_step.py` (a single-OG dispatcher mirroring the Snakefile `run:` blocks); both share `lib/aggregate.py` for fragment concat so outputs stay identical. See `nextflow/README.md`.
