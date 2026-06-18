# pipeline_refactor/

All work on the high-throughput pipeline lives here. The legacy notebook-based analysis stays untouched under the repo's top-level `data/` and `notebooks/` directories so the two can be compared side-by-side during the refactor.

See `../ARCHITECTURE.md` for the design and decisions log, and `../CHANGELOG.md` for delivery history.

## Layout

```
pipeline_refactor/
├── README.md                       # this file
├── pyproject.toml                  # makes `aspergillus_bioutility` installable
├── pipeline.yaml                   # canonical run config
├── Snakefile                       # orchestration (per-OG fan-out, mode-aware)
├── aspergillus_bioutility/         # the Python package
│   ├── __init__.py
│   ├── orthogroups.py              # OG resolver
│   ├── paths.py                    # S3/local URI abstraction
│   ├── io.py                       # fsspec + atomic-write helpers + listdir_cached
│   ├── config.py                   # pipeline.yaml loader + fingerprint
│   ├── lib/                        # importable processing functions
│   │   ├── peripherality_common.py # shared MAD-z helper + 3.5 threshold constant
│   │   ├── domain_splitting.py     # per-OG, in DAG
│   │   ├── domain_properties.py    # per-OG, in DAG  (physchem peripherality)
│   │   ├── domain_rf.py            # per-OG, in DAG
│   │   ├── patristic_peripherality.py  # per-OG, in DAG  (tree peripherality)
│   │   ├── structural_peripherality.py # per-OG, in DAG  (TM-align peripherality)
│   │   ├── tm_scores.py            # per-OG, in DAG (full mode only)
│   │   ├── patristic_distances.py  # per-OG, in DAG (full mode only)
│   │   ├── properties_outliers.py  # per-OG, in DAG (full mode only)
│   │   ├── figures.py              # post-pipeline: PNG → S3 + HTML gallery
│   │   └── triage.py               # post-pipeline: outlier ranking + UniProt lookup
│   └── steps/                      # CLI entry points (one per per-OG step + triage)
│       ├── domain_splitting.py
│       ├── domain_properties.py
│       ├── domain_rf.py
│       ├── patristic_peripherality.py
│       ├── structural_peripherality.py
│       ├── tm_scores.py
│       ├── patristic_distances.py
│       ├── properties_outliers.py
│       └── triage_outliers.py      # `make triage`
├── notebooks/
│   └── make_figures.ipynb          # `make figures` runs this in-place
└── tests/                          # ~190 offline unit tests + 2 integration tests
```

The split between `lib/` and `steps/` is deliberate: `lib/*.py` is pure-Python and importable from notebooks, scripts, or tests; `steps/*.py` is the thin argparse driver that the Snakefile (or a human) invokes. The two post-pipeline modules (`lib/figures.py`, `lib/triage.py`) follow the same pattern — the notebook / `triage_outliers` CLI is the thin caller; the heavy lifting lives in `lib/`.
