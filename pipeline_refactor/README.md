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
│   ├── io.py                       # fsspec + atomic-write helpers
│   ├── config.py                   # pipeline.yaml loader
│   ├── lib/                        # per-OG processing functions (importable)
│   │   ├── domain_splitting.py
│   │   ├── domain_properties.py
│   │   ├── domain_rf.py
│   │   ├── tm_scores.py
│   │   ├── patristic_distances.py
│   │   └── properties_outliers.py
│   └── steps/                      # CLI entry points (one per step)
│       ├── domain_splitting.py
│       └── ...
├── notebooks/                      # figure-rendering notebook (make figures)
└── tests/
```
