# notebooks/legacy — reference / provenance only

These are the original single-OG Jupyter notebooks that the production pipeline was refactored
from. **Their logic is fully captured** in `pipeline_refactor/aspergillus_bioutility/lib/` — they
are kept only as (a) provenance (the "Source" column in `ARCHITECTURE.md`'s Scope table maps each
step back to its notebook) and (b) an occasional single-OG interactive-debugging aid.

They are **not run by the pipeline**, are excluded from lint (`ruff`), and have had their cell
outputs stripped. Do not add pipeline logic here — change the corresponding `lib/*.py` module.

| Notebook | Production home |
|---|---|
| `domain_splitting.ipynb` | `lib/domain_splitting.py` (+ `lib/cath_domain_splitting.py`) |
| `domain_properties.ipynb` | `lib/domain_properties.py` (+ `lib/domain_scoping.py`) |
| `domain_tree_rf_discordance.ipynb` | `lib/domain_rf.py` (+ `lib/patristic_peripherality.py`) |
| `patristic_distances.ipynb` | `lib/patristic_distances.py` |
| `properties_outliers.ipynb` | `lib/properties_outliers.py` |
| `tmscore_vs_seqid.ipynb` | `lib/tm_scores.py` |

Notebooks that are **not** here (and why): `make_figures.ipynb` is live (under `pipeline_refactor/`);
`afdb_download.ipynb` is fully ported to `steps/acquire/` (including its §7 integrity
audit → `acquire_structures --verify`); `msa_complexity.ipynb`'s metrics are ported to
`lib/msa_complexity.py` + the `msa_complexity` per-OG step (its heavy Pythia section is
deferred — Phase B — and still lives only in that notebook); one-OG MSA+PDB recovery is
now `scripts/recover_og.py`.
