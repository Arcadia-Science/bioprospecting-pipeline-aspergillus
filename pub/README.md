# Publication analysis

The repository tracks analysis code, pinned source identities, audited summary
statistics, and explicitly selected standalone figures. It does **not** track or
publish the HTML report, manuscript drafts, or the report build manifest.

From the repository root, using the project Python environment with `asp-core`,
the pipeline, PyYAML, Matplotlib, `arcadia_pycolor`, and Atkinson fonts installed:

```sh
python -m pub.src fetch
python -m pub.src fetch-noveltree
python -m pub.src build
pytest pub/tests/ -q
```

`fetch` needs S3 read access. It creates a source lock on first use; subsequent
fetches retrieve only the recorded revisions and verify checksums. `build` works
offline from the verified cache and writes the report to
`pub/private/index.html`, with its build record in `pub/private/build.json`.

`fetch-noveltree` pins additional membership tables, the count matrix, species
tree, and provenance under a separate lock linked to the original source lock.
Neither snapshot is silently refreshed. The build reconciles every membership
cell, unique sequence ID, species-tree tip and universal single-copy family
before making plots. Configured inputs cannot silently be skipped. Biopython
and NumPy are also required for the NovelTree overview.

The additional lock also pins the completed-task trace, expanded selection
command, task wrapper and historical filtering script. The build reconstructs
both core-family ID sets from the recovered thresholds: at least four proteins
from at least two species. This excludes 7,682 smaller families and 59 additional
single-species families from the 24,286 inferred OGs. Of the remaining 16,545,
15 oversized alignments were excluded before bioprospecting, leaving 16,530.
The species-tree/gene-tree split routes eligible families; both sets contribute
to the bioprospecting input cohort.

Three figure sets are written to `pub/figures/` in SVG, PDF and PNG formats:
paired family-size/species-count hexbins, occupancy/copy-number composition,
and the species tree with assigned/unassigned protein counts. Compact summaries
are in `pub/stats/noveltree.json`; source/code/output checksums and software
versions are in `pub/manifests/noveltree_figures.json`. Fixed SVG IDs and omitted
creation timestamps make figures reproducible in the recorded environment.
The generic and private-template HTML builds embed the same standalone figures.

A fresh checkout builds a generic audit report. If a private manuscript template
exists at `pub/private/report.html`, the builder uses it instead. That local
template must contain exactly one each of `{{ARCADIA_CSS}}`, `{{AUDIT_PANEL}}`,
and `{{SOURCE_PANEL}}`. Keep private-template backups in approved private storage;
Git does not back them up.

`pub/private/`, all HTML under `pub/`, the legacy report-manifest path, downloads,
caches, and bulk exports are ignored. A regression test also rejects tracked
files at those report paths. Build commands and CI do not publish anything.

Only explicitly reviewed figure files belong in `pub/figures/` for publication
(SVG, PDF, or PNG). Do not publish the private directory, its HTML/template, or a
bundle of the report's contents. Figure generation does not publish or upload files.
