# Publication analysis

The repository tracks analysis code, pinned source identities, audited summary
statistics, and explicitly selected standalone figures. It does **not** track or
publish the HTML report, manuscript drafts, or the report build manifest.

From the repository root, using the project Python environment with `asp-core`,
the pipeline, PyYAML, Matplotlib, `arcadia_pycolor`, and Atkinson fonts installed:

```sh
python -m pub.src fetch
python -m pub.src build
pytest pub/tests/ -q
```

`fetch` needs S3 read access. It creates a source lock on first use; subsequent
fetches retrieve only the recorded revisions and verify checksums. `build` works
offline from the verified cache and writes the report to
`pub/private/index.html`, with its build record in `pub/private/build.json`.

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
bundle of the report's contents. Figure generation is a later planned PR.
