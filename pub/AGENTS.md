# Publication work

Keep the publication narrative, captions, methods and planning content in the
single generated `pub/private/index.html`; edit `pub/private/report.html` and
rebuild. Both files and the report build manifest are local-only and ignored by
Git. Never commit, upload, attach to public PRs, or publish the HTML or manuscript
template. The agreed six-PR plan is in that private report: source audit,
NovelTree overview, domain coverage, outlier landscape, case studies, and final
report assembly. Use Arcadia plotting styles and embedded Atkinson
fonts; publication builds must not silently fall back to generic styling.

For every implementation PR, follow the user's explicit review workflow:

1. Implement the current planned objective and run relevant checks.
2. Commit, push, and open a PR.
3. Deploy a fresh independent agent that did not implement the change to review
   the PR's current commit, including code and scientific/data claims.
4. Resolve findings and obtain review of the updated commit. Required CI must pass.
5. Only then ask the user to merge. Do not merge on the user's behalf.

Preserve missing/excluded/failed/unflagged distinctions, exact counting units,
source revisions and reproducible denominators. Do not commit downloaded source
files, caches, large derived tables, or report HTML/manuscript content. Compact
statistics and explicitly selected standalone figures may be tracked. Put only
reviewed public figure files (SVG/PDF/PNG) in `pub/figures/`; never export the
private report or its embedded assets as a publication bundle. Shared code must
build a generic local audit report without requiring the private manuscript.
