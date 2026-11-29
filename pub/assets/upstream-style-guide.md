# Arcadia report and plotting style

This is the shared visual specification for Codex, Claude and human contributors to Evolutionary signal. Apply it to the report, explanatory diagrams and exported scientific figures. Scientific meaning takes priority over decoration.

## Source and scope

Adapted from the publication conventions in **2026-twilight-zone-explorer**, specifically `scripts/arcadia_plot_style.py`, `docs/publication-dimensions.md`, `reports/assets/style-guide-reference.json` and its bundled fonts. The copied [source manifest](../reports/assets/style-provenance.json) records the repository revision and hashes of the actual files read. The [palette reference](../reports/assets/style-guide-reference.json) records the original Arcadia 2026 PDF hash and printed color values.

Use that repository's publication palette, not its earlier `src/twilight_zone_explorer/viz/style.py` palette. The PDF values for Parchment, Lapis, Chateau and Tangerine take precedence over the differing `arcadia-pycolor` 0.6.5 values. This repository reads the recorded colors directly and does not require that package.

Typography, the Parchment background and export dimensions follow the source's publication conventions. The semantic assignments below and the responsive report layout are adaptations for this project; they are not additional Arcadia brand requirements. The original PDF has not been re-audited here.

## One implementation

- [scripts/arcadia_style.py](../scripts/arcadia_style.py): shared colors, embedded web fonts, Matplotlib defaults, numeric typography and color scales.
- [reports/assets/style-guide-reference.json](../reports/assets/style-guide-reference.json): exact named palette values. Resolve color tokens from this file instead of adding hex literals to generators.
- [reports/assets/fonts](../reports/assets/fonts): Next and Mono fonts, their manifests and SIL Open Font License notices. Keep the licenses when copying or distributing fonts.

The evolving planning report and its generators are local, gitignored files. When they are available, edit their sources and regenerate outputs; keep those files out of setup or implementation commits. The shared style helper and assets above work without the planning documents.

## Color by meaning

| Use | Arcadia color | Rule |
| --- | --- | --- |
| Page and chart background | Parchment `#FEF7F1` | Use opaque backgrounds in exports. |
| Main text | Slate `#43413F` | Dark text for paragraphs, labels and axes. |
| Secondary text | Charcoal `#484B50` | Keep caveats and captions readable. |
| Links and emphasis | Lapis `#2B66A2` | Underline links; retain a visible keyboard focus indicator. |
| Dividers and guides | Chateau `#B9AFA7` | Never use this light tone for body text. |
| Neutral supporting panels | Shell `#EDE0D6`, Gray `#EBEDE8` | Backgrounds, not a scientific outcome. |
| Optional/proposed notes | Oat `#F5E4BE` | Accompany with an explicit text label. |
| Close / intermediate / broad curves | Lapis / Lilac `#6862AB` / Terracotta `#964222` | Also use solid / dashed / dash-dot lines. |
| Absolute recovery | Parchment → Lapis | Sequential light-to-dark scale; keep 0–100% across comparable panels. |
| Change in recovery | Cinnabar `#9E3F41` → Parchment → Lapis | Negative / zero / positive; symmetric limits around zero. |
| Species / gene reference | Lapis / Terracotta | Keep this identity fixed across history figures. |
| Neither / tied | Shell / Parchment with hatching | Show both explicitly, with numeric labels. |

Do not use rainbow palettes, a diverging scale for a strictly positive quantity, or color alone to communicate identity. Direct labels, line styles, signs, hatching and value tables provide redundant cues. Missing data must be labeled “not evaluable,” not colored as zero. Choose White or Black (`#09090A`) heatmap labels according to contrast; require at least 4.5:1 for the displayed values, adding an opaque label background if neither works.

## Typography

Use **Atkinson Hyperlegible Next** for prose, headings, axes and descriptive labels. Use **Atkinson Hyperlegible Mono** for standalone numbers, numeric ticks, numeric table cells and sequences/code. A descriptive label such as “Layer 16” remains Next.

The source publication's native figure sizes are:

| Role | Size |
| --- | --- |
| Body, axis and descriptive labels | 15 pt |
| Standalone numbers | 14.5 pt |
| Legend title, when needed | 17 pt |
| Multi-panel letters, when needed | 38 pt |

Use medium or semibold headings and regular numeric labels. Increase the canvas or reorganize the plot when labels collide; do not shrink the type. Use a fallback only for a glyph absent from the bundled fonts, and record it. Keep labels as editable SVG text; PDFs embed font subsets. Standalone SVG viewers need the bundled fonts installed, while the HTML embeds its fonts and works offline.

For HTML, use 17–18 px body text with approximately 1.6 line spacing, 15–16 px table/caption text where possible, and a restrained heading hierarchy. The five-column literature table may use 14 px at desktop widths; give its explanatory column extra space and switch to labeled row cards on narrow screens. HTML pixel sizes are reading-layout choices, not native publication point sizes.

## Figures and exports

Use a 1,000-point-wide canvas for full-width plots and 490 points for half-width plots. Choose a height suited to the content, below 1,200 points. Export PNG at **72 DPI**, so a 1,000-point SVG/PDF width corresponds to a 1,000-pixel PNG. Preserve native dimensions; do not crop the export with `bbox_inches='tight'` or rewrite its point units to pixels. SVG, PDF and PNG must agree in physical canvas size.

Use thin axes, remove top/right spines, keep legends unboxed, and show only useful grid lines. Overall explanations belong in the report title and caption. Short panel labels may identify different quantities. Retain a visible “Synthetic example” label on illustrative exports, as well as metadata identifying them as examples.

These dimensions apply to exported plots. HTML flow diagrams can reflow at the reader's width. Avoid embedding tiny text in raster images. Export plots as SVG, PNG and PDF; provide full-size links and a value table alongside the embedded version. Preserve the meaning of the chart at narrow widths, using scrolling or stacked panels when necessary.

## Report structure and writing

Each method figure has a title, an immediate one-sentence summary, a clear account of the inputs and processing, and an interpretation. Label proposed designs and synthetic results explicitly. Keep captions next to the figure. Explain uncertainty, exclusions and reference limitations where the result would be interpreted.

Experiment descriptions explain motivation, what we will do and what we will learn in plain scientific language. Link to technical specifications for implementation detail. Literature tables must explain the unanswered question in complete sentences; distinguish questions outside the cited study's scope from methodological weaknesses.

Use spacious paragraphs, restrained borders and neutral panels. Avoid decorative gradients, oversized badges, promotional phrasing and color-coded status without text. Preserve figure navigation, explanatory text and source links when editing an existing report.

## Accessibility and responsive behavior

- Embed fonts in the HTML; require no network requests to read the report.
- Use semantic headings and table headers, labeled controls and visible keyboard focus.
- Give SVGs accessible titles/descriptions or labels; keep IDs unique after embedding multiple charts.
- Keep study tables readable on narrow screens with row labels. Allow other wide tables and plots to scroll within their own containers.
- Do not interpret color as statistical significance. Label units, scales and numerical outcomes explicitly.
- Printing must expand technical details, preserve readable figures and restore the reader's previous expansion state afterward.

## Checks and review

Run `make check` after installing the package and development dependencies. This runs the analysis tests, checks Ruff lint/format conventions and verifies the bundled palette, fonts, licenses and provenance using `scripts/check_style_assets.py`. Style-asset validation uses the standard library and requires no local planning files.

To use the plotting helper, import `apply_plot_style` from `scripts/arcadia_style.py` within a script in that directory, apply it before creating plots, and call `style_plot_text(fig)` before exporting. Matplotlib is imported only by the plotting functions; embedded HTML fonts and named colors can be used without it. Future figure generators must declare their own inputs, output paths and validation commands.

If the local planning tools are present, rebuild with `make figures`, then `make report`, and run `make validate-report`. Those targets and their scientific content are not part of a fresh clone.

Inspect exports at native size and report layouts at desktop and narrow widths when a browser is available. Check line/legend distinctions, label clipping, table readability, keyboard focus and printed pages. If rendering is unavailable, state that limitation. Do not claim visual or scientific validation from a syntax or style check.
