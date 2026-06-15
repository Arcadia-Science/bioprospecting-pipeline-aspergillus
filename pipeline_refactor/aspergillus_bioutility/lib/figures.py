"""S3-aware figure writers + browsable gallery generator.

`make figures` runs the figures notebook, which renders matplotlib figures for
every OG. By default these are streamed to S3 (no local PNG clutter) and a
single static HTML gallery is dropped locally; opening the gallery in a
browser loads each image via a 7-day presigned URL.

Three responsibilities live here so the notebook stays thin:

  * `upload_pyplot_figure(uri)` — render the current matplotlib figure to a
    BytesIO buffer and upload via `bio_io.open_for_write` (atomic on S3 via
    the `.partial` rename).
  * `presigned_url(s3_uri, ttl)` — sign one URL for the in-browser fetches.
  * `generate_gallery(...)` — build the static HTML index page. Pure function
    over the URI lists, easy to unit-test.

The notebook decides where to dispatch by reading `FIGURES_DEST`:

  * `FIGURES_DEST=s3` (default)   — upload to `paths.figure_*` and link
    presigned URLs in the gallery.
  * `FIGURES_DEST=local`          — write under `data/figures/` and link
    relative paths.

The gallery file path is `paths.figure_gallery_local(cfg)` in both modes —
so `open data/figures/index.html` is the entry point regardless.
"""

from __future__ import annotations
import functools
import html
import io
import logging
from datetime import UTC, datetime
from pathlib import Path

import boto3
import matplotlib.pyplot as plt

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import Config

logger = logging.getLogger(__name__)

#: Max S3-presigned-URL lifetime when signing with an IAM user / long-lived
#: credentials. STS-based creds cap shorter (12h) but that's also fine.
PRESIGNED_TTL_SECONDS = 7 * 24 * 60 * 60


def upload_pyplot_figure(uri: str, *, dpi: int = 110) -> None:
    """Render the current `plt.gcf()` to PNG and upload to `uri`.

    Atomic on S3 (writes to `<key>.partial` then renames; see
    `bio_io.open_for_write`). On a local URI, ensures parent dirs exist.
    """
    buf = io.BytesIO()
    plt.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    buf.seek(0)
    with bio_io.open_for_write(uri, mode="wb") as fh:
        fh.write(buf.read())


@functools.lru_cache(maxsize=1)
def _s3_client():
    """Reuse a single boto3 S3 client across all presigned-URL signings — a
    gallery on a 16k-OG corpus signs ~2000+ URLs in a tight loop, so paying
    the client-construction + credential-resolution cost once is meaningful."""
    return boto3.client("s3")


def presigned_url(s3_uri: str, *, ttl: int = PRESIGNED_TTL_SECONDS) -> str:
    """Generate a GetObject presigned URL for an `s3://bucket/key` URI."""
    if not s3_uri.startswith("s3://"):
        raise ValueError(f"not an S3 URI: {s3_uri}")
    bucket, key = s3_uri[len("s3://") :].split("/", 1)
    return _s3_client().generate_presigned_url(
        "get_object",
        Params={"Bucket": bucket, "Key": key},
        ExpiresIn=ttl,
    )


def _gallery_img_src(uri: str, *, output_dir: Path) -> tuple[str, str]:
    """Return `(url, label)` for an `<img>` tag.

    Local URIs become a relative path from the gallery HTML's directory;
    S3 URIs are presigned.
    """
    if uri.startswith("s3://"):
        url = presigned_url(uri)
        label = uri.rsplit("/", 1)[-1]
    else:
        p = Path(uri)
        try:
            url = p.relative_to(output_dir).as_posix()
        except ValueError:
            # Different roots — fall back to absolute file:// URI.
            url = p.as_uri()
        label = p.stem
    return url, label


def generate_gallery(
    *,
    cfg: Config,
    aggregate_uris: list[str],
    per_og_uris: dict[str, list[str]],
    output_path: Path,
    title: str = "Aspergillus bio-utility — figure index",
    effective_mode: str = "",
    extra_metadata: dict | None = None,
) -> Path:
    """Write a static HTML page that links every figure by URL.

    `aggregate_uris` are listed at the top of the page. `per_og_uris` is
    grouped under one `<details>` block per OG, with a quick-jump anchor
    index above. Images use `loading="lazy"` so a 2000-image gallery
    doesn't melt the browser on open.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    extra_metadata = extra_metadata or {}

    def _img(uri: str) -> str:
        url, label = _gallery_img_src(uri, output_dir=output_path.parent)
        return (
            f'<figure><a href="{html.escape(url)}" target="_blank">'
            f'<img src="{html.escape(url)}" loading="lazy" '
            f'style="max-width:520px;border:1px solid #ddd"></a>'
            f"<figcaption>{html.escape(label)}</figcaption></figure>"
        )

    meta_parts = [
        f"run_id={html.escape(cfg.run_id)}",
        f"effective_mode={html.escape(effective_mode)}" if effective_mode else "",
        f"config_hash={html.escape(cfg.fingerprint())}",
        *(f"{k}={html.escape(str(v))}" for k, v in extra_metadata.items()),
        f"generated {datetime.now(UTC):%Y-%m-%d %H:%M UTC}",
    ]
    meta = " · ".join(m for m in meta_parts if m)

    using_s3 = any(uri.startswith("s3://") for uri in aggregate_uris) or any(
        any(u.startswith("s3://") for u in v) for v in per_og_uris.values()
    )
    expiry_note = (
        "<p class=note>Image URLs are presigned for 7 days. "
        "Re-run <code>make figures</code> to refresh.</p>"
        if using_s3
        else ""
    )

    parts: list[str] = [
        "<!doctype html><meta charset=utf-8>",
        f"<title>{html.escape(title)}</title>",
        "<style>"
        "body{font-family:system-ui,sans-serif;max-width:1200px;margin:2em auto;padding:0 1em}"
        "figure{display:inline-block;margin:6px;vertical-align:top}"
        "figcaption{font-size:.85em;color:#555;text-align:center;word-break:break-word;max-width:520px}"
        "details{margin:1em 0;border:1px solid #eee;padding:.5em 1em;border-radius:6px}"
        "summary{cursor:pointer;font-weight:600}"
        ".meta{color:#888;font-size:.9em;margin-bottom:1em}"
        ".note{background:#fef7e0;border:1px solid #f0c14b;"
        "padding:.6em 1em;border-radius:6px;margin:1em 0}"
        ".og-index{line-height:1.8;font-family:ui-monospace,monospace;font-size:.9em}"
        ".og-index a{display:inline-block;margin-right:6px}"
        "</style>",
        f"<h1>{html.escape(title)}</h1>",
        f"<p class=meta>{meta}</p>",
        expiry_note,
        "<h2>Summary plots</h2>",
    ]
    if aggregate_uris:
        parts += [_img(uri) for uri in aggregate_uris]
    else:
        parts.append("<p><em>no summary plots present yet</em></p>")

    parts.append(f"<h2>Per-OG figures ({len(per_og_uris)} orthogroup(s))</h2>")
    if per_og_uris:
        # Quick-jump anchor index across the top so users don't scroll 2000 PNGs.
        parts.append("<p class=og-index>")
        for og in sorted(per_og_uris):
            parts.append(f'<a href="#og-{html.escape(og)}">{html.escape(og)}</a>')
        parts.append("</p>")

        for og in sorted(per_og_uris):
            pngs = per_og_uris[og]
            parts.append(
                f'<details id="og-{html.escape(og)}">'
                f"<summary>{html.escape(og)} &mdash; {len(pngs)} figure(s)</summary>"
            )
            parts += [_img(uri) for uri in pngs]
            parts.append("</details>")

    output_path.write_text("\n".join(parts))
    n_per_og_total = sum(len(v) for v in per_og_uris.values())
    logger.info(
        "wrote gallery: %s (%d summary, %d per-OG figures across %d OG(s))",
        output_path,
        len(aggregate_uris),
        n_per_og_total,
        len(per_og_uris),
    )
    return output_path
