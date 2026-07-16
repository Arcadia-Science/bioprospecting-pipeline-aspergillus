"""Tests for the S3-aware figure writer + gallery generator.

Covers:
  * `upload_pyplot_figure` writes a PNG to S3 via the standard
    `bio_io.open_for_write` atomic-rename path
  * `presigned_url` returns a URL containing the expected S3 query params
  * `generate_gallery` produces an HTML page with the expected structure:
      - aggregate <figure> tags at the top
      - an anchor-link index for per-OG navigation
      - one <details> block per OG
      - presigned URLs for S3 inputs, relative paths for local inputs
"""

from __future__ import annotations
from pathlib import Path

import boto3
import matplotlib

matplotlib.use("Agg")  # headless backend for tests

import matplotlib.pyplot as plt
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import figures as fig_lib

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def cfg_with_bucket(tmp_path, moto_endpoint):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    cfg = load_config(cfg_path)
    # Create the output bucket in moto so the upload path succeeds.
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=cfg.s3_bucket)
    return cfg


@pytest.fixture
def small_figure():
    """Draw a tiny figure and yield. Test code calls `_save` after this."""
    fig, ax = plt.subplots(figsize=(2, 2))
    ax.plot([0, 1], [0, 1])
    yield fig
    plt.close(fig)


# ---------------------------------------------------------------------------
# upload_pyplot_figure
# ---------------------------------------------------------------------------


def test_upload_pyplot_figure_writes_to_s3(cfg_with_bucket, small_figure, moto_endpoint):
    """Round-trip: render a tiny plot → upload to S3 → read back the bytes."""
    from aspergillus_bioutility import paths

    uri = paths.figure_aggregate("01_test.png", cfg=cfg_with_bucket)
    fig_lib.upload_pyplot_figure(uri)

    bucket, key = uri[len("s3://") :].split("/", 1)
    obj = boto3.client("s3", endpoint_url=moto_endpoint).get_object(Bucket=bucket, Key=key)
    body = obj["Body"].read()
    # PNG magic header: 89 50 4E 47 0D 0A 1A 0A
    assert body[:8] == b"\x89PNG\r\n\x1a\n"


def test_upload_pyplot_figure_writes_to_local(tmp_path, small_figure):
    """A non-S3 URI gets written to disk via the normal local path."""
    out = tmp_path / "subdir" / "fig.png"
    fig_lib.upload_pyplot_figure(str(out))
    assert out.exists()
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


# ---------------------------------------------------------------------------
# presigned_url
# ---------------------------------------------------------------------------


def test_presigned_url_signs_an_s3_get(cfg_with_bucket, moto_endpoint):
    """The signed URL embeds the bucket, key, and a signature query param.

    boto3 may use either SigV2 (`Signature=...&Expires=...`) or SigV4
    (`X-Amz-Signature=...&X-Amz-Expires=...`) depending on the endpoint and
    client config — accept either.
    """
    url = fig_lib.presigned_url("s3://my-bucket/path/to/figure.png", ttl=300)
    assert "my-bucket" in url
    assert "path/to/figure.png" in url
    assert "Signature=" in url  # matches both SigV2 and SigV4 ("X-Amz-Signature")
    assert "Expires=" in url  # matches both SigV2 ("Expires=") and SigV4 ("X-Amz-Expires=")


def test_presigned_url_rejects_non_s3():
    with pytest.raises(ValueError, match="not an S3 URI"):
        fig_lib.presigned_url("file:///tmp/foo.png")
    with pytest.raises(ValueError, match="not an S3 URI"):
        fig_lib.presigned_url("/tmp/foo.png")


# ---------------------------------------------------------------------------
# generate_gallery
# ---------------------------------------------------------------------------


def test_generate_gallery_produces_well_formed_html(tmp_path, cfg_with_bucket):
    """Local URIs → relative paths; S3 URIs → presigned URLs in <img src>."""
    out = tmp_path / "data" / "figures" / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_with_bucket,
        aggregate_uris=[
            "s3://my-bucket/figures/aggregate/01_pipeline_status.png",
        ],
        per_og_uris={
            "OG0000001": [
                "s3://my-bucket/figures/per_og/OG0000001/OG0000001_pca.png",
                "s3://my-bucket/figures/per_og/OG0000001/OG0000001_arch.png",
            ],
            "OG0000002": [
                "s3://my-bucket/figures/per_og/OG0000002/OG0000002_pca.png",
            ],
        },
        output_path=out,
        effective_mode="domain_only",
        extra_metadata={"figures_dest": "s3"},
    )
    assert out.exists()
    html = out.read_text()
    # Title + run metadata
    assert "Aspergillus bio-utility" in html
    assert "mode=domain_only" in html
    assert "figures_dest=s3" in html
    # Aggregate figure rendered server-side with a presigned URL
    assert "01_pipeline_status.png" in html
    assert "Signature=" in html  # SigV2 / SigV4
    # JS dependencies + JSON data block embedded
    assert 'id="gallery-data"' in html
    assert "datatables.net" in html.lower()
    # Per-OG figures rendered client-side via JS — assert they're in the JSON
    # blob the JS will read on page load.
    import json
    import re
    m = re.search(r'<script id="gallery-data" type="application/json">(.*?)</script>',
                  html, re.DOTALL)
    assert m, "embedded JSON data block missing"
    data = json.loads(m.group(1).replace("<\\/", "</"))
    assert set(data["per_og_figures"]) == {"OG0000001", "OG0000002"}
    assert len(data["per_og_figures"]["OG0000001"]) == 2
    assert len(data["aggregate_figures"]) == 1
    # Browser-side lazy loading still on (aggregate <figure> elements +
    # the JS template for per-OG thumbnails)
    assert 'loading="lazy"' in html


def test_generate_gallery_with_local_uris_uses_relative_paths(tmp_path, cfg_with_bucket):
    """Local URIs become relative to the gallery's directory — no signing call."""
    fig_dir = tmp_path / "data" / "figures"
    (fig_dir / "per_og" / "OG0000001").mkdir(parents=True)
    agg = fig_dir / "01.png"
    per = fig_dir / "per_og" / "OG0000001" / "OG0000001_pca.png"
    agg.write_bytes(b"")
    per.write_bytes(b"")

    fig_lib.generate_gallery(
        cfg=cfg_with_bucket,
        aggregate_uris=[str(agg)],
        per_og_uris={"OG0000001": [str(per)]},
        output_path=fig_dir / "index.html",
        effective_mode="domain_only",
        extra_metadata={"figures_dest": "local"},
    )
    html = (fig_dir / "index.html").read_text()
    # Aggregate <figure> rendered server-side with a relative path.
    assert 'src="01.png"' in html
    # Per-OG figures live inside the embedded JSON data block (JS-rendered).
    import json
    import re
    m = re.search(r'<script id="gallery-data" type="application/json">(.*?)</script>',
                  html, re.DOTALL)
    data = json.loads(m.group(1).replace("<\\/", "</"))
    per_og_url = data["per_og_figures"]["OG0000001"][0]["url"]
    assert "per_og/OG0000001/OG0000001_pca.png" in per_og_url
    # The "presigned for 7 days" note doesn't appear in pure-local mode.
    assert "presigned for 7 days" not in html


def test_generate_gallery_handles_no_figures(tmp_path, cfg_with_bucket):
    """An empty pipeline run shouldn't make the gallery generator crash."""
    out = tmp_path / "data" / "figures" / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_with_bucket,
        aggregate_uris=[],
        per_og_uris={},
        output_path=out,
    )
    html = out.read_text()
    # No aggregate figures + no per-OG figures still produces a valid page
    # with the empty JSON blob. The triage section is removed by JS at runtime
    # if the triage table is empty.
    assert "Per-OG figures (0 orthogroup" in html
    import json
    import re
    m = re.search(r'<script id="gallery-data" type="application/json">(.*?)</script>',
                  html, re.DOTALL)
    data = json.loads(m.group(1).replace("<\\/", "</"))
    assert data["aggregate_figures"] == []
    assert data["per_og_figures"] == {}
