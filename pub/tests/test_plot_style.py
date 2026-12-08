"""Publication export contract, licensed assets and immutable selection inputs."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET

import pytest
from arcadia_pycolor import colors
from arcadia_pycolor.style_defaults import ARCADIA_MATPLOTLIB_RC_PARAMS
from PIL import Image, ImageChops, ImageDraw

from pub.src import style
from pub.src.pair_sources import selection_manifest
from pub.src.plot_export import (
    HEIGHTS,
    LETTER_INSET,
    PANEL_BACKGROUNDS,
    WIDTHS,
    figure_filename,
    save,
)


def test_bundled_assets_match_recorded_sources():
    manifest = json.loads((style.ASSETS / "fonts/manifest.json").read_text())
    for name, digest in manifest.items():
        assert hashlib.sha256((style.ASSETS / "fonts" / name).read_bytes()).hexdigest() == digest
    assert {"OFL-Next.txt", "OFL-Mono.txt"} <= manifest.keys()
    provenance = json.loads((style.ASSETS / "provenance.json").read_text())
    palette = (style.ASSETS / "style-guide-reference.json").read_bytes()
    assert (
        hashlib.sha256(palette).hexdigest()
        == provenance["files"]["reports/assets/style-guide-reference.json"]
    )
    assert style.COLORS == {
        name: str(getattr(colors, name.lower())) for name in json.loads(palette)["core_colours"]
    }


def test_export_contract(tmp_path):
    style.arcadia_style()
    import matplotlib.pyplot as plt

    for key in ("axes.edgecolor", "axes.prop_cycle", "xtick.major.size", "legend.fontsize"):
        assert plt.rcParams[key] == ARCADIA_MATPLOTLIB_RC_PARAMS[key]
    fig, ax = plt.subplots()
    ax.plot([0, 1], [1, 2])
    ax.set(xlabel="Domain value", ylabel="Full value", title="A  Example & comparison")
    save(fig, tmp_path, "example")
    plt.close(fig)
    svg = ET.parse(tmp_path / "example.svg").getroot()
    ns = {"s": "http://www.w3.org/2000/svg"}
    assert svg.attrib["width"] == "1000pt"
    assert svg.attrib["height"] == "700pt"
    assert svg.find("s:title", ns) is not None
    assert svg.find("s:desc", ns) is not None
    assert svg.findall(".//s:text", ns)
    panels = [
        g for g in svg.findall(".//s:g", ns) if g.get("id", "").startswith("publication-panel-")
    ]
    assert len(panels) == 1
    letter = panels[0].find("s:text", ns)
    assert letter.text == "A"
    assert "#b9afa7" in letter.get("style", "")
    assert "500" not in letter.get("style", "")
    assert "38px" in letter.get("style", "")
    assert "Atkinson Hyperlegible Next" in letter.get("style", "")
    assert ax.get_title() == "Example & comparison"
    numbers = [
        g for g in svg.findall(".//s:g", ns) if g.get("id", "").startswith("publication-number-")
    ]
    assert numbers
    for group in numbers:
        for node in group.findall(".//s:text", ns):
            assert "Atkinson Hyperlegible Mono" in node.get("style", "")
            assert "14.5px" in node.get("style", "")
    text = (tmp_path / "example.svg").read_text()
    assert "Atkinson Hyperlegible Mono" in text
    assert "data:font/ttf;base64," in text
    assert "#fef7f1" in text
    png = Image.open(tmp_path / "example.png").convert("RGBA")
    assert png.size == (1000, 700)
    assert png.getchannel("A").getextrema() == (255, 255)
    assert png.getpixel((0, 0)) == (254, 247, 241, 255)
    pdf = (tmp_path / "example.pdf").read_bytes()
    assert b"/FontFile2" in pdf
    box = re.search(rb"/MediaBox\s*\[([^]]+)\]", pdf)
    assert [float(n) for n in box[1].split()] == [0, 0, 1000, 700]


@pytest.mark.parametrize("field", ["stats_sha256", "exports", "inputs"])
def test_style_rebuild_cannot_change_selection_inputs(tmp_path, field):
    path = tmp_path / "manifests"
    path.mkdir()
    original = {
        "stats_sha256": "stats",
        "exports": {"candidates": "abc"},
        "inputs": {"lock": "def"},
    }
    frozen = path / "cohort_selection.json"
    frozen.write_text(json.dumps(original))
    current = path / "cohort_figures.json"
    current.write_text(json.dumps({**original, "figure_files": {"new": "plot"}}))
    assert selection_manifest(tmp_path) == frozen
    current.write_text(json.dumps({**original, field: "changed"}))
    with pytest.raises(ValueError, match="selection inputs changed"):
        selection_manifest(tmp_path)


def test_numeric_roles():
    assert style.numeric_label("−1.50")
    assert style.numeric_label("1,234")
    assert style.numeric_label("50%")
    assert not style.numeric_label("Domain 1")
    assert style.numeric_label("<25")
    assert style.numeric_label("≥90")
    assert not style.numeric_label("<25 pairs")


def test_true_minus():
    assert style.true_minus("-0.51") == "−0.51"
    assert style.true_minus("−0.51") == "−0.51"
    assert style.true_minus("25–50") == "25–50"
    assert style.true_minus("AF-2") == "AF-2"
    assert style.true_minus(" -0.5") == " −0.5"
    assert style.true_minus("<-5") == "<−5"
    assert not style.numeric_label("A0A319E5B9")


def test_registered_exports_have_native_editable_canvases():
    root = style.ROOT
    ns = {"s": "http://www.w3.org/2000/svg"}
    for record in json.loads((root / "config/report.json").read_text())["figures"]:
        paths = {
            suffix: root / "figures" / figure_filename(record["asset"], suffix)
            for suffix in ("svg", "pdf", "png")
        }
        svg = ET.parse(paths["svg"]).getroot()
        width, height = (float(svg.attrib[k].removesuffix("pt")) for k in ("width", "height"))
        assert width == WIDTHS.get(record["asset"], 1000), record["asset"]
        assert height == HEIGHTS[record["asset"]], record["asset"]
        assert svg.findall(".//s:text", ns), record["asset"]
        assert svg.find("s:title", ns) is not None
        assert svg.find("s:desc", ns) is not None
        png = Image.open(paths["png"]).convert("RGBA")
        assert png.size == (width, height), record["asset"]
        alpha = png.getchannel("A")
        if panels := PANEL_BACKGROUNDS.get(record["asset"]):
            gutters = Image.new("L", png.size, 255)
            draw = ImageDraw.Draw(gutters)
            for _, left, top, right, bottom in panels:
                draw.rectangle((left, top, right - 1, bottom - 1), fill=0)
            assert ImageChops.multiply(alpha, gutters).getbbox() is None, record["asset"]
            assert ImageChops.lighter(alpha, gutters).getextrema() == (255, 255), record["asset"]
        else:
            assert alpha.getextrema() == (255, 255), record["asset"]
        letters = {
            node.text: float(node.attrib["x"])
            for group in svg.findall(".//s:g", ns)
            if group.get("id", "").startswith("publication-panel-")
            for node in group.findall("s:text", ns)
        }
        assert letters == {
            letter: left + LETTER_INSET[0] for letter, left, *_ in panels or () if letter
        }, record["asset"]
        assert png.getpixel((0, 0)) == (254, 247, 241, 255), record["asset"]
        pdf = paths["pdf"].read_bytes()
        box = re.search(rb"/MediaBox\s*\[([^]]+)\]", pdf)
        assert [float(n) for n in box[1].split()] == [0, 0, width, height], record["asset"]
        assert b"/FontFile2" in pdf


def test_installed_fonts_cannot_shadow_bundled_versions():
    from matplotlib import font_manager

    # Simulate a previously cached installation with the same family/weight.
    font_manager.fontManager.ttflist.insert(
        0,
        font_manager.FontEntry(
            fname="/not-the-publication-font.ttf",
            name=style.BODY_FONT,
            style="normal",
            weight=400,
            stretch="normal",
        ),
    )
    style.arcadia_style()
    for filename, family, weight, slant in style.FONT_SPECS:
        actual = font_manager.findfont(
            font_manager.FontProperties(family=family, weight=weight, style=slant),
            fallback_to_default=False,
        )
        assert actual == str(style.ASSETS / "fonts" / filename)
