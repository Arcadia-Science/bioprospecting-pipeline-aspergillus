"""Strict shared plotting style: publication figures must never silently fall back."""


def arcadia_style() -> dict:
    import matplotlib

    matplotlib.use("Agg")
    from aspergillus_bioutility.lib.figures.style import build_style
    from matplotlib import font_manager

    style, effective = build_style("arcadia")
    if effective != "arcadia":
        raise RuntimeError("Publication build requires arcadia_pycolor; fallback is not allowed")
    for family in ("Atkinson Hyperlegible Next", "Atkinson Hyperlegible Mono"):
        font_manager.findfont(font_manager.FontProperties(family=family), fallback_to_default=False)
    return style
