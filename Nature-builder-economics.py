"""Reference economics figures (RH = 15 mm/event) as separate vector Nature figures.

Run: python Nature-builder-economics.py
Writes to results/4_economics/total_scenarios/PH15mm/ (PDF vector, PNG 600 dpi), each 183 mm wide:
- fig_design_panel:    design levers, panels a-d (from fig_design_levers.pdf).
- fig_cleaning_panel:  cleaning strategies, panels a-c (from fig_cleaning.pdf).
- fig_energy_curves:   energy lost against band height per site, panels a-c.
- fig_energy_loss_maps: energy-loss maps in (f, h) per site, panels a-c.
Existing standalone figures, numerical results and physical models are untouched.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pymupdf

from soilspice import config

WIDTH_MM, HEIGHT_MM = 183., 170.
MARGIN_MM, GAP_MM = 2.5, 4.
LABEL_PT, DPI = 9., 600
MM = 72 / 25.4


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_without_letters(path, expected):
    """Redact only standalone bold subplot letters in an in-memory PDF copy."""
    doc = pymupdf.open(path)
    if len(doc) != 1 or doc[0].get_images():
        raise ValueError(f"Expected one vector source page: {path}")
    page = doc[0]
    letters = []
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]:
                if span["text"] in tuple(expected) and "bold" in span["font"].lower():
                    letters.append(span)
    letters.sort(key=lambda span: span["origin"][0])
    if "".join(span["text"] for span in letters) != expected:
        raise ValueError(f"Expected source labels {expected!r}: {path}")
    for span in letters:
        page.add_redact_annot(span["bbox"], fill=None, cross_out=False)
    page.apply_redactions(images=0, graphics=0)
    return doc, letters


def compose(path, expected, output, protected_outputs):
    """One source figure at 183 mm wide, letters redrawn in 9 pt bold, restarting at a."""
    doc, letters = source_without_letters(path, expected)
    width = (WIDTH_MM - 2 * MARGIN_MM) * MM
    height = width * doc[0].rect.height / doc[0].rect.width
    result = pymupdf.open()
    page = result.new_page(width=WIDTH_MM * MM, height=height + 2 * MARGIN_MM * MM)
    x = y = MARGIN_MM * MM
    page.show_pdf_page(pymupdf.Rect(x, y, x + width, y + height), doc, 0, keep_proportion=True)
    scale = width / doc[0].rect.width
    for k, span in enumerate(letters):
        page.insert_text((x + span["origin"][0] * scale, y + span["origin"][1] * scale),
                         "abcdefg"[k], fontname="hebo", fontsize=LABEL_PT)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.save(output.with_suffix(".pdf"), garbage=4, deflate=True)
    page.get_pixmap(dpi=DPI, alpha=False).save(output.with_suffix(".png"))
    assert not page.get_images(), "The figure PDF must remain entirely vector"
    labels = [sp["text"] for block in page.get_text("dict")["blocks"]
              for line in block.get("lines", []) for sp in line["spans"]
              if sp["text"] in tuple("abcdefg") and "bold" in sp["font"].lower()]
    assert labels == list("abcdefg"[:len(expected)]), labels
    size = (WIDTH_MM, round(page.rect.height / MM, 1))
    doc.close(); result.close()
    protected_outputs.update({output.with_suffix(".pdf"), output.with_suffix(".png")})
    print(f"Saved {output}.pdf and .png ({size[0]:g} × {size[1]:g} mm, {DPI} dpi).")
    return dict(source=str(path.relative_to(config.REPO_DIR)), sha256=digest(path),
                output=str(output.relative_to(config.REPO_DIR)), width_mm=size[0], height_mm=size[1])


def main():
    import pandas as pd
    from soilspice import fig_energy
    scenario = config.CH4_DIR / "total_scenarios/PH15mm"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cleaning-figure", type=Path, default=scenario / "fig_cleaning.pdf",
                        help="Explicit cleaning-cost scenario source (default: remaining-life residual credit)")
    parser.add_argument("--cleaning-output", type=Path, default=scenario / "fig_cleaning_panel",
                        help="Output stem of the cleaning figure")
    args = parser.parse_args()
    args.cleaning_figure = args.cleaning_figure.resolve()
    sources = [(scenario / "fig_design_levers.pdf", "abcd", scenario / "fig_design_panel"),
               (args.cleaning_figure, "abc", args.cleaning_output.resolve())]
    maps_csv = scenario / "data/energy_maps.csv"
    for path in [s[0] for s in sources] + [maps_csv]:
        if not path.is_file():
            parser.error(f"Missing source: {path}")
    energy = [scenario / "fig_energy_curves", scenario / "fig_energy_loss_maps"]
    outputs = {o.with_suffix(e) for o in [s[2] for s in sources] + energy for e in (".pdf", ".png")}
    protected = {path: digest(path) for path in config.CH4_DIR.rglob("*")
                 if path.is_file() and path.suffix in (".csv", ".tex", ".pdf", ".png") and path not in outputs}
    written = set()
    placements = [compose(path, expected, output, written) for path, expected, output in sources]
    fig_energy.energy_maps(pd.read_csv(maps_csv), None, neuchatel_zoom=True, split_paths=energy)
    for path, sha in protected.items():
        assert digest(path) == sha, f"Unexpected change to an existing output: {path}"
    metadata = dict(R_H_mm_event=15, png_dpi=DPI, vector_pdf=True, label_size_pt=LABEL_PT,
                    figures=placements + [dict(source=str(maps_csv.relative_to(config.REPO_DIR)),
                                               output=str(o.relative_to(config.REPO_DIR))) for o in energy],
                    preexisting_exports_unchanged=len(protected), model_or_simulation_changes=False)
    (scenario / "fig_economics_split.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n")
    print(f"Preserved {len(protected)} existing figures and data files.")


if __name__ == "__main__":
    main()
