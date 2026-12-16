"""Draw the regime response map and the regime atlas as two separate vector figures.

Run: python Nature-builder-regimes.py
- fig_regimes_map   (89 × 94.5 mm, single column): full response scatter with a compact key above it (regimes, module colours, band configurations).
- fig_regimes_atlas (183 × 112 mm): module columns, configuration rows and power-loss contours.
No metric is recalculated.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
import numpy as np
import pymupdf

from soilspice import config, fig_regimes
from soilspice.style import ORDER
from soilspice.analysis import regime


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pdf(path, width_mm, height_mm):
    with pymupdf.open(path) as doc:
        assert len(doc) == 1 and not doc[0].get_images()
        np.testing.assert_allclose([doc[0].rect.width, doc[0].rect.height],
                                   [width_mm / 25.4 * 72, height_mm / 25.4 * 72], atol=1e-3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--map-output", type=Path, default=config.CH2_DIR / "fig_regimes_map")
    parser.add_argument("--atlas-output", type=Path, default=config.CH2_DIR / "fig_regimes_atlas")
    args = parser.parse_args()
    source = config.SWEEP_DIR / "resilience_states.csv"
    if not source.is_file():
        parser.error(f"Source data not found: {source}")
    outputs = {base.with_suffix(ext) for base in (args.map_output, args.atlas_output)
               for ext in (".pdf", ".png")}
    protected = {p: digest(p) for p in config.CH2_DIR.rglob("*") if p.is_file()
                 and p.suffix in (".csv", ".tex", ".pdf", ".png") and p not in outputs}
    states = pd.read_csv(source)
    states = states[states["module"].isin(ORDER)]
    assert not states.duplicated(["module", "shape", "orientation", "A_cov", "tau_I"]).any()
    np.testing.assert_array_equal(states.regime,
                                  [regime(v, i) for v, i in zip(states["Vmp_loss_%"], states["Imp_loss_%"])])
    for base in (args.map_output, args.atlas_output):
        base.parent.mkdir(parents=True, exist_ok=True)

    map_report = fig_regimes.draw_map(states, args.map_output)
    atlas_report = fig_regimes.draw_atlas(states, args.atlas_output)
    assert map_report["scatter_points_plotted"] == atlas_report["saved_states_plotted"] == len(states)
    check_pdf(args.map_output.with_suffix(".pdf"), fig_regimes.MAP_WIDTH_MM, fig_regimes.MAP_HEIGHT_MM)
    check_pdf(args.atlas_output.with_suffix(".pdf"), fig_regimes.WIDTH_MM, fig_regimes.ATLAS_HEIGHT_MM)
    for p, expected in protected.items():
        assert digest(p) == expected, f"A pre-existing data file or figure changed: {p}"

    common = dict(source=str(source.relative_to(config.REPO_DIR)), source_sha256=digest(source),
                  preexisting_exports_unchanged=len(protected))
    for name, base, report in (("map", args.map_output, map_report),
                               ("atlas", args.atlas_output, atlas_report)):
        report.update(common, pdf_sha256=digest(base.with_suffix(".pdf")),
                      png_sha256=digest(base.with_suffix(".png")))
        (config.SWEEP_DIR / f"fig_regimes_{name}_verification.json").write_text(
            json.dumps(report, indent=2) + "\n")

    map_caption = (
        r"\caption{\textbf{Electrical regimes under bottom-edge soiling.} "
        r"Simulated losses in maximum-power voltage and current, defined as clean minus soiled relative to the clean module; "
        rf"all {len(states)} saved states are shown. Background colours distinguish current-limited, "
        r"voltage-dominated and mixed regimes. Point colours identify the module, as keyed above the plot; "
        r"rectangles and triangles denote band shape, with open symbols "
        r"for portrait and filled symbols for landscape.\label{fig:regime_map}}"
    )
    atlas_caption = (
        r"\caption{\textbf{Regime atlas.} Electrical regime versus band transmittance $\tau_I$ "
        r"and active-cell coverage $A_{\mathrm{cov}}$ for each module (columns) and band configuration (rows). "
        r"Background colours give the electrical regime (current-limited, voltage-dominated or mixed), keyed below the atlas; row labels use the same four configuration symbols. Black contours show "
        r"relative maximum-power loss in percent, also keyed below; positive values indicate power loss. "
        r"All classifications and power values are unchanged from the saved simulations.\label{fig:regime_atlas}}"
    )
    (config.SWEEP_DIR / "fig_regimes_map_caption.tex").write_text(map_caption + "\n")
    (config.SWEEP_DIR / "fig_regimes_atlas_caption.tex").write_text(atlas_caption + "\n")
    print(f"Verified {len(states)} saved states in the map and 16 atlas panels; source figures unchanged.")


if __name__ == "__main__":
    main()
