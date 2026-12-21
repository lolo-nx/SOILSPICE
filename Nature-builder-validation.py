"""Draw the validation results as three separate vector figures.

Run: python Nature-builder-validation.py
Writes to results/1_validation/ (PDF vector and PNG at 600 dpi), without panel letters:
- fig_validation_iv:     rectangle I-V curves, measured against SPICE (full width, 183 mm).
- fig_validation_errors: nRMSE and nMBE of the curves per module and configuration (single column).
- fig_validation_models: predicted against measured P_mp loss, optical assumption and SPICE (single column).
- fig_SI_pv_regimes:     SunPower in landscape, P-V curves measured against SPICE for a rectangular and a
                         triangular band at every measured tau_I (183 x 74 mm, Supplementary Information).
Each figure is redrawn from saved results; nothing is recalculated.
"""
import argparse
from pathlib import Path

import pandas as pd
import pymupdf

from soilspice import config, fig_validation


def size_mm(pdf):
    with pymupdf.open(pdf) as doc:
        assert len(doc) == 1
        return round(doc[0].rect.width / 72 * 25.4, 1), round(doc[0].rect.height / 72 * 25.4, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=config.CH1_DIR)
    args = parser.parse_args()
    data = config.CH1_DIR / "data"
    inputs = {"iv": data / "iv_grid_rectangle.csv",
              "errors": config.VALIDATION_DIR / "curve_errors_summary.csv",
              "models": data / "three_models_measured.csv"}
    for source in inputs.values():
        if not source.is_file():
            parser.error(f"Source data not found: {source}")
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    fig_validation.iv_grid(pd.read_csv(inputs["iv"]), out / "fig_validation_iv",
                           figsize=(7.2, 3.15), compact_layout=True, panel_letters=False, dpi=600)
    fig_validation.errors_grid(pd.read_csv(inputs["errors"]), out / "fig_validation_errors",
                               figsize=(3.4, 2.8), panel_letters=False, dpi=600)
    fig_validation.model_hierarchy(pd.read_csv(inputs["models"]), out / "fig_validation_models",
                                   figsize=(3.5, 2.8))
    regimes = fig_validation.pv_regimes(out / "fig_SI_pv_regimes")
    print("  regime of each measured curve (fig_SI_pv_regimes):", regimes)
    for name in ("fig_validation_iv", "fig_validation_errors", "fig_validation_models", "fig_SI_pv_regimes"):
        w, h = size_mm(out / f"{name}.pdf")
        print(f"  {name}.pdf: {w} × {h} mm")


if __name__ == "__main__":
    main()
