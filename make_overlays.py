"""Draw the Table S10 values on Supplementary Figure S17 (page 18 of the Supplementary Information PDF).

Left: the figure as published. Right: the same crop with a red dash, across each bar, at the height of
the Table S10 value that the bar shows (TableS10_MD_convergence.csv; every one of these cells is
reproduced by replay.py, so every dash is red). The y position comes from each panel's own labelled
ticks (extract_figure_points.read_figure), never from the bars.

Reads sources/zip/Supplementary_Information.pdf, TableS10_MD_convergence.csv and compare.csv (run
replay.py first). Writes overlays/figure_S17_overlay.png. Run: python make_overlays.py
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
import pymupdf                           # noqa: E402

from extract_figure_points import PAGE, PDF, read_figure   # noqa: E402

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
OUT = HERE / "overlays" / "figure_S17_overlay.png"
ZOOM = 6.0                                       # pixels per PDF point
CROP = (62.0, 68.0, 534.0, 596.0)                # the figure: panels A-C with axes and legend
PRINTED_HALF_STEP = {"RMSD_SE_pct": 0.005, "Rg_SE_pct": 0.005, "SASA_SE_pct": 0.005,
                     "Cosine_PC1": 0.0005, "Subspace_Overlap": 0.0005}


def main():
    s10 = {r["Complex"]: r for r in csv.DictReader(open(HERE / "TableS10_MD_convergence.csv", encoding="utf-8"))}
    reproduced = set()
    for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")):
        if r["table"] == "S10":
            reproduced.add((r["row_label"], r["column"]))
    bars, calib = read_figure()

    page = pymupdf.open(PDF)[PAGE]
    clip = pymupdf.Rect(*CROP)
    pix = page.get_pixmap(matrix=pymupdf.Matrix(ZOOM, ZOOM), clip=clip)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]

    def to_px(x_pt, y_pt):
        return (x_pt - CROP[0]) * ZOOM, (y_pt - CROP[1]) * ZOOM

    n_eq = 0
    fig, axes = plt.subplots(1, 2, figsize=(2 * pix.width / 300, pix.height / 300 + 0.6), dpi=300)
    for ax in axes:
        ax.imshow(img)
        ax.set_axis_off()
    ax = axes[1]
    for b in bars:
        file_value = float(s10[b["Complex"]][b["column"]])
        ya, va, scale, _, _ = calib[b["panel"]]
        y_pt = ya + (file_value - va) / scale            # tick calibration only
        x0, y = to_px(b["x0_pt"] - 1.0, y_pt)
        x1, _ = to_px(b["x1_pt"] + 1.0, y_pt)
        colour = "red" if (b["Complex"], b["column"]) in reproduced else "blue"
        ax.plot([x0, x1], [y, y], color="black", lw=3.2, solid_capstyle="butt")   # outline: visible on red bars
        ax.plot([x0, x1], [y, y], color=colour, lw=1.6, solid_capstyle="butt")
        d = abs(b["bar_value"] - file_value)
        n_eq += d <= PRINTED_HALF_STEP[b["column"]]
    ax.plot([], [], color="red", lw=3, path_effects=[], label="Table S10 value (reproduced by R set.seed(2026))")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), fontsize=12, frameon=False)
    axes[0].set_title("Supplementary Figure S17 as published", fontsize=14)
    ax.set_title(f"Supplementary Fig. S17: {n_eq} of {len(bars)} bars equal a Table S10 value\n"
                 f"(to within half a unit of the value's last printed digit)", fontsize=14)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.04, wspace=0.03)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=300)
    print(f"{OUT.relative_to(HERE)}: {n_eq} of {len(bars)} bars equal a Table S10 value")


if __name__ == "__main__":
    main()
