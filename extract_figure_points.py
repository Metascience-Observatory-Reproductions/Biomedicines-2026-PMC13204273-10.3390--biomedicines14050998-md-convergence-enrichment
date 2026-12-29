"""Read the bar heights of Supplementary Figure S17 from the Supplementary Information PDF.

Supplementary Figure S17 (printed page 18 of Supplementary_Information.pdf, inside the article's
supplementary zip biomedicines-14-00998-s001.zip) is a vector figure with three bar-chart panels:
  A  "Block SE (% of mean)", three bars per complex (legend: Rg, RMSD, SASA)
  B  "Cosine content (PC1)"
  C  "Subspace overlap"
Each bar is a filled rectangle. The y calibration of each panel comes only from its own labelled tick
marks (the short horizontal tick lines left of the y axis, paired with the tick label beside each), using
the two labelled ticks furthest apart. Bars are assigned to complexes by the nearest x tick mark (the
complex labels under each panel, left to right); in panel A the bar colour is mapped to the metric
through the legend keys.

Writes figure_S17_bars.csv: panel, complex, S10 column, bar position (PDF points) and bar top in axis
units. Needs sources/zip/Supplementary_Information.pdf (not redistributed; see README "Files").
Run: python extract_figure_points.py
"""

import csv
from pathlib import Path

import pymupdf

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "zip" / "Supplementary_Information.pdf"
PAGE = 17                                  # 0-based index of printed page 18
OUT = HERE / "figure_S17_bars.csv"
PANEL_COLUMN = {"B": "Cosine_PC1", "C": "Subspace_Overlap"}
LEGEND_A = {"Rg": "Rg_SE_pct", "RMSD": "RMSD_SE_pct", "SASA": "SASA_SE_pct"}
BLACK = (0.0, 0.0, 0.0)
WHITE = (1.0, 1.0, 1.0)


def short_lines(draws, horizontal, y0, y1):
    """Short black tick strokes (1-2.5 pt long) inside the vertical band y0-y1."""
    out = []
    for d in draws:
        if d["type"] != "s" or d.get("color") != BLACK:
            continue
        for it in d["items"]:
            if it[0] != "l" or not y0 < it[1].y < y1:
                continue
            p, q = it[1], it[2]
            if horizontal and abs(p.y - q.y) < 1e-6 and 1.0 < abs(q.x - p.x) < 2.5:
                out.append(p.y)
            if not horizontal and abs(p.x - q.x) < 1e-6 and 1.0 < abs(q.y - p.y) < 2.5:
                out.append(p.x)
    return sorted(out)


def read_figure():
    """Return (bars, calibration). calibration[panel] = (y_pt_of_tick_a, value_a, units_per_pt, band)."""
    page = pymupdf.open(PDF)[PAGE]
    words = page.get_text("words")
    draws = page.get_drawings()
    letters = sorted((w[1], w[4]) for w in words if w[4] in ("A", "B", "C") and w[0] < 80)
    tops = [y for y, _ in letters] + [600.0]
    bands = {name: (tops[i], tops[i + 1]) for i, (_, name) in enumerate(letters)}
    first = [w for w in words if "−" in w[4] and bands["A"][0] < w[1] < bands["A"][1]]
    complexes = [w[4].replace("−", "-") for w in sorted(first, key=lambda w: w[2])]

    bars, calib = [], {}
    for name, (y0, y1) in bands.items():
        labels = []
        for w in words:
            if y0 < w[1] < y1 and 84 < w[0] and w[2] < 98:
                try:
                    labels.append((0.5 * (w[1] + w[3]), float(w[4])))
                except ValueError:
                    pass
        pairs = sorted(((ty, min(labels, key=lambda t: abs(t[0] - ty))[1])
                        for ty in short_lines(draws, True, y0, y1)), key=lambda p: p[1])
        (ya, va), (yb, vb) = pairs[0], pairs[-1]
        scale = (vb - va) / (yb - ya)                     # axis units per point (negative: y grows down)
        calib[name] = (ya, va, scale, (y0, y1), pairs)
        xticks = short_lines(draws, False, y0, y1)
        assert len(xticks) == len(complexes) == 10
        filled = [d for d in draws if d["type"] == "f" and d["fill"] not in (None, WHITE)
                  and y0 < d["rect"].y1 < y1]
        legend = {}
        for d in filled:
            r = d["rect"]
            if r.x0 > 490:                                # legend key squares (panel A)
                key = min((w for w in words if w[4] in LEGEND_A),
                          key=lambda w: abs(0.5 * (w[1] + w[3]) - 0.5 * (r.y0 + r.y1)))
                legend[d["fill"]] = LEGEND_A[key[4]]
        for d in filled:
            r = d["rect"]
            if r.x0 > 490:
                continue
            xm = 0.5 * (r.x0 + r.x1)
            k = min(range(10), key=lambda i: abs(xticks[i] - xm))
            col = legend[d["fill"]] if name == "A" else PANEL_COLUMN[name]
            bars.append({"panel": name, "Complex": complexes[k], "column": col,
                         "x0_pt": r.x0, "x1_pt": r.x1, "bar_top_pt": r.y0,
                         "bar_value": va + (r.y0 - ya) * scale})
    bars.sort(key=lambda b: (b["panel"], b["x0_pt"]))
    return bars, calib


def main():
    bars, calib = read_figure()
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["panel", "Complex", "column", "x0_pt", "x1_pt", "bar_top_pt", "bar_value"])
        for b in bars:
            w.writerow([b["panel"], b["Complex"], b["column"], f"{b['x0_pt']:.3f}", f"{b['x1_pt']:.3f}",
                        f"{b['bar_top_pt']:.3f}", f"{b['bar_value']:.6f}"])
    for name, (ya, va, scale, _, pairs) in calib.items():
        print(f"panel {name}: ticks {[v for _, v in pairs]}, {abs(1 / scale):.2f} pt per axis unit")
    print(f"{len(bars)} bars written to {OUT.name}")


if __name__ == "__main__":
    main()
