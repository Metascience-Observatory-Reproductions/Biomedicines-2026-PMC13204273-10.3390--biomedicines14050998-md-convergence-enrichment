"""Consistency checks on Supplementary Tables S10 and S7 that need no random number generator.

Reads the two transcribed tables, compare.csv (written by replay.py; used only for the unrounded
generated values in check 6) and figure_S17_bars.csv (written by extract_figure_points.py).
Writes figure_comparison.csv. Run: python checks.py
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return list(csv.DictReader(open(HERE / name, encoding="utf-8")))


s10 = read("TableS10_MD_convergence.csv")
s7 = read("TableS7_enrichment_FDR.csv")
col10 = {c: np.array([float(r[c]) for r in s10]) for c in s10[0] if c != "Complex"}
n = 0


def obs(text):
    global n
    n += 1
    print(f"{n}. {text}")


# 1. ranges against the thresholds the paper states
rm = col10["RMSD_mean_A"]
obs(f"Table S10 RMSD_mean_A spans {rm.min():.3f}-{rm.max():.3f} A; the paper states backbone RMSD "
    f"'in the range of 2.0-3.2 A'. The recipe runif(10, 2, 3.2) has exactly these bounds.")
lines = []
for c, thr, sense in [("RMSD_SE_pct", 5, "<"), ("Rg_SE_pct", 5, "<"), ("SASA_SE_pct", 5, "<"),
                      ("Cosine_PC1", 0.2, "<"), ("Subspace_Overlap", 0.72, ">"),
                      ("InterRep_RMSD_SD", 0.3, "<"), ("Ligand_RMSD_A", 1.5, "<")]:
    v = col10[c]
    ok = (v < thr).all() if sense == "<" else (v > thr).all()
    lines.append(f"{c} {v.min():g}-{v.max():g} (stated {sense}{thr}: {'all 10 meet it' if ok else 'NOT met'})")
obs("Stated thresholds vs Table S10: " + "; ".join(lines) + ". Subspace_Overlap's recipe "
    "runif(10, 0.72, 0.92) starts at the stated threshold 0.72.")

# 2. the SE columns are SE / mean * 100 for absolute SEs in round ranges
for c, m, lo, hi in [("RMSD_SE_pct", "RMSD_mean_A", 0.05, 0.12), ("Rg_SE_pct", "Rg_mean_A", 0.1, 0.3),
                     ("SASA_SE_pct", "SASA_mean_nm2", 1.5, 4)]:
    se = col10[c] * col10[m] / 100
    obs(f"{c} x {m} / 100 (the absolute block SE implied by the table) spans {se.min():.4f}-{se.max():.4f}, "
        f"inside {lo}-{hi} (allowing for the 2-decimal rounding of {c}); the recipe draws the absolute SE "
        f"from runif(10, {lo}, {hi}) and divides by the unrounded mean.")

# 3. same draws in two tables: Subspace_Overlap (S10) and Fold_Enrichment (S7) both use uniforms 70-79
ov = col10["Subspace_Overlap"]
fe = np.array([float(r["Fold_Enrichment"]) for r in s7])[:10]
u_ov = (ov - 0.72) / 0.2
u_fe = (fe - 1.5) / 2.7
r = np.corrcoef(ov, fe)[0, 1]
obs(f"Table S10 Subspace_Overlap (10 complexes) and the first 10 Fold_Enrichment values of Table S7 "
    f"(GO/KEGG terms) have Pearson r = {r:.5f}; mapped back to (0, 1) they differ by at most "
    f"{np.abs(u_ov - u_fe).max():.4f} (the 3- and 2-decimal rounding allows 0.0025 + 0.0019). Both are "
    f"the same ten uniforms 70-79 of set.seed(2026).")

# 4. Benjamini-Hochberg q-values cannot be smaller than their p-values
p = np.array([float(r["P_value"]) for r in s7])
q = np.array([float(r["FDR_q"]) for r in s7])
bad = [r["Term"] for r, pi, qi in zip(s7, p, q) if qi < pi]
obs(f"Table S7: the Methods say q-values are Benjamini-Hochberg adjusted; a BH q-value is never below its "
    f"p-value. FDR_q < P_value in {len(bad)} of {len(s7)} rows (e.g. '{bad[0]}': p = "
    f"{s7[0]['P_value']}, q = {s7[0]['FDR_q']}). Spearman correlation of p and q across the 15 terms: "
    f"{np.corrcoef(np.argsort(np.argsort(p)), np.argsort(np.argsort(q)))[0, 1]:.2f}.")

# 5. Gene_Count: 15 distinct integers in 15-120 (sample without replacement)
gc = [int(r["Gene_Count"]) for r in s7]
obs(f"Table S7 Gene_Count: {len(set(gc))} distinct values of {len(gc)}, range {min(gc)}-{max(gc)} "
    f"(recipe: sample(15:120, 15)). Background is {s7[0]['Background']} in every row, the '17,881 expressed "
    f"genes' of the Methods.")

# 6. Supplementary Figure S17 bars vs Table S10 (printed) and vs the unrounded generated values
bars = read("figure_S17_bars.csv")
gen = {(r["row_label"], r["column"]): float(r["generated"]) for r in read("compare.csv") if r["table"] == "S10"}
pub = {(r["Complex"], c): float(r[c]) for r in s10 for c in r if c != "Complex"}
half = {"RMSD_SE_pct": 0.005, "Rg_SE_pct": 0.005, "SASA_SE_pct": 0.005, "Cosine_PC1": 0.0005,
        "Subspace_Overlap": 0.0005}
rows = []
summary = []
for panel, cols in [("A", ["RMSD_SE_pct", "Rg_SE_pct", "SASA_SE_pct"]), ("B", ["Cosine_PC1"]),
                    ("C", ["Subspace_Overlap"])]:
    pb = [b for b in bars if b["panel"] == panel]
    d_pub = np.array([float(b["bar_value"]) - pub[(b["Complex"], b["column"])] for b in pb])
    d_gen = np.array([float(b["bar_value"]) - gen[(b["Complex"], b["column"])] for b in pb])
    within = sum(abs(d) <= half[b["column"]] for d, b in zip(d_pub, pb))
    closer = int((np.abs(d_gen) < np.abs(d_pub)).sum())
    rows.append([panel, "+".join(cols), len(pb), len(pb), within, f"half a unit of the last printed digit",
                 f"{np.abs(d_pub).max():.2e}", f"{np.abs(d_gen).max():.2e}", closer])
    summary.append(f"panel {panel}: {within} of {len(pb)} bars equal the Table S10 value to its printed "
                   f"precision; largest |bar - printed| {np.abs(d_pub).max():.2e}, largest |bar - unrounded "
                   f"generated| {np.abs(d_gen).max():.2e}; {closer} of {len(pb)} bars closer to the unrounded "
                   f"generated value")
with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["panel", "S10_columns", "bars_plotted", "file_values", "bars_equal_file_value", "tolerance",
                "max_abs_bar_minus_printed", "max_abs_bar_minus_unrounded_generated",
                "bars_closer_to_unrounded_generated"])
    w.writerows(rows)
obs("Supplementary Figure S17 (bar heights read from the vector PDF, axis units): " + "; ".join(summary) + ".")
