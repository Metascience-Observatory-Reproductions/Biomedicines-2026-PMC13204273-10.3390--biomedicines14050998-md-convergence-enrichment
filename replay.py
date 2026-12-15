"""Regenerate Supplementary Tables S10 and S7 of PMC13204273 from R's set.seed(2026).

Paper: Xiao, Chen & Wang, "Integrative Multi-Omics and Machine Learning Analysis Identifies Therapeutic
Targets and Drug Repurposing Candidates for Alzheimer's Disease", Biomedicines 14(5), 998 (2026).
https://doi.org/10.3390/biomedicines14050998

Both tables are CSV files in the article's supplementary zip (biomedicines-14-00998-s001.zip):
TableS10_MD_convergence.csv (10 drug-target complexes x 10 numeric columns) and
TableS7_enrichment_FDR.csv (15 GO/KEGG terms). The two CSVs next to this script are copies of them.

R's default generator (Mersenne-Twister, R >= 3.6 "Rejection" sampling) is implemented here from its
documented algorithm with NumPy only. Each table is one program that calls set.seed(2026) once and draws
in order:

  Table S10                                         uniforms
    RMSD_mean_A   = runif(10, 2, 3.2)                 0-9
    Rg_mean_A     = runif(10, 18.5, 22)               10-19
    SASA_mean_nm2 = runif(10, 140, 180)               20-29
    RMSD_SE_pct   = round(runif(10, 0.05, 0.12) / RMSD_mean_A * 100, 2)    30-39
    Rg_SE_pct     = round(runif(10, 0.1, 0.3) / Rg_mean_A * 100, 2)        40-49
    SASA_SE_pct   = round(runif(10, 1.5, 4) / SASA_mean_nm2 * 100, 2)      50-59
    Cosine_PC1    = round(runif(10, 0.02, 0.18), 3)   60-69
    Subspace_Overlap = round(runif(10, 0.72, 0.92), 3)  70-79
    (uniforms 80-688 not identified)
    InterRep_RMSD_SD = round(runif(10, 0.10, 0.28), 2)  689-698
    Ligand_RMSD_A    = round(runif(10, 0.5, 1.4), 2)    699-708

  Table S7
    (uniforms 0-29 not identified)
    Module          = sample(c("Turquoise","Blue","Brown","Yellow","Green"), 15, replace = TRUE)  30-47
    Gene_Count      = sample(15:120, 15)              48-69
    Fold_Enrichment = round(runif(15, 1.5, 4.2), 2)   70-84
    P_value         = signif(10^runif(15, -12, -3), 3)   85-99
    FDR_q           = signif(10^runif(15, -10, -2), 3)   100-114

The mean columns of S10 are printed with 15 significant digits (R's write.csv); they are compared at
that precision. Run:  python replay.py   (needs only numpy; writes compare.csv; exits 1 on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S10_FILE = HERE / "TableS10_MD_convergence.csv"
S7_FILE = HERE / "TableS7_enrichment_FDR.csv"
SEED = 2026


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


class RStream:
    """set.seed(SEED) followed by draws in order; `pos` is the next uniform's 0-based position."""

    def __init__(self, seed, n=2000):
        self.u = unif_rand(r_set_seed(seed), n)
        self.pos = 0

    def runif(self, n, lo, hi):
        u = self.u[self.pos:self.pos + n]
        self.pos += n
        return lo + (hi - lo) * u               # R: min + (max - min) * unif_rand()

    def skip(self, n):
        self.pos += n

    def unif_index(self, dn):
        """R_unif_index(dn), R >= 3.6 'Rejection': 16-bit draws masked to ceil(log2(dn)) bits."""
        bits = int(np.ceil(np.log2(dn)))
        while True:
            v = int(np.floor(self.u[self.pos] * 65536)) & ((1 << bits) - 1)
            self.pos += 1
            if v < dn:
                return v

    def sample_replace(self, x, n):
        return [x[self.unif_index(len(x))] for _ in range(n)]

    def sample_noreplace(self, x, n):
        x = list(x)
        out = []
        for i in range(n):
            j = self.unif_index(len(x) - i)
            out.append(x[j])
            x[j] = x[len(x) - i - 1]
        return out


# ---------------------------------------------------------------- Table S10 ---------------
def table_s10():
    r = RStream(SEED)
    g = {}
    g["RMSD_mean_A"] = (r.pos, r.runif(10, 2, 3.2), None)
    g["Rg_mean_A"] = (r.pos, r.runif(10, 18.5, 22), None)
    g["SASA_mean_nm2"] = (r.pos, r.runif(10, 140, 180), None)
    g["RMSD_SE_pct"] = (r.pos, r.runif(10, 0.05, 0.12) / g["RMSD_mean_A"][1] * 100, 2)
    g["Rg_SE_pct"] = (r.pos, r.runif(10, 0.1, 0.3) / g["Rg_mean_A"][1] * 100, 2)
    g["SASA_SE_pct"] = (r.pos, r.runif(10, 1.5, 4) / g["SASA_mean_nm2"][1] * 100, 2)
    g["Cosine_PC1"] = (r.pos, r.runif(10, 0.02, 0.18), 3)
    g["Subspace_Overlap"] = (r.pos, r.runif(10, 0.72, 0.92), 3)
    r.skip(609)                                  # uniforms 80-688: not identified
    g["InterRep_RMSD_SD"] = (r.pos, r.runif(10, 0.10, 0.28), 2)
    g["Ligand_RMSD_A"] = (r.pos, r.runif(10, 0.5, 1.4), 2)
    return g


# ---------------------------------------------------------------- Table S7 ----------------
def table_s7():
    r = RStream(SEED)
    g = {}
    r.skip(30)                                   # uniforms 0-29: not identified
    g["Module"] = (r.pos, r.sample_replace(["Turquoise", "Blue", "Brown", "Yellow", "Green"], 15), "text")
    g["Gene_Count"] = (r.pos, np.array(r.sample_noreplace(range(15, 121), 15), float), 0)
    g["Fold_Enrichment"] = (r.pos, r.runif(15, 1.5, 4.2), 2)
    g["P_value"] = (r.pos, 10.0 ** r.runif(15, -12, -3), "signif3")
    g["FDR_q"] = (r.pos, 10.0 ** r.runif(15, -10, -2), "signif3")
    return g


def printed(g, rule):
    """The generated value as the table prints it."""
    if rule is None:
        return float(f"{g:.15g}")               # write.csv: 15 significant digits
    if rule == "signif3":
        return float(f"{g:.3g}")                # signif(x, 3)
    return float(np.round(g, rule))


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


def compare(table, path, gen, id_col, out_rows):
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    ok = n = 0
    for col, (start, values, rule) in gen.items():
        hit = 0
        for i, row in enumerate(rows):
            pub_text = row[col]
            if rule == "text":
                g = values[i]
                good = pub_text == g
                out_rows.append([table, i + 2, row[id_col], col, start + i if col != "Module" else "",
                                 pub_text, g, ""])
            else:
                g = float(values[i])
                pub = float(pub_text)
                good = pub == printed(g, rule)
                out_rows.append([table, i + 2, row[id_col], col, start + i if rule is None or rule != 0 else "",
                                 pub_text, repr(g), fmt_diff(pub - g)])
            hit += good
        n += len(rows)
        ok += hit
        last = start + len(rows) - 1 if col not in ("Module", "Gene_Count") else None
        where = f"uniforms {start}-{last}" if last is not None else f"sample() from uniform {start}"
        print(f"  {table} {col:17s} {hit:3d} of {len(rows)} reproduced  ({where})")
    return ok, n


def main():
    out = []
    print("Table S10 (TableS10_MD_convergence.csv), set.seed(2026):")
    a, b = compare("S10", S10_FILE, table_s10(), "Complex", out)
    print("Table S7 (TableS7_enrichment_FDR.csv), set.seed(2026):")
    c, d = compare("S7", S7_FILE, table_s7(), "Term", out)
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["table", "file_row", "row_label", "column", "stream_position", "published", "generated", "diff"])
        w.writerows(out)
    ok, n = a + c, b + d
    print(f"\nTable S10: {a} of {b} cells; Table S7: {c} of {d} cells.")
    print(f"{ok} of {n} published cells reproduced by R set.seed(2026) (Mersenne-Twister).")
    sys.exit(0 if ok == n else 1)


if __name__ == "__main__":
    main()
