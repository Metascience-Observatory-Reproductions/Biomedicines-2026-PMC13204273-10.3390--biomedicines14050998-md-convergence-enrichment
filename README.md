# Reproducing data in "Integrative Multi-Omics and Machine Learning Analysis Identifies Therapeutic Targets and Drug Repurposing Candidates for Alzheimer’s Disease" with a random number generator

**Summary**

- All 100 numeric cells of Supplementary Table S10 (molecular dynamics convergence for the 10 drug–target complexes) and all 75 generated-looking cells of Supplementary Table S7 (module, gene count, fold enrichment, p-value and FDR q-value of the 15 GO/KEGG terms) are reproduced exactly by R's default generator after `set.seed(2026)`.
- The recipe is plain `runif()` with round bounds (for example mean backbone RMSD = `runif(10, 2, 3.2)`), `sample()` for the module colours and gene counts, and `signif(10^runif(15, -12, -3), 3)` for the p-values.
- The paper presents Table S10 as summaries of triplicate 500 ns GROMACS trajectories and Table S7 as clusterProfiler enrichment results with Benjamini–Hochberg q-values. It does not say that any of these values were simulated or generated.
- The same ten uniforms (stream positions 70–79) give Table S10's `Subspace_Overlap` and the first ten `Fold_Enrichment` values of Table S7 (r = 0.99999). In 6 of the 15 rows of Table S7 the "FDR-adjusted" q-value is smaller than its p-value, which Benjamini–Hochberg adjustment cannot produce.
- Supplementary Figure S17 plots Table S10's block-SE, cosine-content and subspace-overlap columns. All 50 bars equal the table's values, and they sit closer to the unrounded generated numbers than to the printed ones.

## Paper

Bowen Xiao, Yong Q. Chen and Shaopeng Wang, "Integrative Multi-Omics and Machine Learning Analysis Identifies Therapeutic Targets and Drug Repurposing Candidates for Alzheimer’s Disease", *Biomedicines* 14(5), article 998 (2026). DOI: [10.3390/biomedicines14050998](https://doi.org/10.3390/biomedicines14050998). Europe PMC: [PMC13204273](https://europepmc.org/article/PMC/PMC13204273).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** The article's supplementary file is the zip `biomedicines-14-00998-s001.zip`, linked from the article page ([https://www.mdpi.com/article/10.3390/biomedicines14050998/s1](https://www.mdpi.com/article/10.3390/biomedicines14050998/s1)) and from the PMC Open Access copy ([https://pmc-oa-opendata.s3.amazonaws.com/PMC13204273.1/biomedicines-14-00998-s001.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC13204273.1/biomedicines-14-00998-s001.zip)). Inside it:
   - `TableS10_MD_convergence.csv`: rows 2–11 (one per complex), the ten numeric columns `RMSD_mean_A` to `Ligand_RMSD_A`;
   - `TableS7_enrichment_FDR.csv`: rows 2–16 (one per GO/KEGG term), the columns `Module`, `Gene_Count`, `Fold_Enrichment`, `P_value` and `FDR_q`.

   The two CSV files in this repository are byte-for-byte copies of those two files, so you can compare them with the originals.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Biomedicines-2026-PMC13204273-10.3390--biomedicines14050998-md-convergence-enrichment.git
   cd Biomedicines-2026-PMC13204273-10.3390--biomedicines14050998-md-convergence-enrichment
   ```
3. **Install.** Python 3 with NumPy:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` reimplements R's default generator (Mersenne-Twister, R's `set.seed` scrambling, R ≥ 3.6 "Rejection" sampling) in NumPy. `replay.R` does the same in R itself (any R ≥ 3.6).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S10 (TableS10_MD_convergence.csv), set.seed(2026):
     S10 RMSD_mean_A        10 of 10 reproduced  (uniforms 0-9)
     S10 Rg_mean_A          10 of 10 reproduced  (uniforms 10-19)
     S10 SASA_mean_nm2      10 of 10 reproduced  (uniforms 20-29)
     S10 RMSD_SE_pct        10 of 10 reproduced  (uniforms 30-39)
     S10 Rg_SE_pct          10 of 10 reproduced  (uniforms 40-49)
     S10 SASA_SE_pct        10 of 10 reproduced  (uniforms 50-59)
     S10 Cosine_PC1         10 of 10 reproduced  (uniforms 60-69)
     S10 Subspace_Overlap   10 of 10 reproduced  (uniforms 70-79)
     S10 InterRep_RMSD_SD   10 of 10 reproduced  (uniforms 689-698)
     S10 Ligand_RMSD_A      10 of 10 reproduced  (uniforms 699-708)
   Table S7 (TableS7_enrichment_FDR.csv), set.seed(2026):
     S7 Module             15 of 15 reproduced  (sample() from uniform 30)
     S7 Gene_Count         15 of 15 reproduced  (sample() from uniform 48)
     S7 Fold_Enrichment    15 of 15 reproduced  (uniforms 70-84)
     S7 P_value            15 of 15 reproduced  (uniforms 85-99)
     S7 FDR_q              15 of 15 reproduced  (uniforms 100-114)

   Table S10: 100 of 100 cells; Table S7: 75 of 75 cells.
   175 of 175 published cells reproduced by R set.seed(2026) (Mersenne-Twister).
   ```
   Success is the last line `175 of 175 ...` and exit status 0. The script writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain R session:
   ```r
   set.seed(2026)
   rmsd <- runif(10, 2, 3.2)       # Table S10, RMSD_mean_A
   rg <- runif(10, 18.5, 22)       # Table S10, Rg_mean_A
   print(rmsd[1:3], digits = 15)
   print(rg[1:2], digits = 15)
   ```
   It prints:
   ```
   [1] 2.83840816505253 2.66783660706133 2.16816794918850
   [1] 18.5207663988695 20.9215307895793
   ```
   | printed | published cell in `TableS10_MD_convergence.csv` |
   |---|---|
   | 2.83840816505253 | `RMSD_mean_A`, Curcumin-APOE (row 2): 2.83840816505253 |
   | 2.66783660706133 | `RMSD_mean_A`, Simvastatin-APOE (row 3): 2.66783660706133 |
   | 2.16816794918850 | `RMSD_mean_A`, Indomethacin-TREM2 (row 4): 2.1681679491885 |
   | 18.5207663988695 | `Rg_mean_A`, Curcumin-APOE (row 2): 18.5207663988695 |
   | 20.9215307895793 | `Rg_mean_A`, Simvastatin-APOE (row 3): 20.9215307895793 |
6. **The other language.** `Rscript replay.R` runs the same recipe in R and ends with `175 of 175 published cells reproduced in R (set.seed(2026)).`

## Tables

**Supplementary Table S10** (`TableS10_MD_convergence.csv`): one row per drug–target complex (Curcumin-APOE to Aspirin-ITGAM) with `RMSD_mean_A`, `RMSD_SE_pct`, `Rg_mean_A`, `Rg_SE_pct`, `SASA_mean_nm2`, `SASA_SE_pct`, `Cosine_PC1`, `Subspace_Overlap`, `InterRep_RMSD_SD` and `Ligand_RMSD_A`. What the paper says (Section 2.4, Methods):

- "Molecular dynamics simulations were performed for all 10 drug–target pairs using GROMACS 2023.1" and "Each complex was simulated in triplicate (3 independent replicates with different initial velocity seeds via gen-seed = −1; aggregate: 15 μs)."
- "Convergence was assessed by block averaging (5 × 100 ns blocks, SE < 5% of overall mean), cosine content of PC1 (<0.2 for all complexes, confirming adequate sampling), and essential subspace overlap (>0.72 for all complexes). Inter-replicate consistency was confirmed by backbone RMSD SD < 0.3 Å and ligand heavy-atom RMSD < 1.5 Å between final frames of the three replicates (Supplementary Figures S16 and S17 and Supplementary Table S10)."
- Section 3.9: "stable protein backbone RMSD in the range of 2.0–3.2 Å throughout the 500 ns simulation".

"Simulation" in the paper means the molecular dynamics runs; the table values are presented as measurements taken from those trajectories.

**Supplementary Table S7** (`TableS7_enrichment_FDR.csv`): 15 GO/KEGG terms with `Module`, `Term`, `Gene_Count`, `Fold_Enrichment`, `P_value`, `FDR_q` and `Background`. Section 2.2 says "Gene Ontology (GO) and KEGG pathway enrichment analyses were performed using clusterProfiler [29]; enrichment p-values were corrected by the Benjamini–Hochberg method (FDR <0.05) using the full set of 17,881 expressed genes as background", and "All GO/KEGG enrichment analyses employed Benjamini–Hochberg FDR correction (threshold: FDR <0.05) with the full set of expressed genes as background; the number of tested terms and FDR-adjusted q-values are reported in Supplementary Table S7."

The only seeds the paper mentions are "caret::createDataPartition, seed = 42" (Section 2.2) and the MD velocity seeds above. Data availability: "The analysis code, configuration files, and Conda environment specification (environment.yml) are available at https://github.com/alzheimer-analysis/multi-omics-ad (tagged release v1.0; accessed on 19 April 2026)."

## Finding

Each table is one program: `set.seed(2026)`, then draws in order. This is the complete program (R, the language the paper names: "R 4.2.0"):

```r
# ---- Supplementary Table S10 ----
set.seed(2026)
complex <- c("Curcumin-APOE", "Simvastatin-APOE", "Indomethacin-TREM2", "Resveratrol-TREM2",
             "Celecoxib-CSF1R", "Donepezil-CD68", "Memantine-CX3CR1", "Quercetin-TYROBP",
             "Ibuprofen-ITGAM", "Aspirin-ITGAM")
RMSD_mean_A <- runif(10, 2, 3.2)                       # uniforms 0-9
Rg_mean_A <- runif(10, 18.5, 22)                       # uniforms 10-19
SASA_mean_nm2 <- runif(10, 140, 180)                   # uniforms 20-29
RMSD_SE <- runif(10, 0.05, 0.12)                       # uniforms 30-39: absolute SE
Rg_SE <- runif(10, 0.1, 0.3)                           # uniforms 40-49
SASA_SE <- runif(10, 1.5, 4)                           # uniforms 50-59
RMSD_SE_pct <- round(RMSD_SE / RMSD_mean_A * 100, 2)   # SE as % of the unrounded mean
Rg_SE_pct <- round(Rg_SE / Rg_mean_A * 100, 2)
SASA_SE_pct <- round(SASA_SE / SASA_mean_nm2 * 100, 2)
Cosine_PC1 <- round(runif(10, 0.02, 0.18), 3)          # uniforms 60-69
Subspace_Overlap <- round(runif(10, 0.72, 0.92), 3)    # uniforms 70-79
skipped <- runif(609)                                  # uniforms 80-688: not identified
InterRep_RMSD_SD <- round(runif(10, 0.10, 0.28), 2)    # uniforms 689-698
Ligand_RMSD_A <- round(runif(10, 0.5, 1.4), 2)         # uniforms 699-708
s10 <- data.frame(Complex = complex, RMSD_mean_A, RMSD_SE_pct, Rg_mean_A, Rg_SE_pct,
                  SASA_mean_nm2, SASA_SE_pct, Cosine_PC1, Subspace_Overlap,
                  InterRep_RMSD_SD, Ligand_RMSD_A)
print(s10, digits = 15)

# ---- Supplementary Table S7 ----
set.seed(2026)
skipped <- runif(30)                                   # uniforms 0-29: not identified
Module <- sample(c("Turquoise", "Blue", "Brown", "Yellow", "Green"), 15, replace = TRUE)  # 30-47
Gene_Count <- sample(15:120, 15)                       # uniforms 48-69
Fold_Enrichment <- round(runif(15, 1.5, 4.2), 2)       # uniforms 70-84
P_value <- signif(10^runif(15, -12, -3), 3)            # uniforms 85-99
FDR_q <- signif(10^runif(15, -10, -2), 3)              # uniforms 100-114
s7 <- data.frame(Module, Gene_Count, Fold_Enrichment, P_value, FDR_q, Background = 17881)
print(s7)
```

- **Ranges.** Every column is uniform between round bounds. Several bounds are the paper's own numbers: RMSD 2–3.2 Å ("in the range of 2.0–3.2 Å"), subspace overlap from 0.72 (">0.72 for all complexes"). The p-values are uniform on a log scale between 10⁻¹² and 10⁻³, the q-values between 10⁻¹⁰ and 10⁻², independently of each other.
- **Derived columns.** `RMSD_SE_pct`, `Rg_SE_pct` and `SASA_SE_pct` are an absolute SE drawn from a round range, divided by the unrounded mean of the same row. (The means are printed with 15 significant digits, so the rounded and unrounded means give the same result.)
- **Stream positions.** Table S10 uses uniforms 0–79 and 689–708 of one stream; Table S7 uses uniforms 30–114 of a second run with the same seed. Because both start from `set.seed(2026)`, Table S10's `Subspace_Overlap` and Table S7's `Fold_Enrichment` share uniforms 70–79.
- **Not generated.** `Complex`, `Term` and `Background` (17881, the number given in the Methods) are fixed text or constants.
- The paper does not say that any value in these tables was simulated, generated or illustrative.

"How to reproduce" above shows how to run the replay and check it by hand.

## Published vs generated values

Generated values rounded as printed; all 175 cells are in `compare.csv`.

Table S10, five of the ten columns, every row:

<table>
<tr><th rowspan="2">Complex</th><th colspan="2"><code>RMSD_mean_A</code></th><th colspan="2"><code>Rg_mean_A</code></th><th colspan="2"><code>SASA_mean_nm2</code></th><th colspan="2"><code>RMSD_SE_pct</code></th><th colspan="2"><code>Ligand_RMSD_A</code></th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Curcumin-APOE</td><td>2.83840816505253</td><td>2.83840816505253</td><td>18.5207663988695</td><td>18.5207663988695</td><td>153.662321036682</td><td>153.662321036682</td><td>4.01</td><td>4.01</td><td>0.8</td><td>0.8</td></tr>
<tr><td>Simvastatin-APOE</td><td>2.66783660706133</td><td>2.66783660706133</td><td>20.9215307895793</td><td>20.9215307895793</td><td>153.737551998347</td><td>153.737551998347</td><td>2.33</td><td>2.33</td><td>1.28</td><td>1.28</td></tr>
<tr><td>Indomethacin-TREM2</td><td>2.1681679491885</td><td>2.1681679491885</td><td>19.3089376643766</td><td>19.3089376643766</td><td>149.302507732064</td><td>149.302507732064</td><td>4.67</td><td>4.67</td><td>0.94</td><td>0.94</td></tr>
<tr><td>Resveratrol-TREM2</td><td>2.34286796748638</td><td>2.34286796748638</td><td>21.4698636179091</td><td>21.4698636179091</td><td>142.454753108323</td><td>142.454753108323</td><td>2.18</td><td>2.18</td><td>0.72</td><td>0.72</td></tr>
<tr><td>Celecoxib-CSF1R</td><td>2.66644281195477</td><td>2.66644281195477</td><td>19.0384233426303</td><td>19.0384233426303</td><td>156.495050070807</td><td>156.495050070807</td><td>3.41</td><td>3.41</td><td>0.69</td><td>0.69</td></tr>
<tr><td>Donepezil-CD68</td><td>2.03015738045797</td><td>2.03015738045797</td><td>19.7488326018211</td><td>19.7488326018211</td><td>147.42048708722</td><td>147.42048708722</td><td>3.93</td><td>3.93</td><td>1.36</td><td>1.36</td></tr>
<tr><td>Memantine-CX3CR1</td><td>2.55947666596621</td><td>2.55947666596621</td><td>20.4082157645607</td><td>20.4082157645607</td><td>156.426882548258</td><td>156.426882548258</td><td>2.53</td><td>2.53</td><td>0.94</td><td>0.94</td></tr>
<tr><td>Quercetin-TYROBP</td><td>3.03321282211691</td><td>3.03321282211691</td><td>18.5041916482151</td><td>18.5041916482151</td><td>145.603234227747</td><td>145.603234227747</td><td>2.75</td><td>2.75</td><td>0.71</td><td>0.71</td></tr>
<tr><td>Ibuprofen-ITGAM</td><td>2.3030014145188</td><td>2.3030014145188</td><td>19.6123857146595</td><td>19.6123857146595</td><td>140.217380672693</td><td>140.217380672693</td><td>4.47</td><td>4.47</td><td>1.1</td><td>1.1</td></tr>
<tr><td>Aspirin-ITGAM</td><td>2.69696760475636</td><td>2.69696760475636</td><td>18.5605127381859</td><td>18.5605127381859</td><td>164.069552626461</td><td>164.069552626461</td><td>3.01</td><td>3.01</td><td>0.55</td><td>0.55</td></tr>
</table>

Table S7, first three and last two terms:

<table>
<tr><th rowspan="2">Term</th><th colspan="2"><code>Module</code></th><th colspan="2"><code>Gene_Count</code></th><th colspan="2"><code>Fold_Enrichment</code></th><th colspan="2"><code>P_value</code></th><th colspan="2"><code>FDR_q</code></th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>GO:0007268 chemical synaptic transmission</td><td>Green</td><td>Green</td><td>19</td><td>19</td><td>3.87</td><td>3.87</td><td>0.000628</td><td>0.000628</td><td>9.29e-10</td><td>9.29e-10</td></tr>
<tr><td>GO:0006811 ion transport</td><td>Brown</td><td>Brown</td><td>87</td><td>87</td><td>2.52</td><td>2.52</td><td>3.84e-07</td><td>3.84e-07</td><td>0.000443</td><td>0.000443</td></tr>
<tr><td>GO:0006816 calcium ion transport</td><td>Yellow</td><td>Yellow</td><td>96</td><td>96</td><td>3.45</td><td>3.45</td><td>0.000222</td><td>0.000222</td><td>2.22e-07</td><td>2.22e-07</td></tr>
<tr><td>hsa05010 Alzheimer disease</td><td>Green</td><td>Green</td><td>22</td><td>22</td><td>4.1</td><td>4.1</td><td>9.69e-07</td><td>9.69e-07</td><td>3.76e-08</td><td>3.76e-08</td></tr>
<tr><td>hsa04020 Calcium signaling pathway</td><td>Turquoise</td><td>Turquoise</td><td>23</td><td>23</td><td>1.81</td><td>1.81</td><td>2.27e-09</td><td>2.27e-09</td><td>2.22e-09</td><td>2.22e-09</td></tr>
</table>

## Supplementary Figure S17 compared with Table S10

Supplementary Figure S17 (page 18 of `Supplementary_Information.pdf` in the same zip) is a vector bar chart of Table S10's convergence columns. `extract_figure_points.py` reads each bar's top from the PDF and converts it with the panel's own labelled y ticks.

| panel | Table S10 columns | bars | file values | bars equal to the file value (± half the last printed digit) |
|---|---|---|---|---|
| A, "Block SE (% of mean)" | `RMSD_SE_pct`, `Rg_SE_pct`, `SASA_SE_pct` | 30 | 30 | 30 |
| B, "Cosine content (PC1)" | `Cosine_PC1` | 10 | 10 | 10 |
| C, "Subspace overlap" | `Subspace_Overlap` | 10 | 10 | 10 |

- All three panels plot the table's values, one bar per cell, in the table's row order.
- The bars are drawn at the unrounded generated values, not at the printed ones. In panel B the largest gap between a bar and the unrounded value is 9.9 × 10⁻⁶; the largest gap to the printed 3-decimal value is 4.3 × 10⁻⁴. In panel A the gaps are 4.2 × 10⁻⁴ and 5.0 × 10⁻³. 47 of the 50 bars are closer to the unrounded value (`checks.py`, observation 9).

## Figure overlays

Red dashes (with a black outline so they show on red bars) mark the Table S10 value for each bar, placed with the panel's own tick calibration; every one of these cells is reproduced by `replay.py`.

![Fig. S17: published, and with the Table S10 values drawn on top](overlays/figure_S17_overlay.png)

Supplementary Figure S17 of Xiao et al. 2026 (CC BY 4.0), with the Table S10 values drawn on top.

## Supporting observations

`python checks.py` prints these (numbers from its output):

1. `RMSD_mean_A` spans 2.030–3.033 Å, inside the recipe's 2–3.2 Å and the paper's "2.0–3.2 Å".
2. Every Table S10 column meets the threshold the Methods state for it: SE% 0.54–4.67 (< 5), cosine 0.033–0.163 (< 0.2), overlap 0.757–0.9 (> 0.72), inter-replicate SD 0.12–0.26 Å (< 0.3), ligand RMSD 0.55–1.36 Å (< 1.5).
3. The absolute block SEs implied by the table (SE% × mean / 100) span 0.0511–0.1138 Å for RMSD, 0.1066–0.2857 Å for Rg and 1.6162–3.9338 nm² for SASA: inside the recipe's ranges 0.05–0.12, 0.1–0.3 and 1.5–4.
4. Table S10 `Subspace_Overlap` and the first ten Table S7 `Fold_Enrichment` values (rows for different objects: complexes and GO terms) have Pearson r = 0.99999. Mapped back to (0, 1) they differ by at most 0.0028, within the rounding of the two columns.
5. In Table S7, `FDR_q` is smaller than `P_value` in 6 of the 15 rows (e.g. "GO:0007268 chemical synaptic transmission": p = 0.000628, q = 9.29e-10). The paper says the q-values are Benjamini–Hochberg adjusted, and that adjustment never lowers a p-value. The rank correlation of p and q is 0.33.
6. `Gene_Count` holds 15 distinct values between 19 and 115 (sampled without replacement from 15–120).
7. Supplementary Figure S17: 50 of 50 bars equal Table S10, drawn at the unrounded generated values (above).

## Not explained

- **Uniforms 80–688 of the Table S10 run** (609 draws) and **uniforms 0–29 of the Table S7 run** (30 draws) are used by no cell of these two tables. (The draw at position 30 is rejected by `sample()` with these five labels, so the Table S7 module draws could also start at 31.) They may belong to other tables or columns generated in the same sessions.
- `sample()` with 5, 6 or 7 labels consumes the same draws here; the five colours used are the simplest fit, and the order Turquoise, Blue, Brown, Yellow, Green is fixed by the data.
- Every numeric cell in both tables is reproduced; nothing in them is left unexplained.

## Open checks

- **The authors' code.** The Data Availability Statement links https://github.com/alzheimer-analysis/multi-omics-ad (tag v1.0). We could not open it from our environment. It should be checked for a script containing `set.seed(2026)` and for any statement that these tables are placeholders.
- **Other supplementary tables.** The zip also contains Tables S1–S6, S8, S9 and S11–S13. They are not examined in this repository. Some cells of `TableS8_MR_instruments.csv` look inconsistent with genomic coordinates: for example rs1559085 is listed on chromosome 21 at position 165,928,079, beyond the length of that chromosome, and several SNPs have the same effect and other allele (rs2308451, "A", "A").
- **Other figures.** Supplementary Figures S1, S3 and S4 (RMSD, Rg and SASA trajectories) and S16 (replicate RMSD) show traces whose levels could be compared with the Table S10 means.
- **Earlier versions.** We did not search for a preprint, thesis or earlier version of these tables.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'RMSD_mean_A' | — (R's generator) | R: `set.seed(2026)`, then `runif(10, 2, 3.2)` | 0–9 | 10 of 10 |
| F1B2 | , column 'Rg_mean_A' | — (R's generator) | R: `set.seed(2026)`, then `runif(20, 18.5, 22.0)` | 10–19 | 10 of 10 |
| F1B3 | , column 'SASA_mean_nm2' | — (R's generator) | R: `set.seed(2026)`, then `runif(29, 140, 180.0)` | 20–28 | 9 of 9 |
| F2B1 | , column 'Fold_Enrichment' | — (R's generator) | R: `set.seed(2026)`, then `runif(84, 1.5, 4.2)` | 70–83 | 14 of 14 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `TableS10_MD_convergence.csv` | Supplementary Table S10, as published |
| `TableS7_enrichment_FDR.csv` | Supplementary Table S7, as published |
| `replay.py` | regenerates both tables with NumPy (R's generator reimplemented); writes `compare.csv`; exits 1 on any mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | published, generated (unrounded) and difference for all 175 cells |
| `checks.py` | consistency checks that need no generator; writes `figure_comparison.csv` |
| `extract_figure_points.py` | reads the Supplementary Figure S17 bars from the PDF; writes `figure_S17_bars.csv` |
| `figure_S17_bars.csv` | the 50 bars of Supplementary Figure S17 in axis units |
| `figure_comparison.csv` | per-panel agreement of Supplementary Figure S17 with Table S10 |
| `make_overlays.py` | draws Table S10's values on Supplementary Figure S17 |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `overlays/figure_S17_overlay.png` | the overlay |
| `requirements.txt` | Python packages |
| `sources/` | the article's supplementary zip and its contents (not committed); `extract_figure_points.py` and `make_overlays.py` need `sources/zip/Supplementary_Information.pdf` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python extract_figure_points.py   # first downloads what it reads into sources/ (fetch_sources.py)
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

## Technical notes

- R's `set.seed(2026)` scrambles the seed with 50 rounds of a linear congruential generator and fills the Mersenne-Twister state; `runif()` returns each 32-bit word times 2⁻³². `replay.py` does this with NumPy's `RandomState` (`r_set_seed`, `unif_rand`).
- `sample()` in R ≥ 3.6 takes one 16-bit chunk per try (`floor(u × 65536)`), masks it to ⌈log₂ n⌉ bits and rejects values ≥ n. Sampling without replacement (`Gene_Count`) shrinks n by one after each draw and swaps the last element into the chosen slot. The module draws use 18 uniforms (30–47), the gene counts 22 (48–69).
- The three mean columns are compared after R's `write.csv` formatting (15 significant digits); every other column at its printed precision.

**Funding stated** (Funding). "This research received no external funding."
