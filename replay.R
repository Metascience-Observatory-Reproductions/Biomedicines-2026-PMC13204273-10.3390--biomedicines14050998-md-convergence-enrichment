# Regenerate Supplementary Tables S10 and S7 of PMC13204273 (Biomedicines 14, 998, 2026) in base R.
# Same recipe as replay.py; needs R >= 3.6 (default "Rejection" sampling). Run: Rscript replay.R

s10 <- read.csv("TableS10_MD_convergence.csv", stringsAsFactors = FALSE)
s7 <- read.csv("TableS7_enrichment_FDR.csv", stringsAsFactors = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Table S10: one set.seed(2026) program
set.seed(2026)
RMSD <- runif(10, 2, 3.2)                                   # uniforms 0-9
Rg <- runif(10, 18.5, 22)                                   # 10-19
SASA <- runif(10, 140, 180)                                 # 20-29
RMSD_SE <- round(runif(10, 0.05, 0.12) / RMSD * 100, 2)     # 30-39
Rg_SE <- round(runif(10, 0.1, 0.3) / Rg * 100, 2)           # 40-49
SASA_SE <- round(runif(10, 1.5, 4) / SASA * 100, 2)         # 50-59
Cos <- round(runif(10, 0.02, 0.18), 3)                      # 60-69
Ovl <- round(runif(10, 0.72, 0.92), 3)                      # 70-79
invisible(runif(609))                                       # 80-688: not identified
InterRep <- round(runif(10, 0.10, 0.28), 2)                 # 689-698
Ligand <- round(runif(10, 0.5, 1.4), 2)                     # 699-708

# write.csv prints 15 significant digits; compare after the same round trip
tmp <- tempfile(fileext = ".csv")
write.csv(data.frame(RMSD, Rg, SASA), tmp, row.names = FALSE)
w <- read.csv(tmp)
gen10 <- list(RMSD_mean_A = w$RMSD, RMSD_SE_pct = RMSD_SE, Rg_mean_A = w$Rg, Rg_SE_pct = Rg_SE,
              SASA_mean_nm2 = w$SASA, SASA_SE_pct = SASA_SE, Cosine_PC1 = Cos,
              Subspace_Overlap = Ovl, InterRep_RMSD_SD = InterRep, Ligand_RMSD_A = Ligand)

# Table S7: a second set.seed(2026) program
set.seed(2026)
invisible(runif(30))                                        # uniforms 0-29: not identified
Module <- sample(c("Turquoise", "Blue", "Brown", "Yellow", "Green"), 15, replace = TRUE)   # 30-47
Gene_Count <- sample(15:120, 15)                            # 48-69
Fold_Enrichment <- round(runif(15, 1.5, 4.2), 2)            # 70-84
P_value <- signif(10^runif(15, -12, -3), 3)                 # 85-99
FDR_q <- signif(10^runif(15, -10, -2), 3)                   # 100-114
gen7 <- list(Module = Module, Gene_Count = Gene_Count, Fold_Enrichment = Fold_Enrichment,
             P_value = P_value, FDR_q = FDR_q)

ok <- 0; n <- 0
for (col in names(gen10)) {
  h <- sum(gen10[[col]] == s10[[col]]); ok <- ok + h; n <- n + nrow(s10)
  cat(sprintf("  S10 %-17s %2d of %d\n", col, h, nrow(s10)))
}
for (col in names(gen7)) {
  h <- sum(gen7[[col]] == s7[[col]]); ok <- ok + h; n <- n + nrow(s7)
  cat(sprintf("  S7  %-17s %2d of %d\n", col, h, nrow(s7)))
}
cat(sprintf("%d of %d published cells reproduced in R (set.seed(2026)).\n", ok, n))
quit(status = if (ok == n) 0 else 1)
