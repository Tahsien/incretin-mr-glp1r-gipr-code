# coloc-SuSiE, GIPR region (FinnGen R12 summary statistics, FinnGen R12 in-sample LD, 625 variants, 45.43-45.93 Mb).
# BMI: N = 362,327. Cholelithiasis: 49,834 cases / 437,418 controls.
# Diagnostics: estimate_s_rss (LD-z consistency; s > ~0.3 suggests mismatch) and kriging outlier count.
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(susieR); library(coloc); library(data.table)})
set.seed(20261107)
v <- fread("/root/mrdata/susie/gipr_variants_pruned.tsv"); R <- as.matrix(fread("/root/mrdata/susie/gipr_ld_pruned.csv", header = FALSE))
dimnames(R) <- list(v$SNP, v$SNP)
zb <- v$FINNGEN_beta / v$FINNGEN_sebeta; zg <- v$fg_beta / v$fg_sebeta
Nb <- 362327; Ng <- 49834 + 437418
tgt <- "19:45678134:G:C"
diag_s <- c(BMI = estimate_s_rss(zb, R, n = Nb), Gallstones = estimate_s_rss(zg, R, n = Ng))
cat("LD-z consistency s (BMI, gallstones):", round(diag_s, 3), "\n")
kr <- function(z, n) { k <- kriging_rss(z, R, n = n); sum(k$conditional_dist$logLR > 2 & abs(k$conditional_dist$z) > 2) }
cat("Kriging outliers (logLR>2 & |z|>2): BMI", kr(zb, Nb), " gallstones", kr(zg, Ng), "\n")
fit <- function(z, n) susie_rss(z = z, R = R, n = n, L = 10, max_iter = 500, estimate_residual_variance = FALSE, refine = TRUE)
sb <- fit(zb, Nb); sg <- fit(zg, Ng)
cs_tab <- function(s, lab) {
  if (is.null(s$sets$cs)) return(data.table(trait = lab, cs = NA))
  rbindlist(lapply(names(s$sets$cs), function(k) { i <- s$sets$cs[[k]]
    data.table(trait = lab, cs = k, size = length(i), lead = v$SNP[i][which.max(s$pip[i])], lead_rsid = v$rsid[i][which.max(s$pip[i])],
               lead_pip = max(s$pip[i]), contains_rs1800437 = tgt %in% v$SNP[i], purity = s$sets$purity[k, "min.abs.corr"]) }))
}
cs <- rbind(cs_tab(sb, "BMI"), cs_tab(sg, "Cholelithiasis")); print(cs)
cat("PIP of rs1800437: BMI", round(sb$pip[v$SNP == tgt], 3), " gallstones", round(sg$pip[v$SNP == tgt], 3), "\n")
names(sb$pip) <- v$SNP; names(sg$pip) <- v$SNP
colnames(sb$alpha) <- v$SNP; colnames(sg$alpha) <- v$SNP
res <- list()
for (p12 in c(1e-5, 5e-6, 5e-5)) {
  cr <- coloc.susie(sb, sg, p12 = p12)
  if (!is.null(cr$summary)) res[[as.character(p12)]] <- cbind(p12 = p12, as.data.table(cr$summary))
}
out <- rbindlist(res, fill = TRUE)
if (nrow(out)) print(out[, .(p12, hit1, hit2, nsnps, PP.H3.abf, PP.H4.abf)]) else cat("coloc.susie: no credible-set pairs\n")
rd <- "/home/claude/incretin_mr/results_confirmatory"
fwrite(cs, file.path(rd, "R_D_susie_credible_sets.csv")); fwrite(out, file.path(rd, "R_D_coloc_susie.csv"))
fwrite(data.table(trait = names(diag_s), s = diag_s), file.path(rd, "R_D_susie_ld_diagnostic.csv"))
