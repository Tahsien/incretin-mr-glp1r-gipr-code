# Revision 1 (R3.1, R4.4, R2.3b): coloc.abf and coloc-SuSiE for the GIPR region using the DENSE, UNFILTERED window
# (rs1800437 +/- 500 kb; all biallelic SNVs with MAF >= 1% in UK Biobank; no p-value filter), UK Biobank BMI and cholelithiasis,
# complete LD from 673 non-Finnish European genomes (gnomAD v3.1.2 HGDP+1KG). Three priors for p12. L = 10.
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(susieR); library(coloc); library(data.table)})
set.seed(20261107)
out <- "/home/claude/incretin-mr-glp1r-gipr/revision1/results"
v <- fread("/root/mrdata/ldref/gipr_dense_variants.tsv"); R <- as.matrix(fread("/root/mrdata/ldref/gipr_dense_ld.csv.gz", header = FALSE))
snp <- paste0("19:", v$POS, ":", v$REF, ":", v$ALT); dimnames(R) <- list(snp, snp)
zb <- v$beta_bmi / v$sebeta_bmi; zg <- v$beta_gal / v$sebeta_gal
Nb <- 419316; Ng <- 25423 + 387531; tgt <- "19:45678134:G:C"; gl <- v$POS[v$rsid_gal == "rs12976390"]
cat("variants:", length(snp), " window:", min(v$POS), "-", max(v$POS), "\n")
s <- c(BMI = estimate_s_rss(zb, R, n = Nb), Gallstones = estimate_s_rss(zg, R, n = Ng)); cat("LD-z consistency s:", round(s, 3), "\n")
outl <- function(z, n) { k <- kriging_rss(z, R, n = n)$conditional_dist; which(k$logLR > 2 & abs(k$z) > 2) }
ob <- outl(zb, Nb); og <- outl(zg, Ng); cat("kriging outliers BMI:", length(ob), " gallstones:", length(og), "\n")
# coloc.abf at three priors (single causal variant)
ab <- rbindlist(lapply(c(1e-5, 5e-6, 5e-5), function(p12) {
  r <- coloc.abf(list(beta = v$beta_bmi, varbeta = v$sebeta_bmi^2, type = "quant", N = Nb, sdY = 1, snp = snp, MAF = pmin(v$af_alt_bmi, 1 - v$af_alt_bmi)),
                 list(beta = v$beta_gal, varbeta = v$sebeta_gal^2, type = "cc", N = Ng, s = 25423 / Ng, snp = snp, MAF = pmin(v$af_alt_gal, 1 - v$af_alt_gal)), p12 = p12)
  as.data.table(t(r$summary))[, p12 := p12] }))
print(ab); fwrite(ab, file.path(out, "R6_coloc_abf_dense.csv"))
res <- list(); csl <- list(); pipl <- list()
for (variant in c("all variants", "outliers removed")) {
  keep <- if (variant == "all variants") seq_along(snp) else setdiff(seq_along(snp), union(ob, og))
  Rk <- R[keep, keep]
  sb <- susie_rss(z = zb[keep], R = Rk, n = Nb, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
  sg <- susie_rss(z = zg[keep], R = Rk, n = Ng, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
  cs <- function(sf, lab) { if (is.null(sf$sets$cs)) return(data.table(analysis = variant, trait = lab))
    rbindlist(lapply(names(sf$sets$cs), function(k) { i <- sf$sets$cs[[k]]; ss <- snp[keep][i]; pp <- v$POS[keep][i]
      data.table(analysis = variant, trait = lab, cs = k, size = length(i), lead = ss[which.max(sf$pip[i])], lead_rsid = v$rsid_bmi[keep][i][which.max(sf$pip[i])],
                 lead_pip = round(max(sf$pip[i]), 3), start_bp = min(pp), end_bp = max(pp), contains_rs1800437 = tgt %in% ss,
                 contains_rs12976390 = "rs12976390" %in% v$rsid_bmi[keep][i], purity = round(sf$sets$purity[k, "min.abs.corr"], 3)) })) }
  csl[[variant]] <- rbind(cs(sb, "BMI"), cs(sg, "Cholelithiasis"), fill = TRUE); print(csl[[variant]])
  pipl[[variant]] <- data.table(analysis = variant, snp = snp[keep], pos = v$POS[keep], rsid = v$rsid_bmi[keep], pip_bmi = sb$pip, pip_gal = sg$pip)
  colnames(sb$alpha) <- snp[keep]; colnames(sg$alpha) <- snp[keep]
  cat(variant, "| PIP rs1800437: BMI", round(sb$pip[match(tgt, snp[keep])], 3), " gallstones", round(sg$pip[match(tgt, snp[keep])], 3), "\n")
  for (p12 in c(1e-5, 5e-6, 5e-5)) { cr <- coloc.susie(sb, sg, p12 = p12)
    if (!is.null(cr$summary)) res[[paste(variant, p12)]] <- cbind(analysis = variant, p12 = p12, as.data.table(cr$summary)) }
}
o <- rbindlist(res, fill = TRUE); options(width = 220)
if (nrow(o)) print(o[, .(analysis, p12, hit1, hit2, nsnps, PP.H3 = signif(PP.H3.abf, 3), PP.H4 = signif(PP.H4.abf, 3))])
fwrite(o, file.path(out, "R6_coloc_susie_dense.csv")); fwrite(rbindlist(csl, fill = TRUE), file.path(out, "R6_susie_cs_dense.csv"))
fwrite(rbindlist(pipl), file.path(out, "R6_susie_pip_dense.csv"))
fwrite(data.table(trait = names(s), s = s, n_outliers = c(length(ob), length(og)), n_variants = length(snp)), file.path(out, "R6_susie_diagnostic_dense.csv"))
