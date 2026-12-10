# coloc-SuSiE, GIPR region, UK Biobank BMI and cholelithiasis with complete LD from 673 non-Finnish European genomes
# (gnomAD v3.1.2 HGDP+1KG). Diagnostics: estimate_s_rss (LD-z consistency), kriging outliers. L = 10.
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(susieR); library(coloc); library(data.table)})
set.seed(20261107)
v <- fread("/root/mrdata/ldref/gipr_ukb_variants.tsv"); R <- as.matrix(fread("/root/mrdata/ldref/gipr_1kg_eur_ld.csv", header = FALSE))
snp <- paste0("19:", v$POS, ":", v$REF, ":", v$ALT); dimnames(R) <- list(snp, snp)
zb <- v$beta_bmi / v$sebeta_bmi; zg <- v$beta_gal / v$sebeta_gal
Nb <- 419316; Ng <- 25423 + 387531; tgt <- "19:45678134:G:C"
s <- c(BMI = estimate_s_rss(zb, R, n = Nb), Gallstones = estimate_s_rss(zg, R, n = Ng)); cat("LD-z consistency s:", round(s, 3), "\n")
outl <- function(z, n) { k <- kriging_rss(z, R, n = n)$conditional_dist; which(k$logLR > 2 & abs(k$z) > 2) }
ob <- outl(zb, Nb); og <- outl(zg, Ng); cat("kriging outliers BMI:", length(ob), " gallstones:", length(og), "\n")
fit <- function(z, n) susie_rss(z = z, R = R, n = n, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
res_all <- list()
for (variant in c("all variants", "outliers removed")) {
  keep <- if (variant == "all variants") seq_along(snp) else setdiff(seq_along(snp), union(ob, og))
  Rk <- R[keep, keep]; R_ <- R; R <- Rk
  sb <- susie_rss(z = zb[keep], R = Rk, n = Nb, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
  sg <- susie_rss(z = zg[keep], R = Rk, n = Ng, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
  R <- R_
  cs <- function(sf, lab) { if (is.null(sf$sets$cs)) return(data.table(trait = lab))
    rbindlist(lapply(names(sf$sets$cs), function(k) { i <- sf$sets$cs[[k]]; ss <- snp[keep][i]
      data.table(analysis = variant, trait = lab, cs = k, size = length(i), lead = ss[which.max(sf$pip[i])], lead_rsid = v$rsid_bmi[keep][i][which.max(sf$pip[i])],
                 lead_pip = round(max(sf$pip[i]), 3), contains_rs1800437 = tgt %in% ss, purity = round(sf$sets$purity[k, "min.abs.corr"], 3)) })) }
  print(rbind(cs(sb, "BMI"), cs(sg, "Cholelithiasis"), fill = TRUE))
  colnames(sb$alpha) <- snp[keep]; colnames(sg$alpha) <- snp[keep]; names(sb$pip) <- snp[keep]; names(sg$pip) <- snp[keep]
  cat(variant, "| PIP rs1800437: BMI", round(sb$pip[tgt], 3), " gallstones", round(sg$pip[tgt], 3), "\n")
  for (p12 in c(1e-5, 5e-6, 5e-5)) { cr <- coloc.susie(sb, sg, p12 = p12)
    if (!is.null(cr$summary)) res_all[[paste(variant, p12)]] <- cbind(analysis = variant, p12 = p12, as.data.table(cr$summary)) }
  fwrite(rbind(cs(sb, "BMI"), cs(sg, "Cholelithiasis"), fill = TRUE), sprintf("/home/claude/incretin_mr/results_confirmatory/R_D_susie1kg_cs_%s.csv", gsub(" ", "_", variant)))
}
out <- rbindlist(res_all, fill = TRUE)
if (nrow(out)) { options(width = 220); print(out[, .(analysis, p12, hit1, hit2, nsnps, PP.H3 = signif(PP.H3.abf, 3), PP.H4 = signif(PP.H4.abf, 3))]) } else cat("no credible-set pairs\n")
fwrite(out, "/home/claude/incretin_mr/results_confirmatory/R_D_coloc_susie_1kg.csv")
fwrite(data.table(trait = names(s), s = s, n_outliers = c(length(ob), length(og))), "/home/claude/incretin_mr/results_confirmatory/R_D_susie1kg_diagnostic.csv")
