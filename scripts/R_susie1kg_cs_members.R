# Export SuSiE credible-set members and PIPs (all variants) for the GIPR regional figure. Same settings as R_coloc_susie_1kg.R.
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(susieR); library(data.table)})
set.seed(20261107)
v <- fread("/root/mrdata/ldref/gipr_ukb_variants.tsv"); R <- as.matrix(fread("/root/mrdata/ldref/gipr_1kg_eur_ld.csv", header = FALSE))
zb <- v$beta_bmi / v$sebeta_bmi; zg <- v$beta_gal / v$sebeta_gal
sb <- susie_rss(z = zb, R = R, n = 419316, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
sg <- susie_rss(z = zg, R = R, n = 25423 + 387531, L = 10, max_iter = 1000, estimate_residual_variance = FALSE, refine = TRUE)
mem <- function(sf, lab) rbindlist(lapply(names(sf$sets$cs), function(k) data.table(trait = lab, cs = k, POS = v$POS[sf$sets$cs[[k]]])))
out <- rbind(mem(sb, "BMI"), mem(sg, "Cholelithiasis"))
fwrite(out, "/home/claude/incretin_mr/results_confirmatory/R_D_susie1kg_cs_members.csv")
fwrite(data.table(POS = v$POS, pip_bmi = sb$pip, pip_gal = sg$pip), "/home/claude/incretin_mr/results_confirmatory/R_D_susie1kg_pip.csv")
print(out[, .N, by = .(trait, cs)])
