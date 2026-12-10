# R rerun of analysis C (BMI -> gallstones genome-wide MR) with the MendelianRandomization package,
# using the same harmonised instrument tables as the Python run, then the GIPR mediation arithmetic.
.libPaths("/root/Rlib")
suppressPackageStartupMessages(library(MendelianRandomization))
set.seed(20261107)
res_dir <- "/home/claude/incretin_mr/results_confirmatory"
py <- read.csv(file.path(res_dir, "C_bmi_mediation.csv"))
pairs <- list(
  list(f = "C_instruments_UKBB_to_fg.csv",      lab = "UKB BMI -> FinnGen R12 gallstones"),
  list(f = "C_instruments_UKBB_to_MVP_EUR.csv", lab = "UKB BMI -> MVP EUR gallstones"),
  list(f = "C_instruments_FINNGEN_to_ukbb.csv", lab = "FinnGen R12 BMI -> UKB gallstones"))
out <- list()
for (p in pairs) {
  d <- read.csv(file.path(res_dir, p$f))
  inp <- mr_input(bx = d$bx_sd, bxse = d$sx_sd, by = d$by, byse = d$sy)
  ivw <- mr_ivw(inp, model = "random")
  wm  <- mr_median(inp, weighting = "weighted", iterations = 1000, seed = 20261107)
  eg  <- mr_egger(inp)
  row <- py[py$pair == p$lab, ]
  # mediation: expected log-OR via BMI = GIPR per-allele BMI (SD) x BMI->gallstones; prop = expected / observed
  bmr <- ivw$Estimate; sbmr <- ivw$StdError
  sims <- replicate(20000, {
    bx <- rnorm(1, row$gipr_bmi_sd, row$gipr_bmi_sd_se); bm <- rnorm(1, bmr, sbmr); by <- rnorm(1, row$gipr_gall_logor, row$gipr_gall_se)
    c(bx * bm, by - bx * bm, bx * bm / by) })
  expd <- row$gipr_bmi_sd * bmr; dirc <- row$gipr_gall_logor - expd; dse <- sd(sims[2, ])
  out[[p$lab]] <- data.frame(pair = p$lab, nsnp = nrow(d),
    R_ivw_OR = exp(bmr), R_ivw_lci = exp(ivw$CILower), R_ivw_uci = exp(ivw$CIUpper),
    PY_ivw_OR = exp(row$ivw),
    R_wm_OR = exp(wm$Estimate), R_egger_OR = exp(eg$Estimate), R_egger_int_p = eg$Pvalue.Int,
    R_prop_mediated = expd / row$gipr_gall_logor, R_prop_lci = quantile(sims[3, ], 0.025), R_prop_uci = quantile(sims[3, ], 0.975),
    PY_prop_mediated = row$prop_mediated,
    R_direct_OR = exp(dirc), R_direct_lci = exp(dirc - 1.96 * dse), R_direct_uci = exp(dirc + 1.96 * dse),
    PY_direct_OR = row$direct_or)
}
o <- do.call(rbind, out); rownames(o) <- NULL
w <- 1 / ((log(o$R_direct_uci) - log(o$R_direct_lci)) / 3.92)^2
pd <- sum(w * log(o$R_direct_OR)) / sum(w); pse <- sqrt(1 / sum(w))
cat(sprintf("Pooled BMI-adjusted OR (R): %.4f (%.4f-%.4f), p = %.2g\n", exp(pd), exp(pd - 1.96 * pse), exp(pd + 1.96 * pse), 2 * pnorm(-abs(pd / pse))))
write.csv(o, file.path(res_dir, "R_C_bmi_mediation.csv"), row.names = FALSE)
print(format(o, digits = 4), row.names = FALSE)
