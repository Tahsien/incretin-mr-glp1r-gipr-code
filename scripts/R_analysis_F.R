# Analysis F (exploratory): MR with secondary cis instruments (IVW random effects, weighted median, MR-Egger if >= 3 SNPs).
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(MendelianRandomization); library(data.table)})
rd <- "/home/claude/incretin_mr/results_confirmatory"
h <- fread(file.path(rd, "F_harmonised.csv"))
res <- h[, {
  n <- .N
  if (n < 2) NULL else {
    inp <- mr_input(bx = bx, bxse = sx, by = by, byse = sy)
    iv <- mr_ivw(inp, model = "random")
    wm <- if (n >= 3) mr_median(inp, weighting = "weighted", iterations = 1000, seed = 20261107) else NULL
    eg <- if (n >= 3) mr_egger(inp) else NULL
    list(nsnp = n, ivw = iv$Estimate, ivw_se = iv$StdError, ivw_p = iv$Pvalue, Q_p = iv$Heter.Stat[2],
         wm = if (is.null(wm)) NA_real_ else wm$Estimate, wm_p = if (is.null(wm)) NA_real_ else wm$Pvalue,
         egger = if (is.null(eg)) NA_real_ else eg$Estimate, egger_int_p = if (is.null(eg)) NA_real_ else eg$Pvalue.Int)
  }}, by = .(gene, outcome, cohort)]
# report in the drug direction: per unit LOWER exposure (T2D log-odds for GLP1R, BMI SD for GIPR)
res[, ivw_or := exp(-ivw)][, lci := exp(-ivw - 1.96 * ivw_se)][, uci := exp(-ivw + 1.96 * ivw_se)][, wm := -wm][, egger := -egger]
ctrl <- c("T2D", "E4_OBESITY", "G6_SLEEPAPNO")
res[!outcome %in% ctrl, q := p.adjust(ivw_p, "BH"), by = .(gene, cohort)]
fwrite(res, file.path(rd, "F_secondary_mr.csv"))
print(res[outcome %in% ctrl | ivw_p < 0.05, .(gene, outcome, cohort, nsnp, OR = round(ivw_or, 3), lci = round(lci, 3), uci = round(uci, 3), p = signif(ivw_p, 2), q = signif(q, 2), WM = round(exp(wm), 3), Egger_int_p = signif(egger_int_p, 2), Q_p = signif(Q_p, 2))])
