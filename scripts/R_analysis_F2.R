# Analysis F2: per-cohort IVW (random effects), weighted median, MR-Egger; then fixed-effect meta of per-cohort IVW across cohorts.
# Estimates reported in the drug direction (per unit LOWER exposure).
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(MendelianRandomization); library(data.table)})
rd <- "/home/claude/incretin_mr/results_confirmatory"; h <- fread(file.path(rd, "F2_harmonised.csv"))
pc <- h[, { n <- .N
  if (n < 2) NULL else { inp <- mr_input(bx = bx, bxse = sx, by = by, byse = sy); iv <- mr_ivw(inp, model = "random")
    wm <- if (n >= 3) mr_median(inp, weighting = "weighted", iterations = 1000, seed = 20261107) else NULL
    eg <- if (n >= 3) mr_egger(inp) else NULL
    list(nsnp = n, b = -iv$Estimate, se = iv$StdError, p = iv$Pvalue, Q_p = iv$Heter.Stat[2],
         wm = if (is.null(wm)) NA_real_ else -wm$Estimate, wm_p = if (is.null(wm)) NA_real_ else wm$Pvalue,
         egger = if (is.null(eg)) NA_real_ else -eg$Estimate, egger_int_p = if (is.null(eg)) NA_real_ else eg$Pvalue.Int) } },
  by = .(gene, exposure, outcome, cohort)]
pc[, `:=`(OR = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))]
fwrite(pc, file.path(rd, "F2_per_cohort.csv"))
mt <- pc[, { w <- 1 / se^2; bb <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w)); q <- sum(w * (b - bb)^2); k <- .N
  list(k_cohorts = k, cohorts = paste(cohort, collapse = "+"), OR = exp(bb), lci = exp(bb - 1.96 * s), uci = exp(bb + 1.96 * s),
       p = 2 * pnorm(-abs(bb / s)), I2 = ifelse(k > 1 & q > 0, max(0, (q - (k - 1)) / q), 0)) }, by = .(gene, outcome)]
ctrl <- c("T2D", "E4_OBESITY", "G6_SLEEPAPNO"); mt[!outcome %in% ctrl, q := p.adjust(p, "BH"), by = gene]
fwrite(mt, file.path(rd, "F2_meta.csv"))
options(width = 200); print(mt[order(gene, p), .(gene, outcome, k_cohorts, OR = round(OR, 3), lci = round(lci, 3), uci = round(uci, 3), p = signif(p, 2), q = signif(q, 2), I2 = round(I2, 2))])
