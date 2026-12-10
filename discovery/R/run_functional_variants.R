# Primary analysis after the blood-eQTL family failed its positive control:
# functional coding variants as target proxies (single-variant phenome scan).
#   GLP1R Ala316Thr rs10305492 — oriented to the T2D-lowering allele (A)
#   GIPR  Glu354Gln rs1800437  — oriented to the obesity-lowering allele
# Estimates are per-allele odds ratios in FinnGen R13.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
D <- "/home/claude/mrdata/finngen"
OUT <- "/home/claude/incretin_mr/results"; FIG <- "/home/claude/incretin_mr/figures"
man <- fread(file.path(D, "manifest13.tsv"))
ends <- fread(file.path(D, "endpoints.txt"), header = FALSE)$V1
src <- new.env(); sys.source("/home/claude/incretin_mr/R/labels.R", envir = src)
labels <- src$labels; domain <- src$domain
variants <- data.table(gene = c("GLP1R", "GIPR"), SNP = c("rs10305492", "rs1800437"),
                       protein = c("Ala316Thr", "Glu354Gln"),
                       anchor = c("T2D", "E4_OBESITY"))

rows <- list()
for (code in ends) {
  d <- fread(file.path(D, "regions", paste0(code, ".tsv")))
  d[, SNP := sub(",.*", "", rsids)]
  for (i in seq_len(nrow(variants))) {
    v <- d[SNP == variants$SNP[i]][1]
    if (is.na(v$beta)) next
    rows[[paste(code, i)]] <- data.table(gene = variants$gene[i], SNP = v$SNP, ref = v$ref, alt = v$alt,
      af_alt = v$af_alt, code = code, beta_alt = v$beta, se = v$sebeta, p = v$pval)
  }
}
r <- rbindlist(rows)
# orient each variant to the allele that lowers its anchor trait
anch <- merge(variants, r[, .(SNP, code, beta_alt)], by.x = c("SNP", "anchor"), by.y = c("SNP", "code"))
anch[, sign := ifelse(beta_alt < 0, 1, -1)]
r <- merge(r, anch[, .(SNP, sign, protein)], by = "SNP")
r[, `:=`(b = beta_alt * sign, protective_allele = ifelse(sign == 1, alt, ref))]
r[, `:=`(or = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))]
r[, `:=`(outcome = labels[code], domain = domain[code])]
r <- merge(r, man[, .(code = phenocode, ncase = num_cases, ncontrol = num_controls)], by = "code")
r[, is_control := code %in% c("T2D", "E4_OBESITY", "G6_SLEEPAPNO")]
r[, fdr := NA_real_]; r[!(is_control), fdr := p.adjust(p, "BH")]
setorder(r, gene, domain, outcome)
fwrite(r[, .(gene, SNP, protein, protective_allele, code, outcome, domain, ncase, ncontrol,
             or, lci, uci, p, fdr, is_control)], file.path(OUT, "functional_variants.csv"))

pd <- copy(r)[, outcome := factor(outcome, levels = rev(unique(r[order(domain, outcome)]$outcome)))]
pd[, sig := fifelse(!is.na(fdr) & fdr < 0.05, "FDR < 0.05",
             fifelse(is_control & p < 1e-5, "Control trait, p < 1e-5",
             fifelse(p < 0.05, "p < 0.05 (not FDR-significant)", "Not significant")))]
pd[, panel := paste0(gene, " ", protein, " (", SNP, ")")]
p <- ggplot(pd, aes(or, outcome)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0, colour = "grey30") +
  geom_point(aes(fill = sig), shape = 21, size = 2.4) +
  scale_fill_manual(values = c(`FDR < 0.05` = "#b2182b", `Control trait, p < 1e-5` = "#2166ac",
                               `p < 0.05 (not FDR-significant)` = "#fddbc7", `Not significant` = "white")) +
  scale_x_log10() + facet_grid(domain ~ panel, scales = "free_y", space = "free_y") +
  labs(x = "Odds ratio per protective allele (95% CI, log scale), FinnGen R13", y = NULL, fill = NULL) +
  theme_bw(base_size = 9) + theme(strip.text.y = element_text(angle = 0), legend.position = "bottom")
ggsave(file.path(FIG, "fig3_functional_variants.png"), p, width = 9.5, height = 8.5, dpi = 300)
ggsave(file.path(FIG, "fig3_functional_variants.pdf"), p, width = 9.5, height = 8.5)
print(r[, .(gene, outcome, or = round(or, 3), lci = round(lci, 3), uci = round(uci, 3), p = signif(p, 3), fdr = signif(fdr, 3))])
