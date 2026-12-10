# Evidence grading (Table 2) and the main forest plot (Figure 2).
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(ggplot2) })
source("config.R")

mr    <- fread(file.path(DIR_OUT, "mr_main.csv"))
coloc <- if (file.exists(file.path(DIR_OUT, "coloc.csv")))
  fread(file.path(DIR_OUT, "coloc.csv")) else data.table(gene = character(),
                                                         outcome = character(), PP.H4 = numeric())

# Concordance: how many instrument families agree in direction and reach p < 0.05
conc <- mr %>% group_by(gene, outcome) %>%
  summarise(n_fam = n(),
            n_sig_same_dir = max(sum(pval < 0.05 & b > 0), sum(pval < 0.05 & b < 0)),
            best_fdr = min(fdr), .groups = "drop")

grades <- conc %>% left_join(coloc %>% select(gene, outcome, PP.H4),
                             by = c("gene", "outcome")) %>%
  mutate(grade = case_when(
    best_fdr < FDR_Q & coalesce(PP.H4, 0) > COLOC_H4 & n_sig_same_dir >= 2 ~ "Robust",
    best_fdr < FDR_Q & (coalesce(PP.H4, 0) > 0.5 | n_sig_same_dir >= 2)   ~ "Probable",
    n_sig_same_dir >= 1                                                    ~ "Suggestive",
    TRUE                                                                   ~ "No evidence"))
fwrite(grades, file.path(DIR_OUT, "evidence_grades.csv"))
print(grades %>% arrange(gene, outcome))

# Figure 2: forest plot, GLP1R and GIPR side by side, one colour per family
p <- ggplot(mr, aes(x = or, y = outcome, colour = family)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lci, xmax = uci),
                  position = position_dodge(width = 0.6), size = 0.3) +
  scale_x_log10() + facet_wrap(~gene) +
  labs(x = "Odds ratio (95% CI), per genetically proxied agonist-like effect",
       y = NULL, colour = "Instrument family") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(DIR_FIG, "fig2_forest.pdf"), p, width = 9, height = 7)
ggsave(file.path(DIR_FIG, "fig2_forest.png"), p, width = 9, height = 7, dpi = 300)
message("Saved figures/fig2_forest.pdf and .png")
