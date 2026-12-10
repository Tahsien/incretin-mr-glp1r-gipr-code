# Step 1-2: build three instrument families per gene and run positive controls.
# Output: results/instruments.csv, results/positive_controls.csv
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(dplyr); library(data.table)
})
source("config.R")

region_string <- function(t) {
  sprintf("%d:%d-%d", t$chr, max(1, t$start - CIS_WINDOW), t$end + CIS_WINDOW)
}

clump_and_format <- function(assoc, id, gene, family, flip = FALSE) {
  if (is.null(assoc) || !nrow(assoc)) return(NULL)
  assoc <- assoc %>% filter(p < P_MAIN)
  if (!nrow(assoc)) return(NULL)
  cl <- ld_clump(dplyr::tibble(rsid = assoc$rsid, pval = assoc$p, id = id),
                 clump_r2 = CLUMP_R2, clump_kb = CLUMP_KB)
  assoc <- assoc %>% filter(rsid %in% cl$rsid)
  # flip = TRUE for BMI / HbA1c so estimates read "per unit LOWER" (agonist-like)
  sgn <- if (flip) -1 else 1
  format_data(as.data.frame(assoc), type = "exposure",
              snp_col = "rsid", beta_col = "beta", se_col = "se",
              effect_allele_col = "ea", other_allele_col = "nea",
              eaf_col = "eaf", pval_col = "p", samplesize_col = "n") %>%
    mutate(beta.exposure = sgn * beta.exposure,
           exposure = paste(gene, family, sep = "_"),
           id.exposure = paste(gene, family, sep = "_"),
           gene = gene, family = family)
}

all_inst <- list()
for (i in seq_len(nrow(TARGETS))) {
  t <- TARGETS[i, ]; reg <- region_string(t)
  message("== ", t$gene, " (", reg, ")")

  # Family 1: blood cis-eQTL (higher expression ~ agonism)
  eq_id <- EXPOSURE_IDS$eqtl(t$ensg)
  eq <- tryCatch(associations(reg, eq_id), error = function(e) NULL)
  all_inst[[paste(t$gene, "eqtl")]] <- clump_and_format(eq, eq_id, t$gene, "eqtl")

  # Family 2-3: biomarker-anchored cis variants (lower BMI / HbA1c ~ agonism)
  for (fam in c("bmi", "hba1c")) {
    id <- EXPOSURE_IDS[[fam]]
    a  <- tryCatch(associations(reg, id), error = function(e) NULL)
    all_inst[[paste(t$gene, fam)]] <- clump_and_format(a, id, t$gene, fam, flip = TRUE)
  }
}
inst <- bind_rows(all_inst) %>%
  mutate(F = (beta.exposure / se.exposure)^2) %>%
  filter(F > F_MIN)
fwrite(inst, file.path(DIR_OUT, "instruments.csv"))
print(inst %>% count(exposure, name = "n_snps"))

# Positive controls: every family must LOWER T2D risk (and BMI for eQTL)
pc <- list()
for (nm in names(POS_CONTROLS)) {
  out <- extract_outcome_data(unique(inst$SNP), POS_CONTROLS[[nm]])
  h <- harmonise_data(inst, out)
  r <- mr(h, method_list = c("mr_ivw", "mr_wald_ratio"))
  pc[[nm]] <- r %>% mutate(control = nm)
}
pc <- bind_rows(pc)
fwrite(pc, file.path(DIR_OUT, "positive_controls.csv"))

pass <- pc %>% filter(control == "T2D") %>%
  group_by(exposure) %>% summarise(pass = all(b < 0 & pval < 0.05))
fwrite(pass, file.path(DIR_OUT, "positive_control_pass.csv"))
message("Families failing the T2D positive control are dropped in step 3:")
print(pass)
