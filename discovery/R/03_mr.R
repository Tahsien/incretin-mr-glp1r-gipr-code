# Step 3 + 5 + 6: main MR, sensitivity analyses, GLP1R vs GIPR contrast, FDR.
# Output: results/mr_main.csv, mr_sensitivity.csv, mr_contrast.csv
suppressPackageStartupMessages({
  library(TwoSampleMR); library(MendelianRandomization); library(ieugwasr)
  library(data.table); library(dplyr)
})
source("config.R")

# force alleles to character: fread reads an all-"T" column as logical TRUE
inst <- fread(file.path(DIR_OUT, "instruments.csv"),
              colClasses = list(character = c("effect_allele.exposure", "other_allele.exposure")))
pass <- fread(file.path(DIR_OUT, "positive_control_pass.csv"))
inst <- inst %>% filter(exposure %in% pass$exposure[pass$pass %in% TRUE]) %>% as.data.frame()
message("Families kept after positive controls: ",
        paste(unique(inst$exposure), collapse = ", "))

read_outcome <- function(code, label) {
  f <- file.path(DIR_DATA, sprintf("finngen_%s_cis.tsv.gz", code))
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  # rsids can hold several IDs separated by commas: keep the first
  d[, SNP := sub(",.*", "", rsids)]
  format_data(as.data.frame(d), type = "outcome", snp_col = "SNP",
              beta_col = "beta", se_col = "sebeta", effect_allele_col = "alt",
              other_allele_col = "ref", eaf_col = "af_alt", pval_col = "pval") %>%
    mutate(outcome = label, id.outcome = code)
}

# LD-aware IVW: accounts for correlation among cis variants
ivw_correlated <- function(h) {
  if (nrow(h) < 3) return(NULL)
  ld <- tryCatch(ld_matrix(h$SNP, with_alleles = TRUE), error = function(e) NULL)
  if (is.null(ld)) return(NULL)
  # rownames are rsid_A1_A2 and r refers to A1: align signs to the harmonised effect allele
  p <- do.call(rbind, strsplit(rownames(ld), "_"))
  h <- h[match(p[, 1], h$SNP), ]
  s <- ifelse(p[, 2] == h$effect_allele.exposure & p[, 3] == h$other_allele.exposure, 1,
       ifelse(p[, 2] == h$other_allele.exposure & p[, 3] == h$effect_allele.exposure, -1, NA))
  ok <- !is.na(s)
  if (sum(ok) < 3) return(NULL)
  ld <- ld[ok, ok, drop = FALSE] * outer(s[ok], s[ok]); h <- h[ok, ]
  inp <- MendelianRandomization::mr_input(bx = h$beta.exposure, bxse = h$se.exposure,
                  by = h$beta.outcome,  byse = h$se.outcome, correlation = unname(ld))
  r <- MendelianRandomization::mr_ivw(inp, correl = TRUE)
  data.frame(method = "IVW (LD-corrected)", b = r@Estimate, se = r@StdError,
             pval = r@Pvalue, nsnp = nrow(h))
}

main <- list(); sens <- list()
for (k in seq_len(nrow(OUTCOMES))) {
  o <- OUTCOMES[k, ]
  out <- read_outcome(o$finngen, o$outcome)
  if (is.null(out)) { message("skip ", o$outcome, " (no file)"); next }
  h <- harmonise_data(inst, out, action = 2) %>% filter(mr_keep)
  if (!nrow(h)) next

  for (ex in unique(h$exposure)) {
    hx <- h %>% filter(exposure == ex)
    meth <- if (nrow(hx) == 1) "mr_wald_ratio" else
      c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    r <- mr(hx, method_list = meth) %>% mutate(domain = o$domain)
    lc <- ivw_correlated(hx)
    if (!is.null(lc)) r <- bind_rows(r, lc %>% mutate(
      id.exposure = ex, id.outcome = o$finngen, exposure = ex,
      outcome = o$outcome, domain = o$domain))
    main[[paste(ex, o$finngen)]] <- r

    if (nrow(hx) >= 3) {
      het <- mr_heterogeneity(hx); ple <- mr_pleiotropy_test(hx)
      sens[[paste(ex, o$finngen)]] <- data.frame(
        exposure = ex, outcome = o$outcome,
        Q_pval = het$Q_pval[het$method == "Inverse variance weighted"][1],
        egger_intercept = ple$egger_intercept, egger_int_p = ple$pval)
    }
  }
}
main <- bind_rows(main) %>%
  mutate(gene = sub("_.*", "", exposure), family = sub(".*_", "", exposure),
         or = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))

# FDR over the primary estimate of every outcome x family
primary <- main %>%
  filter(method %in% c("Inverse variance weighted", "IVW (LD-corrected)", "Wald ratio")) %>%
  mutate(pref = match(method, c("IVW (LD-corrected)", "Inverse variance weighted",
                                "Wald ratio"))) %>%
  group_by(exposure, outcome) %>% arrange(pref, .by_group = TRUE) %>%
  slice(1) %>% ungroup() %>% select(-pref)
primary$fdr <- p.adjust(primary$pval, method = "BH")

fwrite(main,    file.path(DIR_OUT, "mr_all_methods.csv"))
fwrite(primary, file.path(DIR_OUT, "mr_main.csv"))
fwrite(bind_rows(sens), file.path(DIR_OUT, "mr_sensitivity.csv"))

# GLP1R vs GIPR contrast within each family and outcome (z-test of difference)
contrast <- primary %>%
  select(family, outcome, gene, b, se) %>%
  tidyr::pivot_wider(names_from = gene, values_from = c(b, se)) %>%
  filter(!is.na(b_GLP1R), !is.na(b_GIPR)) %>%
  mutate(diff = b_GLP1R - b_GIPR,
         se_diff = sqrt(se_GLP1R^2 + se_GIPR^2),
         p_diff = 2 * pnorm(-abs(diff / se_diff)))
fwrite(contrast, file.path(DIR_OUT, "mr_contrast.csv"))
message("MR done: ", nrow(primary), " primary estimates.")
