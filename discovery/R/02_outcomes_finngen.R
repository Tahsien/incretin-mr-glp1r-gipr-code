# Step: download FinnGen summary statistics and keep only the SNPs we need.
# FinnGen files are 0.5-1 GB each; this keeps cis regions only (small).
# Output: data/finngen_<code>_cis.tsv.gz, results/outcome_counts.csv
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(ieugwasr) })
source("config.R")
options(timeout = max(3600, getOption("timeout")))   # default 60 s aborts 0.5-1 GB downloads

# VERIFY this URL pattern for the release you use (FinnGen "access results" page).
fg_url <- function(code) sprintf(
  "https://storage.googleapis.com/finngen-public-data-%s/summary_stats/finngen_%s_%s.gz",
  tolower(FINNGEN_RELEASE), FINNGEN_RELEASE, code)
manifest_url <- sprintf(
  "https://storage.googleapis.com/finngen-public-data-%s/summary_stats/%s_manifest.tsv",
  tolower(FINNGEN_RELEASE), FINNGEN_RELEASE)   # VERIFY

# rsIDs in both cis windows (from the eQTL dataset) — used for MR and coloc
cis_snps <- unique(unlist(lapply(seq_len(nrow(TARGETS)), function(i) {
  t <- TARGETS[i, ]
  reg <- sprintf("%d:%d-%d", t$chr, t$start - CIS_WINDOW, t$end + CIS_WINDOW)
  associations(reg, EXPOSURE_IDS$eqtl(t$ensg))$rsid
})))
# BMI / HbA1c instruments need not be in the eQTL SNP set: keep them too
inst_f <- file.path(DIR_OUT, "instruments.csv")
if (file.exists(inst_f)) cis_snps <- unique(c(cis_snps, fread(inst_f)$SNP))
message(length(cis_snps), " cis SNPs to keep")

# Case / control counts
man <- tryCatch(fread(manifest_url), error = function(e) NULL)
counts <- list()

for (code in OUTCOMES$finngen) {
  out_file <- file.path(DIR_DATA, sprintf("finngen_%s_cis.tsv.gz", code))
  # record counts before any skip, so a re-run does not drop already-downloaded outcomes
  if (!is.null(man)) {
    m <- man[phenocode == code]
    if (nrow(m)) counts[[code]] <- data.frame(finngen = code,
                                              ncase = m$num_cases[1], ncontrol = m$num_controls[1])
  }
  if (file.exists(out_file)) { message("have ", code); next }
  tmp <- tempfile(fileext = ".gz")
  ok <- tryCatch({ download.file(fg_url(code), tmp, mode = "wb", quiet = TRUE); TRUE },
                 error = function(e) FALSE)
  if (!ok) { warning("Could not download ", code, " - check the endpoint code"); next }
  d <- fread(tmp, select = c("#chrom", "pos", "ref", "alt", "rsids",
                             "pval", "beta", "sebeta", "af_alt"))
  setnames(d, "#chrom", "chrom")
  d <- d[sub(",.*", "", rsids) %in% cis_snps]   # multi-ID rsids: match first, as 03/04 do
  fwrite(d, out_file, sep = "\t")
  unlink(tmp)
  message("saved ", code, ": ", nrow(d), " SNPs")
}
counts <- bind_rows(counts)
if (nrow(counts)) {
  fwrite(counts, file.path(DIR_OUT, "outcome_counts.csv"))
  low <- counts %>% filter(ncase < 100)
  if (nrow(low)) warning("Fewer than 100 cases (drop or treat as exploratory): ",
                         paste(low$finngen, collapse = ", "))
} else {
  message("Manifest not read: enter case/control counts by hand in ",
          file.path(DIR_OUT, "outcome_counts.csv"))
}
