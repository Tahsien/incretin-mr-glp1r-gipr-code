# Step 4: colocalisation of blood eQTL (exposure) and each outcome in each cis region.
# Output: results/coloc.csv
suppressPackageStartupMessages({
  library(coloc); library(ieugwasr); library(data.table); library(dplyr)
})
source("config.R")

N_EQTLGEN <- 31684          # VERIFY: eQTLGen phase 1 sample size
counts_f  <- file.path(DIR_OUT, "outcome_counts.csv")
counts    <- if (file.exists(counts_f)) fread(counts_f) else data.table()

res <- list()
for (i in seq_len(nrow(TARGETS))) {
  t <- TARGETS[i, ]
  reg <- sprintf("%d:%d-%d", t$chr, t$start - CIS_WINDOW, t$end + CIS_WINDOW)
  ex <- associations(reg, EXPOSURE_IDS$eqtl(t$ensg)) %>%
    filter(!is.na(se), se > 0) %>% distinct(rsid, .keep_all = TRUE)

  for (k in seq_len(nrow(OUTCOMES))) {
    o <- OUTCOMES[k, ]
    f <- file.path(DIR_DATA, sprintf("finngen_%s_cis.tsv.gz", o$finngen))
    if (!file.exists(f) || !"finngen" %in% names(counts)) next
    cc <- as.data.frame(counts)[counts$finngen == o$finngen, , drop = FALSE]
    if (!nrow(cc)) next
    cc <- cc[1, ]
    out <- fread(f)[, SNP := sub(",.*", "", rsids)][sebeta > 0]
    out <- out[!duplicated(SNP)]
    setnames(out, "beta", "beta_out")

    m <- inner_join(ex, out, by = c("rsid" = "SNP"))
    if (nrow(m) < 50) { message("too few shared SNPs: ", t$gene, " / ", o$outcome); next }
    # align exposure allele to outcome alt allele
    same <- m$ea == m$alt & m$nea == m$ref
    flip <- m$ea == m$ref & m$nea == m$alt
    ok <- which(same | flip); m <- m[ok, ]; flip <- flip[ok]
    m$beta[flip] <- -m$beta[flip]
    maf <- pmin(m$af_alt, 1 - m$af_alt)    # FinnGen MAF used for both traits
    keep <- which(maf > 0.01); m <- m[keep, ]; maf <- maf[keep]

    d1 <- list(beta = m$beta, varbeta = m$se^2, snp = m$rsid, type = "quant",
               N = N_EQTLGEN, MAF = maf)
    d2 <- list(beta = m$beta_out, varbeta = m$sebeta^2, snp = m$rsid,
               type = "cc", s = cc$ncase / (cc$ncase + cc$ncontrol), MAF = maf)
    r <- coloc.abf(d1, d2, p12 = 1e-5)
    res[[paste(t$gene, o$finngen)]] <- data.frame(
      gene = t$gene, outcome = o$outcome, nsnps = r$summary["nsnps"],
      PP.H3 = r$summary["PP.H3.abf"], PP.H4 = r$summary["PP.H4.abf"])
  }
}
res <- bind_rows(res)
fwrite(res, file.path(DIR_OUT, "coloc.csv"))
message("Colocalisation done. PP.H4 > ", COLOC_H4, " in ",
        sum(res$PP.H4 > COLOC_H4), " of ", nrow(res), " tests.")
