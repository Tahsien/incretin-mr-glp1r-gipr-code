# R recheck of A (fixed-effect meta), B (Wald ratios via MendelianRandomization::mr_ivw on single variants)
# and coloc.abf with the coloc package (BMI vs gallstones, GIPR region, within cohort).
.libPaths("/root/Rlib"); suppressPackageStartupMessages({library(coloc); library(data.table); library(MendelianRandomization)})
rd <- "/home/claude/incretin_mr/results_confirmatory"
a <- fread(file.path(rd, "A_replication.csv"))
fe <- function(b, s) { ok <- !is.na(b) & !is.na(s); w <- 1/s[ok]^2; bb <- sum(w*b[ok])/sum(w); c(bb, sqrt(1/sum(w))) }
a[, c("R_b_all","R_se_all") := as.list(fe(c(b_fg13,b_ukb,b_mvp), c(se_fg13,se_ukb,se_mvp))), by = .(gene, code)]
cat("A: max |R - Python| meta logOR:", max(abs(a$R_b_all - a$b_all), na.rm=TRUE), " SE:", max(abs(a$R_se_all - a$se_all), na.rm=TRUE), "\n")
# coloc.abf
rg <- function(code) { d <- fread(cmd = sprintf("zcat /root/mrdata/meta/regions/%s.tsv.gz", code)); setnames(d, "#CHR", "CHR"); d[CHR == 19 & POS >= 45168221 & POS <= 46183722][!duplicated(SNP)] }
bmi <- rg("BMI"); gal <- rg("K11_CHOLELITH")
run <- function(lab, bcol, gcol, sdy, Nb, Ng, sg) {
  m <- merge(bmi[, .(SNP, b1 = as.numeric(get(paste0(bcol,"_beta"))), s1 = as.numeric(get(paste0(bcol,"_sebeta"))), maf = as.numeric(get(paste0(bcol,"_af_alt"))))],
             gal[, .(SNP, b2 = as.numeric(get(paste0(gcol,"_beta"))), s2 = as.numeric(get(paste0(gcol,"_sebeta"))))], by = "SNP")
  m <- m[complete.cases(m) & s1 > 0 & s2 > 0]
  d1 <- list(beta = m$b1/sdy, varbeta = (m$s1/sdy)^2, type = "quant", sdY = 1, snp = m$SNP)
  d2 <- list(beta = m$b2, varbeta = m$s2^2, type = "cc", s = sg, snp = m$SNP)
  r <- sapply(c(1e-5, 5e-6, 5e-5), function(p12) coloc.abf(d1, d2, p12 = p12)$summary)
  data.table(pair = lab, p12 = c(1e-5, 5e-6, 5e-5), nsnps = r[1, ], PP.H3 = r[5, ], PP.H4 = r[6, ])
}
co <- rbind(run("UKB: BMI vs cholelithiasis", "UKBB", "ukbb", 4.62, 419316, NA, 0.09),
            run("FinnGen R12: BMI vs cholelithiasis", "FINNGEN", "fg", 5.21, 362327, NA, 0.10))
fwrite(co, file.path(rd, "R_D_coloc_abf.csv")); print(co)
