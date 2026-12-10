# =====================================================================
# Incretin drug-target MR — analysis actually run on 7 Nov 2026
# Exposure : eQTLGen blood cis-eQTLs for GLP1R and GIPR (2019-12-11 release)
# Outcomes : FinnGen R13 summary statistics (GRCh38)
# LD panel : gnomAD HGDP+1KG phased haplotypes, 1000 Genomes EUR samples
# =====================================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(MendelianRandomization)
  library(coloc); library(ggplot2)
})
set.seed(20261107)
D   <- "/home/claude/mrdata"
OUT <- "/home/claude/incretin_mr/results"; FIG <- "/home/claude/incretin_mr/figures"
dir.create(OUT, FALSE, TRUE); dir.create(FIG, FALSE, TRUE)
BCF <- "/home/claude/mamba/envs/mr/bin/bcftools"

P_INST <- 5e-8; CLUMP_R2 <- 0.1; F_MIN <- 10

# ---- outcomes ---------------------------------------------------------
man <- fread(file.path(D, "finngen/manifest13.tsv"))
ends <- fread(file.path(D, "finngen/endpoints.txt"), header = FALSE)$V1
labels <- c(
  T2D = "Type 2 diabetes (positive control)", E4_OBESITY = "Obesity (positive control)",
  G6_SLEEPAPNO = "Sleep apnoea (NAION risk factor)",
  H7_OPTNERVNAS = "Optic nerve disorder NEC (H47.0; NAION proxy)",
  H7_OPTNERVE = "Optic nerve and visual pathway disorders",
  DM_RETINOPATHY = "Diabetic retinopathy",
  K11_ACUTPANC = "Acute pancreatitis", K11_CHOLELITH = "Cholelithiasis",
  K11_CHOLECYST = "Cholecystitis", K11_ILEUS = "Ileus and intestinal obstruction",
  K11_PARALIL = "Paralytic ileus", K11_FUNCDYSP = "Functional dyspepsia",
  J10_PNEUMONISOLLIQ = "Aspiration pneumonitis (solids/liquids)",
  F5_PANIC = "Panic disorder", F5_ALLANXIOUS = "Anxiety disorders",
  F5_DEPRESSIO = "Depression", VWXY20_SUICI_OTHER_INTENTI_SELF_H = "Suicide or intentional self-harm",
  ST19_FRACT_FEMUR = "Femur fracture", OSTEOPOROSIS_FRACTURE_FG = "Osteoporotic fracture",
  L12_ALOPECAREATA = "Alopecia areata", N14_ACUTERENFAIL = "Acute kidney injury",
  C3_THYROID_GLAND_WIDE = "Thyroid cancer", C3_THYROID_MEDULLARY_WIDE = "Medullary thyroid cancer")
domain <- c(T2D = "Control", E4_OBESITY = "Control", G6_SLEEPAPNO = "Eye",
  H7_OPTNERVNAS = "Eye", H7_OPTNERVE = "Eye", DM_RETINOPATHY = "Eye",
  K11_ACUTPANC = "Pancreas/biliary", K11_CHOLELITH = "Pancreas/biliary", K11_CHOLECYST = "Pancreas/biliary",
  K11_ILEUS = "GI motility", K11_PARALIL = "GI motility", K11_FUNCDYSP = "GI motility",
  J10_PNEUMONISOLLIQ = "Aspiration", F5_PANIC = "Psychiatric", F5_ALLANXIOUS = "Psychiatric",
  F5_DEPRESSIO = "Psychiatric", VWXY20_SUICI_OTHER_INTENTI_SELF_H = "Psychiatric",
  ST19_FRACT_FEMUR = "Musculoskeletal", OSTEOPOROSIS_FRACTURE_FG = "Musculoskeletal",
  L12_ALOPECAREATA = "Hair/skin", N14_ACUTERENFAIL = "Kidney",
  C3_THYROID_GLAND_WIDE = "Thyroid", C3_THYROID_MEDULLARY_WIDE = "Thyroid")
controls <- c("T2D", "E4_OBESITY")

read_fg <- function(code) {
  d <- fread(file.path(D, "finngen/regions", paste0(code, ".tsv")))
  setnames(d, "#chrom", "chrom")
  d[, SNP := sub(",.*", "", rsids)]
  d <- d[SNP != "" & sebeta > 0 & !is.na(beta)]
  d[!duplicated(SNP)]
}

# ---- exposure: eQTLGen z -> beta/se ------------------------------------
eq <- fread(file.path(D, "eqtlgen/cis_glp1r_gipr.tsv"))
af <- fread(file.path(D, "eqtlgen/af_chr6_19.tsv"))
eq <- merge(eq, af[, .(SNP, AlleleA, AlleleB, AlleleB_all)], by = "SNP")
eq <- eq[(AssessedAllele == AlleleA & OtherAllele == AlleleB) |
         (AssessedAllele == AlleleB & OtherAllele == AlleleA)]
eq[, eaf := ifelse(AssessedAllele == AlleleB, AlleleB_all, 1 - AlleleB_all)]
eq <- eq[eaf > 0.01 & eaf < 0.99]
eq[, denom := sqrt(2 * eaf * (1 - eaf) * (NrSamples + Zscore^2))]
eq[, `:=`(bx = Zscore / denom, sx = 1 / denom)]   # per-allele effect in SD of expression

# map to GRCh38 positions via FinnGen (same rsID)
ref38 <- read_fg("T2D")[, .(SNP, chrom, pos38 = pos, ref, alt, af_fg = af_alt)]
eq <- merge(eq, ref38, by = "SNP")
eq <- eq[(AssessedAllele == alt & OtherAllele == ref) | (AssessedAllele == ref & OtherAllele == alt)]
# palindromic SNPs with MAF > 0.42 cannot be aligned safely
pal <- (eq$AssessedAllele %in% c("A","T") & eq$OtherAllele %in% c("A","T")) |
       (eq$AssessedAllele %in% c("C","G") & eq$OtherAllele %in% c("C","G"))
eq <- eq[!(pal & pmin(eaf, 1 - eaf) > 0.42)]
fwrite(eq, file.path(OUT, "eqtl_harmonised_all.csv"))

# ---- LD from 1000G EUR haplotypes ----------------------------------------
ld_matrix_signed <- function(e) {
  chr <- unique(e$chrom)
  pos <- tempfile(); fwrite(data.table(paste0("chr", chr), e$pos38), pos, sep = "\t", col.names = FALSE)
  cmd <- sprintf("%s query -R %s -f '%%POS\\t%%REF\\t%%ALT[\\t%%GT]\\n' %s/ld/reg_chr%s.bcf 2>/dev/null",
                 BCF, pos, D, chr)
  g <- fread(cmd = cmd, header = FALSE, colClasses = "character")
  key <- paste(g$V1, g$V2, g$V3)
  dos <- as.matrix(g[, -(1:3)])
  dos <- apply(dos, 2, function(x) as.integer(substr(x,1,1) == "1") + as.integer(substr(x,3,3) == "1"))
  if (is.null(dim(dos))) dos <- matrix(dos, nrow = 1)
  rownames(dos) <- key
  ek <- paste(e$pos38, e$ref, e$alt)
  keep <- ek %in% key & !duplicated(ek)
  e <- e[keep]; ek <- ek[keep]
  m <- dos[ek, , drop = FALSE]
  ok <- apply(m, 1, var) > 0
  e <- e[ok]; m <- m[ok, , drop = FALSE]
  r <- if (nrow(m) > 1) cor(t(m)) else matrix(1)
  s <- ifelse(e$AssessedAllele == e$alt, 1, -1)       # orient to eQTL assessed allele
  r <- r * outer(s, s); dimnames(r) <- list(e$SNP, e$SNP)
  list(e = e, r = r)
}

clump <- function(e, r) {
  e <- e[order(Pvalue)]; kept <- character()
  for (s in e$SNP) if (!length(kept) || all(r[s, kept]^2 < CLUMP_R2)) kept <- c(kept, s)
  kept
}

inst <- list(); ldl <- list()
for (g in c("GLP1R", "GIPR")) {
  e <- eq[GeneSymbol == g & Pvalue < P_INST]
  e[, F := (bx / sx)^2]; e <- e[F > F_MIN]
  L <- ld_matrix_signed(e)
  k <- clump(L$e, L$r)
  inst[[g]] <- L$e[SNP %in% k]; ldl[[g]] <- L$r[k, k, drop = FALSE]
  message(g, ": ", nrow(e), " significant cis-eQTLs, ", nrow(L$e), " in LD panel, ",
          length(k), " after clumping r2<", CLUMP_R2)
}
instruments <- rbindlist(inst, idcol = "gene")
fwrite(instruments[, .(gene, SNP, chr = SNPChr, pos37 = SNPPos, pos38, effect_allele = AssessedAllele,
                       other_allele = OtherAllele, eaf, z = Zscore, bx, sx, F, Pvalue, N = NrSamples)],
       file.path(OUT, "instruments.csv"))

# ---- MR for each gene x outcome ------------------------------------------
harm <- function(I, o) {
  m <- merge(I[, .(SNP, ea = AssessedAllele, oa = OtherAllele, bx, sx)],
             o[, .(SNP, ref, alt, beta, sebeta)], by = "SNP")
  m[, by := ifelse(ea == alt, beta, ifelse(ea == ref, -beta, NA_real_))]
  m[!is.na(by), .(SNP, bx, sx, by, sy = sebeta)]
}
res <- list(); loo <- list()
for (code in ends) {
  o <- read_fg(code)
  for (g in names(inst)) {
    h <- harm(inst[[g]], o); if (!nrow(h)) next
    R <- ldl[[g]][h$SNP, h$SNP, drop = FALSE]
    base <- data.table(gene = g, code = code, outcome = labels[code], domain = domain[code], nsnp = nrow(h))
    if (nrow(h) == 1) {
      b <- h$by / h$bx; se <- h$sy / abs(h$bx)
      res[[paste(g, code, "w")]] <- cbind(base, method = "Wald ratio", b = b, se = se, p = 2 * pnorm(-abs(b / se)))
      next
    }
    i1 <- mr_input(bx = h$bx, bxse = h$sx, by = h$by, byse = h$sy, snps = h$SNP)
    i2 <- mr_input(bx = h$bx, bxse = h$sx, by = h$by, byse = h$sy, snps = h$SNP, correlation = R)
    add <- function(nm, est, se, p) res[[paste(g, code, nm)]] <<-
      cbind(base, method = nm, b = est, se = se, p = p)
    r <- mr_ivw(i2, correl = TRUE); add("IVW (LD-corrected)", r@Estimate, r@StdError, r@Pvalue)
    r <- mr_ivw(i1);                add("IVW", r@Estimate, r@StdError, r@Pvalue)
    if (nrow(h) >= 3) {
      r <- mr_median(i1, weighting = "weighted", iterations = 2000)
      add("Weighted median", r@Estimate, r@StdError, r@Pvalue)
      r <- mr_egger(i2, correl = TRUE)
      add("MR-Egger (LD-corrected)", r@Estimate, r@StdError.Est, r@Pvalue.Est)
      add("Egger intercept", r@Intercept, r@StdError.Int, r@Pvalue.Int)
      q <- r@Heter.Stat; add("Cochran Q p (Egger)", q[1], NA, q[2])
      for (s in h$SNP) {   # leave-one-out IVW
        hh <- h[SNP != s]
        rr <- mr_ivw(mr_input(bx = hh$bx, bxse = hh$sx, by = hh$by, byse = hh$sy,
                              correlation = ldl[[g]][hh$SNP, hh$SNP, drop = FALSE]), correl = TRUE)
        loo[[paste(g, code, s)]] <- data.table(gene = g, code = code, dropped = s,
                                               b = rr@Estimate, se = rr@StdError, p = rr@Pvalue)
      }
    }
  }
}
allres <- rbindlist(res)
fwrite(allres, file.path(OUT, "mr_all_methods.csv")); fwrite(rbindlist(loo), file.path(OUT, "mr_leave_one_out.csv"))

primary <- allres[method %in% c("IVW (LD-corrected)", "Wald ratio")]
primary[, `:=`(or = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))]
primary[, fdr := NA_real_]
primary[!code %in% controls, fdr := p.adjust(p, "BH")]
fwrite(primary, file.path(OUT, "mr_main.csv"))

# GLP1R vs GIPR contrast
ct <- dcast(primary, code + outcome ~ gene, value.var = c("b", "se"))
if (all(c("b_GLP1R", "b_GIPR") %in% names(ct))) {
  ct[, `:=`(diff = b_GLP1R - b_GIPR, se_diff = sqrt(se_GLP1R^2 + se_GIPR^2))]
  ct[, p_diff := 2 * pnorm(-abs(diff / se_diff))]
  fwrite(ct, file.path(OUT, "mr_contrast_glp1r_vs_gipr.csv"))
}

# ---- colocalisation ------------------------------------------------------
cres <- list()
for (g in c("GLP1R", "GIPR")) {
  e <- eq[GeneSymbol == g]
  for (code in ends) {
    o <- read_fg(code)
    m <- merge(e[, .(SNP, ea = AssessedAllele, bx, sx, eaf, N = NrSamples)],
               o[, .(SNP, ref, alt, beta, sebeta)], by = "SNP")
    m[, by := ifelse(ea == alt, beta, -beta)]
    m <- m[!duplicated(SNP)]
    mm <- man[phenocode == code]
    s <- mm$num_cases / (mm$num_cases + mm$num_controls)
    r <- suppressWarnings(coloc.abf(
      list(beta = m$bx, varbeta = m$sx^2, snp = m$SNP, type = "quant", N = max(m$N), MAF = pmin(m$eaf, 1 - m$eaf)),
      list(beta = m$by, varbeta = m$sebeta^2, snp = m$SNP, type = "cc", s = s, MAF = pmin(m$eaf, 1 - m$eaf)),
      p12 = 1e-5))
    top <- r$results$snp[which.max(r$results$SNP.PP.H4)]
    cres[[paste(g, code)]] <- data.table(gene = g, code = code, outcome = labels[code],
      nsnps = r$summary[["nsnps"]], PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]],
      PP.H2 = r$summary[["PP.H2.abf"]], PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]],
      top_snp_H4 = top)
  }
}
coloc_res <- rbindlist(cres); fwrite(coloc_res, file.path(OUT, "coloc.csv"))

# ---- evidence grade --------------------------------------------------------
wm <- allres[method == "Weighted median", .(gene, code, wm_b = b, wm_p = p)]
eg <- allres[method == "Egger intercept", .(gene, code, egger_int_p = p)]
grade <- primary %>% left_join(coloc_res[, .(gene, code, PP.H4, PP.H3)], by = c("gene", "code")) %>%
  left_join(wm, by = c("gene", "code")) %>% left_join(eg, by = c("gene", "code")) %>%
  mutate(wm_agrees = !is.na(wm_b) & sign(wm_b) == sign(b),
         grade = case_when(
           code %in% controls ~ "Positive control",
           fdr < 0.05 & PP.H4 > 0.8 & (is.na(egger_int_p) | egger_int_p > 0.05) ~ "Robust",
           fdr < 0.05 & (PP.H4 > 0.5 | wm_agrees) ~ "Probable",
           p < 0.05 ~ "Suggestive",
           TRUE ~ "No evidence")) %>% as.data.table()
fwrite(grade, file.path(OUT, "evidence_grades.csv"))

# ---- figure ----------------------------------------------------------------
pd <- grade[!code %in% controls]
pd[, outcome := factor(outcome, levels = rev(unique(pd[order(domain, outcome)]$outcome)))]
p <- ggplot(pd, aes(x = or, y = outcome)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0, colour = "grey30") +
  geom_point(aes(shape = grade, fill = grade), size = 2.4) +
  scale_shape_manual(values = c(Robust = 23, Probable = 22, Suggestive = 21, `No evidence` = 21)) +
  scale_fill_manual(values = c(Robust = "#b2182b", Probable = "#ef8a62", Suggestive = "#fddbc7", `No evidence` = "white")) +
  scale_x_log10() + facet_grid(domain ~ gene, scales = "free_y", space = "free_y") +
  labs(x = "Odds ratio per 1-SD higher genetically proxied blood expression (95% CI, log scale)",
       y = NULL, shape = "Evidence", fill = "Evidence") +
  theme_bw(base_size = 9) + theme(strip.text.y = element_text(angle = 0), legend.position = "bottom")
ggsave(file.path(FIG, "fig2_forest.png"), p, width = 9, height = 9, dpi = 300)
ggsave(file.path(FIG, "fig2_forest.pdf"), p, width = 9, height = 9)
message("DONE")
print(grade[, .(gene, outcome, nsnp, or = round(or, 3), lci = round(lci, 3), uci = round(uci, 3),
                p = signif(p, 3), fdr = signif(fdr, 3), PP.H4 = round(PP.H4, 3), grade)])
