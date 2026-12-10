"""Revision 1: build Supplementary Tables S16-S24 (LaTeX) from the result files. Output: manuscript/supp_r1_tables.tex"""
import pandas as pd, numpy as np, json
R = 'revision1/results'; out = []
def ci(o, l, u, d=2): return f"{o:.{d}f} ({l:.{d}f}--{u:.{d}f})"
def lt(cap, lab, cols, head, rows, note):
    s = [r"\clearpage", r"\begin{longtable}{" + cols + "}", r"\caption{" + cap + r"}\label{" + lab + r"}\\", r"\toprule", head + r"\\", r"\midrule", r"\endfirsthead",
         r"\toprule", head + r"\\", r"\midrule", r"\endhead", r"\bottomrule", r"\endfoot"]
    s += [" & ".join(map(str, r)) + r"\\" for r in rows]; s += [r"\end{longtable}", r"{\footnotesize " + note + "}"]
    return "\n".join(s)
# ---------- S16 eQTL controls ----------
mr = pd.read_csv('discovery/results/mr_main.csv'); co = pd.read_csv('discovery/results/coloc.csv'); ins = pd.read_csv('discovery/results/instruments.csv')
rows = []
for g in ['GLP1R', 'GIPR']:
    i = ins[ins.gene == g]
    for c, lab in [('T2D', 'Type 2 diabetes'), ('E4_OBESITY', 'Obesity')]:
        m = mr[(mr.gene == g) & (mr.code == c)].iloc[0]; k = co[(co.gene == g) & (co.code == c)].iloc[0]
        rows.append([f"\\textit{{{g}}}", f"{len(i)} ({', '.join(i.SNP)})", f"{i.F.min():.0f}--{i.F.max():.0f}" if len(i) > 1 else f"{i.F.iloc[0]:.0f}", lab, m.method,
                     ci(m['or'], m.lci, m.uci), f"{m.p:.2g}", f"{k['PP.H3']:.4f}", f"{k['PP.H4']:.1e}"])
gt = pd.read_csv('confirmatory/GTEx_lookup.csv')
note = ("eQTLGen whole-blood cis-eQTLs ($p<5\\times10^{-8}$, clumped), oriented to higher expression (the agonist direction); outcome estimates from FinnGen R13. "
        "Registered positive-control rule: the instrument must lower type 2 diabetes risk ($\\beta<0$, $p<0.05$); the same rule is used in other drug-target studies (Lu et al., Int J Med Sci 2026). "
        "The \\textit{GLP1R} expression instrument failed the rule. For type 2 diabetes, eQTL and outcome signals had distinct causal variants for both genes (PP.H3 $\\geq 0.9998$); for obesity PP.H3 was 0.54 (\\textit{GLP1R}) and $>0.9999$ (\\textit{GIPR}). "
        "Tissue consistency (GTEx v8 significant pairs): \\textit{GLP1R} is an eGene in pancreas (102 significant variants) and stomach (60); among variants also associated with type 2 diabetes at $p<10^{-5}$, "
        f"{gt.pct_among_T2D_p_lt_1e5.iloc[0]:.0f}\\% (pancreas, {gt.n_T2D_p_lt_1e5.iloc[0]}) and {gt.pct_among_T2D_p_lt_1e5.iloc[1]:.0f}\\% (stomach, {gt.n_T2D_p_lt_1e5.iloc[1]}) carried higher expression on the diabetes-lowering allele, "
        "so the blood instrument, not \\textit{GLP1R} expression in general, was inconsistent. \\textit{GIPR} was not an eGene in pancreas, stomach or hypothalamus. LD-corrected IVW used the 1000 Genomes European LD reference (ieugwasr ld\\_matrix).")
out.append(lt("Blood expression (eQTL) instruments considered in discovery and their positive controls", "tab:s16", "p{1.2cm}p{5.0cm}cp{2.2cm}p{2.6cm}ccc c",
              r"Gene & Variants & $F$ & Control & Method & OR (95\% CI) & $p$ & PP.H3 & PP.H4", rows, note))
# ---------- S17 overlap ----------
rows = [["Primary per-allele (all genes)", "None (per-allele outcome associations only)", "FinnGen R13; UK Biobank; MVP EUR/AFR/HIS", "None; each cohort analysed separately and meta-analysed"],
        ["Rescaled MDOR (\\textit{GLP1R})", "Combined T2D estimate (FinnGen, UK Biobank, MVP)", "Same cohorts", "Full overlap; used for power description only, no causal estimate"],
        ["Scaled cis MR, original (\\textit{GLP1R})", "MVP EUR (selection and weights)", "FinnGen R12; UK Biobank", "None"],
        ["Scaled cis MR, original (\\textit{GIPR})", "UK Biobank BMI; FinnGen R12 BMI", "FinnGen R12, MVP EUR (UKB weights); UK Biobank (FinnGen weights)", "None"],
        ["Scaled cis MR, split-sample (\\textit{GLP1R})", "Selection MVP EUR; weights UK Biobank / FinnGen R12", "FinnGen R12 / UK Biobank respectively", "None among selection, weight and outcome samples"],
        ["Scaled cis MR, split-sample (\\textit{GIPR})", "Selection UK Biobank / FinnGen; weights FinnGen / UK Biobank", "MVP EUR", "None"],
        ["BMI mediation", "Genome-wide BMI: UK Biobank; FinnGen R12", "Gallstones: FinnGen R12, MVP EUR; UK Biobank", "None (three cross-cohort pairs)"],
        ["coloc.abf, SuSiE, coloc-SuSiE", "UK Biobank BMI", "UK Biobank cholelithiasis", "Same sample (does not bias colocalisation); LD from external 673 genomes"],
        ["Conditional analysis (rs1800437 | rs12976390)", "--", "FinnGen R13; UK Biobank; MVP EUR", "LD from external 673 genomes"],
        ["Multi-ancestry replication", "--", "MVP AFR; MVP HIS", "None; HARE groups are mutually exclusive"]]
note = ("FinnGen (Finnish biobanks), UK Biobank and MVP (US veterans) recruit from different populations and share no participants. FinnGen R12 and R13 overlap almost completely and were never used as exposure and outcome in the same pair. "
        "UK Biobank and MVP estimates are the per-cohort columns of the FinnGen R12 cross-biobank meta-analysis, not the meta-analysed estimate. Bias from overlap in two-sample MR is proportional to the overlapping fraction (Burgess et al., Genet Epidemiol 2016).")
out.append(lt("Sample sources and overlap for each exposure--outcome pairing", "tab:s17", "p{4.2cm}p{5.2cm}p{5.4cm}p{6.6cm}", r"Analysis & Exposure sample & Outcome sample & Overlap", rows, note))
# ---------- S18 RWA ----------
rwa = [("NAION proxy (H47.0)", "R?", "Proposed mechanisms include GLP1R-mediated effects on optic nerve head perfusion and rapid glycaemic change; no mechanism established. Regulators accept a very rare association (EMA PRAC, June 2025)."),
("Optic nerve disorders", "R", "Broader optic nerve endpoint; same rationale as NAION."),
("Diabetic retinopathy", "A", "Early worsening linked to rapid HbA1c lowering (SUSTAIN-6), not to receptor activity per se."),
("Acute pancreatitis", "R", "GLP1R expressed in pancreatic acinar and duct cells; receptor-mediated mechanism proposed in label warnings."),
("Cholelithiasis", "W", "Risk tracks rapid weight loss; also proposed effects on gallbladder motility."),
("Cholecystitis", "W", "As for cholelithiasis."),
("Ileus or obstruction", "A", "Delayed gastric emptying and intestinal transit, dose-dependent and greatest at initiation and escalation."),
("Paralytic ileus", "A", "As for ileus."),
("Functional dyspepsia", "A", "Gastrointestinal intolerance at initiation and escalation."),
("Aspiration pneumonitis", "A", "Retained gastric contents during anaesthesia; acute pharmacology."),
("Panic disorder", "R", "Central GLP1R signalling proposed for psychiatric effects."),
("Anxiety disorders", "R", "As for panic disorder."),
("Depression", "R", "As for panic disorder."),
("Suicide or self-harm", "R", "As for panic disorder; reviewed by EMA and FDA."),
("Femur fracture", "W", "Weight loss and loss of bone and lean mass."),
("Osteoporotic fracture", "W", "As for femur fracture."),
("Alopecia", "W", "Telogen effluvium after rapid weight loss."),
("Acute kidney injury", "A", "Volume depletion from vomiting and diarrhoea; acute and dose-dependent."),
("Thyroid cancer", "R", "C-cell GLP1R activation in rodents; label boxed warning for medullary thyroid cancer."),
("Medullary thyroid cancer", "R", "As for thyroid cancer.")]
note = ("R, receptor-mediated: a lifelong difference in receptor activity could in principle reproduce the effect. W, weight-loss mediated: the proposed mechanism runs through rapid or large weight loss, which the primary \\textit{GLP1R} allele does not model (it slightly raises obesity risk). "
        "A, acute or dose-dependent pharmacology: the proposed mechanism depends on supraphysiological exposure, initiation or rapid glycaemic change, which a germline variant cannot model. R?, receptor-mediated but uncertain. "
        "Classes were assigned by the author before triangulation from drug labels, regulatory assessments and the trial literature cited in the main text; several outcomes may involve more than one mechanism, and the class records the dominant proposed mechanism only.")
out.append(lt("Mechanism class assigned to each outcome and its basis", "tab:s18", "p{4.0cm}cp{17.0cm}", r"Outcome & Class & Basis", [list(x) for x in rwa], note))
# ---------- S19 separate comparators ----------
d = pd.read_csv(f'{R}/R4_faers_separate_comparators.csv')
def f(r):
    v = ci(r.ROR, r.lci, r.uci) if r.ROR < 10 else ci(r.ROR, r.lci, r.uci, 1)
    return ("\\textbf{" + v + "}") if r.signal else v
rows = []
for st, lab in [('all', 'All reports'), ('t2d', 'Type 2 diabetes indication')]:
    rows.append([f"\\multicolumn{{7}}{{l}}{{\\textit{{{lab}}}}}", "", "", "", "", "", ""][:1] + [])
    rows[-1] = [f"\\multicolumn{{8}}{{l}}{{\\textit{{{lab}}}}}"]
    for code, g in d[d.stratum == st].groupby('code', sort=False):
        x = {r.comparator: r for r in g.itertuples()}
        rows.append([g.outcome.iloc[0], f"{x['all'].a:,}".replace(',', '\\,'), f(x['all']), f"{x['dpp4'].b:,}".replace(',', '\\,'), f(x['dpp4']), f"{x['sglt2'].b:,}".replace(',', '\\,'), f(x['sglt2']), ""])
rows = [r[:-1] if len(r) == 8 else r for r in rows]
rows = [[r[0].replace('multicolumn{8}', 'multicolumn{7}')] if len(r) == 1 else r for r in rows]
note = ("openFDA \\texttt{drug/event}, reports received to 8 November 2026, queried 9--11 December 2026. Class: GLP-1RA brand or generic names (any drug role); $n=525\\,001$ (all reports) and 92\\,113 (type 2 diabetes indication). "
        "DPP-4i: reports naming a DPP-4 inhibitor and neither an SGLT2 inhibitor nor a GLP-1RA ($n=120\\,722$; 22\\,306). SGLT2i: reports naming an SGLT2 inhibitor and neither a DPP-4 inhibitor nor a GLP-1RA ($n=138\\,624$; 21\\,563). "
        "Fixed-dose DPP-4i/SGLT2i combinations are therefore excluded from both. All drugs: all non-class reports ($n=20\\,529\\,158$; 158\\,949). Type 2 diabetes indication: \\texttt{drugindication} ``Type 2 diabetes mellitus'' or ``Diabetes mellitus non-insulin-dependent'' on any drug. "
        "Haldane correction 0.5 in all cells. Bold, lower 95\\% confidence limit above one. The paralytic ileus definition listed Gastroparesis, which returns no reports (only Diabetic gastroparesis exists); estimates are identical for Ileus paralytic alone.")
out.append(lt("openFDA disproportionality for the GLP-1RA class against all drugs and separately against DPP-4 and SGLT2 inhibitors, in all reports and in reports with a type 2 diabetes indication", "tab:s19",
              "p{4.0cm}rcrcrc", r"Outcome & \makecell{Class\\reports} & ROR vs all drugs & \makecell{DPP-4i\\reports} & ROR vs DPP-4i & \makecell{SGLT2i\\reports} & ROR vs SGLT2i", rows, note))
# ---------- S20 signal lists ----------
c = pd.read_csv(f'{R}/R8_signal_classification.csv')
lab = {'all': 'All other drugs', 'dpp4': 'DPP-4 inhibitors', 'sglt2': 'SGLT2 inhibitors'}
rows = [[lab[r.comparator], 'All reports' if r.stratum == 'all' else 'T2D indication', r.n_signals, r.signals.replace('NAION proxy', 'NAION proxy (R?)')] for r in c.itertuples()]
out.append(lt("FAERS signals for the GLP-1RA class by comparator and report stratum", "tab:s20", "p{3.2cm}p{2.6cm}cp{14.5cm}", r"Comparator & Stratum & $n$ & Outcomes with a signal", rows,
              "Signal: lower 95\\% confidence limit of the ROR above one. Mechanism classes are given in Supplementary Table~\\ref{tab:s18}. No signal was matched by a \\textit{GLP1R} genetic association graded probable."))
# ---------- S21 split-sample ----------
m = pd.read_csv(f'{R}/R5_cis_mr_split_meta.csv')
nm = {'T2D': 'Type 2 diabetes (control)', 'E4_OBESITY': 'Obesity (control)', 'G6_SLEEPAPNO': 'Sleep apnoea (control)', 'F5_DEPRESSIO': 'Depression', 'H7_OPTNERVE': 'Optic nerve disorders',
      'J10_PNEUMONISOLLIQ': 'Aspiration pneumonitis', 'K11_ACUTPANC': 'Acute pancreatitis', 'K11_CHOLECYST': 'Cholecystitis', 'K11_CHOLELITH': 'Cholelithiasis', 'K11_ILEUS': 'Ileus or obstruction',
      'L12_ALOPECAREATA': 'Alopecia areata', 'N14_ACUTERENFAIL': 'Acute kidney injury', 'OSTEOPOROSIS_FRACTURE_FG': 'Osteoporotic fracture', 'ST19_FRACT_FEMUR': 'Femur fracture'}
rows = []
for g in ['GLP1R', 'GIPR']:
    o = m[(m.gene == g) & (m.scheme == 'original')].set_index('outcome'); sp = m[(m.gene == g) & (m.scheme == 'split-sample')].set_index('outcome')
    for k in nm:
        if k not in o.index and k not in sp.index: continue
        a = o.loc[k] if k in o.index else None; b = sp.loc[k] if k in sp.index else None
        fa = ci(a.OR, a.lci, a.uci) + (f"; {a.q:.2g}" if a is not None and not np.isnan(a.q) else "") if a is not None else "--"
        fb = ci(b.OR, b.lci, b.uci) + (f"; {b.q:.2g}" if b is not None and not np.isnan(b.q) else "") if b is not None else "--"
        rows.append([f"\\textit{{{g}}}", nm[k], fa, fb])
w = pd.read_csv(f'{R}/R5_cis_mr_split_weights.csv'); ws = w[w.scheme == 'split-sample']
note = ("IVW (multiplicative random effects), fixed-effect combined across outcome cohorts; OR (95\\% CI); FDR $q$ across safety outcomes. \\textit{GLP1R}: OR per unit lower log-odds of type 2 diabetes. "
        "Original: four variants selected and weighted in MVP EUR, outcomes FinnGen R12 (three variants available) and UK Biobank. Split-sample: selected in MVP EUR, weighted by UK Biobank type 2 diabetes estimates for FinnGen outcomes and by FinnGen estimates for UK Biobank outcomes "
        f"(per-variant weight $F$ {ws[ws.gene=='GLP1R'].F.min():.1f}--{ws[ws.gene=='GLP1R'].F.max():.0f}). With unbiased weights the type 2 diabetes control should be $\\exp(-1)=0.37$. "
        "\\textit{GIPR}: OR per SD lower BMI. Original: weights from the selection cohort (UK Biobank or FinnGen), outcomes in non-overlapping cohorts. Split-sample: selected in UK Biobank and weighted in FinnGen, or selected in FinnGen and weighted in UK Biobank, outcomes MVP EUR "
        f"(weight $F$ {ws[ws.gene=='GIPR'].F.min():.0f}--{ws[ws.gene=='GIPR'].F.max():.0f}).")
out.append(lt("Scaled cis-instrument MR: original (selection and weights from the same cohort) and split-sample designs", "tab:s21", "p{1.4cm}p{4.6cm}p{5.6cm}p{5.6cm}",
              r"Gene & Outcome & Original, OR (95\% CI); $q$ & Split-sample, OR (95\% CI); $q$", rows, note))
# ---------- S22 GIPR region ----------
abf = pd.read_csv(f'{R}/R6_coloc_abf_dense.csv'); cs = pd.read_csv(f'{R}/R6_coloc_susie_dense.csv'); sets = pd.read_csv(f'{R}/R6_susie_cs_dense.csv')
c7 = pd.read_csv(f'{R}/R7_gipr_ld_conditional.csv'); cat = pd.read_csv(f'{R}/R11_gipr_region_catalog_ld.csv'); dg = pd.read_csv(f'{R}/R6_susie_diagnostic_dense.csv')
rows = [["\\multicolumn{5}{l}{\\textit{A. Colocalisation, UK Biobank BMI vs cholelithiasis (3\\,140 variants)}}"]]
for r in abf.itertuples(): rows.append(["coloc.abf (single signal)", "BMI vs gallstones", f"{r.p12:.0e}", f"{r[5]:.5f}", f"{r[6]:.1e}"])
lead = {'19:45678134:G:C': 'rs1800437 BMI set', '19:45245104:G:C': 'rs73036519 BMI set'}
for r in cs.itertuples(): rows.append([f"coloc-SuSiE ({r.analysis})", f"{lead[r.hit1]} vs rs12976390 gallstone set", f"{r.p12:.0e}", f"{r[9]:.3f}", f"{r[10]:.1e}"])
rows.append(["\\multicolumn{5}{l}{\\textit{B. SuSiE 95\\% credible sets (all variants; identical after removing outliers)}}"])
for r in sets[sets.analysis == 'all variants'].itertuples():
    rows.append([f"{r.trait} {r.cs}", f"{r.size} variants, {r.start_bp/1e6:.3f}--{r.end_bp/1e6:.3f} Mb; lead {r.lead_rsid} (PIP {r.lead_pip:.2f})", "", f"purity {r.purity:.3f}", "rs1800437 in set" if r.contains_rs1800437 else "--"])
rows.append(["\\multicolumn{5}{l}{\\textit{C. rs1800437 and gallstones conditional on rs12976390 ($r=0.043$; $r^2=0.002$); OR per C allele}}"])
for r in c7[c7.trait == 'Cholelithiasis'].itertuples():
    coh = {'fg': 'FinnGen R13', 'ukbb': 'UK Biobank', 'MVP_EUR': 'MVP EUR'}[r.cohort]
    se = r.rs1800437_se; om = np.exp(r.rs1800437_beta)
    rows.append([coh, f"Unconditional {ci(om, np.exp(r.rs1800437_beta-1.96*se), np.exp(r.rs1800437_beta+1.96*se), 3)}; $z={r.z_marg:.2f}$", "", f"Conditional {ci(r.OR_cond, r.lci_cond, r.uci_cond, 3)}", f"$z={r.z_cond:.2f}$"])
rows.append(["\\multicolumn{5}{l}{\\textit{D. GWAS Catalog gallstone and cholecystitis variants in the window (accessed 11 December 2026)}}"])
for r in cat.itertuples():
    rows.append([f"{r.rsid} ({r.pos/1e6:.3f} Mb)", f"\\textit{{{r.gene}}}; {r.catalog_trait}; PMID {r.pmid}", "", f"$r^2$ with rs1800437 {r.r2_with_rs1800437:.3f}", f"$r^2$ with rs12976390 {r.r2_with_rs12976390:.3f}"])
note = ("Dense window: rs1800437 $\\pm$500 kb (45.18--46.18 Mb, GRCh38), all biallelic variants with minor allele frequency $\\geq$1\\% in UK Biobank, no $p$-value filter; LD from 673 non-Finnish European genomes (gnomAD v3.1.2 HGDP+1KG). "
        f"SuSiE $L=10$; LD--$z$ consistency $s={dg.s.iloc[0]:.3f}$ (BMI, {dg.n_outliers.iloc[0]} kriging outliers) and {dg.s.iloc[1]:.3f} (cholelithiasis, {dg.n_outliers.iloc[1]}). rs1800437 PIP: 0.229 for BMI and 0.008 for cholelithiasis. "
        "Conditional estimates: $\\hat\\beta_{1|2}=\\hat\\beta_1-r\\hat\\beta_2\\mathrm{SE}_1/\\mathrm{SE}_2$, $\\mathrm{SE}_{1|2}=\\mathrm{SE}_1\\sqrt{1-r^2}$. "
        "SuSiE assigned no credible set to the weaker gallstone signals at \\textit{GIPR} (rs10423928) or \\textit{FBXO46}; the registered rule treats PP.H3 as evidence that the dominant signals differ, not that rs1800437 is unassociated.")
out.append(lt("GIPR region: colocalisation at three priors, fine-mapping, conditional analysis and GWAS Catalog loci", "tab:s22", "p{4.0cm}p{7.8cm}cp{4.4cm}p{3.6cm}",
              r"Analysis & Signal or estimate & $p_{12}$ & PP.H3 or estimate & PP.H4 or note", rows, note))
# ---------- S23 NAION cut-offs ----------
n = pd.read_csv(f'{R}/R12_naion_cutoffs.csv')
rows = [[r.cutoff, 'Before' if r.period == 'pre' else 'From', f"{r.a:,}".replace(',', '\\,'), f"{r.n_class:,}".replace(',', '\\,'), f"{r.event_all:,}".replace(',', '\\,'), f"{r.N:,}".replace(',', '\\,'), ci(r.ROR, r.lci, r.uci)] for r in n.itertuples()]
out.append(lt("NAION reporting for the GLP-1RA class before and after alternative cut-off dates", "tab:s23", "p{6.2cm}lrrrrc",
              r"Cut-off & Period & \makecell{Class NAION\\reports} & \makecell{Class\\reports} & \makecell{All NAION\\reports} & \makecell{All\\reports} & ROR (95\% CI)", rows,
              "Split by FDA receipt date; reports to 8 November 2026, queried 11 December 2026. Hathaway et al. (JAMA Ophthalmol 2024;142:732--739) was published online on 3 July 2024; the European Medicines Agency PRAC conclusion that NAION is a very rare side effect of semaglutide was announced on 6 June 2025. The 1 July 2024 counts differ from Supplementary Table~\\ref{tab:naion} by one all-drug NAION report because of database updates between query dates."))
# ---------- S24 mediation sensitivity ----------
a = pd.read_csv('confirmatory/C_bmi_mediation.csv'); b = pd.read_csv(f'{R}/R10_mediation_w5000000/C_bmi_mediation.csv')
rows = []
for lab, d0 in [('1 Mb (main)', a), ('5 Mb, MHC removed', b)]:
    for r in d0.itertuples():
        if r.pair.startswith('Pooled'):
            rows.append([lab, r.pair, "--", "--", "--", ci(r.direct_or, r.direct_lci, r.direct_uci, 3)])
        else:
            rows.append([lab, r.pair, int(r.nsnp), ci(r.or_bmi_per_sd, r.or_bmi_lci, r.or_bmi_uci), f"{100*r.prop_mediated:.0f}\\% ({100*r.prop_lci:.0f} to {100*r.prop_uci:.0f})", ci(r.direct_or, r.direct_lci, r.direct_uci, 3)])
out.append(lt("BMI mediation of the GIPR--cholelithiasis association by clumping window", "tab:s24", "p{2.8cm}p{5.4cm}rccc",
              r"Clumping & Pairing & Instruments & \makecell{Gallstone OR per\\SD higher BMI} & \makecell{Proportion\\mediated (95\% CI)} & \makecell{BMI-adjusted OR\\for rs1800437}", rows,
              "Genome-wide BMI instruments ($p<5\\times10^{-8}$) clumped by distance only, keeping the most significant variant per window; the \\textit{GIPR} region ($\\pm$1 Mb) excluded. No genome-wide LD panel was available, so no $r^2$ threshold was applied. The MVP pairing is uninformative because rs1800437 is not associated with gallstones in MVP. Registered criterion for BMI mediation: more than 80\\% mediated and BMI-adjusted estimate including one."))
open('manuscript/supp_r1_tables.tex', 'w').write("\n\n".join(out) + "\n")
print('ok', len(out))
