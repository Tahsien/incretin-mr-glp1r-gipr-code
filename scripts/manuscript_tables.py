"""Generate LaTeX tables for the manuscript (Table 1, Table 2) and supplement (S1-S8) from result CSVs."""
import pandas as pd, numpy as np, json
RES="/home/claude/incretin_mr/results_confirmatory"; OUT="/home/claude/manuscript/tables"
SCR="/tmp/claude-0/-home-claude/810e44b0-3da0-5912-9194-b24db3fca9ea/scratchpad"
a=pd.read_csv(f"{RES}/A_replication.csv"); g=pd.read_csv(f"{RES}/G2_faers_triangulation.csv"); m=pd.read_csv(f"{RES}/MDOR.csv")
h=pd.read_csv(f"{RES}/H_multiancestry.csv"); f2=pd.read_csv(f"{RES}/F2_meta.csv")
def f(x,d=2): return "--" if pd.isna(x) else f"{x:.{d}f}"
def oc(o,l,u,d=2): return "--" if pd.isna(o) else f"{o:.{d}f} ({l:.{d}f}--{u:.{d}f})"
def p(x):
    if pd.isna(x): return "--"
    if x<1e-3:
        e=int(np.floor(np.log10(x))); mant=x/10**e; return f"${mant:.1f}\\times10^{{{e}}}$"
    return f"{x:.2f}" if x>=0.01 else f"{x:.3f}"
lab={"Optic nerve disorder NEC (H47.0; NAION proxy)":"NAION proxy (H47.0)","Aspiration pneumonitis (solids/liquids)":"Aspiration pneumonitis",
     "Optic nerve and visual pathway disorders":"Optic nerve disorders","Suicide or intentional self-harm":"Suicide or self-harm",
     "Ileus and intestinal obstruction":"Ileus or obstruction","Type 2 diabetes (positive control)":"Type 2 diabetes (control)","Obesity (positive control)":"Obesity (control)",
     "Sleep apnoea (NAION risk factor)":"Sleep apnoea"}
L=lambda s: lab.get(s,s)
order=list(g.code)
# ---------------- Table 1 ----------------
t1=r"""\begin{table*}[!t]
\centering\small
\caption{Data sources, roles and instrument allele frequencies}
\label{tab:sources}
\begin{threeparttable}
\begin{tabularx}{\textwidth}{@{}p{2.5cm} p{2.3cm} p{2.9cm} r X c c@{}}
\toprule
Cohort & Role & Ancestry & Max. $N$\tnote{a} & Outcomes available & \makecell{GLP1R A\\frequency} & \makecell{GIPR C\\frequency}\\
\midrule
FinnGen R13 & Discovery & Finnish & 500\,026 & All 20 safety outcomes and both controls & 0.014\tnote{b} & 0.258\tnote{b}\\
UK Biobank & Replication & European & 420\,531 & 11 safety outcomes, controls and BMI & 0.016 & 0.193\\
MVP & Replication & European & 458\,006 & 9 safety outcomes and controls & 0.016 & 0.207\\
MVP & Multi-ancestry & African & 121\,417 & 9 safety outcomes and controls & 0.003 & 0.115\\
MVP & Multi-ancestry & Hispanic & 50\,640 & 6 safety outcomes and controls & 0.010 & 0.136\\
\midrule
openFDA (FAERS) & Triangulation & -- & 21\,054\,159\tnote{c} & 20 outcomes (MedDRA preferred terms) & -- & --\\
gnomAD HGDP+1KG & LD reference & Non-Finnish European & 673\tnote{d} & GIPR region (713 variants) & -- & --\\
\bottomrule
\end{tabularx}
\begin{tablenotes}\footnotesize
\item Abbreviations: FAERS, FDA Adverse Event Reporting System; LD, linkage disequilibrium; MVP, Million Veteran Program.
\item[a] Largest case plus control count across analysed endpoints. Case and control counts for each outcome are in Supplementary Table~S2.
\item[b] FinnGen R12 frequency. UK Biobank and MVP results were taken from the per-cohort columns of the FinnGen R12 cross-biobank meta-analysis.
\item[c] Adverse event reports to 8 November 2026. \item[d] Genomes.
\end{tablenotes}
\end{threeparttable}
\end{table*}
"""
t1s=t1.replace("\\begin{table*}[!t]","\\begin{table}[!h]").replace("\\end{table*}","\\end{table}\n\\clearpage").replace("\\label{tab:sources}","\\label{tab:s0}")
open(f"{OUT}/supp_sources.tex","w").write(t1s)
# ---------------- Table 2 ----------------
grade={("GLP1R","K11_ACUTPANC"):"S",("GLP1R","N14_ACUTERENFAIL"):"S\\textsuperscript{p}",("GIPR","K11_CHOLELITH"):"P\\textsuperscript{c}"}
aa=a.set_index(["gene","code"]); mm=m.set_index(["gene","code"])
rows=[]
for _,r in g.iterrows():
    c=r.code; gl=aa.loc[("GLP1R",c)]; gi=aa.loc[("GIPR",c)]
    ror=oc(r.ROR_class,r.lci_class,r.uci_class,1 if r.ROR_class>=10 else 2)
    if r.signal_class: ror="\\textbf{"+ror+"}"
    rows.append(" & ".join([L(r.outcome), ror, oc(gl.or_all,gl.lci_all,gl.uci_all), f(mm.loc[("GLP1R",c)].MDOR_combined), grade.get(("GLP1R",c),"N"),
                             oc(gi.or_all,gi.lci_all,gi.uci_all,3), grade.get(("GIPR",c),"N")])+r"\\")
t2=r"""\begin{table*}[!t]
\centering\footnotesize
\caption{Integrated evidence for 20 pharmacovigilance outcomes: FAERS disproportionality, genetic estimates and registered evidence grades}
\label{tab:evidence}
\begin{threeparttable}
\begin{tabularx}{\textwidth}{@{}X c c c c c c@{}}
\toprule
 & \multicolumn{1}{c}{FAERS} & \multicolumn{3}{c}{GLP1R Ala316Thr (rs10305492)} & \multicolumn{2}{c}{GIPR Glu354Gln (rs1800437)}\\
\cmidrule(lr){2-2}\cmidrule(lr){3-5}\cmidrule(lr){6-7}
Outcome & \makecell{GLP-1RA class\\ROR (95\% CI)} & \makecell{OR per allele\\(95\% CI)} & MDOR & Grade & \makecell{OR per allele\\(95\% CI)} & Grade\\
\midrule
"""+"\n".join(rows)+r"""
\bottomrule
\end{tabularx}
\begin{tablenotes}\footnotesize
\item Genetic ORs are fixed-effect combined estimates (FinnGen R13, UK Biobank and MVP European ancestry where available) per drug-like allele. Bold RORs denote FAERS signals (lower 95\% confidence limit above one). MDOR, minimum detectable OR at 80\% power and $\alpha=0.05$.
\item Registered grades: N, no evidence; S, suggestive (UK Biobank $p<0.05$ without discovery $q<0.05$; absent in FinnGen and MVP); P, probable (discovery $q<0.05$ and replicated, partly BMI-mediated). \textsuperscript{p}Protective direction. \textsuperscript{c}Colocalisation shows a distinct gallstone locus (coloc-SuSiE PP.H3 = 0.99); not supported as a GIPR effect.
\item Abbreviations: CI, confidence interval; GLP-1RA, glucagon-like peptide-1 receptor agonist; MVP, Million Veteran Program; NAION, non-arteritic anterior ischaemic optic neuropathy; OR, odds ratio; ROR, reporting odds ratio.
\end{tablenotes}
\end{threeparttable}
\end{table*}
"""
open(f"{OUT}/table1.tex","w").write(t2)

# ================= Supplementary tables =================
S=[]
def longtab(cap,label,colspec,header,body,note=""):
    return (f"\\begin{{longtable}}{{{colspec}}}\n\\caption{{{cap}}}\\label{{{label}}}\\\\\n\\toprule\n{header}\\\\\n\\midrule\n\\endfirsthead\n"
            f"\\toprule\n{header}\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n"+"\n".join(body)+"\n\\end{longtable}\n"+(f"{{\\footnotesize {note}}}\n" if note else "")+"\\clearpage\n")
# S1 counts
cnt=pd.read_csv(f"{SCR}/table1_counts.csv").set_index("code")
dom=a.drop_duplicates("code").set_index("code").domain
def n(x): return "--" if pd.isna(x) else f"{int(x):,}".replace(",","\\,")
extra={"F5_DEPRESSIO":(36840,381949),"OSTEOPOROSIS_FRACTURE_FG":(163,328687)}
body=[]
for c in ["T2D","E4_OBESITY"]+order+["G6_SLEEPAPNO"]:
    r=cnt.loc[c]; uc,uu=(r.ukbb_n_cases,r.ukbb_n_controls) if not pd.isna(r.ukbb_n_cases) else extra.get(c,(np.nan,np.nan))
    body.append(f"{L(r.outcome)} & \\texttt{{{c.replace('_','\\_')}}} & {dom.get(c,'')} & {n(r.fg13_cases)} / {n(r.fg13_ctrl)} & {n(uc)} / {n(uu)} & {n(r.MVP_EUR_n_cases)} / {n(r.MVP_EUR_n_controls)} & {n(r.MVP_AFR_n_cases)} & {n(r.MVP_AMR_n_cases)}\\\\")
S.append(longtab("Outcome definitions (FinnGen endpoint codes) and case/control counts by cohort","tab:s1",r"p{3.6cm}p{6.4cm}p{2.6cm}rrrrr",
 r"Outcome & FinnGen endpoint & Domain & FinnGen R13 & UK Biobank & MVP EUR & \makecell{MVP AFR\\cases} & \makecell{MVP HIS\\cases}",body,
 "Counts are cases / controls. UK Biobank endpoints are harmonised to FinnGen definitions in the FinnGen R12 cross-biobank meta-analysis. Sleep apnoea was a pre-specified NAION risk-factor control. --, not available."))
# S2/S3 per cohort
for gene,lab_,tn in [("GLP1R","rs10305492 A (GLP1R Ala316Thr)","S2"),("GIPR","rs1800437 C (GIPR Glu354Gln)","S3")]:
    d=a[a.gene==gene].set_index("code"); body=[]
    for c in ["T2D","E4_OBESITY"]+order+["G6_SLEEPAPNO"]:
        r=d.loc[c]
        body.append(f"{L(r.outcome)} & {oc(r.or_fg13,r.lci_fg13,r.uci_fg13,3)} & {p(r.q_fg13)} & {oc(r.or_ukb,r.lci_ukb,r.uci_ukb,3)} & {p(r.p_ukb)} & {oc(r.or_mvp,r.lci_mvp,r.uci_mvp,3)} & {oc(r.or_all,r.lci_all,r.uci_all,3)} & {p(r.p_all)} & {f(100*r.i2_all,0) if not pd.isna(r.i2_all) else '--'}\\\\")
    S.append(longtab(f"{gene}: per-cohort and combined estimates per drug-like allele, {lab_}",f"tab:{tn.lower()}",r"p{3.4cm}cccccccc",
     r"Outcome & FinnGen R13 OR & $q$ & UKB OR & $p$ & MVP EUR OR & Combined OR & $p$ & $I^2$ (\%)",body,
     "ORs with 95\\% CIs. $q$, Benjamini--Hochberg across 40 primary tests (controls excluded)."))
# S4 multi-ancestry
body=[]
for gene in ["GLP1R","GIPR"]:
    d=h[h.gene==gene].set_index("code")
    for c in ["T2D","E4_OBESITY"]+order:
        r=d.loc[c]
        if pd.isna(r.b_AFR) and pd.isna(r.b_HIS): continue
        ea=lambda b,s: "--" if pd.isna(b) else oc(np.exp(b),np.exp(b-1.96*s),np.exp(b+1.96*s),3)
        body.append(f"{gene} & {L(r.outcome)} & {ea(r.b_AFR,r.se_AFR)} & {ea(r.b_HIS,r.se_HIS)} & {oc(r.or_nonEUR,r.lci_nonEUR,r.uci_nonEUR,3)} & {p(r.p_nonEUR)} & {oc(r.or_trans,r.lci_trans,r.uci_trans,3)}\\\\")
S.append(longtab("Multi-ancestry replication in MVP African and Hispanic ancestry","tab:s4",r"l p{3.6cm}ccccc",
 r"Gene & Outcome & AFR OR & HIS OR & Non-European OR & $p$ & Trans-ancestry OR",body,
 "Allele frequencies: GLP1R A 0.003 (AFR), 0.010 (HIS); GIPR C 0.115 (AFR), 0.136 (HIS). Trans-ancestry estimates combine all available cohorts and ancestries."))
# S5 F2
body=[]
for _,r in f2.iterrows():
    body.append(f"{r.gene} & {L(a.drop_duplicates('code').set_index('code').outcome.get(r.outcome,r.outcome))} & {r.cohorts} & {oc(r.OR,r.lci,r.uci)} & {p(r.p)} & {p(r.q)}\\\\")
S.append(longtab("Scaled cis-instrument MR (inverse-variance weighted), non-overlapping exposure and outcome cohorts","tab:s5",r"l p{4.5cm}p{5cm}ccc",
 r"Gene & Outcome & Outcome cohorts & OR (95\% CI) & $p$ & $q$",body,
 "GLP1R: 4 cis variants, exposure MVP EUR type 2 diabetes; OR per unit lower type 2 diabetes log-odds. GIPR: cis BMI variants (UK Biobank exposure for FinnGen and MVP outcomes; FinnGen exposure for UK Biobank outcomes); OR per SD lower BMI."))
# S6 instruments
ins=pd.read_csv(f"{RES}/F2_instruments.csv"); body=[]
for _,r in ins.iterrows():
    body.append(f"{r.gene} & {r.exposure.replace('_','\\_')} & {r.rsid} & {int(r.POS):,} & {r.bx:.4f} & {r.sx:.4f} & {p(r.p)} & {r.F:.0f}\\\\".replace(",","\\,",1) if False else
                f"{r.gene} & {r.exposure.replace('_','\\_')} & {r.rsid} & {int(r.POS)} & {r.bx:.4f} & {r.sx:.4f} & {p(r.p)} & {r.F:.0f}\\\\")
S.append(longtab("Secondary cis instruments (oriented to the exposure-lowering allele)","tab:s6",r"llllcccc",
 r"Gene & Exposure (cohort) & rsID & Position (GRCh38) & $\beta_X$ & SE & $p$ & $F$",body,
 "Clumped at $r^2<0.1$ using complete LD from 673 non-Finnish European genomes (gnomAD HGDP+1KG); $\\pm$100 kb of the gene. $\\beta_X$ in log-odds (type 2 diabetes) or SD units (BMI)."))
# S7 mediation + coloc
med=pd.read_csv(f"{RES}/R_C_bmi_mediation.csv"); cab=pd.read_csv(f"{RES}/R_D_coloc_abf.csv"); cs=pd.read_csv(f"{RES}/R_D_coloc_susie_1kg.csv")
open(f"{SCR}/s7_cols.txt","w").write(str(list(med.columns))+"\n"+str(list(cab.columns))+"\n"+med.head().to_string()+"\n"+cab.to_string())
body=[]
for _,r in cs[cs.hit1=="19:45678134:G:C"].iterrows():
    body.append(f"coloc-SuSiE ({r.analysis}) & rs1800437 BMI set vs gallstone set & {r.p12:g} & {r['PP.H3.abf']:.3f} & {r['PP.H4.abf']:.4f}\\\\")
for _,r in cs[cs.hit1!="19:45678134:G:C"].iterrows():
    body.append(f"coloc-SuSiE ({r.analysis}) & rs34759281 BMI set vs gallstone set & {r.p12:g} & {r['PP.H3.abf']:.3f} & {r['PP.H4.abf']:.4f}\\\\")
S.append(longtab("Colocalisation of BMI and cholelithiasis at the GIPR locus (UK Biobank, complete LD from 673 non-Finnish European genomes)","tab:s7",r"p{5.6cm}p{6.4cm}ccc",
 r"Analysis & Signal pair & $p_{12}$ & PP.H3 & PP.H4",body,
 "SuSiE credible sets: BMI L1, 5 variants including rs1800437 (purity 0.997); BMI L2, rs34759281 (PIP 0.96); cholelithiasis, 18 variants at 45.89 Mb, lead rs12976390 (purity 0.57), rs1800437 PIP 0.02. LD--$z$ consistency $s=0.013$ for both traits. coloc.abf (single-signal) PP.H3 $>0.999$ in UK Biobank and FinnGen at all priors. BMI mediation (two-step MR): 29\\% (95\\% CI 20--44\\%) and 18\\% (11--39\\%) mediated; pooled BMI-adjusted OR 0.971 (0.959--0.982)."))
# S8 FAERS
q=json.load(open(f"{RES}/faers_query_definitions.json"))
open(f"{SCR}/faers_q.txt","w").write(json.dumps(q,indent=1)[:4000])
body=[]
for _,r in g.iterrows():
    tz=oc(r.ROR_tirzepatide,r.lci_tirzepatide,r.uci_tirzepatide,2)
    body.append(f"{L(r.outcome)} & {int(r.faers_event_reports):,} & {int(r.a_class):,} & {oc(r.ROR_class,r.lci_class,r.uci_class)} & {int(r.a_tirzepatide) if not pd.isna(r.a_tirzepatide) else '--'} & {tz} & {r.triangulation}\\\\".replace(",","\\,"))
S.append(longtab("openFDA disproportionality estimates for the GLP-1RA class and tirzepatide, and triangulation category","tab:s8",r"p{3.2cm}rrcrcp{3.6cm}",
 r"Outcome & \makecell{All\\reports} & \makecell{Class\\reports} & Class ROR (95\% CI) & \makecell{TZP\\reports} & Tirzepatide ROR (95\% CI) & Triangulation",body,
 "openFDA drug/event endpoint, all reports to 8 November 2026 ($N=21\\,054\\,159$); GLP-1RA class $n=525\\,001$; tirzepatide $n=181\\,458$. Drugs identified by brand and generic product names. Preferred terms for each outcome are listed in the repository file \\texttt{data/faers/faers\\_query\\_definitions.json}. TZP, tirzepatide."))
open(f"{OUT}/supp_tables.tex","w").write("\n".join(S))
print("tables ok")
# S8b preferred terms
body=[]
for c in order:
    pts=q["E"].get(c,[])
    body.append(f"{L(a.drop_duplicates('code').set_index('code').outcome[c])} & {'; '.join(x.title() for x in pts)}\\\\")
open(f"{OUT}/supp_tables.tex","a").write(longtab("MedDRA preferred terms used to define each outcome in openFDA","tab:s8b",r"p{4.5cm}p{11cm}",r"Outcome & MedDRA preferred terms (exact match)",body,""))
print("pt ok")
