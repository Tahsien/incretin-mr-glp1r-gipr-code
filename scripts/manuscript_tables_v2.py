import pandas as pd,numpy as np,math,json
O='confirmatory'; R='confirmatory'
ac=pd.read_csv(f'{O}/R1_active_comparator.csv'); m=pd.read_csv(f'{O}/R3_mdor_rep.csv'); g2=pd.read_csv(f'{R}/G2_faers_triangulation.csv')
names={'H7_OPTNERVNAS':'NAION proxy (H47.0)','H7_OPTNERVE':'Optic nerve disorders','DM_RETINOPATHY':'Diabetic retinopathy','K11_ACUTPANC':'Acute pancreatitis','K11_CHOLELITH':'Cholelithiasis','K11_CHOLECYST':'Cholecystitis','K11_ILEUS':'Ileus or obstruction','K11_PARALIL':'Paralytic ileus','K11_FUNCDYSP':'Functional dyspepsia','J10_PNEUMONISOLLIQ':'Aspiration pneumonitis','F5_PANIC':'Panic disorder','F5_ALLANXIOUS':'Anxiety disorders','F5_DEPRESSIO':'Depression','VWXY20_SUICI_OTHER_INTENTI_SELF_H':'Suicide or self-harm','ST19_FRACT_FEMUR':'Femur fracture','OSTEOPOROSIS_FRACTURE_FG':'Osteoporotic fracture','L12_ALOPECAREATA':'Alopecia areata','N14_ACUTERENFAIL':'Acute kidney injury','C3_THYROID_GLAND_WIDE':'Thyroid cancer','C3_THYROID_MEDULLARY_WIDE':'Medullary thyroid cancer'}
cases={'H7_OPTNERVNAS':739,'H7_OPTNERVE':15860,'DM_RETINOPATHY':15353,'K11_ACUTPANC':19085,'K11_CHOLELITH':95973,'K11_CHOLECYST':18458,'K11_ILEUS':28123,'K11_PARALIL':1515,'K11_FUNCDYSP':12936,'J10_PNEUMONISOLLIQ':7870,'F5_PANIC':7203,'F5_ALLANXIOUS':38032,'F5_DEPRESSIO':98043,'VWXY20_SUICI_OTHER_INTENTI_SELF_H':11838,'ST19_FRACT_FEMUR':19303,'OSTEOPOROSIS_FRACTURE_FG':2971,'L12_ALOPECAREATA':2350,'N14_ACUTERENFAIL':71183,'C3_THYROID_GLAND_WIDE':3003,'C3_THYROID_MEDULLARY_WIDE':74}
mech={'H7_OPTNERVNAS':'R?','H7_OPTNERVE':'R','DM_RETINOPATHY':'A','K11_ACUTPANC':'R','K11_CHOLELITH':'W','K11_CHOLECYST':'W','K11_ILEUS':'A','K11_PARALIL':'A','K11_FUNCDYSP':'A','J10_PNEUMONISOLLIQ':'A','F5_PANIC':'R','F5_ALLANXIOUS':'R','F5_DEPRESSIO':'R','VWXY20_SUICI_OTHER_INTENTI_SELF_H':'R','ST19_FRACT_FEMUR':'W','OSTEOPOROSIS_FRACTURE_FG':'W','L12_ALOPECAREATA':'W','N14_ACUTERENFAIL':'A','C3_THYROID_GLAND_WIDE':'R','C3_THYROID_MEDULLARY_WIDE':'R'}
glp_grade={'K11_ACUTPANC':'S','N14_ACUTERENFAIL':'S\\textsuperscript{p}'}
gip_grade={'K11_CHOLELITH':'P\\textsuperscript{c}'}
def f(x,d=2): return f'{x:.{d}f}'
def ci(o,l,u,d=2): return f'{f(o,d)} ({f(l,d)}--{f(u,d)})'
def ror(r,l,u):
    s=ci(r,l,u,1) if r>=10 else ci(r,l,u,2)
    return f'\\textbf{{{s}}}' if l>1 else s
L=[]
for code,nm in names.items():
    a=ac[ac.code==code].iloc[0]; G=m[(m.gene=='GLP1R')&(m.code==code)].iloc[0]; P=m[(m.gene=='GIPR')&(m.code==code)].iloc[0]
    md=G.MDOR_drug; mds='$>$20' if md>20 else f(md,1)
    gg=glp_grade.get(code,'I' if G.MDOR_allele>1.5 else 'N')
    pg=gip_grade.get(code,'I' if P.MDOR_allele>1.5 else 'N')
    cs=f'{cases[code]:,}'.replace(',','\\,')+('\\textsuperscript{\\dag}' if cases[code]<500 else '')
    L.append(f"{nm} & {cs} & {ror(a.ROR_all,a.ROR_all_l,a.ROR_all_u)} & {ror(a.ROR_ac,a.ROR_ac_l,a.ROR_ac_u)} & {ci(G.or_all,G.lci_all,G.uci_all)} & {f(G.MDOR_allele)} / {mds} & {gg} & {ci(P.or_all,P.lci_all,P.uci_all,3)} & {pg} & {mech[code]}\\\\")
open(f'{O}/tab_evidence_rows.tex','w').write('\n'.join(L))
# S: active comparator
L=[]
for code,nm in names.items():
    a=ac[ac.code==code].iloc[0]
    L.append(f"{nm} & {int(a.a_class):,} & {int(a.c_comp):,} & {ror(a.ROR_all,a.ROR_all_l,a.ROR_all_u)} & {ror(a.ROR_ac,a.ROR_ac_l,a.ROR_ac_u)}\\\\".replace(',','\\,'))
open(f'{O}/tab_ac_rows.tex','w').write('\n'.join(L))
# S: drug-scaled MDOR and replication-only
L=[]
for gene in ['GLP1R','GIPR']:
  for code,nm in [('T2D','Type 2 diabetes (control)'),('E4_OBESITY','Obesity (control)')]+list(names.items()):
    G=m[(m.gene==gene)&(m.code==code)].iloc[0]
    rep=ci(G.or_rep,G.lci_rep,G.uci_rep,3) if not np.isnan(G.or_rep) else '--'
    prep='--' if np.isnan(G.p_rep) else (f'{G.p_rep:.2g}' if G.p_rep>=0.001 else '$<$0.001')
    mdv=G.MDOR_drug if gene=='GLP1R' else math.exp(2.80*G.se_all/0.03482)
    md='$>$20' if mdv>20 else f(mdv,2)
    L.append(f"{gene} & {nm} & {ci(G.or_all,G.lci_all,G.uci_all,3)} & {f(G.MDOR_allele)} & {md} & {rep} & {prep}\\\\")
open(f'{O}/tab_rep_rows.tex','w').write('\n'.join(L))
# S: cis IVW per cohort with Q
P=pd.read_csv(f'{R}/F2_per_cohort.csv'); nm2=dict(names); nm2.update({'T2D':'Type 2 diabetes (control)','E4_OBESITY':'Obesity (control)','G6_SLEEPAPNO':'Sleep apnoea'})
def pf(p): return f'{p:.2g}' if p>=0.001 else '$<$0.001'
L=[]
for _,x in P.iterrows():
    L.append(f"{x.gene} & {x.exposure.replace('_',' ')} & {nm2[x.outcome]} & {x.cohort} & {int(x.nsnp)} & {ci(x.OR,x.lci,x.uci)} & {pf(x.p)} & {pf(x.Q_p)} & {'--' if pd.isna(x.egger_int_p) else pf(x.egger_int_p)}\\\\")
open(f'{O}/tab_q_rows.tex','w').write('\n'.join(L))
print(open(f'{O}/tab_evidence_rows.tex').read())
