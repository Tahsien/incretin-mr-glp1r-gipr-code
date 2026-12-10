"""Revision 1: GLP-1RA class RORs against (i) all other reports, (ii) DPP-4i-only reports, (iii) SGLT2i-only reports,
each in all reports and in reports listing a type 2 diabetes indication. Haldane 0.5 correction when any cell is 0."""
import json, math, pandas as pd, sys
c=json.load(open('revision1/faers/counts_r1.json'))
names={'H7_OPTNERVNAS':'NAION proxy','H7_OPTNERVE':'Optic nerve disorders','DM_RETINOPATHY':'Diabetic retinopathy','K11_ACUTPANC':'Acute pancreatitis','K11_CHOLELITH':'Cholelithiasis','K11_CHOLECYST':'Cholecystitis','K11_ILEUS':'Ileus or obstruction','K11_PARALIL':'Paralytic ileus','K11_FUNCDYSP':'Functional dyspepsia','J10_PNEUMONISOLLIQ':'Aspiration pneumonitis','F5_PANIC':'Panic disorder','F5_ALLANXIOUS':'Anxiety disorders','F5_DEPRESSIO':'Depression','VWXY20_SUICI_OTHER_INTENTI_SELF_H':'Suicide or self-harm','ST19_FRACT_FEMUR':'Femur fracture','OSTEOPOROSIS_FRACTURE_FG':'Osteoporotic fracture','L12_ALOPECAREATA':'Alopecia','N14_ACUTERENFAIL':'Acute kidney injury','C3_THYROID_GLAND_WIDE':'Thyroid cancer','C3_THYROID_MEDULLARY_WIDE':'Medullary thyroid cancer'}
def ror(a,n1,b,n2):
    A,B,C,D=a,n1-a,b,n2-b
    if min(A,B,C,D)==0: A,B,C,D=A+.5,B+.5,C+.5,D+.5
    r=(A/B)/(C/D); se=math.sqrt(1/A+1/B+1/C+1/D)
    return r,r*math.exp(-1.96*se),r*math.exp(1.96*se)
rows=[]
for code,nm in names.items():
  for s in ['all','t2d']:
    a=c[f'{code}|class|{s}']; n1=c[f'N|class|{s}']
    for comp in ['all','dpp4','sglt2']:
        if comp=='all': b=c[f'{code}|all|{s}']-a; n2=c[f'N|all|{s}']-n1
        else: b=c[f'{code}|{comp}|{s}']; n2=c[f'N|{comp}|{s}']
        r,l,u=ror(a,n1,b,n2)
        rows.append(dict(code=code,outcome=nm,stratum=s,comparator=comp,a=a,n_class=n1,b=b,n_comp=n2,ROR=r,lci=l,uci=u,signal=(l>1 and a>=3)))
df=pd.DataFrame(rows); df.to_csv('revision1/results/R4_faers_separate_comparators.csv',index=False)
w=df.pivot_table(index='outcome',columns=['stratum','comparator'],values='ROR').round(2)
print(w.to_string())
print(df.groupby(['stratum','comparator']).signal.sum())
