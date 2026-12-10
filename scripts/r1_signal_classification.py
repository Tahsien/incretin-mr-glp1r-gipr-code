# Revision 1 (R2.6, R4.1): signal-classification counts by mechanism class (R/W/A) for each FAERS comparator and stratum.
import pandas as pd
mech = {'H7_OPTNERVNAS':'R?','H7_OPTNERVE':'R','DM_RETINOPATHY':'A','K11_ACUTPANC':'R','K11_CHOLELITH':'W','K11_CHOLECYST':'W',
        'K11_ILEUS':'A','K11_PARALIL':'A','K11_FUNCDYSP':'A','J10_PNEUMONISOLLIQ':'A','F5_PANIC':'R','F5_ALLANXIOUS':'R',
        'F5_DEPRESSIO':'R','VWXY20_SUICI_OTHER_INTENTI_SELF_H':'R','ST19_FRACT_FEMUR':'W','OSTEOPOROSIS_FRACTURE_FG':'W',
        'L12_ALOPECAREATA':'W','N14_ACUTERENFAIL':'A','C3_THYROID_GLAND_WIDE':'R','C3_THYROID_MEDULLARY_WIDE':'R'}
d = pd.read_csv('revision1/results/R4_faers_separate_comparators.csv')
d['mech'] = d.code.map(mech)
assert d.mech.notna().all()
rows = []
for (s, c), g in d.groupby(['stratum', 'comparator'], sort=False):
    sig = g[g.signal]
    r = dict(stratum=s, comparator=c, n_outcomes=len(g), n_signals=len(sig),
             R=int((sig.mech == 'R').sum()), R_uncertain=int((sig.mech == 'R?').sum()),
             W=int((sig.mech == 'W').sum()), A=int((sig.mech == 'A').sum()),
             signals='; '.join(sig.outcome), supported_by_genetics=0)
    rows.append(r)
out = pd.DataFrame(rows)
out.to_csv('revision1/results/R8_signal_classification.csv', index=False)
print(out.drop(columns='signals').to_string())
for _, r in out.iterrows(): print(r.stratum, r.comparator, '|', r.signals)
