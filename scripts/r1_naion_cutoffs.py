# Revision 1 (R2.m4): NAION (MedDRA PTs optic ischaemic neuropathy; NAION) ROR, GLP-1RA class vs all other reports, before/after
# alternative cut-off dates. Counts from openFDA queried 11 Dec 2026 (receivedate <= 8 Nov 2026). 20240701 = original cut-off.
import json, math, pandas as pd
c = json.load(open('revision1/faers/naion_cutoff_counts.json')); rows = []
lab = {'20240101': '1 Jan 2024', '20240701': '1 Jul 2024 (original)', '20240703': '3 Jul 2024 (Hathaway et al. online)', '20250606': '6 Jun 2025 (EMA PRAC conclusion)'}
for cut in lab:
    for per in ['pre', 'post']:
        a, n1, e, n = (c[f'{cut}|{per}|{k}'] for k in ['A', 'Nclass', 'E', 'N'])
        b, cc, d = n1 - a, e - a, (n - n1) - (e - a)
        r = (a * d) / (b * cc); se = math.sqrt(1/a + 1/b + 1/cc + 1/d)
        rows.append(dict(cutoff=lab[cut], period=per, a=a, n_class=n1, event_all=e, N=n, ROR=r, lci=math.exp(math.log(r)-1.96*se), uci=math.exp(math.log(r)+1.96*se)))
out = pd.DataFrame(rows); out.to_csv('revision1/results/R12_naion_cutoffs.csv', index=False); print(out.round(2).to_string())
