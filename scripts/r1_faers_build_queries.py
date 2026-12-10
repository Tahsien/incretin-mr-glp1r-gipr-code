"""Build openFDA query URLs for revision 1 (separate DPP-4i / SGLT2i comparators, T2D-indication restriction,
paralytic ileus without gastroparesis). All queries restricted to reports received up to 8 Nov 2026 (original snapshot date)."""
import json, urllib.parse, sys
E_DEF=json.load(open('data/faers/faers_query_definitions.json'))['E']
E_DEF=dict(E_DEF); E_DEF['K11_PARALIL_ONLY']=['ILEUS PARALYTIC']
CLASS="SEMAGLUTIDE OZEMPIC WEGOVY RYBELSUS LIRAGLUTIDE VICTOZA SAXENDA DULAGLUTIDE TRULICITY EXENATIDE BYETTA BYDUREON LIXISENATIDE ADLYXIN TIRZEPATIDE MOUNJARO ZEPBOUND ALBIGLUTIDE TANZEUM XULTOPHY SOLIQUA".split()
SGLT2="EMPAGLIFLOZIN JARDIANCE DAPAGLIFLOZIN FARXIGA FORXIGA CANAGLIFLOZIN INVOKANA ERTUGLIFLOZIN STEGLATRO SYNJARDY XIGDUO INVOKAMET SEGLUROMET GLYXAMBI QTERN STEGLUJAN TRIJARDY BEXAGLIFLOZIN BRENZAVVY SOTAGLIFLOZIN INPEFA".split()
DPP4="SITAGLIPTIN JANUVIA JANUMET LINAGLIPTIN TRADJENTA SAXAGLIPTIN ONGLYZA ALOGLIPTIN NESINA VILDAGLIPTIN GALVUS JENTADUETO KOMBIGLYZE KAZANO OSENI GLYXAMBI QTERN STEGLUJAN TRIJARDY ZITUVIO".split()
T2D=['TYPE 2 DIABETES MELLITUS','DIABETES MELLITUS NON-INSULIN-DEPENDENT']
q=lambda xs:'('+'+'.join(f'"{x}"'.replace(' ','+') for x in xs)+')'
prod=lambda xs:'patient.drug.medicinalproduct:('+'+'.join(xs)+')'
DATE='receivedate:[19000101+TO+20261108]'
cls=prod(CLASS); s=prod(SGLT2); d=prod(DPP4)
ind='patient.drug.drugindication.exact:'+q(T2D)
G={'class':f'{cls}',
   'dpp4':f'{d}+AND+NOT+{s}+AND+NOT+{cls}',
   'sglt2':f'{s}+AND+NOT+{d}+AND+NOT+{cls}',
   'all':''}
urls={}
for sub in ['all','t2d']:
  for g,gq in G.items():
    base=[DATE]+([gq] if gq else [])+([ind] if sub=='t2d' else [])
    urls[f'N|{g}|{sub}']='+AND+'.join(base)
    for code,pts in E_DEF.items():
      urls[f'{code}|{g}|{sub}']='+AND+'.join(base+['patient.reaction.reactionmeddrapt.exact:'+q(pts)])
out={k:'https://api.fda.gov/drug/event.json?search='+v+'&limit=1' for k,v in urls.items()}
json.dump(out,open(sys.argv[1],'w'),indent=0); print(len(out))
