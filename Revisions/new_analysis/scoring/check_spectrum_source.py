"""Post hoc check: was each standard scored on a spectrum from its own file or pool? Run from this folder."""
import pandas as pd, csv, re, json, numpy as np, sys
src={}
for m in ('pos','neg'):
    for b in open(f'inputs/{m}_aligned_features_filled.mgf').read().split('BEGIN IONS'):
        f=re.search(r'^FEATURE_ID=(\d+)',b,re.M); s=re.search(r'^SOURCE_FILE=(.+?)\.mzML',b,re.M)
        if f and s: src[(m,int(f.group(1)))]=s.group(1)
s=pd.read_csv('per_standard_results.csv'); s=s[(s.status=='scored')&s.in_hits].copy()
s['feature']=s.feature.astype(int)
s['src']=[src.get((m,f)) for m,f in zip(s['mode'],s.feature)]
ev=open('evaluate.py').read(); exec(ev.split('# ---------- join ----------')[0])
pm_ids={}
for r in csv.DictReader(open('inputs/pos_metadata_positive.tsv'),delimiter='\t'):
    std=by_name.get(norm(r['ATTRIBUTE_compound']))
    if std is None and not r['ATTRIBUTE_compound'].endswith('_02'): std=by_well[(int(r['ATTRIBUTE_plate']),r['ATTRIBUTE_well'])]
    if std is not None: pm_ids.setdefault(int(std['ID']),set()).add(r['filename'].replace('.mzML',''))
t=pd.read_excel(GT+'results_neg_vfinal_no_plate2H.xlsx'); t=t[t.confidence.str[0].isin(['A','B'])]
neg_ids={}
for _,r in t.iterrows(): neg_ids.setdefault(int(r.compound_id),set()).add('neg_mix'+r['samples'].replace('. ','_',1).lower())
own_ids={'pos':pm_ids,'neg':neg_ids}
s['own']=[str(x).lower() in {f.lower() for f in own_ids[m].get(int(i),())} for m,i,x in zip(s['mode'],s.id,s.src)]
# same file/pool holding two different structures on one feature stays ambiguous
g=s[(s.libs=='all')&s.own].groupby(['mode','feature']).key.nunique()
s['ambig']=[(m,f) in set(g[g>1].index) for m,f in zip(s['mode'],s.feature)]
a=s[s.libs=='all']
for m in ('pos','neg'):
    x=a[a['mode']==m]
    for name,y in (('all (reported)',x),('spectrum from own file',x[x.own]),('own file, unambiguous',x[x.own&~x.ambig])):
        ok=y.app_ok.astype(str)=='True'; c=y.cos_ok.astype(str)=='True'
        print(m,name,'n=%d app %d (%.1f%%) cos %d (%.1f%%)'%(len(y),ok.sum(),100*ok.mean(),c.sum(),100*c.mean()),
          {l[:5]:'%d/%d'%(ok[y.label==l].sum(),(y.label==l).sum()) for l in y.label.unique()})
w=a[a.own&~a.ambig&(a.app_ok.astype(str)=='False')&(a.label!='Inconsistent')]
print(w.sort_values('score',ascending=False)[['mode','name','app_name','score','cosine','feature','src']].head(16).to_string(index=False,max_colwidth=45))
