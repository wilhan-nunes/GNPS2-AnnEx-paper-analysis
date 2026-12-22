# Builds results_neg_vfinal_no_plate2H.xlsx. Run from MSMLS_lib/data/ground_truth/. Will not overwrite an existing output.
import pandas as pd, openpyxl, re, os
from copy import copy
SRC='results_neg_vfinal.xlsx'; OUT='results_neg_vfinal_no_plate2H.xlsx'
assert not os.path.exists(OUT)
x=pd.read_excel(SRC).set_index('compound_id')
O=pd.read_csv('../../../Revisions/new_analysis/aligned_features_d1231d.csv',low_memory=False).set_index('row ID')
ac=[c for c in O if c.endswith(' Peak area')]; O=O[ac].fillna(0); O.columns=[c.replace('.mzML Peak area','').lower() for c in ac]
H='2. poolh_neg'; removed=sorted(int(i) for i,r in x.iterrows() if r['samples'].lower()==H)
assert removed==list(range(181,193)),removed
def ratio(r,drop_h):
    s=r['samples'].lower(); a=O.loc[int(r.main_feature)]
    ex={m.lower() for m in re.findall(r'\(.*?, (\d\. Pool\w+?)\)(?:, |$)',str(r.isomers_other_pools))}
    if drop_h: ex.add(H)
    o=a.drop([c for c in a.index if c==s or c in ex])
    return min(a[s]/o.max(),1e9) if o.max()>0 else 1e9
changed={}
for i,r in x.drop(removed).dropna(subset=['main_feature']).iterrows():
    r0,r1=ratio(r,False),ratio(r,True)
    assert abs(r0-r.specificity_ratio)<=0.11+0.01*r.specificity_ratio,(i,r0,r.specificity_ratio)
    if r0!=r1:
        c={'specificity_ratio':round(float(r1),1)}
        if r.confidence.startswith('C') and r.specificity_ratio<5 and r1>=5:
            two=r.n_coeluting_adducts>=2 or str(r.annotation).startswith('yes')
            c['confidence']='A - specific, confirmed' if two else 'B - specific, single adduct'
            ev='' if pd.isna(r.evidence) else ' + '+r.evidence
            c['evidence']='specific to its pool/sample'+ev
        assert not (r.confidence[0] in 'AB' and r1<5)
        changed[int(i)]=c
wb=openpyxl.load_workbook(SRC)
data=[ws for ws in wb if ws['A1'].value=='compound_id']
col={c.value:c.column for c in data[0][1]}
find=lambda ws:{int(ws.cell(n,1).value):n for n in range(2,ws.max_row+1) if ws.cell(n,1).value is not None}
for ws in data:
    print(ws.title,'holds removed',len(set(find(ws))&set(removed)),'changed',{i:x.confidence[i][0] for i in set(find(ws))&set(changed) if 'confidence' in changed[i]})
for ws in data:
    for i,n in find(ws).items():
        for k,v in changed.get(i,{}).items(): ws.cell(n,col[k]).value=v
# move promoted rows to the matching Confirmed sheet, with that level's styling
new=wb['Summary - all std']
for i,c in changed.items():
    if 'confidence' not in c: continue
    target=wb['Confirmed (>1 adduct)' if c['confidence'][0]=='A' else 'Confirmed (=1 adduct)']
    ref=next(n for n in range(2,target.max_row+1) if str(target.cell(n,col['confidence']).value).startswith(c['confidence'][0]))
    styles=[copy(target.cell(ref,k)._style) for k in range(1,len(col)+1)]
    n=find(new)[i]; t=target.max_row+1
    for k in range(1,len(col)+1):
        target.cell(t,k).value=new.cell(n,k).value
        target.cell(t,k)._style=copy(styles[k-1]); new.cell(n,k)._style=copy(styles[k-1])
    nc=wb['Not confirmed']
    if i in find(nc): nc.delete_rows(find(nc)[i])
for ws in data:
    for n in sorted((n for i,n in find(ws).items() if i in removed),reverse=True): ws.delete_rows(n)
    if ws.auto_filter.ref: ws.auto_filter.ref=ws.dimensions
p=wb['Parameters']
for row in p.iter_rows(min_row=2):
    if row[0].value=='ignored samples': row[1].value='2. PoolH_neg (positive-mode data)'
    if row[0].value=='number of samples in the table': row[1].value=44
log=wb.create_sheet('Changes')
log.append(['compound_id','name','change','old_level','new_level','old_ratio','new_ratio'])
for i in removed: log.append([i,x['name'][i],'removed: plate 2 row H, no negative-mode data',x.confidence[i],None,None,None])
for i,c in sorted(changed.items()):
    log.append([i,x['name'][i],'level and ratio updated' if 'confidence' in c else 'ratio updated',x.confidence[i],c.get('confidence',x.confidence[i]),float(x.specificity_ratio[i]),c['specificity_ratio']])
for k,w in zip('ABCDEFG',(13,36,46,34,34,14,14)): log.column_dimensions[k].width=w
wb.save(OUT)
y=pd.read_excel(OUT)
print('rows',len(y),y.confidence.str[0].value_counts().sort_index().to_dict())
for ws in openpyxl.load_workbook(OUT): print(ws.title,ws.max_row-1)
print(pd.read_excel(OUT,sheet_name='Changes').iloc[12:].to_string(index=False))
