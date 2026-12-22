# Run from this folder: effect of the local engine on web app scores for the 185 standards.
import sys,glob,os,threading,logging; from pathlib import Path
sys.path.insert(0,str(Path.cwd())); from common import *; import pandas as pd
loc=pd.read_csv("data/parity_hits.tsv",sep="\t",dtype={"spectrum_id":str}); loc["library"]=loc.library_file.str.replace(".mgf","")
gn=pd.read_csv("data/standards_gnps2_hits.tsv",sep="\t")
libs=set(loc.library); want={(l,s) for l,s in zip(loc.library,loc.spectrum_id)}; meta={}
for l in libs:
    for h,_ in read_mgf(LIBS/f"{l}.mgf",peaks=False):
        k=(l,h.get("SPECTRUMID",""))
        if k in want: meta[k]=h
loc=loc.sort_values(["query_scan","cosine"],ascending=[True,False]).groupby("query_scan").head(10)
def R(r):
    h=meta[(r.library,r.spectrum_id)]
    return {"#Scan#":str(r.query_scan),"Compound_Name":h.get("NAME",""),"MQScore":str(r.cosine),"SharedPeaks":str(r.matched_peaks),"Smiles":clean(h.get("SMILES")),"INCHI":clean(h.get("INCHI")),"LibraryName":r.library_file,"MZErrorPPM":str(abs(r.query_precursor_mz-r.library_precursor_mz)/r.library_precursor_mz*1e6),"SpecMZ":str(r.query_precursor_mz),"SpectrumID":r.spectrum_id}
rows=[R(r) for r in loc.itertuples()]
sys.path.insert(0,os.path.expanduser("~/repos/NextGenWebApps")); sys.dont_write_bytecode=True
from app import app; from werkzeug.serving import make_server; from playwright.sync_api import sync_playwright
logging.getLogger("werkzeug").setLevel(50); srv=make_server("127.0.0.1",0,app,threaded=True); threading.Thread(target=srv.serve_forever,daemon=True).start()
chrome=sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
mgf=open("data/parity_queries.mgf").read()
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=chrome,args=["--no-sandbox"]); pg=b.new_page(); pg.route("**/analytics.gnps2.org/**",lambda r:r.abort())
    pg.goto(f"http://127.0.0.1:{srv.server_port}/gnps2_annex")
    res=pg.evaluate("""async([rows,mgf])=>{await loadRDKit();var n=normalizeLibraryMatchesTable(rows);return computeScanLevelConfidence(n,{taskId:"local",workflowChoice:"local",mgfIndex:parseMgf(mgf)}).map(r=>({scan:+r.scan,key:r.structure_key,score:r.confidence_score,label:r.confidence_label}))}""",[rows,mgf]); b.close()
srv.shutdown()
l=pd.DataFrame(res); ref=pd.read_csv("../sensitivity/data/standards_scores.csv")
m=ref.merge(l,on="scan")
print("compared",len(m),"local:",l.label.value_counts().to_dict())
print("same class",(m.confidence_label==m.label).sum(),"same structure",(m.structure_key==m.key).sum(),"median |score diff|",(m.confidence_score-m.score).abs().median(),"95th",round((m.confidence_score-m.score).abs().quantile(.95),1))
print(pd.crosstab(m.confidence_label,m.label).to_string())
