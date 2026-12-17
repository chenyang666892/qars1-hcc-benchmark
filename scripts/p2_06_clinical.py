import os, pandas as pd, numpy as np, json
from scipy import stats
V6=os.path.join(os.environ.get("PROJECT_ROOT", "."), "审稿_20261027/analysis/v6")
d=pd.read_csv(f"{V6}/analysis_ready/clin_tcga.csv")
d01=d[d['sample'].str.endswith('01A')].copy()
res={}
for col in ['grade_num','stage_num']:
    x=d01[['QARS1',col]].dropna()
    groups=[x.loc[x[col]==k,'QARS1'].values for k in sorted(x[col].unique())]
    kw=stats.kruskal(*groups); rho,p=stats.spearmanr(x.QARS1,x[col])
    res[col]=dict(n=len(x),rho=float(rho),p=float(p),kw_p=float(kw.pvalue),ns=[int(len(g)) for g in groups])
# overlap: stage available but grade missing among 01A
stage_ok=d01['stage_num'].notna(); grade_ok=d01['grade_num'].notna()
res['stage_avail_grade_missing']=int((stage_ok & ~grade_ok).sum())
res['grade_avail_stage_missing']=int((grade_ok & ~stage_ok).sum())
# independent filters
for col in ['grade_num','stage_num']:
    x=d01[['QARS1',col]].dropna(); rho,p=stats.spearmanr(x.QARS1,x[col])
    groups=[x.loc[x[col]==k,'QARS1'].values for k in sorted(x[col].unique())]
    res[col+'_independent']=dict(n=len(x),rho=float(rho),p=float(p),kw_p=float(stats.kruskal(*groups).pvalue))
print(json.dumps(res,indent=1)); json.dump(res,open('outputs/p2_06_clinical_stats.json','w'),indent=1)
