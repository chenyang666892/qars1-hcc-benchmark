import os, pandas as pd, numpy as np, statsmodels.api as sm, os, json
from scipy.stats import norm
V6=os.path.join(os.environ.get("PROJECT_ROOT", "."), "审稿_20261027/analysis/v6")
OUT="outputs"
z_a=norm.ppf(0.975); z_b=norm.ppf(0.80)
# TCGA
d=pd.read_csv(f"{V6}/analysis_ready/clin_tcga.csv"); d=d[d['sample'].str.endswith('01A')].copy()
d['T']=pd.to_numeric(d['days_to_death'],errors='coerce').fillna(pd.to_numeric(d['days_to_last_followup'],errors='coerce'))
d['E']=(d.vital_status=='Dead').astype(int)
d['stage_bin']=np.where(d.stage_num.isna(),np.nan,(d.stage_num>=3).astype(float))
d['grade_bin']=np.where(d.grade_num.isna(),np.nan,(d.grade_num>=3).astype(float))
d['male']=(d.gender=='MALE').astype(int); d['log2Q']=np.log2(pd.to_numeric(d.QARS1,errors='coerce'))
d=d.dropna(subset=['T','E','age','male','stage_bin','grade_bin','log2Q']); d=d[d['T']>0]
X=sm.add_constant(d[['age','male','stage_bin','grade_bin']]); r2_tc=sm.OLS(d['log2Q'],X).fit().rsquared
D=75
mde_tc=np.exp((z_a+z_b)/np.sqrt(D*(1-r2_tc)))
# GSE14520
g=pd.read_csv(f"{V6}/analysis_ready/gse14520_expr.csv",index_col=0)
c=pd.read_csv(f"{V6}/analysis_ready/clin_gse14520.csv"); c=c[c['Tissue Type']=='Tumor'].copy()
c=c[c['Survival status'].notna() & c['Survival months'].notna()]; c=c[c['Survival months']>0]; c=c[c.Affy_GSM.isin(g.columns)]
c['T']=c['Survival months'].astype(float); c['E']=c['Survival status'].astype(int)
c['age']=pd.to_numeric(c['Age'],errors='coerce'); c['male']=(c['Gender']=='M').astype(float); c['tnm']=c['TNM staging'].replace('.',np.nan)
c=c.dropna(subset=['T','E','age','male','tnm']).copy()
q=pd.to_numeric(g.loc['QARS1', c['Affy_GSM']].values,errors='coerce')
X2=sm.add_constant(pd.get_dummies(c[['age','male','tnm']],columns=['tnm'],drop_first=True,dtype=float).reset_index(drop=True))
r2_g=sm.OLS(np.log2(q),X2).fit().rsquared
D2=84
mde_g=np.exp((z_a+z_b)/np.sqrt(D2*(1-r2_g)))
alpha19=0.05/19; za19=norm.ppf(1-alpha19/2)
mde_g19=np.exp((za19+z_b)/np.sqrt(D2*(1-r2_g)))
res=pd.DataFrame([
 dict(cohort='TCGA-LIHC', endpoint='OS', n=309, events=75, covariates='age, sex, stage_bin, grade_bin', R2=round(r2_tc,4), alpha=0.05, MDE_per_SD=round(mde_tc,2)),
 dict(cohort='GSE14520', endpoint='OS', n=219, events=84, covariates='age, sex, TNM dummies', R2=round(r2_g,4), alpha=0.05, MDE_per_SD=round(mde_g,2)),
 dict(cohort='GSE14520', endpoint='OS family (19 genes)', n=219, events=84, covariates='age, sex, TNM dummies', R2=round(r2_g,4), alpha=round(alpha19,5), MDE_per_SD=round(mde_g19,2)),
])
res.to_csv(f"{OUT}/p2_04_mde_summary.csv",index=False)
print(res.to_string(index=False)); print('z_a',z_a,'z_a19',za19)
