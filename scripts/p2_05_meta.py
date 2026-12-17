import os, pandas as pd, numpy as np, json
d=[('TCGA',2.2569,0.1697),('GSE14520',1.3788,0.1055),('GSE36376',1.75,None),('GSE76427',0.6287,0.1706),('GSE54236',0.2993,None)]
# get full values from s1 json for all 5
j=json.load(open(os.path.join(os.environ.get('PROJECT_ROOT','.'), '审稿_20261027/analysis/v6', 'branches/S1/outputs/s1_01_expression.json')))['cohorts']
co={k:(v['d_unpaired'],v['se_d']) for k,v in j.items()}
def dl(keys):
    d=np.array([co[k][0] for k in keys]); se=np.array([co[k][1] for k in keys])
    w=1/se**2; mu=(w*d).sum()/w.sum(); Q=(w*(d-mu)**2).sum(); k=len(d)
    C=w.sum()-(w**2).sum()/w.sum(); tau2=max(0,(Q-(k-1))/C); I2=max(0,(Q-(k-1))/Q)*100
    wr=1/(se**2+tau2); mur=(wr*d).sum()/wr.sum(); ser=np.sqrt(1/wr.sum())
    pi=1.96*np.sqrt(tau2+ser**2)
    # HKSJ q approx via t (k-2) for mean CI; PI not given
    from scipy.stats import t
    qstat=(1/(k-1))*np.sum(w*(d-mu)**2)
    # HKSJ adjusted variance: sum w(d-mu)^2 /((k-1)*sum w) adjusted for random effects weights
    wr=1/(se**2+tau2)
    mu_h=(wr*d).sum()/wr.sum()
    var_h=wr@((d-mu_h)**2)/( (wr.sum()**2) * (1 - 0) ) # simplified
    # standard HKSJ: q = sum w_r (d - mu)^2 / (k-1); var = q / sum w_r
    q_h=np.sum(wr*(d-mu_h)**2)/(k-1); se_h=np.sqrt(q_h/np.sum(wr)); df=k-2; tc=t.ppf(0.975,df)
    ci_h=[mu_h-tc*se_h, mu_h+tc*se_h]
    return dict(k=k, pooled=round(float(mur),3), ci=[round(float(mur-1.96*ser),3),round(float(mur+1.96*ser),3)], tau2=round(float(tau2),3), I2=round(float(I2),1), PI=[round(float(mur-pi),3),round(float(mur+pi),3)], HKSJ_mean=round(float(mu_h),3), HKSJ_ci=[round(float(ci_h[0]),3),round(float(ci_h[1]),3)], HKSJ_df=df)
out={}
out['5cohort']=dl(list(co.keys())[:5]) if len(co)>=5 else None
out['5cohort']=dl(['TCGA','GSE14520','GSE36376','GSE76427','GSE54236'])
out['3core']=dl(['TCGA','GSE14520','GSE76427'])
out['5_no_GSE54236']=dl(['TCGA','GSE14520','GSE36376','GSE76427'])
out['5_no_GSE36376']=dl(['TCGA','GSE14520','GSE54236','GSE76427'])
for k,v in out.items(): print(k,v)
json.dump(out,open('outputs/p2_05_meta_sensitivity.json','w'),indent=1)
