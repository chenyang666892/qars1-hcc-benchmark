# -*- coding: utf-8 -*-
"""P2 core: unified rank-residual partial correlation, global-factor sensitivity,
matched-control specificity (Pool A/B, BH across 8 programmes), hepatocyte matched control."""
import os, json, gzip, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = os.environ.get("PROJECT_ROOT", ".")
V6 = os.path.join(BASE, "审稿_20261027/analysis/v6")
OUT = os.path.join(BASE, "大修_20261217/P2/outputs")
os.makedirs(OUT, exist_ok=True)
GENE_DIR = os.path.join(V6, "config/genesets")

def read_gmt(f):
    d = {}
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2: d[p[0]] = [x for x in p[2:] if x]
    return d

def load_gex(cohort):
    if cohort == "TCGA":
        m = pd.read_csv(os.path.join(GENE_DIR, "ensg2sym.csv"))
        mp = dict(zip(m.ensg, m.symbol))
        rows, names, syms = [], None, []
        with gzip.open(os.path.join(BASE, "data/raw/tcga/TCGA-LIHC.star_tpm.tsv.gz"), "rt") as f:
            hdr = f.readline().rstrip("\n").split("\t"); names = hdr[1:]
            for ln in f:
                c = ln.rstrip("\n").split("\t"); ens = c[0].split(".")[0]
                s = mp.get(ens)
                if not s: continue
                syms.append(s); rows.append(c[1:])
        X = np.array(rows, dtype=np.float32).T  # samples x genes
        df = pd.DataFrame(X, index=names, columns=syms)
        df = df.loc[:, ~df.columns.duplicated()]
        df = df.loc[[s for s in df.index if s.endswith("01A")]]
        df = df.astype(float)
        if np.nanmin(df.values) > 0: df = np.log2(df + 1)
        keep = [c for c in df.columns if df[c].notna().all() and df[c].mean() > 1]
        return df[keep]
    if cohort == "GSE14520":
        d = pd.read_csv(os.path.join(V6, "analysis_ready/gse14520_expr.csv"), index_col=0)
        tt = pd.read_csv(os.path.join(V6, "analysis_ready/gse14520_sample_tissue.csv"))
        keep = tt["sample"][~tt["tissue"].str.contains("Non-Tumor", case=False)]
        d = d.loc[:, [c for c in d.columns if c in set(keep)]]
        if np.nanmin(d.values) > 0: d = np.log2(d + 1)
        d = d.T; d = d.loc[:, d.notna().all()]; d = d.loc[:, d.mean() > 1]
        return d
    if cohort == "GSE76427":
        d = pd.read_csv(os.path.join(V6, "analysis_ready/gse76427_expr.csv"), index_col=0)
        cl = pd.read_csv(os.path.join(V6, "analysis_ready/clin_gse76427.csv"))
        lab = np.where(cl["tissue"].str.contains("non-tumor", case=False), "N", "T")
        keep = list(np.array(d.columns)[lab == "T"])
        d = d.loc[:, [c for c in d.columns if c in set(keep)]]
        if np.nanmin(d.values) > 0: d = np.log2(d + 1)
        d = d.T; d = d.loc[:, d.notna().all()]; d = d.loc[:, d.mean() > 1]
        return d

def rank_resid(y, x):
    ry = stats.rankdata(y); rx = stats.rankdata(x)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    b = (rx @ ry) / (rx @ rx)
    return ry - b * rx

def partial_spearman_rank(q, s, g):
    rq, rs = rank_resid(q, g), rank_resid(s, g)
    return float(np.corrcoef(rq, rs)[0,1])

def partial_pearson(q, s, g):
    def resid(y):
        x = g - g.mean(); y = y - y.mean(); b = (x @ y)/(x @ x); return y - b*x
    return float(np.corrcoef(resid(q), resid(s))[0,1])

def resid_spearman(q, s, g):
    def resid(y):
        x = g - g.mean(); y = y - y.mean(); b = (x @ y)/(x @ x); return y - b*x
    return float(stats.spearmanr(resid(q), resid(s)).statistic)

# ---------------- load GSVA scores & gene sets ----------------
progs = ["RIBOSOMAL","HALLMARK_MYC_TARGETS_V1","HALLMARK_MYC_TARGETS_V2","HALLMARK_E2F_TARGETS",
         "HALLMARK_G2M_CHECKPOINT","PROLIFERATION","HALLMARK_UNFOLDED_PROTEIN_RESPONSE","HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
sets = {}
for f in os.listdir(GENE_DIR):
    if f.startswith("HALLMARK_") and f.endswith(".gmt"):
        g = read_gmt(os.path.join(GENE_DIR, f)); sets[list(g)[0]] = [x.upper() for x in list(g.values())[0]]
rib = json.load(open(os.path.join(GENE_DIR, "ribosomal_clean.json")))["genes"]
sets["RIBOSOMAL"] = [x.upper() for x in rib]
sets["PROLIFERATION"] = ["MKI67","PCNA","TOP2A","CCNB1","CDK1","BUB1"]
hep_markers = pd.read_csv(os.path.join(GENE_DIR, "hepatocyte_markers_ensembl.csv"))["symbol"].str.upper().tolist()

gex = {c: load_gex(c) for c in ["TCGA","GSE14520","GSE76427"]}
for c in gex: print(c, "input matrix", gex[c].shape)

res_rows = []
for coh in ["TCGA","GSE14520","GSE76427"]:
    gs = pd.read_csv(os.path.join(V6, f"branches/S2/gsva_{coh.lower()}_clean.csv"), index_col=0)
    X = gex[coh]
    common = [s for s in X.index if s in gs.columns]
    X = X.loc[common]; gs = gs[common]
    qcol = "QARS1" if "QARS1" in X.columns else ("QARS" if "QARS" in X.columns else None)
    q = X[qcol].values.astype(float)
    G = X.values.mean(axis=1)
    Gmed = np.median(X.values, axis=1)
    # PC1 on centered/scaled? use unscaled centered genes -> samples x genes; use SVD on sample covariance via X.T X too big; use randomized? use sklearn
    from sklearn.decomposition import PCA
    Xc = X.values - X.values.mean(axis=0)
    # scale genes to unit variance to avoid dominance; use PCA on samples x genes (n=369, p~15k) via sklearn
    pca = PCA(n_components=1, random_state=0).fit(Xc)
    Gpc = pca.transform(Xc)[:,0]
    print(coh, "genes", X.shape[1], "n", len(common), "PC1 var", round(pca.explained_variance_ratio_[0],3), "corr(PC1,mean)", round(np.corrcoef(Gpc,G)[0,1],3))
    for prog in progs:
        if prog not in gs.index: continue
        s = gs.loc[prog].values.astype(float)
        res_rows.append(dict(cohort=coh, programme=prog, n=len(common),
            raw_spearman=float(stats.spearmanr(q,s).statistic),
            partial_spearman_rank=partial_spearman_rank(q,s,G),
            partial_spearman_rank_Gmed=partial_spearman_rank(q,s,Gmed),
            partial_spearman_rank_Gpc1=partial_spearman_rank(q,s,Gpc),
            partial_pearson=partial_pearson(q,s,G),
            resid_spearman=resid_spearman(q,s,G),
            global_rho_with_prog=float(stats.spearmanr(G,s).statistic),
            global_rho_with_Q=float(stats.spearmanr(G,q).statistic)))
    # matched controls
    means = X.mean(axis=0).values; sds = X.std(axis=0, ddof=1).values
    qm = X[qcol].mean(); qs = X[qcol].std(ddof=1)
    cand = [c for c, mean, sd in zip(X.columns, means, sds) if c != qcol and abs(mean-qm)/abs(qm) <= 0.10 and abs(sd-qs)/abs(qs) <= 0.15]
    # rank-residualize candidates vs G (vectorized)
    rank_G = stats.rankdata(G); rank_G = rank_G - rank_G.mean()
    Xcand = X[cand].values.astype(float)
    Rcand = np.apply_along_axis(stats.rankdata, 0, Xcand)  # n x p
    Rcand = Rcand - Rcand.mean(axis=0)
    b = (rank_G @ Rcand) / (rank_G @ rank_G)
    Res_cand = Rcand - np.outer(rank_G, b)
    for prog in progs:
        if prog not in gs.index: continue
        s = gs.loc[prog].values.astype(float)
        ys = rank_resid(s, G)
        rho_q = partial_spearman_rank(q, s, G)
        r_c = (Res_cand.T @ ys) / (np.linalg.norm(Res_cand, axis=0) * np.linalg.norm(ys))
        gene_set = set(sets.get(prog, []))
        in_set = np.array([c.upper() in gene_set for c in cand])
        for pool, mask in [("A_exclude_set", ~in_set), ("B_include_set", np.ones(len(cand), dtype=bool))]:
            rc = r_c[mask]; nctrl = len(rc); k = int((np.abs(rc) >= abs(rho_q)).sum())
            P = (1 + k) / (1 + nctrl)
            res_rows[-1] if False else None
            key = f"matched_{pool}"
            # store per program/pool in separate rows later; append to list matched
            if "matched" not in locals(): matched = []
            matched.append(dict(cohort=coh, programme=prog, pool=pool, QARS1_r=round(rho_q,4),
                n_ctrl=nctrl, k_in_set=int(in_set.sum()), controls_exceeding=k, rank=k+1,
                denom=nctrl+1, empirical_P=P,
                ctrl_median=round(float(np.median(rc)),4), percentile_signed=round(float((rc < rho_q).mean()*100),1)))
    # hepatocyte matched control on TCGA n=342 using fig6_samples_tcga sample subset
    if coh == "TCGA":
        h = pd.read_csv(os.path.join(V6, "branches/S2/fig6_samples_tcga.csv"))
        h = h[h["sample"].isin(X.index)]
        hX = X.loc[h["sample"].values]
        hq = hX[qcol].values.astype(float); hs = h["hep"].values.astype(float)
        hG = hX.values.mean(axis=1)
        rho_h = partial_spearman_rank(hq, hs, hG)
        hmeans = hX.mean(axis=0).values; hsds = hX.std(axis=0, ddof=1).values
        hqm = hX[qcol].mean(); hqs = hX[qcol].std(ddof=1)
        hcand = [c for c, mean, sd in zip(hX.columns, hmeans, hsds) if c != qcol and abs(mean-hqm)/abs(hqm) <= 0.10 and abs(sd-hqs)/abs(hqs) <= 0.15]
        # residualize ranks on hG
        rank_hG = stats.rankdata(hG); rank_hG = rank_hG - rank_hG.mean()
        Rh = np.apply_along_axis(stats.rankdata, 0, hX[hcand].values.astype(float))
        Rh = Rh - Rh.mean(axis=0); bb = (rank_hG @ Rh)/(rank_hG @ rank_hG)
        Rh_res = Rh - np.outer(rank_hG, bb)
        yh = rank_resid(hs, hG)
        rh_c = (Rh_res.T @ yh)/(np.linalg.norm(Rh_res, axis=0)*np.linalg.norm(yh))
        inset = np.array([c.upper() in set(hep_markers) for c in hcand])
        hep_out = []
        for pool, mask in [("A_exclude_set", ~inset), ("B_include_set", np.ones(len(hcand), dtype=bool))]:
            rc = rh_c[mask]; nctrl = len(rc); k = int((np.abs(rc) >= abs(rho_h)).sum())
            hep_out.append(dict(cohort="TCGA", target="HEPATOCYTE_27", n=len(h), pool=pool, QARS1_r=round(rho_h,4),
                n_ctrl=nctrl, k_in_set=int(inset.sum()), controls_exceeding=k, rank=k+1, denom=nctrl+1,
                empirical_P=(1+k)/(1+nctrl), ctrl_median=round(float(np.median(rc)),4),
                percentile_signed=round(float((rc < rho_h).mean()*100),1)))
        pd.DataFrame(hep_out).to_csv(os.path.join(OUT, "p2_03_hepatocyte_matched_control.csv"), index=False)
        print(pd.DataFrame(hep_out).to_string(index=False))

pc = pd.DataFrame(res_rows)
pc.to_csv(os.path.join(OUT, "p2_01_partial_corr_unified.csv"), index=False)
mt = pd.DataFrame(matched)
# BH across 8 programmes per cohort/pool
mt["BH_q_8progs"] = np.nan
for (coh, pool), idx in mt.groupby(["cohort","pool"]).groups.items():
    P = mt.loc[idx, "empirical_P"].values
    mt.loc[idx, "BH_q_8progs"] = multipletests(P, method="fdr_bh")[1]
mt.to_csv(os.path.join(OUT, "p2_03_matched_control_all8.csv"), index=False)
print("\n=== Partial correlation (TCGA) ===")
print(pc[pc.cohort=="TCGA"][["programme","raw_spearman","partial_spearman_rank","partial_pearson","resid_spearman"]].round(3).to_string(index=False))
print("\n=== Matched control Pool A ===")
print(mt[mt.pool=="A_exclude_set"][["cohort","programme","QARS1_r","n_ctrl","k_in_set","controls_exceeding","empirical_P","BH_q_8progs"]].to_string(index=False))
print("\n=== Matched control Pool B ===")
print(mt[mt.pool=="B_include_set"][["cohort","programme","QARS1_r","n_ctrl","k_in_set","controls_exceeding","empirical_P"]].to_string(index=False))
