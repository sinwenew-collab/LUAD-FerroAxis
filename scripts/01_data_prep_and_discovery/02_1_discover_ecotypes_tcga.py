"""Phase 2.1: Unsupervised discovery of LUAD Dual-Axis Ferroptosis Ecotypes on TCGA-LUAD DESeq2 VST."""
import os, warnings
os.environ["OMP_NUM_THREADS"] = "2"
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import silhouette_score, adjusted_rand_score
from sklearn.cluster import KMeans

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OUT = os.path.join(ROOT, "results", "phase2_ecotypes")
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_genes = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_genes = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
all60 = core["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}

vst_os = pd.read_csv(os.path.join(ROOT, "results", "cleaned", "tcga", "TCGA_LUAD_PCG_VST_OS.csv.gz"), index_col=0)
vst_tn = pd.read_csv(os.path.join(ROOT, "results", "cleaned", "tcga", "TCGA_LUAD_PCG_VST_TN.csv.gz"), index_col=0)
clin = pd.read_csv(os.path.join(ROOT, "results", "cleaned", "tcga", "TCGA_LUAD_clinical_OS_mut.csv"))
clin = clin.set_index("patient_id").reindex(vst_os.columns)
clin.index.name = "patient_id"
clin = clin.reset_index()

def zscore_rows(df):
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0.0)

def singscore_simple(expr_df, genes):
    """Platform-invariant single-sample normalized rank score in [-0.5, +0.5]."""
    present = [g for g in genes if g in expr_df.index]
    ranks = expr_df.rank(axis=0, method="average")
    n = float(expr_df.shape[0])
    return (ranks.loc[present].mean(axis=0) / n) - 0.5

# 1. Tumor vs Normal audit of Core 60 on DESeq2 VST_TN
tum_cols = [c for c in vst_tn.columns if not c.endswith("_Normal")]
norm_cols = [c for c in vst_tn.columns if c.endswith("_Normal")]
tn_rows = []
for _, r in core.iterrows():
    g = r["Gene"]
    tv, nv = vst_tn.loc[g, tum_cols].values, vst_tn.loc[g, norm_cols].values
    st, pv = stats.mannwhitneyu(tv, nv, alternative="two-sided")
    tn_rows.append({"Gene": g, "Axis": r["Axis"], "Branch": r["Branch"],
                    "Mean_Tumor": tv.mean(), "Mean_Normal": nv.mean(),
                    "Diff_VST": tv.mean() - nv.mean(), "P": pv})
tn_df = pd.DataFrame(tn_rows)
from statsmodels.stats.multitest import multipletests
tn_df["FDR"] = multipletests(tn_df["P"], method="fdr_bh")[1]
tn_df.to_csv(os.path.join(OUT, "TCGA_Core60_TumorVsNormal_VST.csv"), index=False)
n_def_up = int(((tn_df["Axis"]=="Defense") & (tn_df["FDR"]<0.05) & (tn_df["Diff_VST"]>0)).sum())
n_vul_dn = int(((tn_df["Axis"]=="Vulnerability") & (tn_df["FDR"]<0.05) & (tn_df["Diff_VST"]<0)).sum())
print(f"Tumor vs Normal (VST, FDR<0.05): Defense UP={n_def_up}/30 (DOWN={int(((tn_df['Axis']=='Defense')&(tn_df['FDR']<0.05)&(tn_df['Diff_VST']<0)).sum())}) | Vulnerability DOWN={n_vul_dn}/30 (UP={int(((tn_df['Axis']=='Vulnerability')&(tn_df['FDR']<0.05)&(tn_df['Diff_VST']>0)).sum())})")

# 2. Sample-level Dual-Axis & 7-Branch scores on TCGA OS (n=503)
z60 = zscore_rows(vst_os.loc[all60])
scores = pd.DataFrame(index=vst_os.columns)
scores["FDS_z"] = z60.loc[def_genes].mean(axis=0)
scores["FVS_z"] = z60.loc[vul_genes].mean(axis=0)
scores["Net_Axis_z"] = scores["FDS_z"] - scores["FVS_z"]
scores["FDS_rank"] = singscore_simple(vst_os, def_genes)
scores["FVS_rank"] = singscore_simple(vst_os, vul_genes)
scores["Net_Axis_rank"] = scores["FDS_rank"] - scores["FVS_rank"]
for b, bgenes in branches.items():
    scores[f"BR_{b}"] = z60.loc[bgenes].mean(axis=0)
print(f"Score concordance (Z vs Rank): FDS r={stats.spearmanr(scores['FDS_z'], scores['FDS_rank'])[0]:.3f}, FVS r={stats.spearmanr(scores['FVS_z'], scores['FVS_rank'])[0]:.3f}, FDS vs FVS r={stats.spearmanr(scores['FDS_z'], scores['FVS_z'])[0]:.3f}")

# 3. Exact Log-Rank Test helper (multi-group Mantel-Haenszel)
def logrank_multigroup(times, events, groups):
    df = pd.DataFrame({"t": times, "e": events, "g": groups}).dropna()
    uniq = sorted(df["g"].unique())
    if len(uniq) < 2: return 1.0, 0.0
    ev_times = np.sort(df.loc[df["e"] == 1, "t"].unique())
    K = len(uniq)
    O = np.zeros(K); E = np.zeros(K); V = np.zeros((K, K))
    t_arr, e_arr, g_arr = df["t"].values, df["e"].values, df["g"].values
    for t in ev_times:
        at_risk = (t_arr >= t)
        ev_at_t = (t_arr == t) & (e_arr == 1)
        n_tot = at_risk.sum(); d_tot = ev_at_t.sum()
        if n_tot <= 1 or d_tot == 0: continue
        n_k = np.array([(at_risk & (g_arr == u)).sum() for u in uniq], dtype=float)
        d_k = np.array([(ev_at_t & (g_arr == u)).sum() for u in uniq], dtype=float)
        O += d_k
        E += n_k * (d_tot / n_tot)
        factor = (d_tot * (n_tot - d_tot)) / (n_tot * n_tot * (n_tot - 1.0))
        V += factor * (np.diag(n_k * n_tot) - np.outer(n_k, n_k))
    diff = (O - E)[:-1]; V_sub = V[:-1, :-1]
    stat = float(diff @ np.linalg.pinv(V_sub) @ diff)
    pval = float(stats.chi2.sf(stat, df=K - 1))
    return pval, stat

# 4. 500-resample Monti Consensus Clustering (pItem=0.8) on X (samples x features)
def consensus_cluster(X, ks=(2, 3, 4, 5), n_rep=500, p_item=0.8, method="kmeans", seed=42):
    rng = np.random.default_rng(seed)
    n = X.shape[0]
    m_sub = int(round(n * p_item))
    results = {}
    for k in ks:
        M = np.zeros((n, n), dtype=np.float64)
        I = np.zeros((n, n), dtype=np.float64)
        for r in range(n_rep):
            idx = rng.choice(n, size=m_sub, replace=False)
            if method == "kmeans":
                lbl = KMeans(n_clusters=k, n_init=5, random_state=int(rng.integers(1e9))).fit_predict(X[idx])
            else:
                Z = linkage(X[idx], method="ward")
                lbl = fcluster(Z, t=k, criterion="maxclust")
            same = (lbl[:, None] == lbl[None, :]).astype(np.float64)
            M[np.ix_(idx, idx)] += same
            I[np.ix_(idx, idx)] += 1.0
        C = np.divide(M, np.maximum(I, 1.0))
        np.fill_diagonal(C, 1.0)
        # Final clusters from hierarchical clustering of consensus distance (1 - C)
        D = squareform(1.0 - C, checks=False)
        Z_fin = linkage(D, method="average")
        labels = fcluster(Z_fin, t=k, criterion="maxclust")
        # PAC in (0.1, 0.9) on upper triangle
        iu = np.triu_indices(n, k=1)
        vals = C[iu]
        pac = float(((vals > 0.1) & (vals < 0.9)).mean())
        sil_c = float(silhouette_score(1.0 - C, labels, metric="precomputed"))
        sil_x = float(silhouette_score(X, labels, metric="euclidean"))
        results[k] = {"C": C, "labels": labels, "pac": pac, "sil_c": sil_c, "sil_x": sil_x}
    return results

X60 = z60.T.values  # 503 x 60
br_cols = [c for c in scores.columns if c.startswith("BR_")]
X7 = zscore_rows(scores[br_cols].T).T.values  # 503 x 7

print("\n=== Consensus Clustering Benchmarks (TCGA-LUAD n=503, 500 resamples) ===")
summary_rows = []
for name, X, meth in [("Core60_KMeans", X60, "kmeans"), ("Core60_Ward", X60, "ward"), ("Branch7_KMeans", X7, "kmeans")]:
    res = consensus_cluster(X, ks=(2, 3, 4, 5), n_rep=500, method=meth, seed=2026)
    for k, d in res.items():
        lbl = d["labels"]
        p_os, chi_os = logrank_multigroup(clin["OS.time"], clin["OS"], lbl)
        # Check KEAP1/NFE2L2, STK11, EGFR, KRAS, TP53 chi-square p
        p_muts = {}
        for g in ["KEAP1", "STK11", "EGFR", "KRAS", "TP53"]:
            sub = clin.dropna(subset=[f"MUT_{g}"])
            ct = pd.crosstab(lbl[sub.index], sub[f"MUT_{g}"])
            p_muts[g] = stats.chi2_contingency(ct)[1] if ct.shape[1] == 2 else 1.0
        sizes = pd.Series(lbl).value_counts().sort_index().to_dict()
        summary_rows.append({"Scheme": name, "k": k, "PAC": round(d["pac"], 4), "Sil_Cons": round(d["sil_c"], 3),
                             "Sil_Feat": round(d["sil_x"], 3), "OS_P": p_os, "KEAP1_P": p_muts["KEAP1"],
                             "STK11_P": p_muts["STK11"], "EGFR_P": p_muts["EGFR"], "KRAS_P": p_muts["KRAS"],
                             "Sizes": str(sizes)})
        print(f"  {name:14s} k={k} | PAC={d['pac']:.4f} SilC={d['sil_c']:.3f} | OS_P={p_os:.4g} | KEAP1={p_muts['KEAP1']:.2e} STK11={p_muts['STK11']:.2e} EGFR={p_muts['EGFR']:.2e} | {sizes}")
        # Save labels and consensus matrix for k=2,3,4
        if k in (2, 3, 4):
            scores[f"{name}_k{k}"] = lbl
            if name in ("Core60_KMeans", "Branch7_KMeans"):
                np.save(os.path.join(OUT, f"ConsensusMat_{name}_k{k}.npy"), d["C"].astype(np.float32))

pd.DataFrame(summary_rows).to_csv(os.path.join(OUT, "TCGA_Consensus_Benchmarks.csv"), index=False)
full_tcga = pd.concat([clin.set_index("patient_id"), scores], axis=1)
full_tcga.to_csv(os.path.join(OUT, "TCGA_DualAxis_Scores_and_Clusters.csv"))
print("Saved TCGA discovery scores & cluster benchmarks to:", OUT)
