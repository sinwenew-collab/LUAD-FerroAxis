"""V4 Fig 1 (170 x 150 mm, JTM title-free): TCGA k=2 + FDS strip, 500x consensus, CPTAC 2x2 kappa, 5-GEO KM + cohort forest."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
sys.path.insert(0, str(ROOT / "scripts"))
from composite_style import INK, MUTED, GRID, new_canvas, clean_sp

OUT = ROOT / "figures" / "v4_jtm"
OUT.mkdir(parents=True, exist_ok=True)
T3  = ROOT / "results" / "v3_rebuild" / "tables"
T4  = ROOT / "results" / "v4_final" / "tables"

COL_HI, COL_LO = "#b83a2d", "#245c8a"
tcga  = pd.read_csv(T3 / "V3_TCGA_LUAD_master.csv")
geo   = pd.read_csv(T3 / "V3_POOLED_5GEO_master.csv")
cp    = pd.read_csv(T3 / "V3_CPTAC_KEAP1_WT_Phenocopy_Table.csv")
surv  = pd.read_csv(T4 / "V4_Survival_Master.csv")
bench = pd.read_csv(ROOT / "results/phase2_ecotypes/TCGA_Consensus_Benchmarks.csv")
cmat2 = np.load(ROOT / "results/phase2_ecotypes/ConsensusMat_Branch7_KMeans_k2.npy")

def km_est(t, e, tmax=3.0):
    ord_i = np.argsort(t); t, e = t[ord_i], e[ord_i]
    ut = np.unique(t[(e == 1) & (t <= tmax)])
    times = np.concatenate([[0.0], ut, [tmax]])
    s, var = 1.0, 0.0
    S, lo, hi = [1.0], [1.0], [1.0]
    for tt in ut:
        nr = np.sum(t >= tt); d = np.sum((t == tt) & (e == 1))
        if nr > 0:
            s *= (1.0 - d / nr)
            if nr > d: var += d / (nr * (nr - d))
        se = s * np.sqrt(var)
        S.append(s); lo.append(max(0.0, s - 1.96 * se)); hi.append(min(1.0, s + 1.96 * se))
    S.append(S[-1]); lo.append(lo[-1]); hi.append(hi[-1])
    return times, np.array(S), np.array(lo), np.array(hi)

fig, mm_ax, mm_txt = new_canvas(150.0, 170.0)

# --- PANEL A: TCGA 7-branch heatmap + FDS continuous strip + k=2/k=3/mutation tracks ---
mm_txt(2.5, 4.5, "A", size=10.0, bold=True)
ord_tc = tcga.sort_values(["K2_Ecotype", "FDS_z"], ascending=[True, False]).reset_index(drop=True)
n_s = len(ord_tc); n_hi = int((ord_tc["K2_Ecotype"] == "FDS_High_k2").sum())

# Continuous FDS strip (explicitly showing overlapping FDS range across k=2 groups)
ax_fds = mm_ax(30.0, 3.8, 76.0, 8.5)
cols_fds = [COL_HI if k == "FDS_High_k2" else COL_LO for k in ord_tc["K2_Ecotype"]]
ax_fds.bar(np.arange(n_s), ord_tc["FDS_z"].values, width=1.0, color=cols_fds, edgecolor="none", rasterized=True)
ax_fds.axhline(0, color="#64748b", lw=0.45); ax_fds.axvline(n_hi - 0.5, color="#111111", lw=0.7, ls="--")
ax_fds.set_xlim(-0.5, n_s - 0.5); ax_fds.set_xticks([])
ax_fds.set_ylabel("FDS", fontsize=5.8, labelpad=1.5); ax_fds.tick_params(axis="y", labelsize=5.2)
clean_sp(ax_fds, ("left",))

ax_ann = mm_ax(30.0, 13.0, 76.0, 12.5)
rgb = np.ones((6, n_s, 3))
c_hi, c_lo = np.array([184,58,45])/255, np.array([36,92,138])/255
c_fe = {"FE1_Fortified": np.array([184,58,45])/255, "FE2_Vulnerable": np.array([35,100,170])/255, "FE3_Quiescent": np.array([20,125,112])/255}
for j, r in ord_tc.iterrows():
    rgb[0, j] = c_hi if r["K2_Ecotype"] == "FDS_High_k2" else c_lo
    rgb[1, j] = c_fe[r["K3_Ecotype"]]
    for ri, mc in enumerate(["MUT_KEAP1", "MUT_SMARCA4", "MUT_NFE2L2", "MUT_EGFR"], 2):
        val = r[mc]
        rgb[ri, j] = np.array([0.88,0.90,0.92]) if pd.isna(val) else (np.array([0.12,0.16,0.22]) if val == 1 else np.array([0.96,0.97,0.98]))
ax_ann.imshow(rgb, aspect="auto", interpolation="nearest")
ax_ann.set_yticks(range(6)); ax_ann.set_yticklabels(["k=2 group", "k=3 subtype", "KEAP1 mut", "SMARCA4 mut", "NFE2L2 mut", "EGFR mut"], fontsize=5.6)
ax_ann.set_xticks([]); ax_ann.tick_params(length=0); ax_ann.axvline(n_hi - 0.5, color="#ffffff", lw=0.9)
for s in ax_ann.spines.values(): s.set_linewidth(0.4)

br_cols = ["BR_SystemXc_GSH_GPX4", "BR_FSP1_CoQ10_BH4", "BR_NRF2_Redox_Detox", "BR_IronSeq_MUFA_Shield",
           "BR_PUFA_Peroxidation", "BR_Iron_Ferritinophagy", "BR_Glutaminolysis_Sensitizer"]
br_lbls = ["System Xc-/GSH/GPX4", "FSP1/CoQ10/BH4", "NRF2 Redox/Detox", "Iron Seq./MUFA",
           "PUFA Peroxidation", "Iron/Ferritinophagy", "Glutaminolysis/p53"]
mat = ord_tc[br_cols].T.values
mat_z = np.clip((mat - mat.mean(1, keepdims=True)) / mat.std(1, keepdims=True), -2.2, 2.2)
ax_hm = mm_ax(30.0, 26.2, 76.0, 36.5)
cmap_div = LinearSegmentedColormap.from_list("rb", ["#1d4e89", "#f7f9fb", "#b83a2d"])
im = ax_hm.imshow(mat_z, aspect="auto", cmap=cmap_div, vmin=-2.2, vmax=2.2, interpolation="nearest")
ax_hm.axvline(n_hi - 0.5, color="#111111", lw=0.8, ls="--"); ax_hm.axhline(3.5, color="#111111", lw=0.7)
ax_hm.set_yticks(range(7)); ax_hm.set_yticklabels(br_lbls, fontsize=5.9)
ax_hm.set_xticks([n_hi/2, n_hi + (n_s - n_hi)/2])
ax_hm.set_xticklabels([f"k=2 High (n={n_hi})", f"k=2 Low (n={n_s-n_hi})"], fontsize=6.3, fontweight="bold")
ax_hm.tick_params(axis="x", length=0, pad=2.0)
cax = mm_ax(30.0, 67.0, 26.0, 2.0)
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_ticks([-2, 0, 2]); cb.ax.tick_params(labelsize=5.5, pad=0.8)
mm_txt(57.5, 68.0, "Branch Z-score   |   Black = mut", size=5.6, color=MUTED)

# --- PANEL B: 500x Consensus Stability (k=2) + Consensus Matrix ---
mm_txt(109.0, 4.5, "B", size=10.0, bold=True)
b7 = bench[bench["Scheme"] == "Branch7_KMeans"].sort_values("k")
ax_b1 = mm_ax(117.5, 5.5, 39.5, 25.0)
ax_b1.plot(b7["k"], b7["PAC"], "-o", color=COL_HI, lw=1.4, ms=4.0)
ax_b1.set_ylabel("PAC", fontsize=6.3, color=COL_HI); ax_b1.set_ylim(0, 0.28)
ax_b1.set_xticks([2, 3, 4, 5]); ax_b1.set_xlabel("Clusters (k)", fontsize=6.2, labelpad=1.2)
ax_b1.tick_params(axis="y", colors=COL_HI, labelsize=5.8); ax_b1.tick_params(axis="x", labelsize=5.8)
ax_b1.grid(axis="y", color=GRID, lw=0.45); clean_sp(ax_b1, ("left", "bottom"))
ax_b1r = ax_b1.twinx()
ax_b1r.plot(b7["k"], b7["Sil_Cons"], "-s", color=COL_LO, lw=1.4, ms=3.6)
ax_b1r.set_ylabel("Consensus Sil.", fontsize=6.2, color=COL_LO, labelpad=2.0); ax_b1r.set_ylim(0.60, 1.05)
ax_b1r.tick_params(axis="y", colors=COL_LO, labelsize=5.8)
ax_b1r.spines["top"].set_visible(False); ax_b1r.spines["left"].set_visible(False)
ax_b1.annotate("k=2 (500x)\nPAC=0.039\nC-Sil=0.986", xy=(2.05, 0.042), xytext=(2.85, 0.020),
               fontsize=5.4, fontweight="bold", color=INK, arrowprops=dict(arrowstyle="->", color=INK, lw=0.6))

ax_b2 = mm_ax(124.0, 39.5, 27.5, 25.0)
ord_idx = np.argsort(tcga["K2_Ecotype"].values)
ax_b2.imshow(cmat2[np.ix_(ord_idx, ord_idx)], cmap="Blues", vmin=0, vmax=1, aspect="auto", interpolation="nearest")
ax_b2.set_xticks([]); ax_b2.set_yticks([]); ax_b2.set_xlabel("k = 2 consensus (500x)", fontsize=5.8, labelpad=2.0)
for s in ax_b2.spines.values(): s.set_linewidth(0.5)

# --- PANEL C: CPTAC RNA vs Protein FDS + 2x2 k=2 Concordance Matrix (kappa = 0.648) ---
mm_txt(2.5, 76.0, "C", size=10.0, bold=True)
ax_c = mm_ax(13.0, 80.0, 56.0, 56.0)
r_cp, p_cp = stats.pearsonr(cp["mRNA_FDS"], cp["Prot_FDS"])
rho_cp, _  = stats.spearmanr(cp["mRNA_FDS"], cp["Prot_FDS"])
for grp, col, lbl in [("FDS_High_k2", COL_HI, "RNA High (n=34)"), ("FDS_Low_k2", COL_LO, "RNA Low (n=76)")]:
    sub = cp[cp["mRNA_K2_Ecotype"] == grp]
    ax_c.scatter(sub["mRNA_FDS"], sub["Prot_FDS"], s=16, c=col, alpha=0.82, edgecolors="#ffffff", lw=0.3, label=lbl)
sl, ic = np.polyfit(cp["mRNA_FDS"], cp["Prot_FDS"], 1)
xs = np.linspace(cp["mRNA_FDS"].min(), cp["mRNA_FDS"].max(), 60)
ax_c.plot(xs, sl * xs + ic, color=INK, lw=1.0, ls="--")
ax_c.set_xlabel("mRNA FDS (Z)", fontsize=6.4); ax_c.set_ylabel("TMT Protein FDS (Z)", fontsize=6.4)
ax_c.grid(color=GRID, lw=0.45); clean_sp(ax_c)
ax_c.legend(frameon=False, loc="upper left", fontsize=5.6, handletextpad=0.25)
ct_cp = pd.crosstab(cp["mRNA_K2_Ecotype"], cp["Prot_K2_Ecotype"]).reindex(index=["FDS_High_k2","FDS_Low_k2"], columns=["FDS_High_k2","FDS_Low_k2"])
hh, hl, lh, ll = int(ct_cp.iloc[0,0]), int(ct_cp.iloc[0,1]), int(ct_cp.iloc[1,0]), int(ct_cp.iloc[1,1])
n_tot = hh + hl + lh + ll
po = (hh + ll) / n_tot; pe = ((hh+hl)*(hh+lh) + (lh+ll)*(hl+ll)) / (n_tot**2)
kap = (po - pe) / (1 - pe)
ax_c.text(0.97, 0.04, f"r = {r_cp:.3f} (P = {p_cp:.1e})\nρ = {rho_cp:.3f} | κ = {kap:.3f}\nProt Hi/Lo | RNA Hi: {hh}/{hl}\nProt Hi/Lo | RNA Lo: {lh}/{ll}",
          transform=ax_c.transAxes, ha="right", va="bottom", fontsize=5.1, family="monospace",
          bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#cbd5e1", lw=0.45))

# --- PANEL D: External 5-GEO 3-Year KM + Per-Cohort 3-Yr HR Forest ---
mm_txt(74.0, 76.0, "D", size=10.0, bold=True)
ax_d = mm_ax(82.5, 80.0, 48.0, 48.0)
ge_ok = geo.dropna(subset=["OS", "OS.time"]).copy(); ge_ok = ge_ok[ge_ok["OS.time"] > 0]
ge_ok["T_yr"] = ge_ok["OS.time"] / 365.25
for grp, col, lbl in [("FDS_High_k2", COL_HI, "k=2 High (n=362)"), ("FDS_Low_k2", COL_LO, "k=2 Low (n=914)")]:
    sub = ge_ok[ge_ok["K2_Ecotype"] == grp]
    tt, S, lo, hi = km_est(sub["T_yr"].values, sub["OS"].values, tmax=3.0)
    ax_d.step(tt, S, where="post", color=col, lw=1.35, label=lbl)
    ax_d.fill_between(tt, lo, hi, step="post", color=col, alpha=0.14, lw=0)
ax_d.set_xlim(0, 3.0); ax_d.set_ylim(0.45, 1.02); ax_d.set_xticks([0, 1, 2, 3])
ax_d.set_xlabel("Time (Years)", fontsize=6.3); ax_d.set_ylabel("3-Year OS Probability", fontsize=6.3)
ax_d.grid(color=GRID, lw=0.45); clean_sp(ax_d)
ax_d.legend(frameon=False, loc="lower left", fontsize=5.5, bbox_to_anchor=(0.0, 0.22))
r_k2 = surv[(surv["Group"]=="5-GEO-Pooled") & (surv["Model"]=="Strat_K2") & (surv["Horizon"]=="3yr")].iloc[0]
r_mv = surv[(surv["Group"]=="4-GEO-Adj") & (surv["Model"]=="MV_K2_Stage4_Age_Sex") & (surv["Horizon"]=="3yr")].iloc[0]
ax_d.text(0.03, 0.04, f"5-GEO strat: HR={r_k2['HR']:.2f} ({r_k2['CI_lo']:.2f}-{r_k2['CI_hi']:.2f})\n4-GEO adj*: HR={r_mv['HR']:.2f} ({r_mv['CI_lo']:.2f}-{r_mv['CI_hi']:.2f})",
          transform=ax_d.transAxes, ha="left", va="bottom", fontsize=5.0,
          bbox=dict(boxstyle="round,pad=0.20", fc="#fff8f6", ec="#e2b8b3", lw=0.45))

# Compact risk table beneath KM
ax_rk = mm_ax(82.5, 134.5, 48.0, 11.0); ax_rk.set_xlim(0, 3.0); ax_rk.set_ylim(-0.5, 1.5); ax_rk.axis("off")
mm_txt(75.0, 133.2, "At risk", size=5.2, bold=True, color=MUTED)
for yi, (grp, col, sh) in enumerate([("FDS_High_k2", COL_HI, "Hi"), ("FDS_Low_k2", COL_LO, "Lo")]):
    sub = ge_ok[ge_ok["K2_Ecotype"] == grp]; yp = 0.95 - yi * 0.85
    ax_rk.text(-0.18, yp, sh, ha="right", va="center", fontsize=5.4, fontweight="bold", color=col)
    for t0 in (0, 1, 2, 3): ax_rk.text(t0, yp, str(int((sub["T_yr"] >= t0).sum())), ha="center", va="center", fontsize=5.4, color=INK)

# Per-cohort 3-yr HR mini-forest plot (right of KM)
ax_f = mm_ax(143.5, 80.0, 23.0, 48.0)
cohs = [("GSE68465", "Uni_K2", "GSE68465"), ("GSE72094", "Uni_K2", "GSE72094"), ("GSE31210", "Uni_K2", "GSE31210"),
        ("GSE50081", "Uni_K2", "GSE50081"), ("GSE30219", "Uni_K2", "GSE30219"), ("5-GEO-Pooled", "Strat_K2", "5-GEO"), ("4-GEO-Adj", "MV_K2_Stage4_Age_Sex", "4-GEO adj*")]
ys_f = np.arange(len(cohs))[::-1]
ax_f.axvline(1.0, color="#64748b", lw=0.65, ls="--")
for yi, (g, m, lbl) in zip(ys_f, cohs):
    r = surv[(surv["Group"]==g) & (surv["Model"]==m) & (surv["Horizon"]=="3yr")].iloc[0]
    is_p = g in ("5-GEO-Pooled", "4-GEO-Adj")
    col = COL_HI if is_p else INK
    ax_f.errorbar(r["HR"], yi, xerr=[[r["HR"]-r["CI_lo"]], [r["CI_hi"]-r["HR"]]], fmt="D" if is_p else "o",
                  color=col, ecolor=col, ms=3.5 if is_p else 2.8, elinewidth=1.0, capsize=1.6)
ax_f.axhline(1.5, color=GRID, lw=0.6)
ax_f.set_yticks(ys_f); ax_f.set_yticklabels([x[2] for x in cohs], fontsize=5.3)
ax_f.set_xscale("log"); ax_f.set_xlim(0.32, 9.0); ax_f.set_xticks([0.5, 1.0, 2.0, 4.0])
ax_f.xaxis.set_major_formatter(plt.FormatStrFormatter("%.1f")); ax_f.xaxis.set_minor_formatter(plt.NullFormatter())
ax_f.tick_params(axis="x", which="minor", length=0); ax_f.tick_params(labelsize=5.2)
ax_f.set_xlabel("3-Yr HR (k=2)", fontsize=5.8); ax_f.grid(axis="x", color=GRID, lw=0.4); clean_sp(ax_f)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig1_DualAxis_k2_CPTAC_3yrOS.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig1 (.pdf, .png, .tif)!")
