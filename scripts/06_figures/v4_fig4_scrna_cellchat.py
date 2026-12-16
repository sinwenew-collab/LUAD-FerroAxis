#!/usr/bin/env python3
"""V4 JTM-compliant Figure 4: Single-cell FDS state sensitivity (incl. raw-count pseudobulk) & CellChat v2.
Fixes: dynamic group sample sizes (11, 11, 10, 7), cell-mean vs pseudobulk tS1-tS2 panel, ND labels for 0.0 CellChat.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
sys.path.insert(0, str(ROOT / "scripts"))
from composite_style import INK, MUTED, GRID, new_canvas, clean_sp

OUT = ROOT / "figures" / "v4_jtm"
TBL = ROOT / "results" / "v4_final" / "tables"
P4  = ROOT / "results" / "phase4_scrna"
AUD = ROOT / "results" / "V3_Audit_20261214"
OUT.mkdir(parents=True, exist_ok=True)

tl_all = pd.read_csv(P4 / "GSE131907_tLung_AllCells_with_TumorGroup.csv", index_col=0)
tvn    = pd.read_csv(P4 / "GSE131907_PatientLevel_TumorVsNormal_Epi.csv")
tvn["DonorKey"] = tvn["Sample"].str.extract(r"(\d+)$")
traj   = pd.read_csv(P4 / "GSE131907_Malignant_DPT_Trajectory.csv", index_col=0)
pat4   = pd.read_csv(P4 / "GSE131907_Unified_Normal_Primary_mLN_PatientMeans.csv")
pb_raw = pd.read_csv(AUD / "pseudobulk_scores.csv")
pb_raw[["Donor", "State"]] = pb_raw.iloc[:, 0].str.split("~", expand=True)
pb_raw[["Donor", "State", "FDS", "FVS", "NRF2_5", "Net", "cells"]].to_csv(
    TBL / "V4_scRNA_Pseudobulk_tS1_tS2.csv", index=False)
hi     = pd.read_csv(P4 / "CellChat_LR_HighDefense.csv")
lo     = pd.read_csv(P4 / "CellChat_LR_LowDefense.csv")

C_HI, C_LO = "#b83a2d", "#245c8a"
fig, mm_ax, mm_txt = new_canvas(150.0, 170.0)

# --- PANEL A (Top Left): Lineage FDS + 10-Donor Paired Normal vs Tumor ---
mm_txt(2.5, 4.0, "A", size=10.0, bold=True)

ax_ln = mm_ax(20.5, 7.0, 29.0, 52.5)
ord_ct = tl_all.groupby("Cell_type")["FDS_all"].median().sort_values(ascending=True).index.tolist()
for i, ct in enumerate(ord_ct):
    vv = tl_all.loc[tl_all["Cell_type"] == ct, "FDS_all"].values
    q25, q50, q75 = np.percentile(vv, [25, 50, 75])
    col = C_HI if "Epithelial" in ct else "#2d5a73"
    ax_ln.plot([q25, q75], [i, i], color=col, lw=2.0, solid_capstyle="butt")
    ax_ln.scatter([q50], [i], s=19, color=col, edgecolors="#ffffff", lw=0.45, zorder=4)
ax_ln.axvline(0, color=MUTED, ls="--", lw=0.6)
ax_ln.set_yticks(range(len(ord_ct)))
ax_ln.set_yticklabels([c.replace(" cells", "").replace(" lymphocytes", " cells") for c in ord_ct], fontsize=5.7)
ax_ln.set_xlim(-0.48, 0.48); ax_ln.set_xlabel("FDS (median & IQR)", fontsize=5.9)
ax_ln.tick_params(labelsize=5.3); ax_ln.grid(axis="x", color=GRID, lw=0.4); clean_sp(ax_ln)

n_df = tvn[tvn["Sample_Origin"] == "nLung"].set_index("DonorKey")
t_df = tvn[tvn["Sample_Origin"] == "tLung"].set_index("DonorKey")
p_ids = sorted(n_df.index.intersection(t_df.index))
for k, (col, ylab) in enumerate([("FDS_epi", "Epithelial FDS"), ("BR_NRF2_Redox_Detox", "NRF2 / redox")]):
    a = mm_ax(58.0 + k * 23.0, 10.0, 14.5, 49.0)
    vn, vt = n_df.loc[p_ids, col].values, t_df.loc[p_ids, col].values
    for y0, y1 in zip(vn, vt): a.plot([0, 1], [y0, y1], color="#9aa7b3", lw=0.75, zorder=2)
    a.scatter(np.zeros(len(p_ids)), vn, s=13, color=C_LO, edgecolors="#ffffff", lw=0.35, zorder=4)
    a.scatter(np.ones(len(p_ids)),  vt, s=13, color=C_HI, edgecolors="#ffffff", lw=0.35, zorder=4)
    p_w = stats.wilcoxon(vt, vn).pvalue
    a.set_xticks([0, 1]); a.set_xticklabels(["Norm", "Tum"], fontsize=5.7)
    a.set_ylabel(ylab, fontsize=5.6, labelpad=1.0); a.set_xlim(-0.25, 1.25)
    a.text(0.5, 1.03, f"{int((vt>vn).sum())}/10\nP={p_w:.4f}", transform=a.transAxes,
           ha="center", va="bottom", fontsize=4.9, fontweight="bold", color=INK)
    a.tick_params(labelsize=5.3); a.grid(axis="y", color=GRID, lw=0.4); clean_sp(a)

# --- PANEL B (Top Right): Malignant UMAP + Cell-Mean vs Pseudobulk tS1-tS2 + Corrected Group Sizes ---
mm_txt(98.5, 4.0, "B", size=10.0, bold=True)

a_u = mm_ax(102.0, 7.5, 21.0, 24.0)
ord_f = np.argsort(traj["FDS_epi"].values)
sc_u = a_u.scatter(traj["UMAP1"].values[ord_f], traj["UMAP2"].values[ord_f], c=traj["FDS_epi"].values[ord_f],
                   cmap="RdYlBu_r", vmin=-0.55, vmax=0.55, s=1.2, alpha=0.82, edgecolors="none", rasterized=True)
a_u.set_xticks([]); a_u.set_yticks([])
a_u.set_xlabel("UMAP 1", fontsize=5.3, labelpad=1.2); a_u.set_ylabel("UMAP 2", fontsize=5.3, labelpad=1.2)
clean_sp(a_u, ("left", "bottom"))
cax_u = mm_ax(123.6, 9.5, 1.7, 20.0)
cbu = fig.colorbar(sc_u, cax=cax_u, extend="both", ticks=[-0.5, 0, 0.5]); cbu.ax.tick_params(labelsize=4.8, pad=1)
mm_txt(124.5, 6.2, "FDS", size=5.0, color=MUTED, ha="center")

# Paired tS1 vs tS2: Cell-mean FDS (left) & Raw-count Pseudobulk FDS (right)
a_cm = mm_ax(137.0, 10.0, 11.5, 21.5)
s12 = traj[traj["Cell_subtype"].isin(["tS1", "tS2"])].groupby(["Sample", "Cell_subtype"])["FDS_epi"].mean().unstack().dropna()
for _, r in s12.iterrows():
    a_cm.plot([0, 1], [r["tS1"], r["tS2"]], "-o", color=C_HI, lw=0.75, ms=2.2, markeredgecolor="#fff", markeredgewidth=0.25)
p_cm = stats.wilcoxon(s12["tS2"], s12["tS1"]).pvalue
a_cm.set_xticks([0, 1]); a_cm.set_xticklabels(["tS1", "tS2"], fontsize=5.4); a_cm.set_xlim(-0.25, 1.25)
a_cm.set_ylabel("Cell-mean", fontsize=5.2, labelpad=0.8)
a_cm.text(0.5, 1.04, f"10/10\nP={p_cm:.4f}", transform=a_cm.transAxes, ha="center", va="bottom", fontsize=4.65, fontweight="bold", color=C_HI)
a_cm.tick_params(labelsize=5.0); a_cm.grid(axis="y", color=GRID, lw=0.35); clean_sp(a_cm)

a_pb = mm_ax(156.5, 10.0, 11.5, 21.5)
pv = pb_raw.pivot(index="Donor", columns="State", values=["FDS", "cells"])
for d in pv.index:
    y0, y1 = pv.loc[d, ("FDS", "tS1")], pv.loc[d, ("FDS", "tS2")]
    ok20 = (pv.loc[d, ("cells", "tS1")] >= 20) and (pv.loc[d, ("cells", "tS2")] >= 20)
    a_pb.plot([0, 1], [y0, y1], "-o" if ok20 else "--o", color="#0f766e" if ok20 else "#94a3b8",
              lw=0.8 if ok20 else 0.65, ms=2.2, markeredgecolor="#fff", markeredgewidth=0.25)
p_pb = stats.wilcoxon(pv[("FDS", "tS2")], pv[("FDS", "tS1")]).pvalue
pv20 = pv[(pv[("cells", "tS1")] >= 20) & (pv[("cells", "tS2")] >= 20)]
p_20 = stats.wilcoxon(pv20[("FDS", "tS2")], pv20[("FDS", "tS1")]).pvalue
a_pb.set_xticks([0, 1]); a_pb.set_xticklabels(["tS1", "tS2"], fontsize=5.4); a_pb.set_xlim(-0.25, 1.25)
a_pb.set_ylabel("Pseudobulk", fontsize=5.2, labelpad=0.8)
a_pb.text(0.5, 1.04, f"8/10 P={p_pb:.3f}\n≥20c: 7/8 P={p_20:.3f}", transform=a_pb.transAxes,
          ha="center", va="bottom", fontsize=4.4, fontweight="bold", color="#0f766e")
a_pb.tick_params(labelsize=5.0); a_pb.grid(axis="y", color=GRID, lw=0.35); clean_sp(a_pb)

# Cross-sectional Normal / tS1 / tS2-3 | Separate mLN (dynamically verified n=11, 11, 10, 7!)
a_m = mm_ax(109.5, 39.5, 58.0, 21.5)
stages = [("1_Normal_Lung", "Normal", C_LO), ("2_Primary_tS1", "Primary tS1", "#147d70"),
          ("3_Primary_tS2_tS3", "Primary tS2/3", "#d9822b"), ("4_LN_Metastasis", "mLN*", "#7b3fa0")]
rng = np.random.default_rng(11)
pos_x = [0, 1, 2, 3.2]
xlabels = []
for xi, (sg, nm, c) in zip(pos_x, stages):
    vv = pat4.loc[pat4["Stage_Group"] == sg, "FDS"].values
    a_m.scatter(xi + rng.uniform(-0.14, 0.14, len(vv)), vv, s=11, color=c, alpha=0.85, edgecolors="#ffffff", lw=0.3, zorder=3)
    a_m.hlines(np.median(vv), xi - 0.28, xi + 0.28, color=INK, lw=1.25, zorder=4)
    xlabels.append(f"{nm}\n(n={len(vv)})")
p_mln = stats.mannwhitneyu(pat4.loc[pat4["Stage_Group"]=="3_Primary_tS2_tS3","FDS"],
                           pat4.loc[pat4["Stage_Group"]=="4_LN_Metastasis","FDS"]).pvalue
a_m.axvline(2.6, color=MUTED, ls="--", lw=0.6)
a_m.set_ylim(-0.26, 0.62); a_m.set_xticks(pos_x); a_m.set_xticklabels(xlabels, fontsize=5.3)
a_m.set_ylabel("Patient FDS", fontsize=5.6, labelpad=1.0); a_m.tick_params(labelsize=5.2)
a_m.grid(axis="y", color=GRID, lw=0.4); clean_sp(a_m)
a_m.text(0.02, 0.96, f"tS2/3 vs mLN: P={p_mln:.2f} (*separate donors)\nPaired cell-mean FDS−FVS: NS (P=0.16)",
         transform=a_m.transAxes, ha="left", va="top", fontsize=4.55, color=MUTED)

# --- PANEL C (Bottom Left): 8x8 Group-Pooled CellChat v2 Differential Matrix (High - Low FDS) ---
mm_txt(2.5, 74.5, "C", size=10.0, bold=True)
lineages = ["B_Cells", "CAF_Fibro", "Endothelial", "Malignant", "Mast", "Myeloid", "NK_Cells", "T_Cells"]
l_disp   = ["B cells", "CAF", "Endoth.", "Malig.", "Mast", "Myeloid", "NK", "T cells"]
m_hi = hi.pivot_table(index="source", columns="target", values="prob", aggfunc="sum", fill_value=0.0).reindex(index=lineages, columns=lineages, fill_value=0.0)
m_lo = lo.pivot_table(index="source", columns="target", values="prob", aggfunc="sum", fill_value=0.0).reindex(index=lineages, columns=lineages, fill_value=0.0)
diff = (m_hi - m_lo) * 1e3

a_cc = mm_ax(17.0, 79.0, 52.5, 53.0)
vmax = float(np.percentile(np.abs(diff.values), 98))
im_cc = a_cc.imshow(diff.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
a_cc.set_xticks(range(8)); a_cc.set_yticks(range(8))
a_cc.set_xticklabels(l_disp, rotation=38, ha="right", fontsize=5.8)
a_cc.set_yticklabels(l_disp, fontsize=5.8)
a_cc.set_xlabel("Receiver lineage", fontsize=6.2, labelpad=1.5)
a_cc.set_ylabel("Sender lineage", fontsize=6.2, labelpad=1.5)
for sp in a_cc.spines.values(): sp.set_linewidth(0.45)
cax_cc = mm_ax(71.5, 83.0, 2.2, 45.0)
cb_c = fig.colorbar(im_cc, cax=cax_cc, extend="both")
cb_c.ax.tick_params(labelsize=5.4, length=1.6, pad=1)
cb_c.set_label(r"$\Delta$ Prob ($\times 10^{-3}$)", fontsize=5.9)

# --- PANEL D (Bottom Right): 7-Pair L-R Weights (explicitly marking undetected 0.0 as ND) ---
mm_txt(85.5, 74.5, "D", size=10.0, bold=True)
key_lrs = [
    ("Myeloid",   "T_Cells", "SPP1 - CD44",    "Myeloid→T: SPP1–CD44"),
    ("CAF_Fibro", "T_Cells", "COL1A2 - CD44",  "CAF→T: COL1A2–CD44"),
    ("CAF_Fibro", "T_Cells", "COL1A1 - CD44",  "CAF→T: COL1A1–CD44"),
    ("CAF_Fibro", "T_Cells", "FN1 - CD44",     "CAF→T: FN1–CD44"),
    ("Malignant", "T_Cells", "MDK - NCL",      "Malig→T: MDK–NCL"),
    ("B_Cells",   "Myeloid", "HLA-DRA - CD4",  "B→Myeloid: HLA-DRA–CD4"),
    ("B_Cells",   "Myeloid", "HLA-DRB1 - CD4", "B→Myeloid: HLA-DRB1–CD4"),
]
def gp(df_, s, t, lr):
    h = df_[(df_["source"] == s) & (df_["target"] == t) & (df_["interaction_name_2"] == lr)]
    return float(h["prob"].max()) * 1e3 if len(h) else 0.0

vals_lo = np.array([gp(lo, s, t, lr) for s, t, lr, _ in key_lrs])
vals_hi = np.array([gp(hi, s, t, lr) for s, t, lr, _ in key_lrs])
a_lr = mm_ax(125.0, 80.5, 42.5, 55.5)
ys_lr = np.arange(len(key_lrs))[::-1]
a_lr.barh(ys_lr + 0.17, vals_hi, height=0.32, color=C_HI, label="High-FDS (n=6)")
a_lr.barh(ys_lr - 0.17, vals_lo, height=0.32, color=C_LO, alpha=0.72, label="Low-FDS (n=5)")
for yi, vh, vl in zip(ys_lr, vals_hi, vals_lo):
    mx = max(vh, vl)
    sh = "ND" if vh == 0.0 else f"{vh:.1f}"
    sl = "ND" if vl == 0.0 else f"{vl:.1f}"
    tag = "↑" if vh > vl else "↓"
    col = C_HI if vh > vl else C_LO
    a_lr.text(mx + 0.4, yi, f"{sh} vs {sl} {tag}", va="center", ha="left", fontsize=5.0, fontweight="bold", color=col)
a_lr.axhline(1.5, color="#94a3b8", lw=0.6, ls="--")
a_lr.set_yticks(ys_lr); a_lr.set_yticklabels([x[3] for x in key_lrs], fontsize=5.5)
a_lr.set_xlim(0, max(vals_hi.max(), vals_lo.max()) * 1.56)
a_lr.set_xlabel(r"Pooled CellChat Prob ($\times 10^{-3}$)", fontsize=6.0)
a_lr.tick_params(labelsize=5.3); a_lr.grid(axis="x", color=GRID, lw=0.4); clean_sp(a_lr)
a_lr.legend(frameon=False, loc="lower center", ncol=2, fontsize=5.0, bbox_to_anchor=(0.35, 1.01), handlelength=0.95, columnspacing=0.6)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig4_scRNA_StateSensitivity_CellChat.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig4 (.pdf, .png, .tif)!")
