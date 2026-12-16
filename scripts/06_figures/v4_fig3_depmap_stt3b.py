#!/usr/bin/env python3
"""V4 JTM-compliant Figure 3: DepMap 24Q4 clean CTRPv2 resistance & 17,787-gene CRISPR STT3B dependency.
No in-figure titles/captions; 170 mm double-column width; .pdf, .tif (LZW 600 DPI), .png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
TBL  = BASE / "results" / "v4_final" / "tables"
OUT  = BASE / "figures" / "v4_jtm"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "axes.linewidth": 0.7, "xtick.major.width": 0.65, "ytick.major.width": 0.65,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4,
    "figure.facecolor": "#ffffff", "axes.facecolor": "#ffffff",
})

INK, MUTED, GRID = "#1e293b", "#64748b", "#e2e8f0"
C_MUT, C_WT, C_UNK = "#b91c1c", "#0f766e", "#94a3b8"
C_POS, C_STT = "#2563eb", "#d97706"

df = pd.read_csv(TBL / "V4_DepMap_CellLine_Clean.csv")
gw = pd.read_csv(TBL / "V4_DepMap_GW_CRISPR_17787.csv")

W_MM, H_MM = 170.0, 146.0
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))

def mm_ax(x, y, w, h):
    return fig.add_axes([x / W_MM, 1.0 - (y + h) / H_MM, w / W_MM, h / H_MM])

def mm_txt(x, y, s, size=8.0, bold=False, color=INK, ha="left", va="top"):
    fig.text(x / W_MM, 1.0 - y / H_MM, s, fontsize=size,
             fontweight="bold" if bold else "normal", color=color, ha=ha, va=va)

def clean_sp(ax):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# --- PANEL A: 2x2 Clean CTRPv2 Resistance (excluding 4 unprofiled models from Double-Neg!) ---
mm_txt(2.5, 3.5, "A", size=10.0, bold=True)
drugs = [("CTRP_ML210", "ML210 AUC"), ("CTRP_ML162", "ML162 AUC"),
         ("CTRP_erastin", "Erastin AUC"), ("CTRP_1S,3R-RSL-3", "RSL3 AUC")]
leg_a = [
    Line2D([0],[0], marker="o", color="w", markerfacecolor=C_WT, ms=3.8, label="No KEAP1/NFE2L2 var."),
    Line2D([0],[0], marker="o", color="w", markerfacecolor=C_MUT, ms=3.8, label="KEAP1/NFE2L2 var."),
    Line2D([0],[0], marker="s", color="w", markerfacecolor=C_UNK, ms=3.5, label="Unprofiled"),
]
fig.legend(handles=leg_a, frameon=False, ncol=3, fontsize=5.1, loc="upper left",
           bbox_to_anchor=(8.5/W_MM, 1.0 - 2.5/H_MM), handletextpad=0.2, columnspacing=0.6)

for idx, (col, ylab) in enumerate(drugs):
    r, c = divmod(idx, 2)
    ax = mm_ax(11.5 + c * 39.5, 10.0 + r * 32.5, 31.0, 24.5)
    sub = df.dropna(subset=["FDS", col]).copy()
    sub_dn = sub[sub["Double_Neg_Known"] == 1]
    sub_mt = sub[(sub["Mut_Profiled"] == 1) & (sub["Double_Neg_Known"] == 0)]
    sub_un = sub[sub["Mut_Profiled"] == 0]
    ax.scatter(sub_un["FDS"], sub_un[col], s=11, c=C_UNK, marker="s", alpha=0.8, edgecolors="white", lw=0.25, zorder=2)
    ax.scatter(sub_wt := sub_dn["FDS"], sub_dn[col], s=12, c=C_WT, alpha=0.82, edgecolors="white", lw=0.25, zorder=3)
    ax.scatter(sub_mt["FDS"], sub_mt[col], s=14, c=C_MUT, alpha=0.90, edgecolors="white", lw=0.3, zorder=4)
    for dat, col_l, ls in [(sub, INK, "-"), (sub_dn, C_WT, "--")]:
        z = np.polyfit(dat["FDS"], dat[col], 1)
        xs = np.linspace(dat["FDS"].min(), dat["FDS"].max(), 50)
        ax.plot(xs, np.polyval(z, xs), color=col_l, lw=0.9, ls=ls, zorder=5)
    ra, pa = stats.pearsonr(sub["FDS"], sub[col])
    rd, pd_ = stats.pearsonr(sub_dn["FDS"], sub_dn[col])
    ymn, ymx = sub[col].min(), sub[col].max(); sp = ymx - ymn
    ax.set_ylim(ymn - 0.07 * sp, ymx + 0.30 * sp)
    ax.text(0.03, 0.97, f"All (n={len(sub)}): r={ra:.2f}, P={pa:.1e}\nNo var. (n={len(sub_dn)}): r={rd:.2f}, P={pd_:.1e}",
            transform=ax.transAxes, va="top", ha="left", fontsize=4.55, color=INK,
            bbox=dict(boxstyle="round,pad=0.15", fc="#ffffff", ec="#cbd5e1", alpha=0.92, lw=0.4))
    ax.set_ylabel(ylab, fontsize=5.7, labelpad=1.0)
    if r == 1: ax.set_xlabel("FDS (Z-score)", fontsize=5.8, labelpad=1.0)
    ax.tick_params(labelsize=5.1); ax.grid(color=GRID, lw=0.35); clean_sp(ax)

# --- PANEL B: 17,787-Gene Genome-Wide CRISPR Volcano (True y = -log10(BH q)) ---
mm_txt(87.5, 3.5, "B", size=10.0, bold=True)
ax_b = mm_ax(96.5, 10.0, 69.5, 57.0)
gw["neglogq"] = -np.log10(np.clip(gw["GW_q"].values, 1e-12, 1.0))
q_thr = -np.log10(0.05)

sig_neg = gw[(gw["GW_q"] < 0.05) & (gw["r_all"] < 0)]
sig_pos = gw[(gw["GW_q"] < 0.05) & (gw["r_all"] > 0)]
bg = gw[gw["GW_q"] >= 0.05]

ax_b.scatter(bg["r_all"], bg["neglogq"], s=4.5, c="#cbd5e1", alpha=0.55, edgecolors="none", rasterized=True, zorder=1)
ax_b.axhline(q_thr, color="#64748b", lw=0.75, ls="--", zorder=2)
ax_b.axvline(0.0, color="#94a3b8", lw=0.6, ls=":", zorder=2)
ax_b.text(0.69, q_thr - 0.04, "BH q = 0.05", ha="right", va="top", fontsize=5.0, color=MUTED, fontweight="bold")

# Reference enzymes & STT3A paralog as diamonds
ref_genes = {"STT3A": ("#0f766e", (-18, 9)), "GPX4": ("#475569", (6, 9)),
             "TXNRD1": ("#475569", (6, -9)), "AIFM2": ("#64748b", (-24, 14)),
             "DHODH": ("#64748b", (14, 16)), "PGD": ("#64748b", (-14, 24))}
for g, (col_g, (dx, dy)) in ref_genes.items():
    row = gw[gw["Gene"] == g].iloc[0]
    ax_b.scatter(row["r_all"], row["neglogq"], s=18, marker="D", c="#ffffff", edgecolors=col_g, lw=0.85, zorder=4)
    ax_b.annotate(g, (row["r_all"], row["neglogq"]), xytext=(dx, dy), textcoords="offset points",
                  fontsize=4.7, color=col_g, arrowprops=dict(arrowstyle="-", color=col_g, lw=0.45))

# All 4 bidirectional GW q < 0.05 hits
ax_b.scatter(sig_neg["r_all"], sig_neg["neglogq"], s=24, c=C_MUT, edgecolors="white", lw=0.5, zorder=5)
stt_row = gw[gw["Gene"] == "STT3B"].iloc[0]
ax_b.scatter(stt_row["r_all"], stt_row["neglogq"], s=52, facecolors="none", edgecolors=C_STT, lw=1.25, zorder=6)
ax_b.scatter(sig_pos["r_all"], sig_pos["neglogq"], s=24, c=C_POS, edgecolors="white", lw=0.5, zorder=5)

hit_ann = [
    ("NFE2L2",  (10, -2),  C_MUT, "bold"),
    ("STT3B",   (12, -2),  C_STT, "bold"),
    ("CLEC18A", (12, 3),   C_MUT, "bold"),
    ("LSMEM2",  (-54, 12), C_POS, "bold"),
]
for g, (dx, dy), col_h, fw in hit_ann:
    row = gw[gw["Gene"] == g].iloc[0]
    lbl = f"{g} (q={row['GW_q']:.4f})" if row["GW_q"] < 0.01 else f"{g} (q={row['GW_q']:.3f})"
    ax_b.annotate(lbl, (row["r_all"], row["neglogq"]), xytext=(dx, dy), textcoords="offset points",
                  fontsize=5.2, fontweight=fw, color=col_h,
                  arrowprops=dict(arrowstyle="-", color=col_h, lw=0.6))

ax_b.text(0.02, 0.04, "17,787 genes tested (n=51)\n3 neg + 1 pos at q<0.05", transform=ax_b.transAxes,
          fontsize=4.9, color=MUTED, va="bottom", ha="left")
ax_b.set_xlim(-0.76, 0.72); ax_b.set_ylim(-0.08, 3.05)
ax_b.set_xlabel("Pearson r (FDS vs Chronos)", fontsize=6.0)
ax_b.set_ylabel(r"$-\log_{10}(\mathrm{genome\text{-}wide\ BH\ } q)$", fontsize=6.0)
ax_b.tick_params(labelsize=5.3); ax_b.grid(color=GRID, lw=0.35); clean_sp(ax_b)

# --- PANEL C: Direct STT3B & NFE2L2 Chronos vs FDS Scatter ---
mm_txt(2.5, 76.5, "C", size=10.0, bold=True)
c_specs = [
    ("CRISPR_STT3B",  "STT3B Chronos",  "STT3B",  C_STT, {"NCI-H2122": (-28, 7), "A549": (-22, 6), "PC-14": (-24, -8)}),
    ("CRISPR_NFE2L2", "NFE2L2 Chronos", "NFE2L2", C_MUT, {"NCI-H2122": (-34, 7), "A549": (-22, 7)}),
]
for idx, (col, ylab, gname, col_h, lab_lines) in enumerate(c_specs):
    ax = mm_ax(11.5 + idx * 39.5, 82.0, 31.0, 52.5)
    sub = df.dropna(subset=["FDS", col]).copy()
    sub_dn = sub[sub["Double_Neg_Known"] == 1]
    sub_mt = sub[sub["Double_Neg_Known"] == 0]
    ax.axhline(0.0, color="#cbd5e1", lw=0.6, ls=":")
    ax.scatter(sub_dn["FDS"], sub_dn[col], s=14, c=C_WT, alpha=0.82, edgecolors="white", lw=0.3, zorder=3)
    ax.scatter(sub_mt["FDS"], sub_mt[col], s=16, c=C_MUT, alpha=0.92, edgecolors="white", lw=0.35, zorder=4)
    for dat, col_l, ls in [(sub, INK, "-"), (sub_dn, C_WT, "--")]:
        z = np.polyfit(dat["FDS"], dat[col], 1)
        xs = np.linspace(dat["FDS"].min(), dat["FDS"].max(), 50)
        ax.plot(xs, np.polyval(z, xs), color=col_l, lw=0.95, ls=ls, zorder=5)
    ymn, ymx = sub[col].min(), sub[col].max(); sp = ymx - ymn
    ax.set_ylim(ymn - 0.08 * sp, ymx + 0.24 * sp)
    gr = gw[gw["Gene"] == gname].iloc[0]
    ax.text(0.97, 0.97,
            f"All (n={int(gr['n_all'])}): r={gr['r_all']:.2f}, q={gr['GW_q']:.4f}\n"
            f"No var. (n={int(gr['n_dn'])}): r={gr['r_dn']:.2f}, q={gr['GW_q_dn']:.3f}",
            transform=ax.transAxes, va="top", ha="right", fontsize=4.6, color=INK,
            bbox=dict(boxstyle="round,pad=0.16", fc="#ffffff", ec="#cbd5e1", alpha=0.92, lw=0.4))
    for nm, (dx, dy) in lab_lines.items():
        m = sub[sub["CellLineName"] == nm]
        if len(m):
            r0 = m.iloc[0]
            ax.annotate(nm, (r0["FDS"], r0[col]), xytext=(dx, dy), textcoords="offset points",
                        fontsize=4.35, color=INK, arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.35))
    ax.set_xlabel("FDS (Z-score)", fontsize=5.9); ax.set_ylabel(ylab, fontsize=5.9, labelpad=1.0)
    ax.tick_params(labelsize=5.2); ax.grid(color=GRID, lw=0.35); clean_sp(ax)

# --- PANEL D: Dependency Specificity & Sensitivity (All vs No-Var & Paralog/Enzyme Controls) ---
mm_txt(87.5, 76.5, "D", size=10.0, bold=True)
ax_d = mm_ax(102.5, 82.0, 44.5, 52.5)
d_genes = [
    ("NFE2L2",  "GW q<0.05", C_MUT),
    ("STT3B",   "GW q<0.05", C_STT),
    ("CLEC18A", "GW q<0.05", C_MUT),
    ("LSMEM2",  "GW q<0.05", C_POS),
    ("STT3A",   "Paralog",   C_WT),
    ("SLC3A2",  "Paralog",   C_WT),
    ("PGD",     "Enzyme",    MUTED),
    ("AIFM2",   "Enzyme",    MUTED),
    ("DHODH",   "Enzyme",    MUTED),
    ("SLC7A11", "Enzyme",    MUTED),
    ("GPX4",    "Enzyme",    MUTED),
    ("TXNRD1",  "Enzyme",    MUTED),
]
ys_d = np.arange(len(d_genes))[::-1]
ax_d.axvline(0.0, color="#64748b", lw=0.7, ls="--", zorder=1)
ax_d.axhline(7.5, color="#cbd5e1", lw=0.6, ls=":")
ax_d.axhline(5.5, color="#cbd5e1", lw=0.6, ls=":")

def fisher_ci(r, n):
    z = np.arctanh(r); se = 1.0 / np.sqrt(n - 3.0)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)

for yi, (g, grp, col) in zip(ys_d, d_genes):
    row = gw[gw["Gene"] == g].iloc[0]
    ra, na, qa = row["r_all"], int(row["n_all"]), row["GW_q"]
    rd = row["r_dn"]
    lo, hi = fisher_ci(ra, na)
    ax_d.plot([lo, hi], [yi, yi], color=col, lw=1.05, zorder=2)
    ax_d.scatter([ra], [yi], s=20, c=col, edgecolors="white", lw=0.35, zorder=4)
    ax_d.scatter([rd], [yi], s=18, marker="D", facecolors="#ffffff", edgecolors=C_WT, lw=0.75, zorder=5)
    qs = f"q={qa:.4f}" if qa < 0.01 else (f"q={qa:.3f}" if qa < 0.05 else f"q={qa:.2f}")
    ax_d.text(1.03, yi, f"{ra:+.2f} ({qs})", transform=ax_d.get_yaxis_transform(),
              va="center", ha="left", fontsize=4.8,
              fontweight="bold" if qa < 0.05 else "normal", color=col if qa < 0.05 else MUTED)

leg_d = [
    Line2D([0],[0], marker="o", color=INK, markerfacecolor=INK, ms=3.5, lw=1.0, label="All (n=48-51, 95% CI)"),
    Line2D([0],[0], marker="D", color="w", markerfacecolor="#fff", markeredgecolor=C_WT, ms=3.5, label="No var. (n=40-42)"),
]
ax_d.legend(handles=leg_d, frameon=False, loc="lower center", ncol=2, fontsize=4.65,
            bbox_to_anchor=(0.58, 1.01), handletextpad=0.25, columnspacing=0.6)
ax_d.set_yticks(ys_d); ax_d.set_yticklabels([x[0] for x in d_genes], fontsize=5.3)
ax_d.set_xlim(-0.88, 0.80); ax_d.set_xticks([-0.8, -0.4, 0.0, 0.4, 0.8])
ax_d.set_xlabel("Pearson r (FDS vs Chronos)", fontsize=5.9)
ax_d.tick_params(labelsize=5.2); ax_d.grid(axis="x", color=GRID, lw=0.35); clean_sp(ax_d)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig3_DepMap_STT3B_Dependency.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig3 (.pdf, .png, .tif)!")
