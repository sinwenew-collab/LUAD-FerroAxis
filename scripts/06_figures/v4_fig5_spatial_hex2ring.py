#!/usr/bin/env python3
"""V4 JTM-compliant Figure 5: 10-Slice Visium Spatial Niches + Equal-Purity In-Spot & Strict Hexagonal 2-Ring.
Fixes: strict Visium hex 2-ring (3*drow^2 + dcol^2 <= 16), Primary (n=8) vs LN Met (n=2) visual & stat stratification,
terminology de-overclaiming (B/TLS -> 2-gene B; Immune_TLS -> Lymph.-enr.).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
sys.path.insert(0, str(ROOT / "scripts"))
from composite_style import INK, MUTED, GRID, new_canvas, clean_sp

OUT  = ROOT / "figures" / "v4_jtm"
P5   = ROOT / "results" / "phase5_spatial"
TBL  = ROOT / "results" / "v4_final" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

spots = pd.read_csv(P5 / "GSE343118_All10Slices_Spots_Deconv_Scored.csv.gz", index_col=0)
df_sp = pd.read_csv(TBL / "V4_Spatial_10Slice_Hex2Ring.csv")
is_prim = (df_sp["Tissue_Type"] == "Primary").values

C_HI, C_LO = "#b83a2d", "#245c8a"
NICHE_PAL = {"Tumor_Core": "#b83a2d", "Invasive_Boundary": "#e07a2f", "CAF_Stroma": "#64748b",
             "Immune_TLS_Niche": "#245c8a", "Mixed_TME": "#cbd5e1"}

fig, mm_ax, mm_txt = new_canvas(150.0, 170.0)

# --- PANEL A (Top): Representative Primary (SMC-51) & LN Met (LUAD-LN1) Visium Maps ---
mm_txt(2.5, 4.0, "A", size=10.0, bold=True)
show = [("GSM9946382_LUAD-SMC-51", "SMC-51\nPrimary\n(4,869)"),
        ("GSM9946387_LUAD-LN1",    "LUAD-LN1\nLN Met\n(6,909)")]
col_titles = ["Niche", "FDS", "Malignant", "B cells"]
for ri, (sid, rlbl) in enumerate(show):
    sub = spots[spots["Slice"] == sid]
    x, y = sub["pxl_col_in_fullres"].values, -sub["pxl_row_in_fullres"].values
    psz = 0.85 if len(sub) > 5500 else 1.25
    mm_txt(3.2, 20.5 + ri * 31.0, rlbl, size=5.5, bold=True, color=INK, ha="left", va="center")
    a0 = mm_ax(22.5, 7.0 + ri * 31.0, 29.0, 27.5)
    for ni, col in NICHE_PAL.items():
        mk = sub["Spatial_Niche"].values == ni
        if mk.any(): a0.scatter(x[mk], y[mk], s=psz, c=col, edgecolors="none", rasterized=True)
    a0.set_aspect("equal"); a0.axis("off")
    if ri == 0: a0.set_title(col_titles[0], fontsize=6.3, fontweight="bold", pad=2.0)

    specs = [("FDS_slice", "RdYlBu_r", -0.65, 0.75), ("Prop_Malignant", "Reds", 0.0, 0.75), ("Prop_B_Cells", "Blues", 0.0, 0.25)]
    for ci, (col, cm, vmin, vmax) in enumerate(specs, 1):
        ax = mm_ax(22.5 + ci * 36.0, 7.0 + ri * 31.0, 29.0, 27.5)
        sc = ax.scatter(x, y, c=sub[col].values, cmap=cm, vmin=vmin, vmax=vmax, s=psz, edgecolors="none", rasterized=True)
        ax.set_aspect("equal"); ax.axis("off")
        if ri == 0: ax.set_title(col_titles[ci], fontsize=6.3, fontweight="bold", pad=2.0)
        if ri == 1:
            cax = mm_ax(24.5 + ci * 36.0, 66.5, 24.0, 1.8)
            cb = fig.colorbar(sc, cax=cax, orientation="horizontal", ticks=[vmin, vmax])
            cb.ax.tick_params(labelsize=5.1, pad=0.8)

leg_items = [Patch(fc=c, label=l) for l, c in [("Core","#b83a2d"),("Bound.","#e07a2f"),("CAF","#64748b"),("Lymph.-enr.","#245c8a"),("Mixed","#cbd5e1")]]
ax_lg = mm_ax(2.0, 65.5, 62.0, 4.5); ax_lg.axis("off")
ax_lg.legend(handles=leg_items, ncol=5, frameon=False, loc="center left", fontsize=4.9, handlelength=0.8, columnspacing=0.55, handletextpad=0.25)

# Shared legend for Panels B & C (Primary n=8 solid circles vs LN Met n=2 dashed squares)
leg_bc = [
    Line2D([0],[0], color=INK, lw=1.0, ls="-",  marker="o", ms=3.0, mfc=INK, mec="w", label="Primary LUAD (n=8)"),
    Line2D([0],[0], color=INK, lw=0.9, ls="--", marker="s", ms=2.9, mfc=INK, mec="w", label="LN Met (n=2)"),
    Line2D([0],[0], color="w", marker="o", ms=3.5, mfc=C_LO, label="Low-FDS"),
    Line2D([0],[0], color="w", marker="o", ms=3.5, mfc=C_HI, label="High-FDS"),
]
fig.legend(handles=leg_bc, frameon=False, ncol=4, fontsize=5.0, loc="upper center",
           bbox_to_anchor=(0.50, 1.0 - 72.2/150.0), handlelength=2.0, columnspacing=1.1, handletextpad=0.35)

def plot_paired_slope(ax, v_lo, v_hi, ylab, dir_down=True, col_sig=C_LO):
    p_all = stats.wilcoxon(v_hi, v_lo).pvalue
    p_pri = stats.wilcoxon(v_hi[is_prim], v_lo[is_prim]).pvalue
    for y0, y1, pr in zip(v_lo, v_hi, is_prim):
        ok = (y1 < y0) if dir_down else (y1 > y0)
        c_ln = col_sig if (ok and col_sig != MUTED) else "#94a3b8"
        ax.plot([0, 1], [y0, y1], color=c_ln, lw=0.9 if pr else 0.75, ls="-" if pr else "--", alpha=0.85, zorder=2)
        mk = "o" if pr else "s"
        ax.scatter([0], [y0], s=13 if pr else 12, marker=mk, c=C_LO, edgecolors="#ffffff", lw=0.35, zorder=4)
        ax.scatter([1], [y1], s=13 if pr else 12, marker=mk, c=C_HI, edgecolors="#ffffff", lw=0.35, zorder=4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Lo", "Hi"], fontsize=5.6)
    ax.set_xlim(-0.28, 1.28); ax.set_ylabel(ylab, fontsize=5.5, labelpad=0.9)
    if col_sig == MUTED:
        s1 = f"All P={p_all:.2f}"
        s2 = f"P8 P={p_pri:.2f}"
        tc = MUTED
    else:
        n_a = int((v_hi < v_lo).sum()) if dir_down else int((v_hi > v_lo).sum())
        n_p = int((v_hi[is_prim] < v_lo[is_prim]).sum()) if dir_down else int((v_hi[is_prim] > v_lo[is_prim]).sum())
        s1 = f"All {n_a}/10 P={p_all:.4f}" if p_all < 0.01 else f"All {n_a}/10 P={p_all:.3f}"
        s2 = f"P8 {n_p}/8 P={p_pri:.4f}" if p_pri < 0.01 else (f"P8 {n_p}/8 P={p_pri:.3f}" if p_pri < 0.05 else f"P8 {n_p}/8 P={p_pri:.2f}")
        tc = col_sig if p_all < 0.05 else MUTED
    ax.text(0.5, 1.03, f"{s1}\n{s2}", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=4.55, fontweight="bold" if (col_sig != MUTED and p_all < 0.05) else "normal", color=tc)
    ax.tick_params(labelsize=5.1); ax.grid(axis="y", color=GRID, lw=0.4); clean_sp(ax)

# --- PANEL B (Bottom Left): Equal-Malignant-Purity In-Spot Paired Verification ---
mm_txt(2.5, 78.5, "B", size=10.0, bold=True)
spot_specs = [
    ("Spot_Prop_Malignant", "Purity (%)",    100.0, False, MUTED),
    ("Spot_Prop_B_Cells",   "B cells (%)",   100.0, True,  C_LO),
    ("Spot_TwoGene_B_sig",  "2-gene B (Z)",  1.0,   True,  C_LO),
    ("Spot_Prop_Myeloid",   "Myeloid (%)",   100.0, False, C_HI),
]
for idx, (col, ylab, mult, ddn, cs) in enumerate(spot_specs):
    ax = mm_ax(10.5 + idx * 21.0, 90.0, 13.5, 50.5)
    plot_paired_slope(ax, df_sp[f"{col}_lo"].values * mult, df_sp[f"{col}_hi"].values * mult, ylab, ddn, cs)

# --- PANEL C (Bottom Right): Strict Visium Hexagonal 2-Ring (3*drow^2 + dcol^2 <= 16) ---
mm_txt(94.5, 78.5, "C", size=10.0, bold=True)
nbr_specs = [
    ("Hex2_Prop_Malignant", "Hex 2-ring purity (%)", 100.0, False, MUTED),
    ("Hex2_Prop_B_Cells",   "Hex 2-ring B (%)",      100.0, True,  C_LO),
    ("Hex2_TwoGene_B_sig",  "Hex 2-ring 2g B (Z)",   1.0,   True,  C_LO),
]
for idx, (col, ylab, mult, ddn, cs) in enumerate(nbr_specs):
    ax = mm_ax(104.5 + idx * 22.0, 90.0, 14.5, 50.5)
    plot_paired_slope(ax, df_sp[f"{col}_lo"].values * mult, df_sp[f"{col}_hi"].values * mult, ylab, ddn, cs)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig5_Spatial_Hex2Ring_BCell.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig5 (.pdf, .png, .tif)!")
