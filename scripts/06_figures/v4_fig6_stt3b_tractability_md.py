#!/usr/bin/env python3
"""V4 JTM-compliant Figure 6 (170 x 178 mm): STT3B target prioritization, OST complex specificity,
FIN resistance coupling, dual-isoform OST inhibitor compatibility, and 400 ns explicit-POPC membrane MD.
No in-figure titles/captions; embedded Arial; .pdf (600 DPI), .tif (600 DPI LZW <10MB), .png (450 DPI).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
sys.path.insert(0, str(ROOT / "scripts"))
from composite_style import INK, MUTED, GRID, new_canvas, clean_sp

TBL = ROOT / "results" / "v4_final" / "tables"
OUT = ROOT / "figures" / "v4_jtm"
OUT.mkdir(parents=True, exist_ok=True)

ost  = pd.read_csv(TBL / "V4_OST_12Subunit_Panel.csv")
rob  = pd.read_csv(TBL / "V4_STT3B_PartialCorr_Robustness.csv")
fin  = pd.read_csv(TBL / "V4_FIN_STT3B_Coupling.csv")
cl   = pd.read_csv(TBL / "V4_DepMap_CellLine_Clean.csv")
dock = pd.read_csv(TBL / "V4_OST_KnownInhibitors_DualIsoform_Docking.csv")
ts   = pd.read_csv(TBL / "V4_MD_400ns_TimeSeries.csv")
pr   = pd.read_csv(TBL / "V4_MD_NGI1_PerResidue_Energy.csv")

C_STT, C_MUT, C_WT, C_BLU, C_AMB = "#b91c1c", "#b91c1c", "#0f766e", "#2563eb", "#d97706"
fig, mm_ax, mm_txt = new_canvas(178.0, 170.0)

def fisher_ci(r, n):
    z = np.arctanh(np.clip(r, -0.999, 0.999)); se = 1.0 / np.sqrt(max(n - 3.0, 1.0))
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)

# --- PANEL A (Top-Left): 12-Subunit OST Complex FDS Dependency Profile ---
mm_txt(2.5, 3.5, "A", size=10.0, bold=True)
ost = ost.sort_values("r_all", ascending=True).reset_index(drop=True)
ax_a = mm_ax(17.5, 8.5, 42.0, 47.0)
ys_a = np.arange(len(ost))[::-1]
ax_a.axvline(0.0, color="#64748b", lw=0.7, ls="--")
for yi, (_, r) in zip(ys_a, ost.iterrows()):
    g, ra, na, qa = r["Gene"], r["r_all"], int(r["n_all"]), r["GW_q"]
    lo, hi = fisher_ci(ra, na)
    col = C_STT if g == "STT3B" else (C_WT if g == "STT3A" else MUTED)
    ax_a.plot([lo, hi], [yi, yi], color=col, lw=1.1 if g == "STT3B" else 0.85, zorder=2)
    ax_a.scatter([ra], [yi], s=22 if g == "STT3B" else 15, c=col, edgecolors="white", lw=0.35, zorder=4)
    qs = f"q={qa:.4f}" if qa < 0.01 else f"q={qa:.2f}"
    ax_a.text(1.03, yi, f"{ra:+.2f} ({qs})", transform=ax_a.get_yaxis_transform(), va="center", ha="left",
              fontsize=4.65, fontweight="bold" if g == "STT3B" else "normal", color=col)
ax_a.set_yticks(ys_a); ax_a.set_yticklabels(ost["Gene"].tolist(), fontsize=5.1)
ax_a.set_xlim(-0.85, 0.55); ax_a.set_xticks([-0.8, -0.4, 0.0, 0.4])
ax_a.set_xlabel("Pearson r (FDS vs Chronos)", fontsize=5.7)
ax_a.tick_params(labelsize=5.0); ax_a.grid(axis="x", color=GRID, lw=0.35); clean_sp(ax_a)

# --- PANEL B (Top-Right): Multi-Covariate Partial-Correlation Robustness of FDS-STT3B ---
mm_txt(87.0, 3.5, "B", size=10.0, bold=True)
rob_order = [
    ("unadjusted",       "Unadjusted"),
    ("STT3A",            "+ STT3A dep."),
    ("common_OST",       "+ Common OST"),
    ("STT3A,common_OST", "+ STT3A & OST"),
    ("common_essential", "+ Common ess."),
    ("EGFR",             "+ EGFR dep."),
    ("STT3B_RNA",        "+ STT3B RNA"),
    ("FVS",              "+ FVS"),
    ("NFE2L2",           "+ NFE2L2 dep."),
    ("STT3A,NRF2_5",     "+ STT3A & NRF2"),
    ("NRF2_5",           "+ 5-gene NRF2"),
]
ax_b = mm_ax(111.5, 8.5, 34.5, 47.0)
ys_b = np.arange(len(rob_order))[::-1]
ax_b.axvline(0.0, color="#64748b", lw=0.7, ls="--")
for yi, (key, lbl) in zip(ys_b, rob_order):
    row = rob[rob["adjusted_for"] == key].iloc[0]
    rv, pv, nv = row["r"], row["two_sided_nominal_P"], int(row["N"])
    lo, hi = fisher_ci(rv, nv - (2 if "," in key else (1 if key != "unadjusted" else 0)))
    col = C_STT if pv < 0.01 else (C_AMB if pv < 0.05 else MUTED)
    ax_b.plot([lo, hi], [yi, yi], color=col, lw=1.0, zorder=2)
    ax_b.scatter([rv], [yi], s=18, marker="s", c=col, edgecolors="white", lw=0.35, zorder=4)
    ps = f"{pv:.1e}" if pv < 1e-3 else f"{pv:.3f}"
    ax_b.text(1.04, yi, f"{rv:+.2f} (P={ps})", transform=ax_b.get_yaxis_transform(), va="center", ha="left",
              fontsize=4.6, fontweight="bold" if pv < 0.05 else "normal", color=col)
ax_b.set_yticks(ys_b); ax_b.set_yticklabels([x[1] for x in rob_order], fontsize=5.0)
ax_b.set_xlim(-0.85, 0.15); ax_b.set_xticks([-0.8, -0.4, 0.0])
ax_b.set_xlabel("Partial r (FDS vs STT3B)", fontsize=5.7)
ax_b.tick_params(labelsize=5.0); ax_b.grid(axis="x", color=GRID, lw=0.35); clean_sp(ax_b)

# --- PANEL C (Mid-Left): Direct FIN Resistance <-> STT3B Dependency Coupling ---
mm_txt(2.5, 62.0, "C", size=10.0, bold=True)
fins_cols = ["CTRP_ML210", "CTRP_ML162", "CTRP_erastin", "CTRP_1S,3R-RSL-3"]
z_fin = cl[fins_cols].apply(lambda s: (s - s.mean()) / s.std(ddof=0))
cl["FIN4_Z"] = z_fin.mean(axis=1)
sub_c = cl.dropna(subset=fins_cols + ["CRISPR_STT3B"]).copy()

ax_c1 = mm_ax(12.5, 68.0, 32.5, 41.0)
c_dn = sub_c[sub_c["Double_Neg_Known"] == 1]
c_mt = sub_c[sub_c["Double_Neg_Known"] == 0]
ax_c1.scatter(c_dn["FIN4_Z"], c_dn["CRISPR_STT3B"], s=15, c=C_WT, alpha=0.85, edgecolors="white", lw=0.3, zorder=3, label="No var.")
ax_c1.scatter(c_mt["FIN4_Z"], c_mt["CRISPR_STT3B"], s=17, c=C_MUT, alpha=0.92, edgecolors="white", lw=0.3, zorder=4, label="KEAP1/NFE2L2")
zp = np.polyfit(sub_c["FIN4_Z"], sub_c["CRISPR_STT3B"], 1)
xs = np.linspace(sub_c["FIN4_Z"].min(), sub_c["FIN4_Z"].max(), 50)
ax_c1.plot(xs, np.polyval(zp, xs), color=INK, lw=0.95, zorder=5)
rc, pc = stats.pearsonr(sub_c["FIN4_Z"], sub_c["CRISPR_STT3B"])
r_adj541 = fin[(fin["gene"]=="STT3B") & (fin["compound"]=="complete4_mean_z")].iloc[0]
ymn, ymx = sub_c["CRISPR_STT3B"].min(), sub_c["CRISPR_STT3B"].max(); sp = ymx - ymn
ax_c1.set_ylim(ymn - 0.08*sp, ymx + 0.30*sp)
ax_c1.text(0.97, 0.97, f"n={len(sub_c)}: r={rc:.2f}, P={pc:.3f}\nAdj. 541-drug: r={r_adj541['r_adj_otherAUC']:.2f}, P={r_adj541['p_adj_otherAUC']:.3f}",
           transform=ax_c1.transAxes, va="top", ha="right", fontsize=4.35, color=INK,
           bbox=dict(boxstyle="round,pad=0.15", fc="#fff", ec="#cbd5e1", alpha=0.92, lw=0.4))
ax_c1.set_xlabel("4-FIN resistance (Z)", fontsize=5.6); ax_c1.set_ylabel("STT3B Chronos", fontsize=5.6, labelpad=1.0)
ax_c1.tick_params(labelsize=5.0); ax_c1.grid(color=GRID, lw=0.35); clean_sp(ax_c1)

ax_c2 = mm_ax(56.5, 68.0, 25.5, 41.0)
fin_stt = fin[fin["gene"] == "STT3B"].copy()
f_map = [("complete4_mean_z", "4-FIN"), ("ML210", "ML210"), ("ML162", "ML162"), ("erastin", "Erastin"), ("1S,3R-RSL-3", "RSL3")]
ys_c = np.arange(len(f_map))[::-1]
ax_c2.axvline(0.0, color="#64748b", lw=0.65, ls="--")
for yi, (ck, clbl) in zip(ys_c, f_map):
    row = fin_stt[fin_stt["compound"] == ck].iloc[0]
    lo, hi = fisher_ci(row["r"], int(row["n"]))
    ax_c2.plot([lo, hi], [yi, yi], color=C_STT, lw=0.95, zorder=2)
    ax_c2.scatter([row["r"]], [yi], s=18, c=C_STT, edgecolors="white", lw=0.3, zorder=4)
    ax_c2.scatter([row["r_adj_otherAUC"]], [yi], s=17, marker="D", facecolors="#fff", edgecolors=C_WT, lw=0.75, zorder=5)
    star = "*" if row["p"] < 0.05 else ""
    ax_c2.text(0.04, yi, f"{row['r']:.2f}{star}", va="center", ha="left", fontsize=4.6, fontweight="bold" if star else "normal", color=C_STT if star else MUTED)
ax_c2.set_yticks(ys_c); ax_c2.set_yticklabels([x[1] for x in f_map], fontsize=5.0)
ax_c2.set_xlim(-0.72, 0.28); ax_c2.set_xticks([-0.6, -0.3, 0.0])
ax_c2.set_xlabel("r vs STT3B Chronos", fontsize=5.5)
leg_c2 = [Line2D([0],[0], marker="o", color=C_STT, ms=3.0, lw=0.8, label="Raw"),
          Line2D([0],[0], marker="D", color="w", mfc="#fff", mec=C_WT, ms=3.0, label="Adj. 541")]
ax_c2.legend(handles=leg_c2, frameon=False, loc="lower center", ncol=2, fontsize=4.5, bbox_to_anchor=(0.45, 1.01), handletextpad=0.2, columnspacing=0.5)
ax_c2.tick_params(labelsize=5.0); ax_c2.grid(axis="x", color=GRID, lw=0.35); clean_sp(ax_c2)

# --- PANEL D (Mid-Right): Dual-Isoform Compatibility of Known Experimental OST Inhibitors ---
mm_txt(87.0, 62.0, "D", size=10.0, bold=True)
ax_d = mm_ax(97.5, 69.0, 69.0, 40.0)
inhs = ["NGI-1", "NGI-189", "NGI-190", "C19"]
inh_lbls = ["NGI-1\n(Pan-OST)", "NGI-189\n(OST-A pref.)", "NGI-190\n(OST-B pref.)", "C19\n(STT3B pref.)"]
recs = [
    ("STT3A_8PN9_Holo",  "STT3A (8PN9)",     "#64748b"),
    ("STT3B_EM_Holo",    "STT3B EM Holo",    C_WT),
    ("STT3B_MD_Holo_C2", "STT3B MD Holo",    C_STT),
    ("STT3B_MD_Apo_C1",  "STT3B Apo (gated)","#cbd5e1"),
]
x0 = np.arange(len(inhs)); bw = 0.19
for ri, (rk, rlbl, col) in enumerate(recs):
    sub_d = dock[dock["Receptor"] == rk].set_index("Inhibitor")
    vals = [-sub_d.loc[i, "Vina_e32_kcal_mol"] for i in inhs]
    offs = (ri - 1.5) * bw
    bars = ax_d.bar(x0 + offs, vals, width=bw * 0.92, color=col, edgecolor="#334155" if rk=="STT3B_MD_Apo_C1" else "none", lw=0.4, label=rlbl)
    for xi, (i, v) in enumerate(zip(inhs, vals)):
        if rk == "STT3B_MD_Holo_C2":
            ax_d.text(xi + offs, v + 0.12, f"{v:.1f}", ha="center", va="bottom", fontsize=4.4, fontweight="bold", color=C_STT)
        elif rk == "STT3B_MD_Apo_C1":
            ax_d.text(xi + offs, v + 0.12, ">8Å", ha="center", va="bottom", fontsize=4.0, color=MUTED)
ax_d.annotate("NGI-1 RMSD:\n0.88–1.32 Å", xy=(0 + 0.5*bw, 10.35), xytext=(0.45, 11.45),
              fontsize=4.4, fontweight="bold", color=C_WT, ha="center",
              arrowprops=dict(arrowstyle="->", color=C_WT, lw=0.55))
ax_d.set_ylim(5.5, 12.3); ax_d.set_xticks(x0); ax_d.set_xticklabels(inh_lbls, fontsize=4.9)
ax_d.set_ylabel("Binding affinity (−kcal/mol)", fontsize=5.6, labelpad=1.0)
ax_d.legend(frameon=False, loc="lower center", ncol=4, fontsize=4.3, bbox_to_anchor=(0.48, 1.01), handlelength=0.8, columnspacing=0.45, handletextpad=0.25)
ax_d.tick_params(labelsize=5.0); ax_d.grid(axis="y", color=GRID, lw=0.35); clean_sp(ax_d)

# --- PANEL E (Bottom-Left): 400 ns Explicit-POPC MD (EL5 Arg383 Gate & Ligand/Backbone RMSD) ---
mm_txt(2.5, 118.5, "E", size=10.0, bold=True)
rep_pal = [("Apo", "rep1", "#475569", "Apo (100 ns)"),
           ("NGI-1", "rep1", C_STT, "NGI-1 r1"),
           ("NGI-1", "rep2", C_AMB, "NGI-1 r2"),
           ("NGI-1", "rep3", C_WT,  "NGI-1 r3")]

ax_e1 = mm_ax(13.0, 123.5, 69.0, 21.5)
ax_e1.axvspan(20, 100, color="#f1f5f9", zorder=0)
for sys_nm, rep, col, lbl in rep_pal:
    sub_t = ts[(ts["System"] == sys_nm) & (ts["Replicate"] == rep)]
    y_sm = sub_t["Arg383_Gate_Dist_A"].rolling(5, min_periods=1, center=True).mean()
    ax_e1.plot(sub_t["Time_ns"], y_sm, color=col, lw=1.05 if sys_nm=="Apo" else 0.9, label=lbl)
ax_e1.text(98.5, 2.75, "Closed (2.21±0.28 Å)", ha="right", va="bottom", fontsize=4.4, fontweight="bold", color="#334155")
ax_e1.text(98.5, 8.05, "Locked open (5.70–5.90 Å)", ha="right", va="top", fontsize=4.4, fontweight="bold", color=C_STT)
ax_e1.set_xlim(0, 100); ax_e1.set_ylim(1.2, 8.35); ax_e1.set_xticklabels([])
ax_e1.set_ylabel("Arg383 gate (Å)", fontsize=5.3, labelpad=1.0)
ax_e1.legend(frameon=False, loc="lower center", ncol=4, fontsize=4.4, bbox_to_anchor=(0.50, 1.01), handlelength=1.0, columnspacing=0.6)
ax_e1.tick_params(labelsize=4.9); ax_e1.grid(color=GRID, lw=0.35); clean_sp(ax_e1)

ax_e2 = mm_ax(13.0, 147.5, 69.0, 21.5)
ax_e2.axvspan(20, 100, color="#f1f5f9", zorder=0)
for sys_nm, rep, col, lbl in rep_pal:
    sub_t = ts[(ts["System"] == sys_nm) & (ts["Replicate"] == rep)]
    bb_sm = sub_t["Backbone_RMSD_A"].rolling(5, min_periods=1, center=True).mean()
    ax_e2.plot(sub_t["Time_ns"], bb_sm, color=col, lw=0.75, ls="--", alpha=0.65)
    if sys_nm == "NGI-1":
        lg_sm = sub_t["Ligand_RMSD_A"].rolling(5, min_periods=1, center=True).mean()
        ax_e2.plot(sub_t["Time_ns"], lg_sm, color=col, lw=0.95)
ax_e2.text(0.02, 0.96, r"Solid: NGI-1 ligand RMSD | Dashed: STT3B backbone (1.8–2.3 Å) | $\mathrm{Mg}^{2+}$: 1.94–1.99 Å",
           transform=ax_e2.transAxes, va="top", ha="left", fontsize=4.15, color=MUTED)
ax_e2.set_xlim(0, 100); ax_e2.set_ylim(0.5, 4.75)
ax_e2.set_xlabel("Simulation time (ns)", fontsize=5.6); ax_e2.set_ylabel("RMSD (Å)", fontsize=5.3, labelpad=1.0)
ax_e2.tick_params(labelsize=4.9); ax_e2.grid(color=GRID, lw=0.35); clean_sp(ax_e2)

# --- PANEL F (Bottom-Right): 3-Replicate Per-Residue Energetic & Contact Hotspots ---
mm_txt(87.0, 118.5, "F", size=10.0, bold=True)
top10 = pr.head(10).reset_index(drop=True)
ax_f = mm_ax(102.0, 123.5, 44.5, 45.5)
ys_f = np.arange(len(top10))[::-1]
for yi, (_, r) in zip(ys_f, top10.iterrows()):
    vw, el, tot, sd, occ = -r["vdW_Mean"], -r["Elec4_Mean"], -r["Total_Mean"], r["Total_SD"], r["Contact_Mean"] * 100.0
    ax_f.barh(yi, vw, height=0.62, color=C_WT, alpha=0.88, label="vdW" if yi==len(top10)-1 else "")
    ax_f.barh(yi, max(el, 0.0), left=vw, height=0.62, color=C_AMB, alpha=0.90, label=r"Elec ($\varepsilon$=4)" if yi==len(top10)-1 else "")
    ax_f.errorbar(tot, yi, xerr=sd, fmt="none", ecolor=INK, elinewidth=0.65, capsize=1.4, zorder=4)
    lbl_s = f"-{tot:.1f} ({occ:.0f}%)"
    ax_f.text(1.03, yi, lbl_s, transform=ax_f.get_yaxis_transform(), va="center", ha="left",
              fontsize=4.6, fontweight="bold" if occ >= 80 else "normal",
              color=C_STT if r["Residue"] in ("LLO", "ARG383") else INK)
ax_f.set_yticks(ys_f); ax_f.set_yticklabels(top10["Residue"].tolist(), fontsize=5.1)
ax_f.set_xlim(0, 23.5); ax_f.set_xticks([0, 5, 10, 15, 20])
ax_f.set_xlabel(r"Interaction strength ($-\Delta E$, kcal/mol)", fontsize=5.6)
ax_f.legend(frameon=False, loc="lower center", ncol=2, fontsize=4.6, bbox_to_anchor=(0.45, 1.01), handlelength=0.85, columnspacing=0.6)
ax_f.text(1.03, 1.01, "kcal/mol (occ.)", transform=ax_f.transAxes, va="bottom", ha="left", fontsize=4.4, color=MUTED, fontweight="bold")
ax_f.tick_params(labelsize=5.0); ax_f.grid(axis="x", color=GRID, lw=0.35); clean_sp(ax_f)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig6_STT3B_Tractability_MD.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig6 (.pdf, .png, .tif)!")
