"""V4 Fig 2 (170 x 146 mm, JTM title-free): KEAP1-WT heterogeneity, clean 6-lesion + narrow CNV, CPTAC proteomic gradient & Stage4 Cox."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
sys.path.insert(0, str(ROOT / "scripts"))
from composite_style import INK, MUTED, GRID, new_canvas, clean_sp

OUT = ROOT / "figures" / "v4_jtm"
T3  = ROOT / "results" / "v3_rebuild" / "tables"
T4  = ROOT / "results" / "v4_final" / "tables"

tc  = pd.read_csv(T3 / "V3_TCGA_KEAP1_WT_Phenocopy_PatientTable.csv")
les = pd.read_csv(T4 / "V4_TCGA_KEAP1_WT_Lesions_Clean.csv")
cp  = pd.read_csv(T3 / "V3_CPTAC_KEAP1_WT_Phenocopy_Table.csv")
cp_pr = pd.read_csv(ROOT / "results/cleaned/cptac/CPTAC_LUAD_protein_log2ratio.csv.gz", index_col=0)
sv  = pd.read_csv(T4 / "V4_Survival_Master.csv")

# Compute 4-complete-protein NRF2 mean in CPTAC (HMOX1, ME1, PIR, SRXN1; all 110/110 non-null, excl. 60/110 ABCC2)
zp = cp_pr.sub(cp_pr.mean(1), axis=0).div(cp_pr.std(1), axis=0)
id_c = "Unnamed: 0" if cp["Unnamed: 0"].isin(zp.columns).any() else "patientId"
cp["Prot_NRF2_4c"] = zp.loc[["HMOX1", "ME1", "PIR", "SRXN1"]].reindex(columns=cp[id_c]).mean(0).values

# Define 4 TCGA subgroups explicitly highlighting k=2 Extra K-WT (n=24) heterogeneity
tc["Sub4"] = np.where((tc["K3_Ecotype"]=="FE1_Fortified") & (tc["MUT_KEAP1"]==1), "FE1_mut",
             np.where((tc["K3_Ecotype"]=="FE1_Fortified") & (tc["MUT_KEAP1"]==0), "FE1_WT",
             np.where((tc["K2_Ecotype"]=="FDS_High_k2")   & (tc["MUT_KEAP1"]==0), "Extra_WT",
             np.where((tc["K2_Ecotype"]=="FDS_Low_k2")    & (tc["MUT_KEAP1"]==0), "Low_WT", "Other"))))

C_FM, C_FW, C_EX, C_LW = "#a82424", "#e07a2f", "#2ca089", "#3b6e9c"
G4 = [("FE1_mut", C_FM, "FE1\nmut\n(75)"), ("FE1_WT", C_FW, "FE1\nWT\n(42)"),
      ("Extra_WT", C_EX, "k2-Ex\nWT\n(24)"), ("Low_WT", C_LW, "k2-Lo\nWT\n(340)")]

fig, mm_ax, mm_txt = new_canvas(146.0, 170.0)
rng = np.random.default_rng(42)

# --- PANEL A: 2x2 TCGA 4-Subgroup Comparison (explicitly separating FE1-WT n=42 vs k=2 Extra-WT n=24) ---
mm_txt(2.5, 4.5, "A", size=10.0, bold=True)
readouts = [("FDS_z", "FDS (Z)"), ("NRF2_5g", "5-gene NRF2 (Z)"),
            ("SQSTM1_z", "SQSTM1 (Z)"), ("MHC2_z", "MHC-II (Z)")]
for idx, (col, ylab) in enumerate(readouts):
    r, c = divmod(idx, 2)
    ax = mm_ax(12.5 + c * 46.5, 5.5 + r * 31.5, 38.5, 23.0)
    vals = [tc.loc[tc["Sub4"] == g, col].dropna().values for g, _, _ in G4]
    bp = ax.boxplot(vals, positions=[0, 1, 2, 3], widths=0.46, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#111111", lw=1.0), whiskerprops=dict(lw=0.65), capprops=dict(lw=0.65))
    for patch, (_, cg, _) in zip(bp["boxes"], G4):
        patch.set_facecolor(cg); patch.set_alpha(0.32); patch.set_edgecolor(cg); patch.set_linewidth(0.8)
    for xi, (v, (_, cg, _)) in enumerate(zip(vals, G4)):
        sv_ = v if len(v) <= 65 else rng.choice(v, 65, replace=False)
        ax.scatter(xi + rng.uniform(-0.15, 0.15, len(sv_)), sv_, s=3.8, c=cg, alpha=0.55, edgecolors="none")
    p_mm = stats.mannwhitneyu(vals[0], vals[1]).pvalue
    p_ex = stats.mannwhitneyu(vals[1], vals[2]).pvalue
    p_lo = stats.mannwhitneyu(vals[1], vals[3]).pvalue
    ymx = max(np.percentile(v, 97) for v in vals); ymn = min(np.percentile(v, 3) for v in vals); sp = ymx - ymn
    ax.set_ylim(ymn - 0.10*sp, ymx + 0.44*sp)
    y1, y2 = ymx + 0.08*sp, ymx + 0.25*sp
    ax.plot([0, 0, 1, 1], [y1-0.03*sp, y1, y1, y1-0.03*sp], color=MUTED, lw=0.55)
    ax.text(0.5, y1 + 0.01*sp, f"P={p_mm:.2f}", ha="center", va="bottom", fontsize=4.8, color=MUTED)
    ax.plot([1, 1, 2, 2], [y1-0.03*sp, y1, y1, y1-0.03*sp], color=C_EX, lw=0.6)
    ax.text(1.5, y1 + 0.01*sp, f"P={p_ex:.1e}" if p_ex<1e-3 else f"P={p_ex:.3f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=C_EX)
    ax.plot([1, 1, 3, 3], [y2-0.03*sp, y2, y2, y2-0.03*sp], color=INK, lw=0.6)
    ax.text(2.0, y2 + 0.01*sp, f"P={p_lo:.1e}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=C_FW)
    ax.set_ylabel(ylab, fontsize=5.9, labelpad=1.0)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["FE1\nmut", "FE1\nWT", "k2-Ex\nWT", "k2-Lo\nWT"] if r == 1 else ["","","",""], fontsize=5.2)
    ax.tick_params(axis="y", labelsize=5.3); ax.grid(axis="y", color=GRID, lw=0.4); clean_sp(ax)

# --- PANEL B: Clean Complete-Case 6 Candidate Alterations (incl. CUL3) + Narrow (mut/±2) & Broad (≥1 of 6) ---
mm_txt(104.0, 4.5, "B", size=10.0, bold=True)
ax_b = mm_ax(125.0, 10.5, 42.5, 56.5)
ys = np.arange(len(les))[::-1]
for yi, (_, r) in zip(ys, les.iterrows()):
    r1, r0, p = r["FE1_WT_pct"], r["NonFE1_WT_pct"], r["P"]
    ax_b.barh(yi + 0.18, r1, height=0.33, color=C_FW, label="FE1 WT (n=42)" if yi==len(les)-1 else "")
    ax_b.barh(yi - 0.18, r0, height=0.33, color=C_LW, alpha=0.68, label="Non-FE1 WT (n=361-364)" if yi==len(les)-1 else "")
    ps = f"P={p:.1e}" if p < 0.001 else (f"P={p:.3f}" if p < 0.05 else f"P={p:.2f}")
    ax_b.text(max(r1, r0) + 2.2, yi, f"{r1:.0f}% vs {r0:.0f}% ({ps})", va="center", ha="left", fontsize=4.65,
              fontweight="bold" if p < 0.05 else "normal", color=INK if p < 0.05 else MUTED)
ax_b.axhline(1.5, color="#94a3b8", lw=0.6, ls="--")
ax_b.set_yticks(ys); ax_b.set_yticklabels(les["Lesion"].tolist(), fontsize=5.2)
ax_b.set_xlim(0, 185); ax_b.set_xticks([0, 25, 50, 75, 100]); ax_b.set_xlabel("Prevalence (%)", fontsize=6.1); ax_b.tick_params(labelsize=5.3)
ax_b.grid(axis="x", color=GRID, lw=0.4); clean_sp(ax_b)
ax_b.legend(frameon=False, loc="lower center", ncol=2, fontsize=4.9, bbox_to_anchor=(0.30, 1.01), handlelength=0.9, columnspacing=0.6)

# --- PANEL C: CPTAC Proteomic Gradient (BOTH FE1-mut vs FE1-WT AND FE1-WT vs Non-FE1-WT brackets!) ---
mm_txt(2.5, 76.5, "C", size=10.0, bold=True)
cp_grps = [("FE1/KEAP1-mut", C_FM), ("FE1/KEAP1-WT", C_FW), ("Non-FE1/KEAP1-WT", C_LW)]
cp_metrics = [("Prot_FDS", "Protein FDS (Z)"), ("Prot_NRF2_4c", "4-protein NRF2 (Z)"), ("TUMOR_PURITY_BYESTIMATE_RNASEQ", "ESTIMATE purity")]
for idx, (col, ylab) in enumerate(cp_metrics):
    ax = mm_ax(12.0 + idx * 30.0, 81.0, 22.0, 52.0)
    vals = [cp.loc[cp["Pheno_FE1"] == g, col].dropna().values for g, _ in cp_grps]
    bp = ax.boxplot(vals, positions=[0, 1, 2], widths=0.46, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#111111", lw=1.0), whiskerprops=dict(lw=0.65), capprops=dict(lw=0.65))
    for patch, (_, cg) in zip(bp["boxes"], cp_grps):
        patch.set_facecolor(cg); patch.set_alpha(0.32); patch.set_edgecolor(cg); patch.set_linewidth(0.8)
    for xi, (v, (_, cg)) in enumerate(zip(vals, cp_grps)):
        ax.scatter(xi + rng.uniform(-0.15, 0.15, len(v)), v, s=6.0, c=cg, alpha=0.65, edgecolors="none")
    p_mm = stats.mannwhitneyu(vals[0], vals[1]).pvalue
    p_wt = stats.mannwhitneyu(vals[1], vals[2]).pvalue
    ymx = max(np.max(v) for v in vals); ymn = min(np.min(v) for v in vals); sp = max(ymx - ymn, 0.2)
    ax.set_ylim(ymn - 0.10*sp, ymx + 0.36*sp)
    y1, y2 = ymx + 0.08*sp, ymx + 0.22*sp
    # Direct mut vs WT gradient bracket
    ax.plot([0, 0, 1, 1], [y2-0.025*sp, y2, y2, y2-0.025*sp], color=C_FM if p_mm < 0.05 else MUTED, lw=0.65)
    s_mm = f"P={p_mm:.1e}" if p_mm < 1e-3 else (f"P={p_mm:.4f}" if p_mm < 0.05 else f"P={p_mm:.2f}")
    ax.text(0.5, y2 + 0.015*sp, s_mm, ha="center", va="bottom", fontsize=4.8, fontweight="bold" if p_mm<0.05 else "normal", color=C_FM if p_mm<0.05 else MUTED)
    # Direct WT vs Non-FE1 WT bracket
    ax.plot([1, 1, 2, 2], [y1-0.025*sp, y1, y1, y1-0.025*sp], color=C_FW if p_wt < 0.05 else MUTED, lw=0.65)
    s_wt = f"P={p_wt:.4f}" if p_wt < 0.01 else (f"P={p_wt:.3f}" if p_wt < 0.05 else f"P={p_wt:.2f}")
    ax.text(1.5, y1 + 0.015*sp, s_wt, ha="center", va="bottom", fontsize=4.8, fontweight="bold" if p_wt<0.05 else "normal", color=C_FW if p_wt<0.05 else MUTED)
    ax.set_ylabel(ylab, fontsize=5.8, labelpad=1.0)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["FE1\nmut\n(10)", "FE1\nWT\n(12)", "Non\nWT\n(86)"], fontsize=5.2)
    ax.tick_params(axis="y", labelsize=5.3); ax.grid(axis="y", color=GRID, lw=0.4); clean_sp(ax)

# --- PANEL D: TCGA-WXS Multivariable Cox with 4-Level Stage (I-IV): Both Full OS & 3-Year OS ---
mm_txt(100.0, 76.5, "D", size=10.0, bold=True)
ax_d = mm_ax(125.0, 81.0, 23.5, 52.0)
f_specs = [
    ("Full H2H: FDS",         "Full", "H2H_FDS_KEAP1",       "FDS_sd",    C_FM),
    ("Full H2H: KEAP1",       "Full", "H2H_FDS_KEAP1",       "MUT_KEAP1", MUTED),
    ("Full +Stg4: FDS",       "Full", "MV_Stage4_FDS_KEAP1", "FDS_sd",    C_FM),
    ("Full +Stg4/A/S: FDS",   "Full", "MV_Stage4_Age_Sex",   "FDS_sd",    C_FM),
    ("3-yr H2H: FDS",         "3yr",  "H2H_FDS_KEAP1",       "FDS_sd",    C_FW),
    ("3-yr H2H: KEAP1",       "3yr",  "H2H_FDS_KEAP1",       "MUT_KEAP1", MUTED),
    ("3-yr +Stg4: FDS",       "3yr",  "MV_Stage4_FDS_KEAP1", "FDS_sd",    C_FW),
    ("3-yr +Stg4/A/S: FDS",   "3yr",  "MV_Stage4_Age_Sex",   "FDS_sd",    C_FW),
]
ys_d = np.arange(len(f_specs))[::-1]
ax_d.axvline(1.0, color="#64748b", lw=0.7, ls="--")
for yi, (lbl, hor, mod, trm, col) in zip(ys_d, f_specs):
    r = sv[(sv["Group"]=="TCGA-WXS") & (sv["Horizon"]==hor) & (sv["Model"]==mod) & (sv["Term"]==trm)].iloc[0]
    ax_d.errorbar(r["HR"], yi, xerr=[[r["HR"]-r["CI_lo"]], [r["CI_hi"]-r["HR"]]],
                  fmt="s", color=col, ecolor=col, ms=3.8, elinewidth=1.05, capsize=1.8)
    ps = f"{r['P']:.4f}" if r["P"] < 0.01 else (f"{r['P']:.3f}" if r["P"] < 0.05 else f"{r['P']:.2f}")
    ax_d.text(1.05, yi, f"{r['HR']:.2f} (P={ps})", transform=ax_d.get_yaxis_transform(), va="center", ha="left",
              fontsize=4.9, fontweight="bold" if r["P"] < 0.05 else "normal", color=col)
ax_d.axhline(3.5, color="#94a3b8", lw=0.65, ls=":")
ax_d.set_yticks(ys_d); ax_d.set_yticklabels([x[0] for x in f_specs], fontsize=5.3)
ax_d.set_xscale("log"); ax_d.set_xlim(0.42, 2.2); ax_d.set_xticks([0.5, 1.0, 2.0])
ax_d.xaxis.set_major_formatter(plt.FormatStrFormatter("%.1f")); ax_d.xaxis.set_minor_formatter(plt.NullFormatter())
ax_d.tick_params(axis="x", which="minor", length=0); ax_d.tick_params(labelsize=5.3)
ax_d.set_xlabel("Hazard Ratio (95% CI)", fontsize=6.1); ax_d.grid(axis="x", color=GRID, lw=0.4); clean_sp(ax_d)

for ext, kw in [("pdf", {"dpi":600}), ("png", {"dpi":450}), ("tif", {"dpi":600, "pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(str(OUT / f"V4_Fig2_KEAP1_WT_Gradient.{ext}"), format="tiff" if ext=="tif" else ext, facecolor="#ffffff", **kw)
plt.close(fig)
print("Saved V4_Fig2 (.pdf, .png, .tif)!")
