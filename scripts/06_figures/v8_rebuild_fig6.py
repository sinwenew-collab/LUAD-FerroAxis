#!/usr/bin/env python3
"""V8: Rebuild Fig 6 with symmetrical 600 ns MD (3x100 ns inhibitor-free vs 3x100 ns NGI-1)."""
import os, re, shutil
from pathlib import Path
os.environ["MPLBACKEND"] = "Agg"

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
OUT = ROOT / "figures" / "v5_jtm"
V8_FIG = ROOT / "V8_JTM_Submission_Package" / "figures"
OUT.mkdir(parents=True, exist_ok=True); V8_FIG.mkdir(parents=True, exist_ok=True)

DOT_D = '''x0 = np.arange(len(inhs))
for xi, inh in enumerate(inhs):
    vals_i = [-dock[(dock["Receptor"] == rk) & (dock["Inhibitor"] == inh)]["Vina_e32_kcal_mol"].iloc[0] for rk, _, _ in recs]
    ax_d.plot([xi, xi], [min(vals_i), max(vals_i)], color="#cbd5e1", lw=1.1, zorder=1)
mk_map = {"STT3A_8PN9_Holo": ("s", 22), "STT3B_EM_Holo": ("o", 22), "STT3B_MD_Holo_C2": ("D", 24), "STT3B_MD_Apo_C1": ("v", 24)}
off_map = {"STT3A_8PN9_Holo": -0.14, "STT3B_EM_Holo": -0.05, "STT3B_MD_Holo_C2": 0.05, "STT3B_MD_Apo_C1": 0.14}
for rk, rlbl, col in recs:
    sub_d = dock[dock["Receptor"] == rk].set_index("Inhibitor")
    vals = [-sub_d.loc[i, "Vina_e32_kcal_mol"] for i in inhs]
    mk, sz = mk_map[rk]; xs = x0 + off_map[rk]
    ec = "#334155" if rk == "STT3B_MD_Apo_C1" else "white"
    ax_d.scatter(xs, vals, s=sz, marker=mk, color=col, edgecolor=ec, lw=0.55, zorder=3, label=rlbl)
    for xi, v in enumerate(vals):
        if rk == "STT3B_MD_Holo_C2":
            ax_d.text(xs[xi] + 0.04, v + 0.14, f"{v:.1f}", ha="left", va="bottom", fontsize=4.3, fontweight="bold", color=C_STT)
        elif rk == "STT3B_MD_Apo_C1":
            ax_d.text(xs[xi], v - 0.18, ">8Å", ha="center", va="top", fontsize=4.1, color=MUTED)
ax_d.annotate("NGI-1 pose RMSD:\\n0.88–1.32 Å", xy=(0.05, 9.95), xytext=(0.48, 11.40),
              fontsize=4.3, fontweight="bold", color=C_WT, ha="center",
              arrowprops=dict(arrowstyle="->", color=C_WT, lw=0.55))'''

PANEL_E_600 = '''rep_pal = [("Apo", "rep1", "#1e293b", "Free r1"),
           ("Apo", "rep2", "#64748b", "Free r2"),
           ("Apo", "rep3", "#94a3b8", "Free r3"),
           ("NGI-1", "rep1", C_STT, "NGI-1 r1"),
           ("NGI-1", "rep2", C_AMB, "NGI-1 r2"),
           ("NGI-1", "rep3", C_WT,  "NGI-1 r3")]

ax_e1 = mm_ax(13.0, 123.5, 69.0, 21.5)
ax_e1.axvspan(20, 100, color="#f1f5f9", zorder=0)
for sys_nm, rep, col, lbl in rep_pal:
    sub_t = ts[(ts["System"] == sys_nm) & (ts["Replicate"] == rep)]
    y_sm = sub_t["Arg383_Gate_Dist_A"].rolling(5, min_periods=1, center=True).mean()
    ax_e1.plot(sub_t["Time_ns"], y_sm, color=col, lw=0.9, ls="-", label=lbl)
ax_e1.text(98.5, 4.02, "Free closed (1.18–2.99 Å)", ha="right", va="bottom", fontsize=4.25, fontweight="bold", color="#334155",
           bbox=dict(boxstyle="round,pad=0.12", fc="#f1f5f9", ec="none", alpha=0.85))
ax_e1.text(98.5, 8.40, "NGI-1 open (5.70–5.90 Å)", ha="right", va="top", fontsize=4.25, fontweight="bold", color=C_STT)
ax_e1.set_xlim(0, 100); ax_e1.set_ylim(0.4, 8.65); ax_e1.set_yticks([1, 3, 5, 7]); ax_e1.set_xticklabels([])
ax_e1.set_ylabel("Arg383 distance (Å)", fontsize=5.3, labelpad=1.0)
ax_e1.legend(frameon=False, loc="lower center", ncol=6, fontsize=3.9, bbox_to_anchor=(0.49, 1.01), handlelength=0.85, columnspacing=0.45, handletextpad=0.25)'''

p = ROOT / "scripts" / "v4_fig6_stt3b_tractability_md.py"
src = p.read_text(encoding="utf-8-sig")
src = re.sub(r'^OUT\s*=\s*.+?v4_jtm"$', f"OUT = Path({repr(OUT.as_posix())})", src, flags=re.M)
src = src.replace('TBL / "V4_MD_400ns_TimeSeries.csv"', 'ROOT / "results/v8_md_600ns/V8_MD_600ns_TimeSeries.csv"')
src = src.replace("Binding affinity (−kcal/mol)", "−Vina score (kcal/mol)").replace("STT3B Apo (gated)", "STT3B MD free")
src = src.replace("4-FIN resistance (Z)", "Mean inducer AUC (Z)")
src = src.replace(r"Interaction strength ($-\Delta E$, kcal/mol)", "−Interaction energy (kcal/mol)")
src = src.replace("z_fin = cl[fins_cols].apply(lambda s: (s - s.mean()) / s.std(ddof=0))",
                  'base_auc = pd.read_csv(ROOT / "results/cleaned/depmap/CTRPv2_LUAD_AUC.csv.gz", index_col=0)\nz_fin = base_auc[[k[5:] for k in fins_cols]].apply(lambda s: (s - s.mean()) / s.std()).reindex(cl["ModelID"].values)\nz_fin.index = cl.index')
src = re.sub(r"x0 = np\.arange\(len\(inhs\)\); bw = 0\.19.*?arrowprops=dict\(arrowstyle=\"->\", color=C_WT, lw=0\.55\)\)", lambda m: DOT_D, src, flags=re.S)
src = src.replace("ax_d.set_ylim(5.5, 12.3)", "ax_d.set_ylim(5.2, 12.4)")
src = re.sub(r"rep_pal = \[.*?columnspacing=0\.6\)", lambda m: PANEL_E_600, src, flags=re.S)
src = src.replace(r"Solid: NGI-1 ligand RMSD | Dashed: STT3B backbone (1.8–2.3 Å) | $\mathrm{Mg}^{2+}$: 1.94–1.99 Å",
                  r"Solid: NGI-1 RMSD | Dashed: Cα 63–485 (1.81–2.66 Å) | $\mathrm{Mg}^{2+}$: 1.92–1.99 Å")
src = src.replace("V4_Fig", "V5_Fig")

exec(compile(src, str(p), "exec"), {"__name__": "__main__", "__file__": str(p.resolve())})
for ext in ("pdf", "png", "tif"):
    fn = f"V5_Fig6_STT3B_Tractability_MD.{ext}"
    shutil.copy2(OUT / fn, V8_FIG / fn)
    print(f"Updated {fn}: {(V8_FIG / fn).stat().st_size / 1e6:.2f} MB")
