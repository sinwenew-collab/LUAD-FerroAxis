#!/usr/bin/env python3
"""V8 (luad_md): Analyze Apo rep2 & rep3 identically to V4 400 ns pipeline and build 600 ns tables."""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms

sys.path.insert(0, str(Path(__file__).parent))
from v4_phaseC_1_extract_clean_receptors import MD, TBL, unwrap_complex_in_place, trj_whole

OUT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\results\v8_md_600ns")
OUT.mkdir(parents=True, exist_ok=True)

# 1. Identical EM_NGI1_Holo reference geometry as v4_phaseC_4_analyze_400ns_ngi1_md.py
os.chdir(str(MD / "ngi1_compact"))
u_ref = mda.Universe("em.tpr", "em.gro")
ag_ref = u_ref.select_atoms("protein or resname LLO or resname MG or resname NGI")
u_rw = mda.Universe("em_complex_whole.gro")
ag_ref.positions = u_rw.atoms.positions
u_ref.dimensions = u_rw.dimensions
unwrap_complex_in_place(u_ref, has_ngi=True)

pkt_res = sorted({int(r.resid) for r in u_ref.select_atoms("protein and around 5.0 resname NGI").residues})
pkt_ca_sel = "protein and name CA and resid " + " ".join(map(str, pkt_res))
pkt_hv_sel = "(protein and not name H* and resid " + " ".join(map(str, pkt_res)) + ") or (resname LLO and (element P or element O or element N))"
bb_sel     = "protein and resid 1:423 and name CA"

ref_ca  = u_ref.select_atoms(pkt_ca_sel).positions.copy()
ref_hv  = u_ref.select_atoms(pkt_hv_sel).positions.copy()
ref_bb  = u_ref.select_atoms(bb_sel).positions.copy()
ref_ctr = u_ref.select_atoms("resname NGI and not name H*").positions.mean(axis=0).copy()

folder = MD / "apo_compact"
sel_apo = "protein or resname LLO or resname MG"
new_rows = []
for rep in ("rep2", "rep3"):
    out_xtc = folder / f"whole_{rep}_0_100ns.xtc"
    if not out_xtc.exists():
        trj_whole(folder, f"md_{rep}.tpr", f"md_{rep}.xtc", out_xtc.name, sel_apo, ["-b", "0", "-dt", "200"])
    os.chdir(str(folder))
    u_top = mda.Universe("em.tpr", "em.gro")
    ag_all  = u_top.select_atoms(sel_apo)
    u_trj   = mda.Universe("em_complex_whole.gro", out_xtc.name)
    ag_ca   = u_top.select_atoms(pkt_ca_sel)
    ag_hv   = u_top.select_atoms(pkt_hv_sel)
    ag_bb   = u_top.select_atoms(bb_sel)
    ag_r383 = u_top.select_atoms("resid 321 and name CZ NH1 NH2 NE")
    ag_asp  = u_top.select_atoms("resid 41 and name OD*")
    ag_lloO = u_top.select_atoms("resname LLO and element O")
    ag_mg   = u_top.select_atoms("resname MG")
    for ts in u_trj.trajectory:
        ag_all.positions = u_trj.atoms.positions
        u_top.dimensions = ts.dimensions
        unwrap_complex_in_place(u_top, has_ngi=False)
        c_pos = ag_ca.positions
        R, _ = align.rotation_matrix(c_pos - c_pos.mean(0), ref_ca - ref_ca.mean(0))
        ag_all.positions = (ag_all.positions - c_pos.mean(0)) @ R.T + ref_ca.mean(0)
        new_rows.append({
            "System": "Apo", "Replicate": rep, "Time_ns": round(ts.time / 1000.0, 2),
            "Backbone_RMSD_A": round(rms.rmsd(ag_bb.positions, ref_bb, superposition=True), 3),
            "Pocket_RMSD_A": round(rms.rmsd(ag_hv.positions, ref_hv, superposition=False), 3),
            "Ligand_RMSD_A": np.nan,
            "Arg383_Gate_Dist_A": round(float(np.min(np.linalg.norm(ag_r383.positions - ref_ctr, axis=1))), 3),
            "Arg383_LLO_Dist_A": round(float(np.min(np.linalg.norm(ag_r383.positions[:, None, :] - ag_lloO.positions[None, :, :], axis=2))), 3),
            "MG_Asp103_A": round(float(np.min(np.linalg.norm(ag_asp.positions - ag_mg.positions[0], axis=1))), 3),
            "MG_LLO_O_A": round(float(np.min(np.linalg.norm(ag_lloO.positions - ag_mg.positions[0], axis=1))), 3),
            "PolarContacts_Prot": np.nan, "PolarContacts_LLO": np.nan,
        })
    print(f"Finished Apo {rep} ({len(u_trj.trajectory)} frames)", flush=True)

df_old = pd.read_csv(TBL / "V4_MD_400ns_TimeSeries.csv")
df_600 = pd.concat([df_old[df_old["System"] == "Apo"], pd.DataFrame(new_rows), df_old[df_old["System"] == "NGI-1"]], ignore_index=True)
df_600.to_csv(OUT / "V8_MD_600ns_TimeSeries.csv", index=False)

eq = df_600[df_600["Time_ns"] >= 20.0]
sm = eq.groupby(["System", "Replicate"], sort=False).agg(
    BB_RMSD_mean=("Backbone_RMSD_A", "mean"), BB_RMSD_sd=("Backbone_RMSD_A", "std"),
    Pkt_RMSD_mean=("Pocket_RMSD_A", "mean"),  Pkt_RMSD_sd=("Pocket_RMSD_A", "std"),
    Lig_RMSD_mean=("Ligand_RMSD_A", "mean"),  Lig_RMSD_sd=("Ligand_RMSD_A", "std"),
    Arg383_Gate_mean=("Arg383_Gate_Dist_A", "mean"), Arg383_Gate_sd=("Arg383_Gate_Dist_A", "std"),
    MG_Asp103_mean=("MG_Asp103_A", "mean"), MG_LLO_mean=("MG_LLO_O_A", "mean"),
).reset_index().round(3)
sm.to_csv(OUT / "V8_MD_600ns_Summary_20_100ns.csv", index=False)
print(sm.to_string(index=False))
