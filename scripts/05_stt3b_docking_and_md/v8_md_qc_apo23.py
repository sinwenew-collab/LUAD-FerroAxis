#!/usr/bin/env python3
"""V8 (luad_md): Exact domain RMSD + periodic-image QC for Apo rep2 & rep3 matching A_MD_Trajectory_QC."""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
os.chdir(str(ROOT))
MD_CHK = ROOT / "results" / "V3_Audit_20261214" / "MD_check"
sys.path.insert(0, str(MD_CHK))
import domain as dom_mod
import image_check as img_mod

OUT = ROOT / "results" / "v8_md_600ns"
OUT.mkdir(parents=True, exist_ok=True)
dom_mod.out = OUT
img_mod.out = OUT

for r in (2, 3):
    dom_mod.audit("apo", r, 1001)
    img_mod.image_qc("apo", r, 1001)

rows = []
specs = [
    ("apo", 1, MD_CHK), ("apo", 2, OUT), ("apo", 3, OUT),
    ("ngi1", 1, MD_CHK), ("ngi1", 2, MD_CHK), ("ngi1", 3, MD_CHK),
]
for tag, r, ddir in specs:
    dd = pd.read_csv(ddir / f"domain_{tag}{r}_1000.csv")
    di = pd.read_csv(ddir / f"image_{tag}{r}_1000.csv")
    d20 = dd[dd["ns"] >= 20.0]
    lt45 = di[di["min_dist_capped15_A"] < 4.5]
    lt45_20 = di[(di["ns"] >= 20.0) & (di["min_dist_capped15_A"] < 4.5)]
    if tag == "apo" and r in (2, 3):
        print(f"Apo rep{r} image<4.5A: 0-100ns={len(lt45)} (max_ns={lt45['ns'].max() if len(lt45) else 'NA'}), 20-100ns={len(lt45_20)}")
        if len(lt45):
            print("  sample pairs:", lt45[["ns", "min_dist_capped15_A", "aa1", "aa2"]].head(5).to_dict("records"))
            print("  unique aa1/aa2:", sorted(lt45["aa1"].unique().tolist()), sorted(lt45["aa2"].unique().tolist()))
    rows.append({
        "system": tag, "rep": r, "frames_20_100ns_every_0.5ns": int(len(d20)),
        "median_all_706_CA_RMSD_vs_initial_A": round(float(d20["rms_all"].median()), 4),
        "median_core_through_770_CA_RMSD_vs_initial_A": round(float(d20["core_rms"].median()), 4),
        "median_tail_after_770_RMSD_core_aligned_A": round(float(d20["tail_on_core"].median()), 4),
        "n_frames_with_protein_image_distance_under_4.5A_every_0.1ns": int(len(lt45)),
        "last_frame_with_image_contact_ns": round(float(lt45["ns"].max()), 3) if len(lt45) else np.nan,
    })

qc6 = pd.DataFrame(rows)
qc6.to_csv(OUT / "V8_MD_600ns_QC.csv", index=False)
print("\n=== 6-Replicate MD Trajectory QC ===")
print(qc6.to_string(index=False))
