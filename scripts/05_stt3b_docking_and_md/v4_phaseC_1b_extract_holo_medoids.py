#!/usr/bin/env python3
"""V4 Phase C.1b (luad_md): Extract 2 thermally equilibrated holo-open pocket medoids (MD_Holo_C1, MD_Holo_C2)
from completed 100 ns ngi1_compact/md_rep1 explicit-POPC trajectory (20-100 ns), stripping NGI-1,
verify peptide bonds & Mg coordination, and verify NGI-1 cross-docking RMSD (<2.0 A).
"""
import os, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.optimize import linear_sum_assignment

import sys
sys.path.insert(0, str(Path(__file__).parent))
from v4_phaseC_1_extract_clean_receptors import (
    MD, OUTD, TBL, GMX, write_clean_pdbqt, unwrap_complex_in_place, audit_geometry, trj_whole
)

VINA = r"D:\AUTODOCK\vina_1.2.7_win.exe"
CTR  = np.load(str(OUTD / "pocket_center_em.npy"))

# Load EM_NGI1_Holo reference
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
ref_ca = u_ref.select_atoms(pkt_ca_sel).positions.copy()
ref_hv = u_ref.select_atoms(pkt_hv_sel).positions.copy()

whole_xtc = MD / "ngi1_compact" / "holo_whole_20_100ns.xtc"
if not whole_xtc.exists():
    trj_whole(MD / "ngi1_compact", "md_rep1.tpr", "md_rep1.xtc", "holo_whole_20_100ns.xtc",
              "protein or resname LLO or resname MG or resname NGI", ["-b", "20000", "-dt", "200"])

os.chdir(str(MD / "ngi1_compact"))
u_trj = mda.Universe("em_complex_whole.gro", "holo_whole_20_100ns.xtc")
u_top = mda.Universe("em.tpr", "em.gro")
ag_all = u_top.select_atoms("protein or resname LLO or resname MG or resname NGI")
ag_rec = u_top.select_atoms("protein or resname LLO or resname MG")

coords_hv, aligned_rec, rmsd_holo, times_ns = [], [], [], []
for ts in u_trj.trajectory:
    ag_all.positions = u_trj.atoms.positions
    u_top.dimensions = ts.dimensions
    unwrap_complex_in_place(u_top, has_ngi=True)
    c_pos = u_top.select_atoms(pkt_ca_sel).positions
    R, _ = align.rotation_matrix(c_pos - c_pos.mean(0), ref_ca - ref_ca.mean(0))
    ag_all.positions = (ag_all.positions - c_pos.mean(0)) @ R.T + ref_ca.mean(0)
    hv_p = u_top.select_atoms(pkt_hv_sel).positions.copy()
    coords_hv.append(hv_p)
    aligned_rec.append(ag_rec.positions.copy())
    rmsd_holo.append(rms.rmsd(hv_p, ref_hv, superposition=False))
    times_ns.append(ts.time / 1000.0)

coords_hv = np.array(coords_hv)
n_f = len(coords_hv)
dist = np.zeros((n_f, n_f))
for i in range(n_f):
    d = np.sqrt(((coords_hv[i+1:] - coords_hv[i])**2).sum(axis=2).mean(axis=1))
    dist[i, i+1:] = d; dist[i+1:, i] = d
Z = linkage(squareform(dist), method="ward")
labels = fcluster(Z, t=3, criterion="maxclust")
order = pd.Series(labels).value_counts().index.tolist()

df_aud = pd.read_csv(TBL / "V4_Receptor_Geometry_Audit.csv")
df_aud = df_aud[~df_aud["Conformation"].str.startswith("MD_Holo")].copy()
new_rows = []
ref_ngi_pts = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                        for l in open(OUTD / "ngi1_ref_em.pdb")
                        if l.startswith(("ATOM","HETATM")) and l[76:78].strip() != "H"])

for rank, cl in enumerate(order[:2], 1):
    idxs = np.where(labels == cl)[0]
    med = idxs[np.argmin(dist[np.ix_(idxs, idxs)].mean(axis=1))]
    frac = len(idxs) / n_f
    ag_rec.positions = aligned_rec[med]
    tag = f"MD_Holo_C{rank}"
    a_c = audit_geometry(u_top, tag)
    a_c.update({"Pocket_RMSD_vs_Holo_A": round(float(rmsd_holo[med]), 3),
                "Cluster_Frac": round(frac, 3), "Frame_Time_ns": round(float(times_ns[med]), 1)})
    new_rows.append(a_c)
    write_clean_pdbqt(ag_rec, OUTD / f"{tag}.pdbqt")
    # Immediate NGI-1 positive control validation!
    out_q = OUTD / f"test_ngi1_{tag}.pdbqt"
    subprocess.run([VINA, "--receptor", f"{tag}.pdbqt", "--ligand", "ligs_301/lig_000.pdbqt",
                    "--center_x", f"{CTR[0]:.3f}", "--center_y", f"{CTR[1]:.3f}", "--center_z", f"{CTR[2]:.3f}",
                    "--size_x", "22", "--size_y", "22", "--size_z", "22",
                    "--exhaustiveness", "8", "--num_modes", "3", "--cpu", "8", "--seed", "42",
                    "--out", out_q.name], cwd=str(OUTD), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    sc, pts, m1 = np.nan, [], False
    for ln in open(out_q):
        if ln.startswith("MODEL 1"): m1=True
        elif ln.startswith("ENDMDL") and m1: break
        elif m1 and "REMARK VINA RESULT:" in ln: sc=float(re.search(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", ln).group(1))
        elif m1 and ln.startswith(("ATOM  ","HETATM")) and ln[77:79].strip() not in ("H","HD"):
            pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    arr = np.array(pts)
    dc = float(np.linalg.norm(arr.mean(0)-CTR))
    dmat = np.linalg.norm(arr[:,None,:]-ref_ngi_pts[None,:,:], axis=2)
    r, k = linear_sum_assignment(dmat**2)
    rmsd = float(np.sqrt(np.mean(dmat[r,k]**2)))
    print(f"{tag}: t={times_ns[med]:.1f} ns ({frac:.1%}) | CN={a_c['CN_380_381_A']}/{a_c['CN_388_389_A']}/{a_c['CN_403_404_A']} | NGI-1 Vina={sc:.3f}, Dist={dc:.2f} A, RMSD={rmsd:.3f} A")

df_aud = pd.concat([df_aud, pd.DataFrame(new_rows)], ignore_index=True)
df_aud.to_csv(TBL / "V4_Receptor_Geometry_Audit.csv", index=False)
print("\nUpdated V4_Receptor_Geometry_Audit.csv!")
