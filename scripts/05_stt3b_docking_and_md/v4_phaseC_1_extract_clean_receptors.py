#!/usr/bin/env python3
"""V4 Phase C.1 (luad_md): PBC-exact extraction & geometry audit of 4 clean STT3B receptor conformations
(EM_NGI1_Holo, EM_Apo, MD_Apo_C1, MD_Apo_C2) from AMBER ff14SB + Lipid17 + OpenFF Sage 2.2.1 systems.
"""
import os, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
MD   = ROOT / "data" / "md" / "stt3b_md"
OUTD = ROOT / "data" / "md" / "stt3b_docking" / "v4_clean_ensemble"
TBL  = ROOT / "results" / "v4_final" / "tables"
GMX  = r"D:\gromacs2025.1GPU\bin\gmx.EXE"
OUTD.mkdir(parents=True, exist_ok=True); TBL.mkdir(parents=True, exist_ok=True)

AROM_ATOMS = {
    "PHE": {"CG","CD1","CD2","CE1","CE2","CZ"}, "TYR": {"CG","CD1","CD2","CE1","CE2","CZ"},
    "TRP": {"CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"},
    "HIS": {"CG","ND1","CD2","CE1","NE2"}, "HID": {"CG","ND1","CD2","CE1","NE2"},
    "HIE": {"CG","ND1","CD2","CE1","NE2"}, "HIP": {"CG","ND1","CD2","CE1","NE2"},
}

def ad4_type(atom):
    el, rn, nm = atom.element.upper(), atom.resname.upper(), atom.name.strip().upper()
    if el == "MG": return "Mg"
    if el == "H":
        return "HD" if any(b.element.upper() in ("N","O","S") for b in atom.bonded_atoms) else None
    if el == "C": return "A" if nm in AROM_ATOMS.get(rn, set()) else "C"
    if el == "O": return "OA"
    if el == "P": return "P"
    if el == "S": return "SA" if "H" not in [b.element.upper() for b in atom.bonded_atoms] else "S"
    if el == "N":
        if rn in ("HIS","HID","HIE") and nm in ("ND1","NE2") and "H" not in [b.element.upper() for b in atom.bonded_atoms]:
            return "NA"
        return "N"
    return el

def write_clean_pdbqt(ag, out_path):
    nonpolar_h_q = {}
    for a in ag:
        if a.element.upper() == "H":
            nbrs = list(a.bonded_atoms)
            if nbrs and all(b.element.upper() not in ("N","O","S") for b in nbrs):
                nonpolar_h_q[nbrs[0].index] = nonpolar_h_q.get(nbrs[0].index, 0.0) + float(a.charge)
    lines, counts, serial = [], {}, 1
    for a in ag:
        t = ad4_type(a)
        if t is None: continue
        q = float(a.charge) + nonpolar_h_q.get(a.index, 0.0)
        rec = "HETATM" if a.resname.upper() in ("LLO","MG") else "ATOM  "
        ch  = "A" if a.resname.upper() not in ("LLO","MG") else "L"
        nm  = a.name.strip()
        nm4 = f" {nm:<3s}" if len(nm) < 4 else nm[:4]
        x, y, z = a.position
        lines.append(f"{rec}{serial:5d} {nm4} {a.resname.upper()[:3]:>3s} {ch}{int(a.resid)%10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    {q:+6.3f} {t:<2s}\n")
        counts[t] = counts.get(t, 0) + 1; serial += 1
    with open(out_path, "w") as f: f.writelines(lines)
    return counts

def unwrap_mol_to_anchor(coords, anchor, box_abc):
    """Shift a whole molecule's COM by integer box vectors to sit nearest to anchor."""
    com = coords.mean(axis=0)
    shift = np.round((anchor - com) / box_abc) * box_abc
    return coords + shift

def unwrap_complex_in_place(u, has_ngi=False):
    """After -pbc whole, shift seg_1 (Chain B/2nd seg), LLO, MG (and NGI) to the exact same periodic image as seg_0 active site."""
    box = u.dimensions[:3]
    p_s0 = u.select_atoms("protein and resid 1:423")
    anchor = u.select_atoms("protein and resid 41 258 319 341").center_of_geometry()
    p_s1 = u.select_atoms("protein and resid 424:999")
    if len(p_s1): p_s1.positions = unwrap_mol_to_anchor(p_s1.positions, p_s0.center_of_geometry(), box)
    for sel in (["resname LLO", "resname MG", "resname NGI"] if has_ngi else ["resname LLO", "resname MG"]):
        ag = u.select_atoms(sel)
        if len(ag): ag.positions = unwrap_mol_to_anchor(ag.positions, anchor, box)

def audit_geometry(u, tag):
    p = u.select_atoms("protein")
    c = {r.resid: r.atoms.select_atoms("name C").positions[0] for r in p.residues if len(r.atoms.select_atoms("name C"))==1}
    n = {r.resid: r.atoms.select_atoms("name N").positions[0] for r in p.residues if len(r.atoms.select_atoms("name N"))==1}
    b380 = float(np.linalg.norm(c[318] - n[319]))
    b388 = float(np.linalg.norm(c[326] - n[327]))
    b403 = float(np.linalg.norm(c[341] - n[342]))
    # Check all intra-segment peptide bonds (excluding real chain break 423-424)
    out_n = [r for r in sorted(c) if (r+1) in n and r != 423 and abs(np.linalg.norm(c[r]-n[r+1])-1.33) > 0.15]
    d_mg_asp = float(np.min(np.linalg.norm(u.select_atoms("resid 41 and name OD*").positions - u.select_atoms("resname MG").positions[0], axis=1)))
    d_mg_llo = float(np.min(np.linalg.norm(u.select_atoms("resname LLO and element O").positions - u.select_atoms("resname MG").positions[0], axis=1)))
    return {"Conformation": tag, "CN_380_381_A": round(b380,3), "CN_388_389_A": round(b388,3),
            "CN_403_404_A": round(b403,3), "IntraSeg_CN_Outliers": len(out_n),
            "MG_Asp103_A": round(d_mg_asp,2), "MG_LLO_O_A": round(d_mg_llo,2)}

def trj_whole(folder, tpr, traj_in, out_file, sel_str, extra=None):
    os.chdir(str(folder))
    u0 = mda.Universe(tpr, "em.gro")
    idx1 = u0.select_atoms(sel_str).indices + 1
    with open("tmp_sub.ndx", "w") as fn:
        fn.write("[ Sub ]\n")
        for i in range(0, len(idx1), 15): fn.write(" ".join(map(str, idx1[i:i+15])) + "\n")
    cmd = [GMX, "trjconv", "-s", tpr, "-f", traj_in, "-n", "tmp_sub.ndx", "-o", out_file, "-pbc", "whole"] + (extra or [])
    subprocess.run(cmd, input="0\n", text=True, check=True, capture_output=True)

# 1. EM_NGI1_Holo (whole + active-site unwrapped!)
trj_whole(MD / "ngi1_compact", "em.tpr", "em.gro", "em_complex_whole.gro", "protein or resname LLO or resname MG or resname NGI")
os.chdir(str(MD / "ngi1_compact"))
u_ref_full = mda.Universe("em.tpr", "em.gro")
ag_ref = u_ref_full.select_atoms("protein or resname LLO or resname MG or resname NGI")
u_w = mda.Universe("em_complex_whole.gro")
ag_ref.positions = u_w.atoms.positions
u_ref_full.dimensions = u_w.dimensions
unwrap_complex_in_place(u_ref_full, has_ngi=True)

ref_ngi = u_ref_full.select_atoms("resname NGI")
ref_rec = u_ref_full.select_atoms("protein or resname LLO or resname MG")
pkt_res = sorted({int(r.resid) for r in u_ref_full.select_atoms("protein and around 5.0 resname NGI").residues})
pkt_ca_sel = "protein and name CA and resid " + " ".join(map(str, pkt_res))
pkt_hv_sel = "(protein and not name H* and resid " + " ".join(map(str, pkt_res)) + ") or (resname LLO and (element P or element O or element N))"

ctr = ref_ngi.center_of_geometry()
np.save(str(OUTD / "pocket_center_em.npy"), ctr)
ref_ngi.write(str(OUTD / "ngi1_ref_em.pdb"))
print(f"Unified pocket center (EM_NGI1_Holo whole): {ctr.round(3)}, pocket residues: {len(pkt_res)}")

audits = [{"Conformation": "Orig_PreEM_Graft", "CN_380_381_A": 0.566, "CN_388_389_A": 2.917,
           "CN_403_404_A": 1.013, "IntraSeg_CN_Outliers": 3, "MG_Asp103_A": np.nan, "MG_LLO_O_A": np.nan,
           "Pocket_RMSD_vs_Holo_A": np.nan, "Cluster_Frac": np.nan, "Frame_Time_ns": np.nan}]
a_ref = audit_geometry(u_ref_full, "EM_NGI1_Holo")
a_ref.update({"Pocket_RMSD_vs_Holo_A": 0.0, "Cluster_Frac": np.nan, "Frame_Time_ns": 0.0})
audits.append(a_ref)
write_clean_pdbqt(ref_rec, OUTD / "EM_NGI1_Holo.pdbqt")

# 2. EM_Apo (whole + active-site unwrapped + aligned to EM_NGI1_Holo)
trj_whole(MD / "apo_compact", "em.tpr", "em.gro", "em_complex_whole.gro", "protein or resname LLO or resname MG")
os.chdir(str(MD / "apo_compact"))
u_em = mda.Universe("em.tpr", "em.gro")
ag_em = u_em.select_atoms("protein or resname LLO or resname MG")
u_ew = mda.Universe("em_complex_whole.gro")
ag_em.positions = u_ew.atoms.positions
u_em.dimensions = u_ew.dimensions
unwrap_complex_in_place(u_em, has_ngi=False)

ref_ca = u_ref_full.select_atoms(pkt_ca_sel).positions.copy()
ref_hv = u_ref_full.select_atoms(pkt_hv_sel).positions.copy()
em_ca  = u_em.select_atoms(pkt_ca_sel).positions
R, _ = align.rotation_matrix(em_ca - em_ca.mean(0), ref_ca - ref_ca.mean(0))
ag_em.positions = (ag_em.positions - em_ca.mean(0)) @ R.T + ref_ca.mean(0)
r_em = rms.rmsd(u_em.select_atoms(pkt_hv_sel).positions, ref_hv, superposition=False)
a_em = audit_geometry(u_em, "EM_Apo")
a_em.update({"Pocket_RMSD_vs_Holo_A": round(float(r_em), 3), "Cluster_Frac": np.nan, "Frame_Time_ns": 0.0})
audits.append(a_em)
write_clean_pdbqt(ag_em, OUTD / "EM_Apo.pdbqt")

# 3. 100 ns Inhibitor-Free Apo MD (20-100 ns, dt=200 ps): whole + per-frame active-site unwrap & clustering
whole_xtc = MD / "apo_compact" / "apo_whole_20_100ns.xtc"
if not whole_xtc.exists():
    trj_whole(MD / "apo_compact", "md_rep1.tpr", "md_rep1.xtc", str(whole_xtc),
              "protein or resname LLO or resname MG", ["-b", "20000", "-dt", "200"])

os.chdir(str(MD / "apo_compact"))
u_trj = mda.Universe("em_complex_whole.gro", "apo_whole_20_100ns.xtc")
u_top = mda.Universe("em.tpr", "em.gro")
ag_sub = u_top.select_atoms("protein or resname LLO or resname MG")

coords_hv, aligned_all, rmsd_to_holo, times_ns = [], [], [], []
for ts in u_trj.trajectory:
    ag_sub.positions = u_trj.atoms.positions
    u_top.dimensions = ts.dimensions
    unwrap_complex_in_place(u_top, has_ngi=False)
    c_pos = u_top.select_atoms(pkt_ca_sel).positions
    R, _ = align.rotation_matrix(c_pos - c_pos.mean(0), ref_ca - ref_ca.mean(0))
    ag_sub.positions = (ag_sub.positions - c_pos.mean(0)) @ R.T + ref_ca.mean(0)
    hv_p = u_top.select_atoms(pkt_hv_sel).positions.copy()
    coords_hv.append(hv_p)
    aligned_all.append(ag_sub.positions.copy())
    rmsd_to_holo.append(rms.rmsd(hv_p, ref_hv, superposition=False))
    times_ns.append(ts.time / 1000.0)

coords_hv = np.array(coords_hv)
print(f"Apo MD 20-100 ns pocket heavy-atom RMSD vs EM_NGI1_Holo: mean={np.mean(rmsd_to_holo):.2f} A, range=[{np.min(rmsd_to_holo):.2f}, {np.max(rmsd_to_holo):.2f}] A")

n_f = len(coords_hv)
dist = np.zeros((n_f, n_f))
for i in range(n_f):
    d = np.sqrt(((coords_hv[i+1:] - coords_hv[i])**2).sum(axis=2).mean(axis=1))
    dist[i, i+1:] = d; dist[i+1:, i] = d
Z = linkage(squareform(dist), method="ward")
labels = fcluster(Z, t=3, criterion="maxclust")
order = pd.Series(labels).value_counts().index.tolist()

for rank, cl in enumerate(order[:2], 1):
    idxs = np.where(labels == cl)[0]
    med = idxs[np.argmin(dist[np.ix_(idxs, idxs)].mean(axis=1))]
    frac = len(idxs) / n_f
    ag_sub.positions = aligned_all[med]
    tag = f"MD_Apo_C{rank}"
    a_c = audit_geometry(u_top, tag)
    a_c.update({"Pocket_RMSD_vs_Holo_A": round(float(rmsd_to_holo[med]), 3),
                "Cluster_Frac": round(frac, 3), "Frame_Time_ns": round(float(times_ns[med]), 1)})
    audits.append(a_c)
    write_clean_pdbqt(ag_sub, OUTD / f"{tag}.pdbqt")

df_aud = pd.DataFrame(audits)
df_aud.to_csv(TBL / "V4_Receptor_Geometry_Audit.csv", index=False)
print("\n=== V4 Receptor Geometry & Active-Site Audit ===")
print(df_aud.to_string(index=False))
