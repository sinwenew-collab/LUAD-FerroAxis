#!/usr/bin/env python3
"""V4 Phase C.5 (luad_md): Dual-isoform (STT3A 8PN9 vs clean STT3B EM_Holo / MD_Holo_C2 / MD_Apo_C1)
high-exhaustiveness (e=32) comparative docking of 4 chemically verified experimental OST inhibitors:
  - NGI-1   (pan-OST reference; Nat Chem Biol 2016; Cell 2024 8PN9)
  - NGI-189 (OST-A preferring; Cell Chem Biol 2025, CAS 2763063-26-7, active in NSCLC PDX)
  - NGI-190 (OST-B/STT3B preferring; Cell Chem Biol 2025, CAS 2763063-58-5)
  - C19     (STT3B preferring; Cell Chem Biol 2018, Enamine Z26531254)
"""
import os, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from scipy.optimize import linear_sum_assignment

ROOT   = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
DDIR   = ROOT / "data" / "md" / "stt3b_docking"
EDIR   = DDIR / "v4_clean_ensemble"
ODIR   = DDIR / "v4_ost_inhibitors"
TBL    = ROOT / "results" / "v4_final" / "tables"
VINA   = r"D:\AUTODOCK\vina_1.2.7_win.exe"
OBABEL = r"D:\AUTODOCK\OpenBabel-2.3.2\obabel.exe"
ENV    = {**os.environ, "BABEL_DATADIR": r"D:\AUTODOCK\OpenBabel-2.3.2\data"}
ODIR.mkdir(parents=True, exist_ok=True)

INHIBITORS = [
    ("NGI-1",   "Pan-OST (Ref)",    "C17H22N4O3S2",   "Cc1cnc(s1)NC(=O)c2cc(ccc2N3CCCC3)S(=O)(=O)N(C)C"),
    ("NGI-189", "OST-A preferring", "C22H30N4O4S2",   "CCc1cnc(s1)NC(=O)c2cc(ccc2N(C)C3CCCC3)S(=O)(=O)N4CCOCC4"),
    ("NGI-190", "OST-B preferring", "C20H24F2N4O4S2", "CCc1cnc(s1)NC(=O)c2cc(ccc2N3CCC(F)(F)C3)S(=O)(=O)N4CCOCC4"),
    ("C19",     "STT3B preferring", "C21H25N3O4S",    "O=C(Nc1c(N2CCCC2)ccc(S(=O)(=O)N3CCOCC3)c1)c4ccccc4"),
]

# 1. Verify exact formula & MW and prepare clean 3D PDBQTs
os.chdir(str(ODIR))
for nm, role, exp_f, smi in INHIBITORS:
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, f"Invalid SMILES for {nm}"
    got_f = rdMolDescriptors.CalcMolFormula(mol)
    mw = Descriptors.MolWt(mol)
    assert got_f == exp_f, f"Formula mismatch for {nm}: got {got_f}, expected {exp_f}"
    print(f"Verified {nm:7s} ({role:16s}): {got_f}, MW={mw:.2f}")
    m3 = Chem.AddHs(mol)
    p = AllChem.ETKDGv3(); p.randomSeed = 42
    AllChem.EmbedMolecule(m3, p); AllChem.MMFFOptimizeMolecule(m3, maxIters=500)
    sdf, pq = f"{nm}.sdf", f"{nm}.pdbqt"
    with open(sdf, "w") as f: f.write(Chem.MolToMolBlock(m3) + "$$$$\n")
    subprocess.run([OBABEL, sdf, "-O", pq, "-p", "7.4", "--partialcharge", "gasteiger"],
                   env=ENV, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

# 2. Pocket centers & reference NGI-1 coords for both STT3A (8PN9) and STT3B (EM_NGI1_Holo)
pts_8pn9 = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in open(DDIR / "8PN9_ZXT_native.pdb")
                     if l.startswith(("ATOM","HETATM")) and l[76:78].strip() != "H"])
ctr_8pn9 = pts_8pn9.mean(0)
pts_6s7t = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in open(EDIR / "ngi1_ref_em.pdb")
                     if l.startswith(("ATOM","HETATM")) and l[76:78].strip() != "H"])
ctr_6s7t = np.load(str(EDIR / "pocket_center_em.npy"))

RECS = [
    ("STT3A_8PN9_Holo",  DDIR / "8PN9_holo_rec.pdbqt",  ctr_8pn9, pts_8pn9),
    ("STT3B_EM_Holo",    EDIR / "EM_NGI1_Holo.pdbqt",   ctr_6s7t, pts_6s7t),
    ("STT3B_MD_Holo_C2", EDIR / "MD_Holo_C2.pdbqt",     ctr_6s7t, pts_6s7t),
    ("STT3B_MD_Apo_C1",  EDIR / "MD_Apo_C1.pdbqt",      ctr_6s7t, pts_6s7t),
]

def parse_m1(pdbqt_path, ctr, ref_pts, is_ngi1):
    sc, pts, m1 = np.nan, [], False
    for ln in open(pdbqt_path, errors="ignore"):
        if ln.startswith("MODEL 1"): m1 = True
        elif ln.startswith("ENDMDL") and m1: break
        elif m1 and "REMARK VINA RESULT:" in ln:
            m = re.search(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", ln)
            if m: sc = float(m.group(1))
        elif m1 and ln.startswith(("ATOM  ","HETATM")) and ln[77:79].strip() not in ("H","HD"):
            pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    arr = np.array(pts)
    dc = round(float(np.linalg.norm(arr.mean(0) - ctr)), 2)
    rmsd = np.nan
    if is_ngi1 and len(arr) == len(ref_pts):
        dmat = np.linalg.norm(arr[:,None,:] - ref_pts[None,:,:], axis=2)
        r, k = linear_sum_assignment(dmat**2)
        rmsd = round(float(np.sqrt(np.mean(dmat[r,k]**2))), 3)
    return sc, dc, rmsd

rows = []
for rname, rpath, ctr, ref_pts in RECS:
    for nm, role, _, _ in INHIBITORS:
        out_q = ODIR / f"{rname}__{nm}_out.pdbqt"
        cmd = [VINA, "--receptor", str(rpath), "--ligand", f"{nm}.pdbqt",
               "--center_x", f"{ctr[0]:.3f}", "--center_y", f"{ctr[1]:.3f}", "--center_z", f"{ctr[2]:.3f}",
               "--size_x", "22", "--size_y", "22", "--size_z", "22",
               "--exhaustiveness", "32", "--num_modes", "9", "--cpu", "12", "--seed", "42",
               "--out", out_q.name]
        subprocess.run(cmd, cwd=str(ODIR), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        sc, dc, rmsd = parse_m1(out_q, ctr, ref_pts, nm == "NGI-1")
        rows.append({"Receptor": rname, "Inhibitor": nm, "Exp_Profile": role,
                     "Vina_e32_kcal_mol": sc, "CenterDist_A": dc, "NGI1_RMSD_A": rmsd})

df = pd.DataFrame(rows)
df.to_csv(TBL / "V4_OST_KnownInhibitors_DualIsoform_Docking.csv", index=False)
print("\n=== Dual-Isoform (STT3A 8PN9 vs Clean STT3B) High-Exhaustiveness (e=32) Docking ===")
print(df.to_string(index=False))
