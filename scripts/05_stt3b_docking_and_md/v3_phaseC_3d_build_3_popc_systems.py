"""Phase C.3d (luad_md): Build compact explicit-POPC systems (Apo, NGI-1, Olaparib) & verify GPU speed."""
import os, subprocess
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from openff.toolkit import ForceField, Molecule, Topology
from openff.interchange import Interchange
from openff.units import unit as off_unit
import parmed as pmd

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
DDIR = ROOT / "data" / "md" / "stt3b_docking"
MDIR = ROOT / "data" / "md" / "stt3b_md"
COF_DIR = MDIR / "cofactors"
GMX = r"D:\gromacs2025.1GPU\bin\gmx.EXE"
shift = np.load(MDIR / "membrane_shift_A.npy")

def reorder_h_adj(mol):
    order, seen = [], set()
    for a in mol.GetAtoms():
        if a.GetSymbol() != "H":
            order.append(a.GetIdx()); seen.add(a.GetIdx())
            for nb in a.GetNeighbors():
                if nb.GetSymbol() == "H" and nb.GetIdx() not in seen:
                    order.append(nb.GetIdx()); seen.add(nb.GetIdx())
    for a in mol.GetAtoms():
        if a.GetIdx() not in seen: order.append(a.GetIdx())
    return Chem.RenumberAtoms(mol, order)

def mol_to_pmd_hmr(resname: str, mol_with_h: Chem.Mol, shift_A: np.ndarray) -> pmd.Structure:
    mol = reorder_h_adj(Chem.MolFromMolBlock(Chem.MolToMolBlock(mol_with_h), removeHs=False))
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x + float(shift_A[0]), p.y + float(shift_A[1]), p.z + float(shift_A[2])))
    offm = Molecule.from_rdkit(Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False), allow_undefined_stereo=True)
    offm.assign_partial_charges(partial_charge_method="openff-gnn-am1bcc-1.0.0.pt")
    top = Topology.from_molecules([offm]); top.box_vectors = np.eye(3) * 10.0 * off_unit.nanometer
    ic = Interchange.from_smirnoff(ForceField("openff_unconstrained-2.2.1.offxml"), top, charge_from_molecules=[offm])
    ps = pmd.openmm.load_topology(ic.to_openmm_topology(), ic.to_openmm(combine_nonbonded_forces=True), xyz=ic.positions.m_as(off_unit.nanometer)*10.0)
    for r in ps.residues: r.name = resname
    for a in ps.atoms:
        a.type = f"{resname}_{a.type}"; a.atom_type.name = a.type
    pmd.tools.HMassRepartition(ps, 3.0).execute()
    return ps

def prep_docked_mode1(sdf_path: Path, smiles: str) -> Chem.Mol:
    blk = [b for b in sdf_path.read_text(encoding="utf-8").split("$$$$") if b.strip()][0]
    m0 = Chem.RemoveHs(Chem.MolFromMolBlock(blk.lstrip("\r\n")))
    tmpl = Chem.MolFromSmiles(smiles)
    m = AllChem.AssignBondOrdersFromTemplate(tmpl, m0)
    Chem.SanitizeMol(m)
    mh = Chem.AddHs(m, addCoords=True)
    mp = AllChem.MMFFGetMoleculeProperties(mh)
    ff = AllChem.MMFFGetMoleculeForceField(mh, mp)
    for a in mh.GetAtoms():
        if a.GetSymbol() != "H": ff.AddFixedPoint(a.GetIdx())
    ff.Minimize(maxIts=500)
    return mh

# 1. Load base membrane & crop outer peripheral POP/HOH/NA/CL via O(N) atom boolean mask (instant!)
base = pmd.load_file(str(MDIR / "stt3b_popc_base.top"), xyz=str(MDIR / "stt3b_popc_base.gro"))
prot_xyz = np.array([[a.xx, a.xy, a.xz] for r in base.residues if r.name not in ("POP","HOH","NA","CL","MG") for a in r.atoms])
xmin, xmax = prot_xyz[:,0].min() - 13.5, prot_xyz[:,0].max() + 13.5
ymin, ymax = prot_xyz[:,1].min() - 13.5, prot_xyz[:,1].max() + 13.5
keep_res = []
for r in base.residues:
    if r.name in ("POP", "HOH", "NA", "CL"):
        rc = np.mean([[a.xx, a.xy] for a in r.atoms], axis=0)
        keep_res.append(xmin <= rc[0] <= xmax and ymin <= rc[1] <= ymax)
    else:
        keep_res.append(True)
# Balance NA/CL inside keep_res so net charge == +2 (exact balance for LLO -2!)
q_cur = round(sum(sum(a.charge for a in r.atoms) for r, k in zip(base.residues, keep_res) if k))
if q_cur != 2:
    diff = q_cur - 2
    t_ion = "NA" if diff > 0 else "CL"
    rem = abs(diff)
    for idx in range(len(base.residues) - 1, -1, -1):
        if keep_res[idx] and base.residues[idx].name == t_ion:
            keep_res[idx] = False; rem -= 1
            if rem == 0: break
keep_atoms = np.array([keep_res[a.residue.idx] for a in base.atoms], dtype=bool)
base = base[keep_atoms]
# Set tight periodic box (A) matching kept coordinates (+1.5 A margin so zero boundary clash before NPT!)
c_all = base.coordinates
base.box = [float(c_all[:,0].max()-c_all[:,0].min()+1.5), float(c_all[:,1].max()-c_all[:,1].min()+1.5), float(base.box[2]), 90.0, 90.0, 90.0]
n_pop = sum(1 for r in base.residues if r.name == "POP")
n_hoh = sum(1 for r in base.residues if r.name == "HOH")
print(f"Compact base: atoms={len(base.atoms)}, POP={n_pop}, HOH={n_hoh}, q={sum(a.charge for a in base.atoms):+.4f}, box={np.round(base.box[:3],1)} A", flush=True)

# 2. Parameterize LLO (-2), NGI-1 (0), and Olaparib (0) via OpenFF Sage 2.2.1 + NAGL + HMR 3.0
llo_mol = Chem.MolFromMolBlock((COF_DIR / "LLO_6S7T_frame.sdf").read_text(encoding="utf-8"), removeHs=False)
llo_ps = mol_to_pmd_hmr("LLO", llo_mol, shift)

fda_df = pd.read_csv(ROOT / "results" / "v3_rebuild" / "phaseC_STT3B_FDA_screen_results.csv")
ngi_smi = "Cc1cnc(s1)NC(=O)c2cc(ccc2N3CCCC3)S(=O)(=O)N(C)C"
ola_smi = fda_df.loc[fda_df["name"] == "olaparib", "smiles"].iloc[0]
ngi_ps = mol_to_pmd_hmr("NGI", prep_docked_mode1(DDIR / "top32_NGI_1_POS_CTRL.sdf", ngi_smi), shift)
ola_ps = mol_to_pmd_hmr("OLA", prep_docked_mode1(DDIR / "top32_olaparib.sdf", ola_smi), shift)
print(f"Parameterized LLO(q={sum(a.charge for a in llo_ps.atoms):+.2f}), NGI(q={sum(a.charge for a in ngi_ps.atoms):+.2f}), OLA(q={sum(a.charge for a in ola_ps.atoms):+.2f})")

# 3. Export 3 complete GROMACS systems: apo_compact, ngi1_compact, olap_compact
for tag, extra in [("apo_compact", None), ("ngi1_compact", ngi_ps), ("olap_compact", ola_ps)]:
    sdir = MDIR / tag; sdir.mkdir(parents=True, exist_ok=True)
    sys_s = base + llo_ps if extra is None else base + llo_ps + extra
    sys_s.box = base.box
    sys_s.save(str(sdir / "topol.top"), overwrite=True)
    sys_s.save(str(sdir / "init.gro"), overwrite=True)
    print(f"Saved {tag}: atoms={len(sys_s.atoms)}, net_q={sum(a.charge for a in sys_s.atoms):+.4f}")
