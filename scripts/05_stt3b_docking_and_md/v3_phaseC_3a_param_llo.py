"""Phase C.3a (luad_md): Build covalently linked Dol-PP-GlcNAc2 (LLO, -2) & verify OpenFF Sage 2.2.1 + NAGL."""
import os
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from openff.toolkit import ForceField, Molecule, Topology
from openff.interchange import Interchange
from openff.units import unit as off_unit

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
DDIR = ROOT / "data" / "md" / "stt3b_docking"
MDIR = ROOT / "data" / "md" / "stt3b_md"
COF_DIR = MDIR / "cofactors"
COF_DIR.mkdir(parents=True, exist_ok=True)

# Exact SMILES of deprotonated (-2) Dol-PP-(alpha-D-GlcNAc)-(1->4)-(beta-D-GlcNAc) matching 8PN9 OTP+NDG1+NAG2 (77 heavy atoms)
# Verify atom count: OTP(49) + NDG(14) + NAG(14) = 77 heavy atoms!
LLO_SMI = (
    "CC(=CCC/C(=C/CC/C(=C/CC/C(=C/CC/C(=C/CC/C(=C/CC/C(=C/CC/C(=C/CO"
    "[P@](=O)([O-])OP(=O)([O-])O[C@H]1O[C@H](CO)[C@@H](O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2NC(C)=O)[C@H](O)[C@H]1NC(C)=O"
    ")/C)/C)/C)/C)/C)/C)/C)C"
)
tmpl = Chem.MolFromSmiles(LLO_SMI)
print(f"LLO template: heavy_atoms={tmpl.GetNumHeavyAtoms()}, formal_charge={Chem.GetFormalCharge(tmpl)}")

# Load 3D coordinates of OTP+NDG1+NAG2 from 6S7T_IF_EL5_llo.pdb (in 6S7T frame) & shift to z_mid=0 (later)
raw_pdb = (DDIR / "6S7T_IF_EL5_llo.pdb").read_text(encoding="utf-8")
raw_mol = Chem.MolFromPDBBlock(raw_pdb, removeHs=True, sanitize=False)
print(f"PDB LLO raw heavy_atoms={raw_mol.GetNumAtoms()}, frags={len(Chem.GetMolFrags(raw_mol))}")

# Explicitly ensure covalent bonds OTP:O7-NDG1:C1 and NDG1:O4-NAG2:C1 exist in rwmol before template matching
rw = Chem.RWMol(raw_mol)
idx_map = {}
for a in rw.GetAtoms():
    info = a.GetPDBResidueInfo()
    idx_map[(info.GetResidueName().strip(), info.GetResidueNumber(), info.GetName().strip())] = a.GetIdx()
for k1, k2 in [(("OTP", 805, "O7"), ("NDG", 1, "C1")), (("NDG", 1, "O4"), ("NAG", 2, "C1"))]:
    i1, i2 = idx_map[k1], idx_map[k2]
    if rw.GetBondBetweenAtoms(i1, i2) is None:
        rw.AddBond(i1, i2, Chem.BondType.SINGLE)
        print(f"Added covalent bond {k1} -- {k2}")
mol3d = AllChem.AssignBondOrdersFromTemplate(tmpl, rw.GetMol())
Chem.SanitizeMol(mol3d)
mol3d_h = Chem.AddHs(mol3d, addCoords=True)
# Lightly relax ONLY added hydrogens (heavy atoms frozen) via MMFF
mp = AllChem.MMFFGetMoleculeProperties(mol3d_h)
ff_m = AllChem.MMFFGetMoleculeForceField(mol3d_h, mp)
for a in mol3d_h.GetAtoms():
    if a.GetSymbol() != "H": ff_m.AddFixedPoint(a.GetIdx())
ff_m.Minimize(maxIts=500)
print(f"LLO 3D with H: total_atoms={mol3d_h.GetNumAtoms()}, formal_q={Chem.GetFormalCharge(mol3d_h)}")

# Save clean 3D SDF & verify OpenFF Sage 2.2.1 + NAGL charging
(COF_DIR / "LLO_6S7T_frame.sdf").write_text(Chem.MolToMolBlock(mol3d_h) + "$$$$\n", encoding="utf-8")
offmol = Molecule.from_rdkit(Chem.MolFromMolBlock(Chem.MolToMolBlock(mol3d_h), removeHs=False), allow_undefined_stereo=True)
offmol.assign_partial_charges(partial_charge_method="openff-gnn-am1bcc-1.0.0.pt")
qsum = float(offmol.partial_charges.m.sum())
top = Topology.from_molecules([offmol])
top.box_vectors = np.eye(3) * 10.0 * off_unit.nanometer
ic = Interchange.from_smirnoff(ForceField("openff_unconstrained-2.2.1.offxml"), top, charge_from_molecules=[offmol])
print(f"OpenFF Sage 2.2.1 + NAGL on LLO: SUCCESS! q_sum={qsum:+.4f}, n_atoms={offmol.n_atoms}")
