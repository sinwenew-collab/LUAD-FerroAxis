"""Phase C.3b (luad_md): Build explicit AMBER ff14SB + Lipid17 POPC bilayer around STT3B (6S7T-IF) + MG + LLO."""
import os
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO
import openmm as mm
import openmm.app as app
import openmm.unit as u
from pdbfixer import PDBFixer
import parmed as pmd

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
PDIR = ROOT / "data" / "md" / "stt3b_probe"
DDIR = ROOT / "data" / "md" / "stt3b_docking"
MDIR = ROOT / "data" / "md" / "stt3b_md"
MDIR.mkdir(parents=True, exist_ok=True)

# 1. Compute exact membrane midplane z_mid from 10 co-resolved EGY phospholipids in 6S7T
s6 = MMCIFParser(QUIET=True).get_structure("6S7T", str(PDIR / "6S7T.cif"))[0]
egy_p = np.array([r["P"].coord for ch in s6 for r in ch if r.resname == "EGY" and "P" in r])
z_mid = float(0.5 * (egy_p[:, 2].min() + egy_p[:, 2].max()))

# Load induced-fit STT3B protein (6S7T_IF_EL5_prot.pdb), center XY & set ER midplane to z=0, split at distal gap 485|533
prot_s = PDBParser(QUIET=True).get_structure("prot", str(DDIR / "6S7T_IF_EL5_prot.pdb"))[0]
all_xyz = np.array([a.coord for a in prot_s.get_atoms()])
shift = np.array([-all_xyz[:, 0].mean(), -all_xyz[:, 1].mean(), -z_mid])
np.save(MDIR / "membrane_shift_A.npy", shift)
print(f"Membrane shift (A): {shift.round(3)} | EGY P shifted z: {(egy_p[:,2]+shift[2]).min():.1f}..{(egy_p[:,2]+shift[2]).max():.1f} A")

# Write 2-chain shifted PDB (Chain A: 63..485, Chain B: 533..815) so 50A-remote gap is capped cleanly (no artificial 47AA loop)
clean_pdb = MDIR / "STT3B_IF_shifted_2chain.pdb"
with open(clean_pdb, "w") as f:
    serial = 1
    for cid, lo, hi in [("A", 1, 485), ("B", 533, 999)]:
        for r in prot_s["A"]:
            if r.id[0] == " " and lo <= r.id[1] <= hi:
                for a in r:
                    x, y, z = a.coord + shift
                    el = (a.element or a.name[0]).strip().rjust(2)
                    f.write(f"ATOM  {serial:5d} {a.name:^4s} {r.resname:>3s} {cid}{r.id[1]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el}\n")
                    serial += 1
        f.write("TER\n")
    f.write("END\n")

# Fix any missing sidechain atoms (NOT adding missing loops!) + add pH 7.4 H via PDBFixer
fixer = PDBFixer(filename=str(clean_pdb))
fixer.findMissingResidues()
fixer.missingResidues = {}  # Do NOT fabricate 47-AA distal loop 485-533
fixer.findMissingAtoms()
print(f"PDBFixer missing heavy atoms to repair: {sum(len(v) for v in fixer.missingAtoms.values())}")
fixer.addMissingAtoms()
fixer.addMissingHydrogens(7.4)

# Embed STT3B in explicit AMBER Lipid17 POPC lipid bilayer + TIP3P + 0.15 M NaCl
ff = app.ForceField("amber14/protein.ff14SB.xml", "amber14/lipid17.xml", "amber14/tip3p.xml")
mod = app.Modeller(fixer.topology, fixer.positions)
# Add catalytic MG2+ (shifted) before membrane build so water/lipids respect it
mg_pos = (next([r for r in s6["A"] if r.resname == "MG"][0].get_atoms()).coord + shift) * 0.1  # nm
mg_top = app.Topology(); mg_ch = mg_top.addChain("M"); mg_res = mg_top.addResidue("MG", mg_ch)
mg_top.addAtom("MG", app.element.magnesium, mg_res)
mod.add(mg_top, [mm.Vec3(*mg_pos)] * u.nanometer)

print("Building explicit Lipid17 POPC bilayer + TIP3P + 0.15 M NaCl (padding=0.9 nm)...")
mod.addMembrane(ff, lipidType="POPC", minimumPadding=0.9 * u.nanometer, ionicStrength=0.15 * u.molar, neutralize=True)

# Remove any HOH (or Lipid17 PA/PC/OL) clashing (< 2.5 A) with LLO or NGI-1 pocket space
llo_xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(DDIR / "6S7T_IF_EL5_llo.pdb") if l.startswith(("ATOM","HETATM"))]) + shift
zxt_xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(DDIR / "6S7T_ZXT_transposed_ref.pdb") if l.startswith(("ATOM","HETATM"))]) + shift
excl_nm = np.vstack([llo_xyz, zxt_xyz]) * 0.1  # nm
pos_nm = np.array([[p.x, p.y, p.z] for p in mod.positions.value_in_unit(u.nanometer)])
to_del = []
for res in mod.topology.residues():
    if res.name in ("HOH", "WAT"):
        idxs = [a.index for a in res.atoms() if a.element != app.element.hydrogen]
        pts = pos_nm[idxs]
        if np.sqrt(((pts[:, None, :] - excl_nm[None, :, :])**2).sum(-1)).min() < 0.25:
            to_del.append(res)
if to_del:
    print(f"Removing {len(to_del)} HOH overlapping LLO/NGI-1 pocket")
    mod.delete(to_del)

# Remove 2 CL- ions to neutralize LLO (-2) -> final net charge with LLO (-2) + MG (+2) = 0
cl_res = [r for r in mod.topology.residues() if r.name == "CL"]
mod.delete(cl_res[-2:])

rc = {}
for r in mod.topology.residues(): rc[r.name] = rc.get(r.name, 0) + 1
print(f"Base membrane box: atoms={mod.topology.getNumAtoms()}, POPC(PC)={rc.get('PC',0)}, HOH={rc.get('HOH',0)}, NA={rc.get('NA',0)}, CL={rc.get('CL',0)}, MG={rc.get('MG',0)}")
# Use constraints=None, rigidWater=False so ParmEd sees TIP3P O-H bonds/H-O-H angles and emits valid GROMACS [ settles ]!
system = ff.createSystem(mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0*u.nanometer, constraints=None, rigidWater=False)
pstruct = pmd.openmm.load_topology(mod.topology, system, xyz=mod.positions)
pmd.tools.HMassRepartition(pstruct, 3.0).execute()
pstruct.save(str(MDIR / "stt3b_popc_base.top"), overwrite=True)
pstruct.save(str(MDIR / "stt3b_popc_base.gro"), overwrite=True)
print("Exported HMR-3.0 GROMACS membrane base: stt3b_popc_base.top & .gro!")
