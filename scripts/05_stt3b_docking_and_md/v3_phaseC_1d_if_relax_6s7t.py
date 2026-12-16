"""Phase C.1d (luad_md): Measure EL5 loop shift (8PN9 vs 6S7T) & build clash-free induced-fit STT3B (6S7T-IF)."""
import os, subprocess, numpy as np
from Bio.PDB import MMCIFParser, PDBIO, Select, Superimposer
from Bio.Data.PDBData import protein_letters_3to1
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
PDIR = os.path.join(ROOT, "data", "md", "stt3b_probe")
DDIR = os.path.join(ROOT, "data", "md", "stt3b_docking")
VINA = r"D:\AUTODOCK\vina_1.2.7_win.exe"
OBABEL = r"D:\AUTODOCK\OpenBabel-2.3.2\obabel.exe"
ENV = {**os.environ, "BABEL_DATADIR": r"D:\AUTODOCK\OpenBabel-2.3.2\data"}
NGI1_SMI = "Cc1cnc(s1)NC(=O)c2cc(ccc2N3CCCC3)S(=O)(=O)N(C)C"

os.chdir(DDIR)
p = MMCIFParser(QUIET=True)
s6 = p.get_structure("6S7T", os.path.join(PDIR, "6S7T.cif"))[0]
s8 = p.get_structure("8PN9", os.path.join(PDIR, "8PN9.cif"))[0]

PAIRS = [(89,143),(210,264),(256,310),(329,383),(330,384),(332,386),(333,387),
         (345,399),(346,400),(349,403),(352,406),(403,457),(405,459),(526,605)]
sup = Superimposer(); sup.set_atoms([s6["A"][b]["CA"] for _, b in PAIRS], [s8["A"][a]["CA"] for a, _ in PAIRS])
sup.apply(s8.get_atoms())

print("EL5 8PN9 (326-336):", "".join(protein_letters_3to1.get(s8["A"][i].resname, "?") for i in range(326, 337)))
print("EL5 6S7T (380-390):", "".join(protein_letters_3to1.get(s6["A"][i].resname, "?") for i in range(380, 391)))
for i8, i6 in zip(range(326, 337), range(380, 391)):
    d = float(np.linalg.norm(s8["A"][i8]["CA"].coord - s6["A"][i6]["CA"].coord))
    print(f"  {s8['A'][i8].resname}{i8} -> {s6['A'][i6].resname}{i6}: CA_shift = {d:.2f} A")

# Adopt the 8PN9 NGI-1-open conformation on the conserved EL5 gate segment (381-388) + Val403 sidechain
for i8, i6 in [(327,381),(328,382),(329,383),(330,384),(331,385),(332,386),(333,387),(334,388)]:
    r8, r6 = s8["A"][i8], s6["A"][i6]
    if r8.resname == r6.resname:
        for a in r6:
            if a.name in r8: a.set_coord(r8[a.name].coord.copy())
    else:
        for an in ("N", "CA", "C", "O"):
            if an in r8 and an in r6: r6[an].set_coord(r8[an].coord.copy())
# Also adopt Val349->Val403 open rotamer
r8v, r6v = s8["A"][349], s6["A"][403]
for a in r6v:
    if a.name in r8v: a.set_coord(r8v[a.name].coord.copy())

# Export STT3B (6S7T-IF) + pre-transfer LLO (OTP + NDG/NAG from 8PN9) + MG -> PDB & PDBQT
class Sel6Prot(Select):
    def accept_chain(self, ch): return ch.id == "A"
    def accept_residue(self, r): return r.id[0] == " "
class Sel8LLO(Select):
    def accept_chain(self, ch): return ch.id in ("A", "N")
    def accept_residue(self, r):
        return (r.parent.id == "A" and r.resname == "OTP") or (r.parent.id == "N" and r.resname in ("NDG", "NAG"))

io = PDBIO()
io.set_structure(s6); io.save("6S7T_IF_EL5_prot.pdb", Sel6Prot())
io.set_structure(s8); io.save("6S7T_IF_EL5_llo.pdb", Sel8LLO())
with open("6S7T_IF_EL5_holo.pdb", "w") as f:
    for ln in open("6S7T_IF_EL5_prot.pdb"):
        if ln.startswith("ATOM  "): f.write(ln)
    f.write("TER\n")
    for ln in open("6S7T_IF_EL5_llo.pdb"):
        if ln.startswith(("ATOM  ", "HETATM")): f.write(ln)
    f.write("END\n")

subprocess.run([OBABEL, "6S7T_IF_EL5_holo.pdb", "-O", "6S7T_IF_EL5_raw.pdbqt", "-xr", "-p", "7.4", "--partialcharge", "gasteiger"], env=ENV, check=True, capture_output=True)
lines = [ln for ln in open("6S7T_IF_EL5_raw.pdbqt") if ln.startswith(("ATOM  ", "HETATM"))]
mg = [r for r in s6["A"] if r.resname == "MG"][0]; x, y, z = next(mg.get_atoms()).coord
lines.append(f"HETATM{9999:5d} Mg    MG A{mg.id[1]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +2.000 Mg\n")
with open("6S7T_STT3B_IF_EL5_holo_rec.pdbqt", "w") as f: f.writelines(lines)

zxt = [r for r in s8["A"] if r.resname == "ZXT"][0]
ctr = np.array([a.coord for a in zxt.get_atoms()]).mean(0)
cmd = [VINA, "--receptor", "6S7T_STT3B_IF_EL5_holo_rec.pdbqt", "--ligand", "NGI1_etkdg.pdbqt",
       "--center_x", f"{ctr[0]:.3f}", "--center_y", f"{ctr[1]:.3f}", "--center_z", f"{ctr[2]:.3f}",
       "--size_x", "22", "--size_y", "22", "--size_z", "22",
       "--exhaustiveness", "32", "--num_modes", "9", "--seed", "42", "--out", "6S7T_IF_EL5_NGI1.pdbqt"]
res = subprocess.run(cmd, check=True, capture_output=True, text=True)
subprocess.run([OBABEL, "6S7T_IF_EL5_NGI1.pdbqt", "-O", "6S7T_IF_EL5_NGI1.sdf"], env=ENV, check=True, capture_output=True)

tmpl = Chem.MolFromSmiles(NGI1_SMI)
ref = AllChem.AssignBondOrdersFromTemplate(tmpl, Chem.RemoveHs(Chem.MolFromPDBBlock(open("6S7T_ZXT_transposed_ref.pdb").read())))
c_ref = np.array([list(ref.GetConformer().GetAtomPosition(i)) for i in range(ref.GetNumAtoms())])
modes = [ln.strip() for ln in res.stdout.splitlines() if ln.strip() and ln.strip()[0].isdigit() and "-" in ln]
blocks = [b for b in open("6S7T_IF_EL5_NGI1.sdf").read().split("$$$$") if b.strip()]
for i, (m_ln, blk) in enumerate(zip(modes[:5], blocks[:5]), 1):
    pr = AllChem.AssignBondOrdersFromTemplate(tmpl, Chem.RemoveHs(Chem.MolFromMolBlock(blk.lstrip("\r\n"))))
    best = min(float(np.sqrt(np.mean(np.sum((c_ref - np.array([list(pr.GetConformer().GetAtomPosition(j)) for j in m]))**2, 1))))
               for m in pr.GetSubstructMatches(ref, uniquify=False))
    print(f"  Mode {i}: {m_ln}  | inPlace_RMSD={best:.3f} A")
