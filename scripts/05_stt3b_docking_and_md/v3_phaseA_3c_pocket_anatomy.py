"""Phase A.3c (luad_md): Quantitative structural anatomy of STT3B (6S7T) vs STT3A-NGI1 (8PN9)."""
import os, numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
PDIR = os.path.join(ROOT, "data", "md", "stt3b_probe")
OUT = os.path.join(ROOT, "results", "v3_rebuild", "phaseA_stt3b_pocket_anatomy.txt")

parser = MMCIFParser(QUIET=True)
s6 = parser.get_structure("6S7T", os.path.join(PDIR, "6S7T.cif"))[0]
s8 = parser.get_structure("8PN9", os.path.join(PDIR, "8PN9.cif"))[0]

def chain_info(model, cid):
    ch = model[cid]
    aa = [r for r in ch if r.id[0] == " " and "CA" in r]
    nums = [r.id[1] for r in aa]
    gaps = [(nums[i], nums[i+1], nums[i+1]-nums[i]-1) for i in range(len(nums)-1) if nums[i+1]-nums[i] > 1]
    seq = "".join(protein_letters_3to1.get(r.resname, "X") for r in aa)
    return aa, nums, gaps, seq

aa6, num6, gap6, seq6 = chain_info(s6, "A")
aa8, num8, gap8, seq8 = chain_info(s8, "A")
lines = [
    f"6S7T Chain A (STT3B): resolved={len(aa6)} AA ({num6[0]}..{num6[-1]}), internal_gaps={len(gap6)}: {gap6}",
    f"8PN9 Chain A (STT3A): resolved={len(aa8)} AA ({num8[0]}..{num8[-1]}), internal_gaps={len(gap8)}: {gap8}",
]

# Locate ZXT (NGI-1) in 8PN9 and find ALL contacts within 4.5 A across all chains & ligands
zxt = [r for ch in s8 for r in ch if r.resname == "ZXT"][0]
zxt_atoms = np.array([a.coord for a in zxt.get_atoms()])
lines.append(f"8PN9 NGI-1 (ZXT): chain={zxt.parent.id}, resseq={zxt.id[1]}, heavy_atoms={len(zxt_atoms)}, center={np.round(zxt_atoms.mean(0),2)}")

contacts_prot, contacts_het = [], []
for ch in s8:
    for r in ch:
        if r is zxt: continue
        pts = np.array([a.coord for a in r.get_atoms()])
        dmin = float(np.sqrt(((zxt_atoms[:, None, :] - pts[None, :, :])**2).sum(-1)).min())
        if dmin <= 4.5:
            if r.id[0] == " ":
                contacts_prot.append((ch.id, r.id[1], r.resname, dmin))
            else:
                contacts_het.append((ch.id, r.id[1], r.resname, dmin))
lines.append(f"8PN9 ZXT contacts <=4.5A: protein={len(contacts_prot)}, hetero={len(contacts_het)}")
for c in contacts_het:
    lines.append(f"  HET contact: chain={c[0]} {c[2]}{c[1]} minDist={c[3]:.2f} A")

# Sequence alignment STT3A vs STT3B + C-alpha superposition
aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-0.5)
aln = aligner.align(seq8, seq6)[0]
map8to6 = {}
c8, c6, ident = [], [], 0
for (b8, e8), (b6, e6) in zip(*aln.aligned):
    for i8, i6 in zip(range(b8, e8), range(b6, e6)):
        r8, r6 = aa8[i8], aa6[i6]
        map8to6[r8.id[1]] = r6
        c8.append(r8["CA"]); c6.append(r6["CA"])
        if seq8[i8] == seq6[i6]: ident += 1
sup = Superimposer()
sup.set_atoms(c6, c8)
lines.append(f"STT3A(8PN9) vs STT3B(6S7T): aligned_CA={len(c8)}, seq_id={100*ident/len(c8):.1f}%, global_CA_RMSD={sup.rms:.2f} A")

# Map NGI-1 pocket residues to STT3B & check 6S7T ligand/peptide proximity after superposition
rotran = sup.rotran
zxt_in_6 = zxt_atoms @ rotran[0] + rotran[1]
pocket_same, pocket_tot = 0, 0
lines.append("Pocket mapping (8PN9 STT3A -> 6S7T STT3B, <=4.5A from NGI-1):")
for cid, rnum, rname, dmin in sorted(contacts_prot, key=lambda x: x[3]):
    if cid != "A":
        lines.append(f"  NON-A subunit contact: Chain {cid} {rname}{rnum} ({dmin:.2f} A)")
        continue
    pocket_tot += 1
    r6 = map8to6.get(rnum)
    if r6 is not None:
        same = (r6.resname == rname)
        pocket_same += int(same)
        d6 = float(np.sqrt(((zxt_in_6[:, None, :] - np.array([a.coord for a in r6.get_atoms()])[None, :, :])**2).sum(-1)).min())
        lines.append(f"  A:{rname}{rnum} ({dmin:.2f}A) -> 6S7T A:{r6.resname}{r6.id[1]} [{'IDENT' if same else 'SUB  '}] superposed_d={d6:.2f}A")
    else:
        lines.append(f"  A:{rname}{rnum} ({dmin:.2f}A) -> 6S7T GAP/UNRESOLVED")
lines.append(f"Pocket identity (Chain A): {pocket_same}/{pocket_tot} ({100*pocket_same/max(1,pocket_tot):.1f}%)")

# Check 6S7T hetero/peptide/lipid proximity to transposed NGI-1
for ch in s6:
    for r in ch:
        if r.id[0] != " " or ch.id == "K":
            pts = np.array([a.coord for a in r.get_atoms()])
            dmin = float(np.sqrt(((zxt_in_6[:, None, :] - pts[None, :, :])**2).sum(-1)).min())
            if dmin <= 8.0:
                lines.append(f"  6S7T near transposed NGI-1: Chain {ch.id} {r.resname}{r.id[1]} minDist={dmin:.2f} A")

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines[:44]))
if len(lines) > 44:
    print(f"... ({len(lines)} total lines written to {OUT})")
