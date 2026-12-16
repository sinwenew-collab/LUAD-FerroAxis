import os
import numpy as np
import MDAnalysis as mda
from scipy.spatial.distance import cdist

d = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\md\stt3b_md\ngi1_compact"
os.chdir(d)
u = mda.Universe("em_complex_whole.gro", "whole_rep3_0_100ns.xtc")
prot = u.select_atoms("protein and not name H*")
ngi = u.select_atoms("resname NGI and not name H*")
# Map MD resid -> 6S7T PDB resid
def pdb_id(r): return r + 62 if r <= 423 else r + 109

shifts = np.array([[i, j, k] for i in (-1,0,1) for j in (-1,0,1) for k in (-1,0,1) if not (i==0 and j==0 and k==0)], dtype=float)
min_d = 999.0
best = None
n_hit = 0
for ts in u.trajectory[:80]:  # 0 to 8 ns
    box = ts.dimensions[:3]
    pos = prot.positions
    fmin = 999.0
    fpair = None
    for s in shifts:
        sh = s * box
        # Fast bounding-box check
        p2 = pos + sh
        if (p2[:,0].min() > pos[:,0].max() + 6 or p2[:,0].max() < pos[:,0].min() - 6 or
            p2[:,1].min() > pos[:,1].max() + 6 or p2[:,1].max() < pos[:,1].min() - 6 or
            p2[:,2].min() > pos[:,2].max() + 6 or p2[:,2].max() < pos[:,2].min() - 6):
            continue
        dm = cdist(pos, p2)
        idx = np.unravel_index(np.argmin(dm), dm.shape)
        val = float(dm[idx])
        if val < fmin:
            fmin = val
            fpair = (idx[0], idx[1], s.tolist())
    if fmin < 4.5:
        n_hit += 1
        if fmin < min_d:
            min_d = fmin
            a1, a2 = prot[fpair[0]], prot[fpair[1]]
            ngi_c = ngi.positions.mean(axis=0)
            d1 = float(np.linalg.norm(a1.position - ngi_c))
            d2 = float(np.linalg.norm(a2.position - ngi_c))
            best = (ts.time/1000.0, fmin, f"{a1.resname}{pdb_id(a1.resid)}", f"{a2.resname}{pdb_id(a2.resid)}", fpair[2], d1, d2)

print(f"Frames <4.5 A in 0-8 ns (ngi1 rep3): {n_hit}/80")
if best:
    t, dval, r1, r2, shv, dn1, dn2 = best
    print(f"Closest contact: t={t:.2f} ns, dist={dval:.2f} A, residues={r1} <-> {r2}, shift={shv}")
    print(f"Distance from NGI-1 catalytic pocket centroid: {r1}={dn1:.1f} A, {r2}={dn2:.1f} A")
# Check 20-100 ns minimum image distance
min20 = 999.0
for ts in u.trajectory[200::10]:
    box = ts.dimensions[:3]; pos = prot.positions
    for s in shifts:
        p2 = pos + s * box
        if (p2[:,0].min() > pos[:,0].max() + 15 or p2[:,0].max() < pos[:,0].min() - 15 or
            p2[:,1].min() > pos[:,1].max() + 15 or p2[:,1].max() < pos[:,1].min() - 15 or
            p2[:,2].min() > pos[:,2].max() + 15 or p2[:,2].max() < pos[:,2].min() - 15):
            continue
        val = float(cdist(pos, p2).min())
        if val < min20: min20 = val
print(f"Minimum periodic-image distance across 20-100 ns (sampled every 1 ns): {min20:.2f} A")
