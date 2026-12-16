# Structural Modeling, Dual-Isoform Docking, and 600-ns Explicit-Membrane MD Inputs

This directory contains the lightweight structural modeling and simulation input files supporting **Fig. 6** and **Supplementary Table S4**.

## 1. Dual-Isoform OST Inhibitor Docking (`docking/`)
- `receptors/`: AutoDock Vina 1.2.7 receptor structures (`8PN9_holo_rec.pdbqt` experimental STT3A; `EM_NGI1_Holo.pdbqt` minimized holo STT3B; `MD_Holo_C2.pdbqt` open holo-MD STT3B medoid at 36.0 ns; `MD_Apo_C1.pdbqt` inhibitor-free gated-MD STT3B medoid at 91.2 ns), reference transferred NGI-1 pose (`ngi1_ref_em.pdb`), and 22 Å cubic grid center (`pocket_center_em.npy`).
- `ost_inhibitors/`: Prepared inputs (`.sdf`, `.pdbqt`) and 16 docked output pose ensembles (`*_out.pdbqt`) for NGI-1 (pan-OST), NGI-189 (OST-A-preferring), NGI-190 (OST-B-preferring), and C19 (STT3B-preferring).

## 2. Explicit-POPC Membrane MD Simulations (`md_popc_600ns/`)
All six 100-ns production trajectories (three inhibitor-free replicates + three NGI-1-bound replicates; 600 ns cumulative time) were run in **GROMACS 2025.1** using AMBER ff14SB, Lipid17 (266 POPC lipids), OpenFF Sage 2.2.1 (LLO donor & NGI-1), TIP3P water, 0.15 M NaCl, catalytic Mg²⁺, and hydrogen mass repartitioning (4 fs timestep, 310 K, 1 bar semi-isotropic).

- `cofactors/LLO_6S7T_frame.sdf`: Lipid-linked oligosaccharide (LLO) donor structure extracted from PDB `6S7T`.
- `apo_compact/` and `ngi1_compact/`:
  - `em.mdp`, `nvt_*.mdp`, `npt_*.mdp`, `md_*.mdp`: GROMACS parameter files for energy minimization, NVT/NPT equilibration, and 100-ns production runs across independent random seeds (`42`, `137`, `2025`/`2026`).
  - `em_complex_whole.gro`: Solvent-stripped minimized protein + LLO + Mg²⁺ (± NGI-1) reference coordinates.
  - `em.gro.gz` & `topol.top.gz`: Gzip-compressed full-system solvated POPC bilayer coordinates and HMR topology.

### Decompressing Inputs Before Running GROMACS
```bash
gunzip -k modeling/md_popc_600ns/apo_compact/em.gro.gz modeling/md_popc_600ns/apo_compact/topol.top.gz
gunzip -k modeling/md_popc_600ns/ngi1_compact/em.gro.gz modeling/md_popc_600ns/ngi1_compact/topol.top.gz
```
Raw multi-gigabyte `.xtc`/`.trr` trajectories are excluded from Git version control; all equilibrated 20–100 ns time series, replicate summaries, per-residue interaction energies, and periodic-image QC metrics are provided in Supplementary Table S4 and reproducible via `scripts/05_stt3b_docking_and_md/v8_analyze_600ns_md.py`.
