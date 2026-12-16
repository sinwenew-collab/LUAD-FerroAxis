# LUAD-FerroAxis

**Ferroptosis defense is associated with local B-cell depletion and STT3B dependency across *KEAP1* genotypes in lung adenocarcinoma**

This repository contains the reproducible analysis scripts, curated 60-gene dual-axis panel, locked TCGA-LUAD seven-branch centroids, publication figure scripts, and structural modeling / explicit-membrane molecular dynamics (MD) inputs for our multi-scale translational study of ferroptosis defense in lung adenocarcinoma (LUAD).

---

## Repository Structure

```text
LUAD-FerroAxis/
├── config/                            # 60-gene dual-axis panel & locked TCGA k=2 / k=3 centroids
├── environment/                       # Python 3.11, R 4.5, and MD/docking conda environment specs
├── scripts/
│   ├── 01_data_prep_and_discovery/    # Dual-axis scoring, TCGA consensus clustering, CPTAC & GEO survival
│   ├── 02_external_cohorts_and_ici/   # CPTAC-3 GDC, OncoSG, CAS, SU2C-MARK, unified survival & ssFDS
│   ├── 03_singlecell_and_spatial/     # GSE131907 scRNA-seq, CellChat v2, GSE343118 Visium spatial analysis
│   ├── 04_depmap_and_ost_dependency/  # CTRPv2 ferroptosis inducers & 17,787-gene DepMap CRISPR analysis
│   ├── 05_stt3b_docking_and_md/       # Dual-isoform OST docking, 600-ns POPC MD setup, analysis & QC
│   └── 06_figures/                    # Publication figure generation scripts (Fig. 1–6)
└── modeling/
    ├── docking/                       # Vina 1.2.7 receptors & OST inhibitor poses (NGI-1, NGI-189, NGI-190, C19)
    └── md_popc_600ns/                 # GROMACS 2025.1 explicit-POPC inputs (.mdp, .gro.gz, .top.gz)
```

---

## Public Data Sources

Raw patient-level matrices and sequencing files are not redistributed here; all 14 datasets are publicly accessible from their original repositories:

| Cohort / Dataset | Role | Platform | Public Accession / Portal |
|---|---|---|---|
| TCGA-LUAD (`n = 503`; WXS `494`) | Discovery & centroid lock | Bulk RNA-seq + WXS + GISTIC2 | [GDC Portal](https://portal.gdc.cancer.gov/) |
| CPTAC-LUAD (`n = 110`) | RNA–protein concordance | Bulk RNA-seq + TMT proteomics | cBioPortal (`luad_cptac_2020`) / [PDC](https://pdc.cancer.gov/) |
| 5 GEO cohorts (`n = 1,276`) | External 3-yr survival | Microarray | NCBI GEO: `GSE68465`, `GSE72094`, `GSE31210`, `GSE50081`, `GSE30219` |
| CPTAC-3 GDC (`n = 228` RNA / `227` WXS) | External primary genotyped | Bulk RNA-seq + WXS | [GDC](https://portal.gdc.cancer.gov/) / cBioPortal (`luad_cptac_gdc`) |
| OncoSG (`n = 169`) | External primary genotyped | Bulk RNA-seq + WXS | cBioPortal (`luad_oncosg_2020`) |
| CAS (`n = 51`) | External primary genotyped | Bulk RNA-seq + WXS | cBioPortal (`luad_cas_2020`) |
| SU2C-MARK (`n = 102` QC) | Pretreatment PD-1/PD-L1 ICI | Bulk RNA-seq + WXS | [Zenodo 10.5281/zenodo.7625517](https://doi.org/10.5281/zenodo.7625517) |
| GSE131907 (`45,149` cells) | Single-cell epithelial & CellChat | 10x scRNA-seq | NCBI GEO: `GSE131907` |
| GSE343118 (`10` Visium sections) | Spatial deconvolution & niches | 10x Genomics Visium | NCBI GEO: `GSE343118` |
| DepMap 24Q4 & CTRPv2 (`n = 80` LUAD) | Drug sensitivity & CRISPR screen | Chronos CRISPR + AUC | [DepMap Portal](https://depmap.org/portal/) |
| Human OST-B & OST-A | Structural modeling & MD | Cryo-EM | RCSB PDB: `6S7T`, `8PN9` |

---

## Figure-to-Script Mapping (Main Figures 1–6)

| Manuscript Figure | Core Content | Primary Script (`scripts/06_figures/`) |
|---|---|---|
| **Fig. 1** | TCGA 7-branch consensus clustering (`k = 2`), CPTAC RNA–protein concordance, 5-GEO/4-GEO 3-yr survival | `v4_fig1_dualaxis_k2_cptac_os.py` |
| **Fig. 2** | *KEAP1*-WT NRF2/MHC-II stratification, 6 genomic alterations, CPTAC protein gradient, TCGA joint Cox | `v4_fig2_keap1_wt_gradient.py` |
| **Fig. 3** | GSE131907 single-cell FDS, normal vs. tumor, tS1 vs. tS2 pseudobulk/complexity, CellChat v2 | `v4_fig4_scrna_cellchat.py` |
| **Fig. 4** | GSE343118 10-section Visium purity-adjusted in-spot & 2-ring hexagonal B-cell/myeloid analysis | `v4_fig5_spatial_hex2ring.py` |
| **Fig. 5** | CTRPv2 4 ferroptosis inducers & DepMap 17,787-gene CRISPR association (*NFE2L2*, *STT3B*) | `v4_fig3_depmap_stt3b.py` |
| **Fig. 6** | 12-subunit OST dependency, partial correlations, 4-FIN coupling, dual-isoform docking, 600-ns POPC MD | `v8_rebuild_fig6.py` (extends `v4_fig6_stt3b_tractability_md.py`) |

---

## Environment Setup

```bash
# 1. Core Python 3.11 analysis & plotting environment
pip install -r environment/requirements_python.txt

# 2. Structural modeling, docking (Vina 1.2.7), and MD analysis environment
conda env create -f environment/environment_md.yml
conda activate luad_md

# 3. R 4.5 packages (listed in environment/r_packages.txt)
# Explicit-membrane MD trajectories were executed with GROMACS 2025.1 (CUDA GPU build).
```

## Notes on Path Configuration & Reproducibility

- Scripts were executed under a local `LUAD_FerroAxis/` project directory; update the top-level `ROOT` path constant at the top of each script to point to your local checkout containing downloaded `data/` folders.
- `config/ferroptosis_60gene_panel.csv` and `config/tcga_locked_centroids.csv` provide the exact 60-gene dual-axis assignments and locked TCGA seven-branch centroids (`k = 2` and `k = 3`) required to project external expression or proteomic cohorts without outcome-based refitting.
- See `modeling/README.md` for instructions on decompressing the full-system POPC GROMACS topologies (`.gro.gz`, `.top.gz`) and inspecting docked OST-inhibitor poses.

## License

This repository is released under the **MIT License** (see `LICENSE`). All third-party datasets remain governed by the data-use agreements and ethics approvals of their original consortia.
