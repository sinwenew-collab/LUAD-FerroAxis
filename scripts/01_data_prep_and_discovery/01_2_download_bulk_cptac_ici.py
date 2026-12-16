"""
Phase 1.2: Download TCGA-LUAD raw counts/mutations/CNV, 3 additional GEO bulk LUAD cohorts
(GSE50081, GSE30219, GSE68465 + GPL96), CPTAC-LUAD proteomics/mRNA/mutations/clinical via
cBioPortal REST API, and 7 open-access GEO NSCLC ICI cohorts.
"""

import json
import os
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
BULK_DIR = ROOT / "data" / "bulk"
CPTAC_DIR = ROOT / "data" / "cptac"
ICI_DIR = ROOT / "data" / "ici"
for d in (BULK_DIR, CPTAC_DIR, ICI_DIR):
    d.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (LUAD-FerroAxis)"}


def download_file(url: str, dest: Path, timeout: int = 300) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        print(f"  [Cached] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)", flush=True)
        return dest
    print(f"  [GET] {dest.name} ...", flush=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 512):
                        if chunk:
                            f.write(chunk)
            tmp.replace(dest)
            print(f"  [OK] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)", flush=True)
            return dest
        except Exception as e:
            print(f"  [Retry {attempt+1}/3] {dest.name}: {e}", flush=True)
            time.sleep(3)
    raise RuntimeError(f"Failed to download {url}")


print("=== 1. TCGA-LUAD Raw Counts, Somatic Mutations, and CNV ===")
tcga_files = [
    ("https://gdc.xenahubs.net/download/TCGA-LUAD.star_counts.tsv.gz", BULK_DIR / "TCGA-LUAD.star_counts.tsv.gz"),
    ("https://gdc.xenahubs.net/download/TCGA-LUAD.somaticmutation_wxs.tsv.gz", BULK_DIR / "TCGA-LUAD.somaticmutation_wxs.tsv.gz"),
    ("https://tcga.xenahubs.net/download/mc3/LUAD_mc3.txt.gz", BULK_DIR / "TCGA-LUAD_mc3.txt.gz"),
    ("https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz", BULK_DIR / "TCGA-LUAD_Gistic2_thresholded.tsv.gz"),
]
for url, dest in tcga_files:
    download_file(url, dest)

print("\n=== 2. External Bulk LUAD Cohorts (GSE50081, GSE30219, GSE68465 + GPL96) ===")
geo_bulk = [
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50081/matrix/GSE50081_series_matrix.txt.gz", BULK_DIR / "GSE50081_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30219/matrix/GSE30219_series_matrix.txt.gz", BULK_DIR / "GSE30219_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/matrix/GSE68465_series_matrix.txt.gz", BULK_DIR / "GSE68465_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz", BULK_DIR / "GPL96.annot.gz"),
]
for url, dest in geo_bulk:
    download_file(url, dest)

print("\n=== 3. Real Public NSCLC Anti-PD-1 / Anti-PD-L1 ICI Cohorts ===")
ici_files = [
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126044/matrix/GSE126044_series_matrix.txt.gz", ICI_DIR / "GSE126044_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126044/suppl/GSE126044_counts.txt.gz", ICI_DIR / "GSE126044_counts.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135222/matrix/GSE135222_series_matrix.txt.gz", ICI_DIR / "GSE135222_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135222/suppl/GSE135222_GEO_RNA-seq_omicslab_exp.tsv.gz", ICI_DIR / "GSE135222_exp.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/matrix/GSE207422_series_matrix.txt.gz", ICI_DIR / "GSE207422_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/suppl/GSE207422_NSCLC_bulk_RNAseq_log2TPM.txt.gz", ICI_DIR / "GSE207422_bulk_log2TPM.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/suppl/GSE207422_NSCLC_bulk_RNAseq_metadata.xlsx", ICI_DIR / "GSE207422_bulk_metadata.xlsx"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161537/matrix/GSE161537_series_matrix.txt.gz", ICI_DIR / "GSE161537_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161537/suppl/GSE161537_nivobio_log2cpm.csv.gz", ICI_DIR / "GSE161537_nivobio_log2cpm.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136961/matrix/GSE136961_series_matrix.txt.gz", ICI_DIR / "GSE136961_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136961/suppl/GSE136961_TPM.tsv.gz", ICI_DIR / "GSE136961_TPM.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190265/matrix/GSE190265_series_matrix.txt.gz", ICI_DIR / "GSE190265_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190265/suppl/GSE190265_TPM_France3.csv.gz", ICI_DIR / "GSE190265_TPM_France3.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190265/suppl/GSE190265_samples_info_France3.csv.gz", ICI_DIR / "GSE190265_samples_info_France3.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93157/matrix/GSE93157_series_matrix.txt.gz", ICI_DIR / "GSE93157_series_matrix.txt.gz"),
]
for url, dest in ici_files:
    try:
        download_file(url, dest)
    except Exception as e:
        print(f"  [WARN] Skipped {dest.name}: {e}", flush=True)

print("\n=== 4. CPTAC-LUAD (luad_cptac_2020, Cell 2020) via cBioPortal REST API ===")
CBIO = "https://www.cbioportal.org/api"


def fetch_cptac_clinical():
    pat_csv = CPTAC_DIR / "cptac_luad_2020_clinical_patient.csv"
    smp_csv = CPTAC_DIR / "cptac_luad_2020_clinical_sample.csv"
    if pat_csv.exists() and smp_csv.exists():
        print("  [Cached] CPTAC clinical tables", flush=True)
        return
    r_p = requests.get(f"{CBIO}/studies/luad_cptac_2020/clinical-data?clinicalDataType=PATIENT&pageSize=100000", headers=HEADERS, timeout=60)
    r_p.raise_for_status()
    df_p = pd.DataFrame(r_p.json())
    piv_p = df_p.pivot(index="patientId", columns="clinicalAttributeId", values="value").reset_index()
    piv_p.to_csv(pat_csv, index=False)

    r_s = requests.get(f"{CBIO}/studies/luad_cptac_2020/clinical-data?clinicalDataType=SAMPLE&pageSize=100000", headers=HEADERS, timeout=60)
    r_s.raise_for_status()
    df_s = pd.DataFrame(r_s.json())
    piv_s = df_s.pivot(index=["sampleId", "patientId"], columns="clinicalAttributeId", values="value").reset_index()
    piv_s.to_csv(smp_csv, index=False)
    print(f"  [OK] CPTAC clinical: {len(piv_p)} patients ({piv_p.shape[1]} attrs), {len(piv_s)} samples ({piv_s.shape[1]} attrs)", flush=True)


def fetch_cptac_mutations():
    mut_csv = CPTAC_DIR / "cptac_luad_2020_mutations.csv.gz"
    if mut_csv.exists():
        print("  [Cached] CPTAC mutations", flush=True)
        return
    r_sl = requests.get(f"{CBIO}/studies/luad_cptac_2020/samples", headers=HEADERS, timeout=30)
    r_sl.raise_for_status()
    sample_ids = [s["sampleId"] for s in r_sl.json()]
    r = requests.post(
        f"{CBIO}/molecular-profiles/luad_cptac_2020_mutations/mutations/fetch?projection=DETAILED",
        json={"sampleIds": sample_ids},
        headers={**HEADERS, "Content-Type": "application/json"},
        timeout=90,
    )
    r.raise_for_status()
    rows = []
    for m in r.json():
        g = m.get("gene") or {}
        rows.append({
            "sampleId": m.get("sampleId"),
            "patientId": m.get("patientId"),
            "geneSymbol": g.get("hugoGeneSymbol"),
            "entrezGeneId": m.get("entrezGeneId"),
            "mutationType": m.get("mutationType"),
            "proteinChange": m.get("proteinChange"),
            "variantType": m.get("variantType"),
        })
    df_m = pd.DataFrame(rows)
    df_m.to_csv(mut_csv, index=False, compression="gzip")
    print(f"  [OK] CPTAC mutations: {len(df_m)} records across {df_m['sampleId'].nunique()} samples", flush=True)


def fetch_cptac_matrix(profile_id: str, out_path: Path, gene_ids: list[int], id2sym: dict[int, str]):
    if out_path.exists():
        print(f"  [Cached] {out_path.name}", flush=True)
        return
    r_sl = requests.get(f"{CBIO}/studies/luad_cptac_2020/samples", headers=HEADERS, timeout=30)
    r_sl.raise_for_status()
    sample_ids = [s["sampleId"] for s in r_sl.json()]

    # Fetch in chunks of 400 Entrez gene IDs to stay fast and well below API payload limits
    all_recs = []
    chunk_sz = 400
    for i in range(0, len(gene_ids), chunk_sz):
        chunk = gene_ids[i : i + chunk_sz]
        resp = requests.post(
            f"{CBIO}/molecular-profiles/{profile_id}/molecular-data/fetch",
            json={"sampleIds": sample_ids, "entrezGeneIds": chunk},
            headers={**HEADERS, "Content-Type": "application/json"},
            timeout=90,
        )
        if resp.status_code == 200:
            data = resp.json()
            for d in data:
                val = d.get("value")
                if val is not None:
                    all_recs.append((d["entrezGeneId"], d["sampleId"], float(val)))
        if (i // chunk_sz) % 10 == 0:
            print(f"    {profile_id}: queried {min(i+chunk_sz, len(gene_ids))}/{len(gene_ids)} genes ({len(all_recs)} values)...", flush=True)
    df_long = pd.DataFrame(all_recs, columns=["entrezGeneId", "sampleId", "value"])
    df_long["geneSymbol"] = df_long["entrezGeneId"].map(id2sym)
    df_long = df_long.dropna(subset=["geneSymbol"])
    piv = df_long.pivot_table(index="geneSymbol", columns="sampleId", values="value", aggfunc="mean")
    piv.to_csv(out_path, compression="gzip")
    print(f"  [OK] {out_path.name}: shape={piv.shape}", flush=True)


fetch_cptac_clinical()
fetch_cptac_mutations()

# Fetch protein-coding Entrez gene IDs from cBioPortal /api/genes
genes_cache = CPTAC_DIR / "cbioportal_protein_coding_genes.csv"
if genes_cache.exists():
    gdf = pd.read_csv(genes_cache)
else:
    r_g = requests.get(f"{CBIO}/genes?pageSize=100000", headers=HEADERS, timeout=90)
    r_g.raise_for_status()
    gdf = pd.DataFrame(r_g.json())
    gdf = gdf[gdf["type"] == "protein-coding"][["entrezGeneId", "hugoGeneSymbol"]].dropna().drop_duplicates(subset=["entrezGeneId"])
    gdf.to_csv(genes_cache, index=False)
print(f"  cBioPortal protein-coding genes catalog: {len(gdf)}", flush=True)

gene_ids = [int(x) for x in gdf["entrezGeneId"].tolist()]
id2sym = dict(zip(gdf["entrezGeneId"].astype(int), gdf["hugoGeneSymbol"].astype(str)))

fetch_cptac_matrix("luad_cptac_2020_protein_quantification", CPTAC_DIR / "cptac_luad_2020_protein_log2ratio.csv.gz", gene_ids, id2sym)
fetch_cptac_matrix("luad_cptac_2020_mrna", CPTAC_DIR / "cptac_luad_2020_mrna_log2rpkm.csv.gz", gene_ids, id2sym)
print("\n=== Phase 1.2 Complete ===", flush=True)
