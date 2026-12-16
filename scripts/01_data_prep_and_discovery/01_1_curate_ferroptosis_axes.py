"""
Phase 1.1: Download and inspect authoritative ferroptosis databases (KEGG hsa04216,
MSigDB WP_FERROPTOSIS, FerrDb V2) and extract GENCODE v36 protein-coding gene mapping.
"""

import gzip
import json
import os
import re
import zipfile
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
GS_DIR = ROOT / "data" / "gene_sets"
BULK_DIR = ROOT / "data" / "bulk"
for d in (GS_DIR, BULK_DIR):
    d.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (LUAD-FerroAxis)"}


def download_file(url: str, dest: Path, timeout: int = 120) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [Cached] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)")
        return dest
    print(f"  [Downloading] {dest.name} from {url} ...", flush=True)
    with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 256):
                if chunk:
                    f.write(chunk)
    print(f"  [Done] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)", flush=True)
    return dest


print("=== 1. Fetch KEGG hsa04216 (Ferroptosis) ===")
kegg_txt_path = download_file("https://rest.kegg.jp/get/hsa04216", GS_DIR / "kegg_hsa04216.txt")
kegg_genes = []
in_gene = False
for ln in kegg_txt_path.read_text(encoding="utf-8", errors="replace").splitlines():
    if ln.startswith("GENE"):
        in_gene = True
        ln = ln[12:]
    elif in_gene and not ln.startswith(" "):
        in_gene = False
    if in_gene:
        m = re.match(r"\s*(\d+)\s+([A-Za-z0-9\-]+);", ln)
        if m:
            kegg_genes.append({"entrez_id": m.group(1), "symbol": m.group(2)})
kegg_df = pd.DataFrame(kegg_genes).drop_duplicates(subset=["symbol"])
kegg_df.to_csv(GS_DIR / "kegg_hsa04216_genes.csv", index=False)
print(f"  KEGG hsa04216 unique genes: {len(kegg_df)} -> {sorted(kegg_df['symbol'].tolist())}")

print("\n=== 2. Fetch MSigDB WP_FERROPTOSIS ===")
wp_json_path = download_file(
    "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=WP_FERROPTOSIS&fileType=json",
    GS_DIR / "WP_FERROPTOSIS.json",
)
wp_data = json.loads(wp_json_path.read_text(encoding="utf-8"))
wp_key = next(iter(wp_data.keys()))
wp_genes = sorted(set(wp_data[wp_key]["geneSymbols"]))
pd.DataFrame({"symbol": wp_genes}).to_csv(GS_DIR / "wp_ferroptosis_genes.csv", index=False)
print(f"  WP_FERROPTOSIS unique genes: {len(wp_genes)} -> {wp_genes}")

print("\n=== 3. Fetch & Inspect FerrDb V2 Files ===")
ferrdb_zip = download_file(
    "http://www.zhounan.org/ferrdb/current/extdownload/ferroptosis_early_preview_upto20231231.zip",
    GS_DIR / "ferroptosis_early_preview_upto20231231.zip",
)
ferrdb_xlsx = download_file(
    "http://www.zhounan.org/ferrdb/current/extdownload/ext_20240730.xlsx",
    GS_DIR / "ferrdb_ext_20240730.xlsx",
)

extract_dir = GS_DIR / "ferrdb_extracted"
extract_dir.mkdir(exist_ok=True)
with zipfile.ZipFile(ferrdb_zip, "r") as zf:
    zf.extractall(extract_dir)
    print("  FerrDb zip contents:", zf.namelist())
    for nm in zf.namelist():
        p = extract_dir / nm
        if p.is_file() and p.suffix.lower() in (".csv", ".tsv", ".txt", ".xlsx"):
            try:
                if p.suffix.lower() == ".csv":
                    df_tmp = pd.read_csv(p)
                elif p.suffix.lower() in (".tsv", ".txt"):
                    df_tmp = pd.read_csv(p, sep="\t")
                else:
                    df_tmp = pd.read_excel(p)
                print(f"    File {nm}: shape={df_tmp.shape}, cols={list(df_tmp.columns)[:12]}")
            except Exception as e:
                print(f"    File {nm}: err={e}")

try:
    xl = pd.ExcelFile(ferrdb_xlsx)
    print("  FerrDb ext_20240730.xlsx sheets:", xl.sheet_names)
    for sh in xl.sheet_names:
        dsh = xl.parse(sh)
        print(f"    Sheet '{sh}': shape={dsh.shape}, cols={list(dsh.columns)[:12]}")
except Exception as e:
    print("  FerrDb xlsx err:", e)

print("\n=== 4. Download GENCODE v36 GTF & Extract Protein-Coding Annotation ===")
gtf_path = download_file(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz",
    BULK_DIR / "gencode.v36.annotation.gtf.gz",
    timeout=300,
)
annot_csv = BULK_DIR / "gencode_v36_gene_biotype.csv"
if not annot_csv.exists():
    rows = []
    re_id = re.compile(r'gene_id "([^"]+)"')
    re_name = re.compile(r'gene_name "([^"]+)"')
    re_type = re.compile(r'gene_type "([^"]+)"')
    with gzip.open(gtf_path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            parts = ln.split("\t", 9)
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attr = parts[8]
            m1, m2, m3 = re_id.search(attr), re_name.search(attr), re_type.search(attr)
            if m1 and m2 and m3:
                rows.append({
                    "ensembl_id": m1.group(1),
                    "gene_symbol": m2.group(1),
                    "gene_type": m3.group(1),
                    "chr": parts[0],
                })
    g_df = pd.DataFrame(rows)
    g_df.to_csv(annot_csv, index=False)
    print(f"  Extracted {len(g_df)} GENCODE v36 genes; protein_coding = {(g_df['gene_type'] == 'protein_coding').sum()}")
else:
    g_df = pd.read_csv(annot_csv)
    print(f"  [Cached] gencode_v36_gene_biotype.csv: {len(g_df)} genes, protein_coding = {(g_df['gene_type'] == 'protein_coding').sum()}")
