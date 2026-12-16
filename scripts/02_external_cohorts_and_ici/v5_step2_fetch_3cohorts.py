import json, os, urllib.request
import pandas as pd

OUT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\ext_genotyped"
gmap = pd.read_csv(os.path.join(OUT, "gene_entrez_map.csv"))
sym2e = dict(zip(gmap["Gene"], gmap["Entrez"]))
e2sym = dict(zip(gmap["Entrez"], gmap["Gene"]))
all_entrez = sorted(gmap["Entrez"].astype(int).tolist())
mut_entrez = [int(sym2e[g]) for g in ["KEAP1", "NFE2L2", "SMARCA4", "STK11", "CUL3", "KRAS", "EGFR", "TP53"]]

def req_json(url, data=None):
    headers = {"Accept": "application/json", "User-Agent": "Mozilla/5.0"}
    if data is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(data).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))

COHORTS = [
    ("luad_oncosg_2020", "luad_oncosg_2020_mutations", "luad_oncosg_2020_rna_seq_v2_mrna_median_all_sample_Zscores", "luad_oncosg_2020_gistic", "luad_oncosg_2020_rna_seq_v2_mrna", "luad_oncosg_2020_sequenced"),
    ("luad_cptac_gdc",   "luad_cptac_gdc_mutations",   "luad_cptac_gdc_mrna_seq_tpm",                                "luad_cptac_gdc_cna",      "luad_cptac_gdc_tpm",              "luad_cptac_gdc_sequenced"),
    ("luad_cas_2020",    "luad_cas_2020_mutations",    "luad_cas_2020_rna_seq_mrna",                                 None,                      "luad_cas_2020_rna_seq_mrna",      "luad_cas_2020_sequenced"),
]

for sid, p_mut, p_rna, p_cna, sl_rna, sl_seq in COHORTS:
    print(f"Fetching {sid}...")
    # Clinical (patient & sample)
    for lvl in ["PATIENT", "SAMPLE"]:
        rows = req_json(f"https://www.cbioportal.org/api/studies/{sid}/clinical-data?clinicalDataType={lvl}&pageSize=100000")
        df = pd.DataFrame(rows)
        if not df.empty:
            idcol = "patientId" if lvl == "PATIENT" else "sampleId"
            piv = df.pivot_table(index=idcol, columns="clinicalAttributeId", values="value", aggfunc="first").reset_index()
            if lvl == "SAMPLE" and "patientId" in df.columns:
                s2p = df[["sampleId", "patientId"]].drop_duplicates()
                piv = s2p.merge(piv, on="sampleId", how="right")
            piv.to_csv(os.path.join(OUT, f"{sid}_clin_{lvl.lower()}.csv"), index=False)
    # Sample lists
    s_rna = req_json(f"https://www.cbioportal.org/api/sample-lists/{sl_rna}")["sampleIds"]
    s_seq = req_json(f"https://www.cbioportal.org/api/sample-lists/{sl_seq}")["sampleIds"]
    pd.DataFrame({"sampleId": s_seq}).to_csv(os.path.join(OUT, f"{sid}_seq_samples.csv"), index=False)
    # Mutations
    muts = req_json(f"https://www.cbioportal.org/api/molecular-profiles/{p_mut}/mutations/fetch",
                    data={"entrezGeneIds": mut_entrez, "sampleIds": s_seq})
    mdf = pd.DataFrame([{"sampleId": m["sampleId"], "patientId": m["patientId"],
                         "Gene": e2sym.get(m["entrezGeneId"], ""), "mutType": m.get("mutationType", ""),
                         "proteinChange": m.get("proteinChange", "")} for m in muts])
    mdf.to_csv(os.path.join(OUT, f"{sid}_mutations.csv"), index=False)
    # CNA if available
    if p_cna:
        cnas = req_json(f"https://www.cbioportal.org/api/molecular-profiles/{p_cna}/discrete-copy-number/fetch",
                        data={"entrezGeneIds": mut_entrez, "sampleIds": s_seq})
        cdf = pd.DataFrame([{"sampleId": c["sampleId"], "patientId": c["patientId"],
                             "Gene": e2sym.get(c["entrezGeneId"], ""), "alteration": c.get("alteration", 0)} for c in cnas])
        cdf.to_csv(os.path.join(OUT, f"{sid}_cna.csv"), index=False)
    # mRNA
    rnas = req_json(f"https://www.cbioportal.org/api/molecular-profiles/{p_rna}/molecular-data/fetch",
                    data={"entrezGeneIds": all_entrez, "sampleIds": s_rna})
    rdf = pd.DataFrame([{"sampleId": r["sampleId"], "patientId": r["patientId"],
                         "Gene": e2sym.get(r["entrezGeneId"], ""), "value": r.get("value")} for r in rnas])
    if not rdf.empty:
        rpiv = rdf.pivot_table(index=["sampleId", "patientId"], columns="Gene", values="value", aggfunc="mean").reset_index()
        rpiv.to_csv(os.path.join(OUT, f"{sid}_mrna.csv"), index=False)
        print(f"  {sid}: seq={len(s_seq)}, rna={rpiv.shape[0]}x{rpiv.shape[1]-2}, mut_rows={len(mdf)}")
