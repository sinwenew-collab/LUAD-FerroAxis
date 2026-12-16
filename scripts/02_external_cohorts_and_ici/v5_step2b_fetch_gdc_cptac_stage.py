import json, os, urllib.request
import pandas as pd

OUT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\ext_genotyped"
os.makedirs(OUT, exist_ok=True)

filters = {
    "op": "and",
    "content": [
        {"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
        {"op": "in", "content": {"field": "primary_site", "value": ["Bronchus and lung"]}}
    ]
}
payload = {
    "filters": filters,
    "fields": "submitter_id,demographic.vital_status,demographic.days_to_death,demographic.gender,demographic.age_at_index,diagnoses.ajcc_pathologic_stage,diagnoses.primary_diagnosis,diagnoses.days_to_last_follow_up,follow_ups.days_to_follow_up",
    "size": 1000,
    "format": "JSON"
}
req = urllib.request.Request(
    "https://api.gdc.cancer.gov/cases",
    data=json.dumps(payload).encode("utf-8"),
    headers={"Content-Type": "application/json", "User-Agent": "Mozilla/5.0"}
)
with urllib.request.urlopen(req, timeout=30) as r:
    hits = json.loads(r.read().decode("utf-8"))["data"]["hits"]

rows = []
for h in hits:
    demo = h.get("demographic", {}) or {}
    diags = h.get("diagnoses", []) or [{}]
    d0 = diags[0] if diags else {}
    fups = [f.get("days_to_follow_up") for f in (h.get("follow_ups", []) or []) if f.get("days_to_follow_up") is not None]
    rows.append({
        "patientId": h.get("submitter_id"),
        "GDC_PrimaryDiag": d0.get("primary_diagnosis"),
        "GDC_Stage": d0.get("ajcc_pathologic_stage"),
        "GDC_Vital": demo.get("vital_status"),
        "GDC_DaysDeath": demo.get("days_to_death"),
        "GDC_DaysFollowUp": max(fups) if fups else d0.get("days_to_last_follow_up"),
        "GDC_Sex": demo.get("gender"),
        "GDC_Age": demo.get("age_at_index"),
    })
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "gdc_cptac3_lung_clinical.csv"), index=False)
print(f"GDC CPTAC-3 lung cases: {len(df)}, with Stage: {df['GDC_Stage'].notna().sum()}")
print(df["GDC_Stage"].value_counts(dropna=False).head(12))
