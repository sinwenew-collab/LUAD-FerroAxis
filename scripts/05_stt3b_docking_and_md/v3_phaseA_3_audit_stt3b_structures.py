"""Phase A.3a: Query RCSB PDB for human STT3B (Q8TCJ2) and STT3A (P46977) structures."""
import json, os, time, urllib.request

OUT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\results\v3_rebuild"
os.makedirs(OUT, exist_ok=True)

def rcsb_search_uniprot(acc):
    q = {
        "query": {
            "type": "terminal", "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match", "value": acc
            }
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 50}}
    }
    req = urllib.request.Request(
        "https://search.rcsb.org/rcsbsearch/v2/query",
        data=json.dumps(q).encode("utf-8"),
        headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        data = json.loads(r.read().decode("utf-8"))
    return [x["identifier"] for x in data.get("result_set", [])]

def fetch_graphql(ids):
    gql = """query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        struct { title }
        exptl { method }
        rcsb_entry_info { resolution_combined deposited_atom_count polymer_entity_count nonpolymer_entity_count }
        rcsb_accession_info { initial_release_date }
        polymer_entities {
          rcsb_polymer_entity_container_identifiers { auth_asym_ids }
          rcsb_polymer_entity { pdbx_description }
          entity_poly { rcsb_sample_sequence_length }
        }
        nonpolymer_entities {
          nonpolymer_comp { chem_comp { id name } }
        }
      }
    }"""
    req = urllib.request.Request(
        "https://data.rcsb.org/graphql",
        data=json.dumps({"query": gql, "variables": {"ids": ids}}).encode("utf-8"),
        headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))["data"]["entries"]

stt3b_ids = rcsb_search_uniprot("Q8TCJ2")
time.sleep(0.6)
stt3a_ids = rcsb_search_uniprot("P46977")
time.sleep(0.6)
all_ids = sorted(set(stt3b_ids + stt3a_ids + ["6S7T", "8PN9"]))
print(f"STT3B (Q8TCJ2) entries ({len(stt3b_ids)}): {stt3b_ids}")
print(f"STT3A (P46977) entries ({len(stt3a_ids)}): {stt3a_ids}")

entries = fetch_graphql(all_ids)
with open(os.path.join(OUT, "phaseA_stt3_pdb_metadata.json"), "w", encoding="utf-8") as f:
    json.dump(entries, f, indent=2)

for e in sorted(entries, key=lambda x: x["rcsb_id"]):
    res = e["rcsb_entry_info"].get("resolution_combined")
    res_s = f"{res[0]:.2f}A" if res else "NA"
    dt = (e.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10]
    ligs = sorted({ne["nonpolymer_comp"]["chem_comp"]["id"] for ne in (e.get("nonpolymer_entities") or [])})
    tag = "STT3B" if e["rcsb_id"] in stt3b_ids else ("STT3A" if e["rcsb_id"] in stt3a_ids else "OTHER")
    print(f"{e['rcsb_id']} [{tag}] {res_s} ({dt}) | ligs={ligs[:10]} | {e['struct']['title'][:65]}")
