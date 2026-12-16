"""Selective HTTP-Range extraction of SU2C-MARK core files from Zenodo 7625517."""
import os, struct, urllib.request, zlib

URL = "https://zenodo.org/api/records/7625517/files/Source%20Data.zip/content"
OUT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\ici\su2c_mark"
os.makedirs(OUT, exist_ok=True)

TARGETS = {
    "Source Data/Clinical/Table_S1_Clinical_Annotations.xlsx",
    "Source Data/Clinical/SU2C-MARK_Harmonized_Clinical_Annotations_Supplement_v1.txt",
    "Source Data/RNA/SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct",
    "Source Data/Exome/SU2C-MARK_Harmonized_Validated_Damaging_Pivot_Bin_v1.txt",
    "Source Data/Exome/SU2C-MARK_Harmonized_Absolute_Purity_Ploidy_v1.txt",
    "Source Data/Exome/SU2C-MARK_Harmonized_Exome_TMB_Signatures_v1.txt",
    "Source Data/Exome/SU2C-MARK_Harmonized_Gistic_Gene_v1.txt",
}

def http_range(start, end):
    req = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()

# Read EOCD + Central Directory
req = urllib.request.Request(URL, method="HEAD")
with urllib.request.urlopen(req, timeout=30) as r:
    total = int(r.headers["Content-Length"])
tail = http_range(total - 65536, total - 1)
idx = tail.rfind(b"PK\x05\x06")
_, _, _, _, _, cd_size, cd_off, _ = struct.unpack("<4sHHHHIIH", tail[idx:idx+22])
cd = http_range(cd_off, cd_off + cd_size - 1)

pos = 0
while pos < len(cd):
    if cd[pos:pos+4] != b"PK\x01\x02":
        break
    hdr = struct.unpack("<4sHHHHHHIIIHHHHHII", cd[pos:pos+46])
    meth, comp_sz, uncomp_sz = hdr[4], hdr[8], hdr[9]
    fn_len, ex_len, cm_len, loff = hdr[10], hdr[11], hdr[12], hdr[16]
    fname = cd[pos+46:pos+46+fn_len].decode("utf-8", errors="replace")
    pos += 46 + fn_len + ex_len + cm_len
    if fname not in TARGETS:
        continue
    out_path = os.path.join(OUT, os.path.basename(fname))
    if os.path.exists(out_path) and os.path.getsize(out_path) == uncomp_sz:
        print(f"SKIP (exists): {os.path.basename(fname)} ({uncomp_sz/1e6:.2f} MB)")
        continue
    lh = http_range(loff, loff + 29)
    _, _, _, _, _, _, _, _, _, lfn, lex = struct.unpack("<4sHHHHHIIIHH", lh)
    data_off = loff + 30 + lfn + lex
    raw = http_range(data_off, data_off + comp_sz - 1)
    data = zlib.decompress(raw, -zlib.MAX_WBITS) if meth == 8 else raw
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"SAVED: {os.path.basename(fname)} ({len(data)/1e6:.2f} MB)")
