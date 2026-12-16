"""Phase 5.0: Unpack all 10 GSE343118 10x Visium slices (8 Primary LUAD + 2 LN Metastases) into clean folders."""
import os, re, tarfile, gzip, shutil

TAR_PATH = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\spatial\GSE343118_RAW.tar"
OUT_BASE = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\spatial\visium_10slices"
os.makedirs(OUT_BASE, exist_ok=True)

with tarfile.open(TAR_PATH, "r") as tf:
    members = tf.getmembers()
    # Group files by GSM sample prefix
    slices = {}
    for m in members:
        fn = os.path.basename(m.name)
        mat = re.match(r"^(GSM\d+_(?:LUAD[-_][^_]+(?:_\d+)?))_(.+)$", fn)
        if not mat: continue
        sid, suffix = mat.group(1), mat.group(2)
        slices.setdefault(sid, []).append((m, suffix))
    for sid, items in sorted(slices.items()):
        sdir = os.path.join(OUT_BASE, sid)
        spdir = os.path.join(sdir, "spatial")
        os.makedirs(spdir, exist_ok=True)
        for m, suffix in items:
            if suffix.endswith(".h5"):
                dst = os.path.join(sdir, "filtered_feature_bc_matrix.h5")
                if not os.path.exists(dst):
                    with tf.extractfile(m) as src, open(dst, "wb") as out: shutil.copyfileobj(src, out)
            elif suffix.endswith(".tar.gz") or suffix.endswith("spatial.tar.gz"):
                with tf.extractfile(m) as src:
                    with tarfile.open(fileobj=src, mode="r:gz") as subtf:
                        subtf.extractall(sdir)
            else:
                # Individual spatial file (positions, scalefactors, hires/lowres png)
                clean_nm = suffix.replace(".gz", "")
                dst = os.path.join(spdir, clean_nm)
                if not os.path.exists(dst):
                    with tf.extractfile(m) as src:
                        if suffix.endswith(".gz"):
                            with gzip.open(src, "rb") as gz, open(dst, "wb") as out: shutil.copyfileobj(gz, out)
                        else:
                            with open(dst, "wb") as out: shutil.copyfileobj(src, out)
        has_h5 = os.path.exists(os.path.join(sdir, "filtered_feature_bc_matrix.h5"))
        sp_files = os.listdir(spdir) if os.path.exists(spdir) else []
        print(f"  {sid:26s}: h5={has_h5} | spatial_files={len(sp_files)} ({sorted(sp_files)[:4]})")
print(f"Total Visium slices unpacked: {len(slices)}")
