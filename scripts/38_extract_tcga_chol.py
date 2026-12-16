# Part of the PSC mitochondrial-signature re-analysis (data acquisition).
# Edit the output path at the top before running.

import tarfile, os, sys
sys.stdout.reconfigure(encoding="utf-8")
src = r"D:\DSH-home\B-我的资料\PSC手稿\26.12重建\00_数据\chol_tcga_pan_can_atlas_2018.tar.gz"
out = r"D:\DSH-home\B-我的资料\PSC手稿\26.12重建\00_数据\TCGA_CHOL"
os.makedirs(out, exist_ok=True)
want = ["data_resource_patient.txt", "data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt",
        "data_clinical_patient.txt", "data_clinical_sample.txt"]
t = tarfile.open(src)
for m in t.getmembers():
    base = os.path.basename(m.name)
    if base in want:
        f = t.extractfile(m)
        if f:
            with open(os.path.join(out, base), "wb") as w:
                w.write(f.read())
            print("extracted", base, m.size)
