# Part of the PSC mitochondrial-signature re-analysis (data acquisition).
# Edit the output path at the top before running.

import urllib.request, os, gzip, sys, time
sys.stdout.reconfigure(encoding="utf-8")
OUT = r"D:\DSH-home\B-我的资料\PSC手稿\26.12重建\00_数据\GSE303271"
os.makedirs(OUT, exist_ok=True)
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303271/suppl/GSE303271_raw_counts.txt.gz"
DST = os.path.join(OUT, "GSE303271_raw_counts.txt.gz")

if not os.path.exists(DST) or os.path.getsize(DST) < 2_900_000:
    for attempt in range(4):
        try:
            req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=180) as r, open(DST, "wb") as f:
                total = 0
                while True:
                    chunk = r.read(65536)
                    if not chunk:
                        break
                    f.write(chunk); total += len(chunk)
            print("downloaded", total, "bytes")
            break
        except Exception as e:
            print("attempt", attempt + 1, "failed:", type(e).__name__, e)
            time.sleep(3)

print("size on disk:", os.path.getsize(DST))
with gzip.open(DST, "rt", encoding="utf-8", errors="ignore") as f:
    head = [next(f) for _ in range(4)]
for h in head:
    print("HDR:", h[:300])
