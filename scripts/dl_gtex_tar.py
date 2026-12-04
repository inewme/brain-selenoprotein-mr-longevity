import os
import subprocess
import time

TAR = r"D:\code\bioinformatics\life\sl\data\ref\GTEx_Analysis_v8_eQTL.tar"
URL = "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar"
FINAL = 1562828800
LOG = r"D:\code\bioinformatics\life\sl\results\coloc_tmp\gtex_tar_dl.log"


def log(msg):
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    print(msg, flush=True)


for attempt in range(1, 200):
    size = os.path.getsize(TAR) if os.path.exists(TAR) else 0
    if size >= FINAL:
        log(f"DONE size={size}")
        break
    with open(TAR, "rb") as f:
        head = f.read(8)
    if head.startswith(b"<?xm"):
        log("FATAL header is XML error page, abort")
        break
    log(f"attempt {attempt} resume from {size}/{FINAL}")
    # stall guard: abort if <10000 B/s for 90s; connect timeout 30s
    r = subprocess.run(
        ["curl.exe", "-sS", "-L", "-C", "-", "--speed-limit", "10000",
         "--speed-time", "90", "--connect-timeout", "30",
         "--max-time", "1800", "-o", TAR, URL],
        capture_output=True, text=True)
    log(f"curl exit={r.returncode} err={r.stderr.strip()[:200]}")
    time.sleep(3)
else:
    log("gave up after 200 attempts")
