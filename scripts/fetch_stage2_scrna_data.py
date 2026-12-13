#!/usr/bin/env python3
"""
下载第二阶段单细胞与 AML CD34+ 跨平台实证所需数据：
  1. GSE116256 (van Galen Cell 2019 骨髓 scRNA-seq):
     - 全部 16 例初诊 AML (-D0) + 6 例健康骨髓 (BM1–BM4 全骨髓 + BM5-34p / BM5-34p38n 物理分选 CD34+)
       的 .dem.txt.gz 表达矩阵与对应 .anno.txt.gz 单细胞注释表（精准跳过 22 例随访与 2 株细胞系）
  2. GSE137429 (Ganan-Gomez Nat Med 2022 物理分选人骨髓 CD34+ scRNA-seq):
     - 仅下载 4 例原代人 CD34+（2 例 MDS + 2 例 HD，跳过 6 例小鼠 PDX）
  3. GSE30029 (AML CD34+ & CD34- vs 正常骨髓 CD34+ Bulk Microarray, Illumina HT-12 v3 GPL6947):
     - GSE30029_series_matrix.txt.gz + GPL6947.annot.gz

依赖：仅 Python 3 标准库。
"""

from __future__ import annotations

import csv
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Set, Tuple

USER_AGENT = "Stage2-scRNA-Fetcher/1.0 (Academic Research; Python urllib)"
OUT_DIR = Path("data/stage2_scrna_and_aml")


def download_file(url: str, dest: Path, retries: int = 3) -> None:
    if dest.exists() and dest.stat().st_size > 200:
        print(f"[SKIP] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
                total = 0
                while True:
                    chunk = resp.read(1024 * 256)
                    if not chunk:
                        break
                    out.write(chunk)
                    total += len(chunk)
            tmp.replace(dest)
            print(f"[OK  ] {dest.name} ({total / 1e6:.2f} MB)", flush=True)
            time.sleep(0.25)
            return
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def extract_gsm_supp_urls(soft_path: Path, target_gsms: Set[str]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    cur_gsm = ""
    for line in soft_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("^SAMPLE = "):
            cur_gsm = line.split("=", 1)[1].strip()
        elif cur_gsm in target_gsms and line.startswith("!Sample_supplementary_file"):
            val = line.split("=", 1)[1].strip()
            if val and val.upper() != "NONE":
                out[cur_gsm] = val.replace("ftp://", "https://")
    return out


def main() -> int:
    # 1) GSE30029 Bulk Microarray + GPL6947 注释
    print("=== Downloading GSE30029 (AML CD34+ Microarray) & GPL6947 ===", flush=True)
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30029/matrix/GSE30029_series_matrix.txt.gz",
        OUT_DIR / "gse30029/GSE30029_series_matrix.txt.gz",
    )
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz",
        OUT_DIR / "gse30029/GPL6947.annot.gz",
    )

    # 2) GSE116256 16 例 AML-D0 + 6 例 HD BM (.dem + .anno)
    manifest = list(csv.DictReader(open("results/geo_audit_extended/clean_gse116256_dem_manifest.csv", encoding="utf-8-sig")))
    target_gsms: Set[str] = set()
    for r in manifest:
        if r["include_baseline_comparison"] == "YES":
            target_gsms.add(r["dem_gsm"])
            if r["anno_gsm"]:
                target_gsms.add(r["anno_gsm"])
    urls_116 = extract_gsm_supp_urls(Path("data/geo_metadata/raw_soft/GSE116256_gsm.soft.txt"), target_gsms)
    print(f"=== Downloading {len(urls_116)} GSE116256 baseline scRNA-seq files (.dem + .anno) ===", flush=True)
    for gsm, url in sorted(urls_116.items()):
        fname = url.split("/")[-1]
        download_file(url, OUT_DIR / "gse116256" / fname)

    # 3) GSE137429 4 例人原代物理分选 CD34+ scRNA-seq
    human_137 = {"GSM4079127", "GSM4079128", "GSM4079129", "GSM4079130"}
    urls_137 = extract_gsm_supp_urls(Path("data/geo_metadata/raw_soft/GSE137429_gsm.soft.txt"), human_137)
    print(f"=== Downloading {len(urls_137)} GSE137429 primary human CD34+ scRNA-seq files ===", flush=True)
    for gsm, url in sorted(urls_137.items()):
        fname = url.split("/")[-1]
        download_file(url, OUT_DIR / "gse137429" / fname)

    print("[DONE] All Stage 2 scRNA-seq and AML CD34+ files downloaded.", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
