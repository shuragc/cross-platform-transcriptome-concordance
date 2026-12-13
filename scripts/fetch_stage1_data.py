#!/usr/bin/env python3
"""
下载第一阶段全部纯生信数据：
  A. 三平台同管 RNA 配对金标准（RT-qPCR + Microarray + Bulk RNA-seq）:
     - GSE5350-GPL4097_series_matrix.txt.gz (MAQC TaqMan RT-qPCR ~1,000 基因)
     - GPL4097 平台完整 SOFT 表 (TaqMan Assay -> Entrez/Symbol 映射)
     - GSE5350-GPL570_series_matrix.txt.gz  (MAQC Affymetrix HG-U133 Plus 2.0)
     - GSE47774_SEQC_ILM_BGI.txt.gz & GSE47774_SEQC_ILM_MAY.txt.gz (SEQC Illumina RNA-seq 同源样品 A/B/C/D)
  B. 纯化单一静息外周血细胞大队列（Microarray vs Bulk RNA-seq）:
     - GSE56033_series_matrix.txt.gz (ImmVar Naive CD4+ T, 499 芯片)
     - GSE56034_series_matrix.txt.gz (ImmVar CD14+ 单核, 485 芯片)
     - GPL6244.annot.gz              (Affymetrix HuGene 1.0 ST 官方注释)
     - GSE107011_Processed_data_TPM.txt.gz (Monaco 29 种分选免疫亚群 Bulk RNA-seq TPM)
     - GSE137143 全部 43 例健康供体（22 例 CD14+ 单核 + 21 例 CD4+ T）RSEM genes.results.txt.gz

依赖：仅 Python 3 标准库。
"""

from __future__ import annotations

import csv
import re
import sys
import time
import urllib.request
from pathlib import Path
from typing import List, Tuple

USER_AGENT = "Stage1-Data-Fetcher/1.0 (Academic Research; Python urllib)"
OUT_DIR = Path("data/stage1_immune_and_qpcr")

CORE_FILES: List[Tuple[str, str]] = [
    # MAQC / SEQC 三平台同管配对 (qPCR + Microarray + RNA-seq)
    (
        "maqc_seqc/GSE5350-GPL4097_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5350/matrix/GSE5350-GPL4097_series_matrix.txt.gz",
    ),
    (
        "maqc_seqc/GPL4097_full.soft.txt",
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL4097&targ=self&form=text&view=full",
    ),
    (
        "maqc_seqc/GSE5350-GPL570_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5350/matrix/GSE5350-GPL570_series_matrix.txt.gz",
    ),
    (
        "maqc_seqc/GSE47774_SEQC_ILM_BGI.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47774/suppl/GSE47774_SEQC_ILM_BGI.txt.gz",
    ),
    (
        "maqc_seqc/GSE47774_SEQC_ILM_MAY.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47774/suppl/GSE47774_SEQC_ILM_MAY.txt.gz",
    ),
    # ImmVar 静息纯化外周血芯片 + 注释
    (
        "immune/GSE56033_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56033/matrix/GSE56033_series_matrix.txt.gz",
    ),
    (
        "immune/GSE56034_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56034/matrix/GSE56034_series_matrix.txt.gz",
    ),
    (
        "immune/GPL6244.annot.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
    ),
    # Monaco 分选免疫亚群 Bulk RNA-seq TPM
    (
        "immune/GSE107011_Processed_data_TPM.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107011/suppl/GSE107011_Processed_data_TPM.txt.gz",
    ),
]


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


def extract_gse137143_hd_urls() -> List[Tuple[str, str]]:
    """
    从已缓存的 GSE137143_gsm.soft.txt 提取全部健康供体（HD）的 CD14+ 单核与 CD4+ T 样本 FTP URL。
    """
    soft_path = Path("data/geo_metadata/raw_soft/GSE137143_gsm.soft.txt")
    text = soft_path.read_text(encoding="utf-8")
    urls: List[Tuple[str, str]] = []
    cur_gsm = ""
    cur_title = ""
    cur_supp = ""
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if cur_gsm and cur_supp and "Healthy controls," in cur_title and ("-CD14" in cur_title or "-CD4" in cur_title):
                https_url = cur_supp.replace("ftp://", "https://")
                fname = https_url.split("/")[-1]
                urls.append((f"immune/gse137143_hd/{fname}", https_url))
            cur_gsm = line.split("=", 1)[1].strip()
            cur_title = ""
            cur_supp = ""
        elif line.startswith("!Sample_title = "):
            cur_title = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_supplementary_file_1 = "):
            cur_supp = line.split("=", 1)[1].strip()
    if cur_gsm and cur_supp and "Healthy controls," in cur_title and ("-CD14" in cur_title or "-CD4" in cur_title):
        https_url = cur_supp.replace("ftp://", "https://")
        fname = https_url.split("/")[-1]
        urls.append((f"immune/gse137143_hd/{fname}", https_url))
    return urls


def main() -> int:
    print("=== Downloading Core Stage 1 Files (MAQC/SEQC + ImmVar + Monaco) ===", flush=True)
    for rel_path, url in CORE_FILES:
        download_file(url, OUT_DIR / rel_path)

    hd_urls = extract_gse137143_hd_urls()
    print(f"=== Downloading {len(hd_urls)} GSE137143 Healthy Donor CD14+/CD4+ RSEM files ===", flush=True)
    for rel_path, url in hd_urls:
        download_file(url, OUT_DIR / rel_path)

    print("[DONE] All Stage 1 datasets downloaded cleanly.", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
