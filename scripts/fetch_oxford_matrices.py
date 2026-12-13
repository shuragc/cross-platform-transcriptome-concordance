#!/usr/bin/env python3
"""
下载牛津组 CD34+ 跨平台实证所需表达矩阵与官方注释文件
======================================================
目标文件（全部来自 NCBI 官方 FTP HTTPS 镜像，支持断点/已存在跳过）：
  1. GSE114922 Bulk RNA-seq (90 例 CD34+ = 82 MDS + 8 HD):
     - GSE114922_Count_table.txt.gz
     - GSE114922_TPM_table.txt.gz
     - GSE114922_CPM_table.txt.gz
  2. GSE19429 Bulk Microarray (200 例 CD34+ = 183 MDS + 17 HD, GPL570):
     - GSE19429_series_matrix.txt.gz
  3. GSE58831 Bulk Microarray (176 例 CD34+ = 159 MDS + 17 HD, GPL570; 含 133 例 Reanalysis + 43 例新增):
     - GSE58831_series_matrix.txt.gz
  4. 权威基因与探针注释：
     - GPL570.annot.gz (Affymetrix HG-U133 Plus 2.0 官方 NCBI 注释)
     - Homo_sapiens.gene_info.gz (NCBI Gene 官方 Entrez <-> Ensembl <-> Symbol <-> Biotype 映射)

依赖：仅使用 Python 3 标准库。
"""

from __future__ import annotations

import argparse
import sys
import time
import urllib.request
from pathlib import Path
from typing import List, Tuple

USER_AGENT = "Oxford-CrossPlatform-Fetcher/1.0 (Academic Research; Python urllib)"

DOWNLOAD_LIST: List[Tuple[str, str]] = [
    (
        "GSE114922_Count_table.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114922/suppl/GSE114922_Count_table.txt.gz",
    ),
    (
        "GSE114922_TPM_table.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114922/suppl/GSE114922_TPM_table.txt.gz",
    ),
    (
        "GSE114922_CPM_table.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114922/suppl/GSE114922_CPM_table.txt.gz",
    ),
    (
        "GSE19429_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19429/matrix/GSE19429_series_matrix.txt.gz",
    ),
    (
        "GSE58831_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58831/matrix/GSE58831_series_matrix.txt.gz",
    ),
    (
        "GPL570.annot.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
    ),
    (
        "Homo_sapiens.gene_info.gz",
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    ),
]


def download_file(url: str, dest: Path, force: bool = False, retries: int = 3) -> None:
    if dest.exists() and dest.stat().st_size > 1024 and not force:
        print(f"[SKIP] {dest.name} already exists ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")

    last_err = None
    for attempt in range(1, retries + 1):
        try:
            print(f"[GET ] {dest.name} <- {url} (attempt {attempt})", flush=True)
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
            time.sleep(0.5)
            return
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def main() -> int:
    parser = argparse.ArgumentParser(description="下载牛津组 CD34+ 表达矩阵与官方注释文件")
    parser.add_argument("--out-dir", type=Path, default=Path("data/oxford_expression"), help="输出目录")
    parser.add_argument("--force", action="store_true", help="强制重新下载")
    args = parser.parse_args()

    for fname, url in DOWNLOAD_LIST:
        download_file(url, args.out_dir / fname, force=args.force)

    print(f"[DONE] All {len(DOWNLOAD_LIST)} files ready in {args.out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
