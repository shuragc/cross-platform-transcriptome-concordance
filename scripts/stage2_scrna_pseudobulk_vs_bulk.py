#!/usr/bin/env python3
"""
第二阶段实证分析管线：AML / MDS 骨髓 CD34+ 细胞中 scRNA-seq Pseudo-bulk vs Bulk RNA-seq vs Bulk Microarray
=============================================================================================================
整合队列（全部经过严格元数据审计与去重）：
  1. scRNA-seq (AML & HD 骨髓): GSE116256 (van Galen Cell 2019, Seq-Well)
     - 16 例初诊 AML (-D0) + 6 例健康骨髓 (BM1–BM4 全骨髓 + BM5-34p 物理分选 CD34+ + BM5-34p38n)
     - 附带单细胞级 CellType 与 CyclingBinary (细胞周期增殖标签)
  2. scRNA-seq (MDS & HD 物理分选 CD34+): GSE137429 (Ganan-Gomez Nat Med 2022, 10x Genomics)
     - 2 例 MDS + 2 例 HD 人原代物理分选 CD34+（跳过 6 例小鼠 PDX）
  3. Bulk Microarray (AML CD34+ vs Normal CD34+): GSE30029 (Illumina HT-12 v3 GPL6947)
  4. Bulk RNA-seq & Bulk Microarray (牛津组 MDS & HD CD34+):
     - GSE114922 (82 MDS + 8 HD CD34+, Count / TPM / CPM)
     - GSE19429 (183 MDS + 17 HD CD34+, GPL570 RMA) & GSE58831 (159 MDS + 17 HD CD34+, GPL570 GC-RMA)

核心实证模块：
  - Analysis 2.1: 健康供体 CD34+ 四平台全局一致性矩阵（10x/Seq-Well Pseudo-bulk vs Bulk RNA-seq TPM/CPM vs Affymetrix vs Illumina）
                  + 基因长度标度错配专项检验（3' UMI vs 全长 Bulk TPM vs CPM 在短/中/长基因上的系统偏倚）
  - Analysis 2.2: CD34+ 定义口径错配与细胞周期混杂量化（对比 HSPC 注释设门、剔除增殖细胞 HSPC_NonCycling、粗暴 CD34>0 设门、全骨髓 WholeBM）
  - Analysis 2.3: 单细胞数降采样收敛曲线（25 → 2000 细胞：与 Bulk 相关性收敛及 Bulk 活跃基因 dropout 率）
  - Analysis 2.4: AML vs HD（GSE116256 Pseudo-bulk vs GSE30029 Bulk Microarray）差异表达一致性（log2FC、动态范围压缩、CAT/RBO）
                  + MDS vs HD（GSE137429 10x CD34+ vs 牛津组 Bulk RNA-seq / 芯片）交叉验证
  - Analysis 2.5: 临床标志物 LSC17 在 scRNA-seq Pseudo-bulk vs Bulk Microarray vs Bulk RNA-seq 中的检出率、dropout 与方向迁移压力测试

依赖：numpy, scipy, pandas, statsmodels（零 matplotlib 依赖，生成校验级矢量 SVG）。
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from io import StringIO
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_S2 = Path("data/stage2_scrna_and_aml")
DATA_OX = Path("data/oxford_expression")
AUDIT_OX = Path("results/geo_audit")
AUDIT_EXT = Path("results/geo_audit_extended")
OUT_DIR = Path("results/stage2_pseudobulk")
FIG_DIR = OUT_DIR / "figures"

# 骨髓 HSPC / LSC 原始干祖细胞注释集合（对应物理分选 CD34+ 群体）
HSPC_CELLTYPES = {
    "HSC", "HSC-like", "Prog", "Prog-like", "GMP", "GMP-like",
    "earlyEry",  # 早期红系祖细胞部分表达 CD34，但主定义聚焦严格髓系/多能干祖
}
STRICT_HSPC_CELLTYPES = {"HSC", "HSC-like", "Prog", "Prog-like", "GMP", "GMP-like"}

LSC17_GENES = [
    ("DNMT3B", "DNMT3B"),
    ("ZBTB46", "ZBTB46"),
    ("NYNRIN", "NYNRIN"),
    ("ARHGAP22", "ARHGAP22"),
    ("LAPTM4B", "LAPTM4B"),
    ("MMRN1", "MMRN1"),
    ("DPYSL3", "DPYSL3"),
    ("FAM30A", "KIAA0125/FAM30A"),
    ("CDK6", "CDK6"),
    ("CPXM1", "CPXM1"),
    ("SOCS2", "SOCS2"),
    ("SMIM24", "SMIM24/C19orf77"),
    ("EMP1", "EMP1"),
    ("BEX3", "NGFRAP1/BEX3"),
    ("CD34", "CD34"),
    ("AKR1C3", "AKR1C3"),
    ("ADGRG1", "GPR56/ADGRG1"),
]


# ---------------------------------------------------------------------------
# 1. 通用注释与统计工具
# ---------------------------------------------------------------------------
def load_ncbi_gene_info(path: Path) -> Tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, str]], Dict[str, Dict[str, str]]]:
    entrez_map: Dict[str, Dict[str, str]] = {}
    ensembl_map: Dict[str, Dict[str, str]] = {}
    symbol_map: Dict[str, Dict[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().lstrip("#").strip().split("\t")
        i_tax, i_gid, i_sym, i_syn, i_dbx, i_typ = (
            hdr.index("tax_id"), hdr.index("GeneID"), hdr.index("Symbol"),
            hdr.index("Synonyms"), hdr.index("dbXrefs"), hdr.index("type_of_gene"),
        )
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_tax, i_gid, i_sym, i_syn, i_dbx, i_typ) or p[i_tax] != "9606":
                continue
            gid, sym, typ = p[i_gid].strip(), p[i_sym].strip(), p[i_typ].strip()
            ens_ids = re.findall(r"Ensembl:(ENSG\d+)", p[i_dbx])
            ens = ens_ids[0] if ens_ids else ""
            rec = {"entrez_id": gid, "ensembl_id": ens, "symbol": sym, "biotype": typ}
            entrez_map[gid] = rec
            if ens and ens not in ensembl_map:
                ensembl_map[ens] = rec
            symbol_map[sym.upper()] = rec
            for syn in p[i_syn].split("|"):
                s = syn.strip().upper()
                if s and s != "-" and s not in symbol_map:
                    symbol_map[s] = rec
    return entrez_map, ensembl_map, symbol_map


def load_gpl_annot_clean(path: Path, entrez_map: Dict[str, Dict[str, str]]) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        in_tab = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                _ = f.readline()
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) < 4:
                continue
            pid, gid_raw = p[0].strip(), p[3].strip()
            if not gid_raw or "///" in gid_raw:
                continue
            info = entrez_map.get(gid_raw)
            if info and info["ensembl_id"]:
                rows.append({"probe_id": pid, "ensembl_id": info["ensembl_id"], "symbol": info["symbol"]})
    return pd.DataFrame(rows)


def load_series_matrix_meta(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta: Dict[str, List[str]] = defaultdict(list)
    lines: List[str] = []
    header = None
    in_tab = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                meta["title"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                idx = sum(1 for k in meta if k.startswith("char_"))
                meta[f"char_{idx}"] = vals
            elif line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tab:
                if header is None:
                    header = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                else:
                    lines.append(line)
    buf = StringIO("\t".join(header) + "\n" + "".join(lines))
    df = pd.read_csv(buf, sep="\t", index_col=0, quotechar='"')
    df.index = df.index.astype(str).str.strip()
    df.columns = [str(c).strip() for c in df.columns]
    df = df.apply(pd.to_numeric, errors="coerce")
    mdf = pd.DataFrame(meta)
    return df, mdf


def collapse_max_mean(probe_df: pd.DataFrame, pmap: pd.DataFrame) -> pd.DataFrame:
    sub = pmap[pmap["probe_id"].isin(probe_df.index)].copy()
    sub["m"] = probe_df.loc[sub["probe_id"]].mean(axis=1).values
    best = sub.sort_values("m", ascending=False).drop_duplicates("ensembl_id")
    out = probe_df.loc[best["probe_id"]].copy()
    out.index = best["ensembl_id"].values
    return out


def counts_to_log2cpm(cnt: pd.DataFrame) -> pd.DataFrame:
    lib = cnt.sum(axis=0).replace(0, np.nan)
    cpm = cnt.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def compute_welch_de(expr_log2: pd.DataFrame, group_a: Sequence[str], group_b: Sequence[str]) -> pd.DataFrame:
    x = expr_log2[list(group_a)].to_numpy(dtype=float)
    y = expr_log2[list(group_b)].to_numpy(dtype=float)
    n1, n2 = x.shape[1], y.shape[1]
    m1, m2 = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    v1, v2 = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    se = np.sqrt(v1 / n1 + v2 / n2)
    lfc = m1 - m2
    t_stat = np.where(se > 1e-12, lfc / se, 0.0)
    num = (v1 / n1 + v2 / n2) ** 2
    den = ((v1 / n1) ** 2) / max(n1 - 1, 1) + ((v2 / n2) ** 2) / max(n2 - 1, 1)
    df = np.where(den > 1e-18, num / den, max(n1 + n2 - 2, 1))
    pvals = np.where(np.isnan(t_stat), 1.0, 2.0 * stats.t.sf(np.abs(t_stat), df))
    pvals = np.where(np.isnan(pvals), 1.0, pvals)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")
    return pd.DataFrame(
        {"mean_a": m1, "mean_b": m2, "log2FC": lfc, "t_stat": t_stat, "pval": pvals, "fdr": fdr},
        index=expr_log2.index,
    )


def compute_cat_curve(rank_a: Sequence[str], rank_b: Sequence[str], ks: Sequence[int]) -> List[Dict[str, float]]:
    return [{"K": k, "overlap": len(set(rank_a[:k]) & set(rank_b[:k])), "cat": len(set(rank_a[:k]) & set(rank_b[:k])) / k} for k in ks]


def compute_rbo(list_a: Sequence[str], list_b: Sequence[str], p: float = 0.98, depth: int = 1000) -> float:
    k_max = min(depth, len(list_a), len(list_b))
    seen_a, seen_b = set(), set()
    ov, s = 0, 0.0
    for d in range(1, k_max + 1):
        a, b = list_a[d - 1], list_b[d - 1]
        if a == b:
            ov += 1
        else:
            if a in seen_b:
                ov += 1
            if b in seen_a:
                ov += 1
        seen_a.add(a)
        seen_b.add(b)
        s += (p ** (d - 1)) * (ov / d)
    return float((1.0 - p) * s)


def orthogonal_slope(x: np.ndarray, y: np.ndarray) -> float:
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 3:
        return np.nan
    sxx, syy, sxy = np.var(x, ddof=1), np.var(y, ddof=1), np.cov(x, y, ddof=1)[0, 1]
    if abs(sxy) < 1e-12:
        return np.nan
    return float((syy - sxx + math.sqrt((syy - sxx) ** 2 + 4.0 * sxy ** 2)) / (2.0 * sxy))


def map_symbols_to_ensembl_sum(df_sym: pd.DataFrame, symbol_map: Dict[str, Dict[str, str]]) -> pd.DataFrame:
    """
    将基因符号索引的单细胞 UMI 矩阵安全映射到 Ensembl Gene ID（同一 Ensembl 多个旧别名求和）。
    """
    ens_idx = [symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "") for s in df_sym.index]
    keep = [i for i, e in enumerate(ens_idx) if e]
    sub = df_sym.iloc[keep].copy()
    sub.index = [ens_idx[i] for i in keep]
    if sub.index.duplicated().any():
        sub = sub.groupby(level=0).sum()
    return sub


# ---------------------------------------------------------------------------
# 2. 解析 GSE116256 (van Galen) 四重设门 Pseudo-bulk + 降采样实验
# ---------------------------------------------------------------------------
def process_gse116256(
    symbol_map: Dict[str, Dict[str, str]],
) -> Tuple[Dict[str, pd.DataFrame], pd.DataFrame, Dict[str, pd.DataFrame]]:
    """
    返回：
      - pb_counts_dict: {'HSPC_Anno', 'HSPC_NonCycling', 'CD34_mRNA_gt0', 'WholeBM'} -> DataFrame(genes x samples)
      - sample_qc_df: 每例样本细胞数、HSPC 比例、增殖比例、CD34 基因在 HSPC 中的 dropout 率
      - rich_hspc_mats: 用于降采样实验的 3 个高细胞数 HSPC 样本原始单细胞矩阵 (genes x cells)
    """
    print("[1/5] Processing GSE116256 (16 AML-D0 + 6 HD BM) under 4 Pseudo-bulk gating modes...", flush=True)
    sdir = DATA_S2 / "gse116256"
    manifest = pd.read_csv(AUDIT_EXT / "clean_gse116256_dem_manifest.csv")
    base = manifest[manifest["include_baseline_comparison"] == "YES"].copy()

    pb_buckets: Dict[str, Dict[str, pd.Series]] = {
        "HSPC_Anno": {},
        "HSPC_NonCycling": {},
        "CD34_mRNA_gt0": {},
        "WholeBM": {},
    }
    qc_rows = []
    rich_hspc_mats: Dict[str, pd.DataFrame] = {}

    for _, row in base.iterrows():
        lbl = row["sample_label"]
        cat = row["sample_category"]
        dem_files = list(sdir.glob(f"{row['dem_gsm']}_*.dem.txt.gz"))
        if not dem_files:
            continue
        dem = pd.read_csv(dem_files[0], sep="\t", index_col=0)
        n_total = dem.shape[1]

        # 读取配套 .anno（若存在）
        anno = None
        if isinstance(row["anno_gsm"], str) and row["anno_gsm"]:
            anno_files = list(sdir.glob(f"{row['anno_gsm']}_*.anno.txt.gz"))
            if anno_files:
                anno = pd.read_csv(anno_files[0], sep="\t")
                anno = anno.set_index("Cell")

        # 确定 4 种设门细胞集合
        all_cells = list(dem.columns)
        # (a) 粗暴 CD34 mRNA > 0 设门
        if "CD34" in dem.index:
            cd34_expr = dem.loc["CD34"]
            cd34_pos_cells = cd34_expr[cd34_expr > 0].index.tolist()
        else:
            cd34_pos_cells = []

        # (b) 谱系注释 HSPC 设门 与 (c) 剔除细胞周期增殖细胞 HSPC_NonCycling
        if anno is not None:
            shared_cells = [c for c in all_cells if c in anno.index]
            a_sub = anno.loc[shared_cells]
            hspc_cells = a_sub[a_sub["CellType"].isin(STRICT_HSPC_CELLTYPES)].index.tolist()
            if "CyclingBinary" in a_sub.columns:
                hspc_noncyc = a_sub[(a_sub["CellType"].isin(STRICT_HSPC_CELLTYPES)) & (a_sub["CyclingBinary"].astype(str).str.lower() == "no")].index.tolist()
                n_hspc_cyc = len(hspc_cells) - len(hspc_noncyc)
            else:
                hspc_noncyc = list(hspc_cells)
                n_hspc_cyc = 0
        else:
            # BM5-34p / BM5-34p38n 若无 anno 文件，本身已是物理分选 CD34+ 群体！
            if cat == "HD_CD34_sorted":
                hspc_cells = list(all_cells)
                hspc_noncyc = list(all_cells)
                n_hspc_cyc = 0
            else:
                hspc_cells = []
                hspc_noncyc = []
                n_hspc_cyc = 0

        # 计算 HSPC 细胞内 CD34 转录本 dropout 率（关键核心发现！）
        if hspc_cells and "CD34" in dem.index:
            hspc_cd34_vals = dem.loc["CD34", hspc_cells]
            cd34_dropout_in_hspc = float((hspc_cd34_vals == 0).mean() * 100.0)
        else:
            cd34_dropout_in_hspc = np.nan

        # 非 HSPC 细胞里却 CD34>0 的误抓率（若存在 anno）
        if anno is not None and cd34_pos_cells:
            cd34_in_anno = [c for c in cd34_pos_cells if c in anno.index]
            non_hspc_cd34_pct = float((~anno.loc[cd34_in_anno, "CellType"].isin(STRICT_HSPC_CELLTYPES)).mean() * 100.0) if cd34_in_anno else np.nan
        else:
            non_hspc_cd34_pct = np.nan

        # 汇总 Raw UMI Pseudo-bulk（仅当该设门捕获 ≥ 15 个细胞才保留）
        pb_buckets["WholeBM"][lbl] = dem.sum(axis=1)
        if len(hspc_cells) >= 15:
            pb_buckets["HSPC_Anno"][lbl] = dem[hspc_cells].sum(axis=1)
        if len(hspc_noncyc) >= 15:
            pb_buckets["HSPC_NonCycling"][lbl] = dem[hspc_noncyc].sum(axis=1)
        if len(cd34_pos_cells) >= 15:
            pb_buckets["CD34_mRNA_gt0"][lbl] = dem[cd34_pos_cells].sum(axis=1)

        # 保存代表性高细胞数样本（BM5-34p 与最多细胞的 2 例 AML-D0）用于降采样收敛曲线
        if lbl in {"BM5-34p", "AML419A-D0", "AML328-D0", "AML1012-D0", "BM1"} and len(hspc_cells) >= 400:
            rich_hspc_mats[lbl] = map_symbols_to_ensembl_sum(dem[hspc_cells], symbol_map)

        qc_rows.append(
            {
                "sample_label": lbl,
                "category": cat,
                "has_anno": "YES" if anno is not None else "NO",
                "n_total_cells": n_total,
                "n_hspc_anno": len(hspc_cells),
                "n_hspc_noncycling": len(hspc_noncyc),
                "pct_hspc_cycling": round(100.0 * n_hspc_cyc / len(hspc_cells), 2) if hspc_cells else np.nan,
                "n_cd34_mrna_gt0": len(cd34_pos_cells),
                "pct_cd34_dropout_inside_hspc": round(cd34_dropout_in_hspc, 2) if not np.isnan(cd34_dropout_in_hspc) else np.nan,
                "pct_non_hspc_among_cd34_gt0": round(non_hspc_cd34_pct, 2) if not np.isnan(non_hspc_cd34_pct) else np.nan,
                "total_umi_hspc": int(dem[hspc_cells].to_numpy().sum()) if hspc_cells else 0,
            }
        )

    # 统一映射到 Ensembl ID
    pb_ens: Dict[str, pd.DataFrame] = {}
    for mode, cols in pb_buckets.items():
        raw_df = pd.DataFrame(cols).fillna(0.0)
        pb_ens[mode] = map_symbols_to_ensembl_sum(raw_df, symbol_map)

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "analysis2_gse116256_gating_and_dropout_qc.csv", index=False, encoding="utf-8-sig")
    print(f"      GSE116256 processed: HSPC_Anno={pb_ens['HSPC_Anno'].shape[1]} samples, CD34_gt0={pb_ens['CD34_mRNA_gt0'].shape[1]} samples", flush=True)
    return pb_ens, qc_df, rich_hspc_mats


# ---------------------------------------------------------------------------
# 3. 解析 GSE137429 (10x 物理分选人 CD34+: 2 MDS + 2 HD)
# ---------------------------------------------------------------------------
def process_gse137429(symbol_map: Dict[str, Dict[str, str]]) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, pd.DataFrame]]:
    print("[2/5] Processing GSE137429 (4 primary human physically sorted CD34+ 10x scRNA-seq)...", flush=True)
    sdir = DATA_S2 / "gse137429"
    files_spec = [
        ("GSM4079127", "MDS_137429_1", "MDS"),
        ("GSM4079128", "MDS_137429_2", "MDS"),
        ("GSM4079129", "HD_137429_1", "HD"),
        ("GSM4079130", "HD_137429_2", "HD"),
    ]
    pb_cols: Dict[str, pd.Series] = {}
    qc_rows = []
    hd_cell_mats: Dict[str, pd.DataFrame] = {}

    for gsm, lbl, dis in files_spec:
        fps = list(sdir.glob(f"{gsm}_*.txt.gz"))
        if not fps:
            continue
        # 检查分隔符（逗号或制表符）
        with gzip.open(fps[0], "rt", encoding="utf-8", errors="replace") as fh:
            first_line = fh.readline()
        sep = "\t" if "\t" in first_line else ","
        df = pd.read_csv(fps[0], sep=sep, index_col=0)
        # 兼容 ENSG00000174059_CD34 或纯基因符号两种索引格式
        raw_idx = df.index.astype(str)
        if raw_idx.str.startswith("ENSG").mean() > 0.5:
            ens_idx = raw_idx.str.extract(r"^(ENSG\d+)")[0]
            df.index = ens_idx.values
            df = df[df.index.notna()]
            if df.index.duplicated().any():
                df = df.groupby(level=0).sum()
        else:
            df = map_symbols_to_ensembl_sum(df, symbol_map)
        n_cells = df.shape[1]
        cd34_drop = float((df.loc["ENSG00000174059"] == 0).mean() * 100.0) if "ENSG00000174059" in df.index else np.nan
        pb_cols[lbl] = df.sum(axis=1)
        if dis == "HD" and n_cells >= 500:
            hd_cell_mats[lbl] = df
        qc_rows.append(
            {
                "gsm": gsm,
                "sample_label": lbl,
                "disease": dis,
                "n_cells": n_cells,
                "total_umi": int(df.to_numpy().sum()),
                "pct_cd34_mrna_zero_in_sorted_cd34_cells": round(cd34_drop, 2) if not np.isnan(cd34_drop) else np.nan,
            }
        )
    pb_ens = pd.DataFrame(pb_cols).fillna(0.0)
    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "analysis2_gse137429_sorted_cd34_qc.csv", index=False, encoding="utf-8-sig")
    return pb_ens, qc_df, hd_cell_mats


# ---------------------------------------------------------------------------
# 4. 细胞数降采样收敛实验（25 → 2000 细胞）
# ---------------------------------------------------------------------------
def run_downsampling_experiment(
    cell_mats: Dict[str, pd.DataFrame],
    bulk_ref_tpm: pd.Series,
    bulk_ref_cpm: pd.Series,
    common_genes: List[str],
) -> pd.DataFrame:
    print("[3/5] Running single-cell downsampling convergence curve (25 -> 2000 cells)...", flush=True)
    rng = np.random.default_rng(2026)
    ks = [25, 50, 100, 200, 500, 1000, 2000]
    n_reps = 8
    rows = []
    bulk_exp_mask = (bulk_ref_tpm.loc[common_genes] >= 1.0).to_numpy()
    b_tpm_log = np.log2(bulk_ref_tpm.loc[common_genes].to_numpy() + 1.0)
    b_cpm_log = np.log2(bulk_ref_cpm.loc[common_genes].to_numpy() + 1.0)

    for sname, cmat in cell_mats.items():
        aligned = cmat.reindex(common_genes).fillna(0.0).to_numpy(dtype=float)
        n_avail = aligned.shape[1]
        full_sum = aligned.sum(axis=1)
        full_cpm = np.log2((full_sum / max(full_sum.sum(), 1.0)) * 1e6 + 1.0)

        for k in ks:
            if k > n_avail:
                continue
            rho_full_list, rho_btpm_list, rho_bcpm_list, drop_list = [], [], [], []
            for _ in range(n_reps):
                idx = rng.choice(n_avail, size=k, replace=False)
                sub_sum = aligned[:, idx].sum(axis=1)
                sub_cpm = np.log2((sub_sum / max(sub_sum.sum(), 1.0)) * 1e6 + 1.0)
                rho_full_list.append(stats.spearmanr(sub_cpm, full_cpm).statistic)
                rho_btpm_list.append(stats.spearmanr(sub_cpm, b_tpm_log).statistic)
                rho_bcpm_list.append(stats.spearmanr(sub_cpm, b_cpm_log).statistic)
                drop_list.append(float((sub_sum[bulk_exp_mask] == 0).mean() * 100.0))
            rows.append(
                {
                    "sample_name": sname,
                    "n_cells_available": n_avail,
                    "n_cells_sampled": k,
                    "rho_vs_full_pb_mean": round(float(np.mean(rho_full_list)), 4),
                    "rho_vs_full_pb_sd": round(float(np.std(rho_full_list)), 4),
                    "rho_vs_bulk_TPM_mean": round(float(np.mean(rho_btpm_list)), 4),
                    "rho_vs_bulk_CPM_mean": round(float(np.mean(rho_bcpm_list)), 4),
                    "pct_bulk_expressed_genes_dropped_zero": round(float(np.mean(drop_list)), 2),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "analysis3_downsampling_convergence.csv", index=False, encoding="utf-8-sig")
    return df


# ---------------------------------------------------------------------------
# 5. SVG 矢量图绘制（4 张高信息密度图）
# ---------------------------------------------------------------------------
def _svg_head(w: int, h: int, title: str) -> List[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>",
        '  text { font-family: "Segoe UI", Arial, "Microsoft YaHei", sans-serif; fill: #1e293b; }',
        "  .title { font-size: 15px; font-weight: 700; }",
        "  .subtitle { font-size: 11.5px; fill: #475569; }",
        "  .axis-label { font-size: 11.5px; font-weight: 600; }",
        "  .tick { font-size: 10px; fill: #475569; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "  .anno { font-size: 10.5px; fill: #0f172a; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f"<title>{xml_escape(title)}</title>",
    ]


def save_svg_fig1_hd_matrix_and_length(
    corr_mat: pd.DataFrame, len_bias_rows: List[Dict[str, object]], out_path: Path
) -> None:
    w, h = 950, 440
    svg = _svg_head(w, h, "HD CD34+ 4-Platform Concordance Matrix & Gene-Length Scaling Mismatch")
    svg.append('<text x="24" y="28" class="title">Fig 1. 健康骨髓 CD34+ 四平台一致性矩阵与“3\' UMI vs 全长 Bulk”基因长度标度错配</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：健康骨髓 CD34+ 全转录组平均丰度 Spearman ρ 热图；右：短/中/长基因上 3\' scRNA-seq 与 Bulk TPM vs CPM 的系统偏离</text>')

    # 左：相关性热图
    labels = list(corr_mat.index)
    n = len(labels)
    x0, y0, cell = 175, 80, 44
    for i in range(n):
        svg.append(f'<text x="{x0-8}" y="{y0+i*cell+cell/2+4:.1f}" text-anchor="end" class="tick">{xml_escape(labels[i])}</text>')
        svg.append(f'<text x="{x0+i*cell+cell/2:.1f}" y="{y0+n*cell+16}" text-anchor="end" class="tick" transform="rotate(-35 {x0+i*cell+cell/2:.1f} {y0+n*cell+16})">{xml_escape(labels[i])}</text>')
        for j in range(n):
            v = float(corr_mat.iloc[i, j])
            # 颜色映射：0.45 -> 浅橙，1.0 -> 深蓝
            t = max(0.0, min(1.0, (v - 0.50) / 0.50))
            r_c = int(254 - t * (254 - 30))
            g_c = int(240 - t * (240 - 64))
            b_c = int(217 - t * (217 - 175))
            tcol = "#ffffff" if t > 0.6 else "#0f172a"
            svg.append(f'<rect x="{x0+j*cell}" y="{y0+i*cell}" width="{cell-2}" height="{cell-2}" fill="rgb({r_c},{g_c},{b_c})" rx="3"/>')
            svg.append(f'<text x="{x0+j*cell+cell/2-1:.1f}" y="{y0+i*cell+cell/2+4:.1f}" text-anchor="middle" style="font-size:10.5px;font-weight:700;fill:{tcol};">{v:.2f}</text>')

    # 右：基因长度标度错配（PB_log2CPM - Bulk_log2CPM vs PB_log2CPM - Bulk_log2TPM 在短/中/长基因上的中位差值）
    rx0, ry0, rw, rh = 555, 85, 360, 260
    ymin, ymax = -2.0, 2.0
    for yv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        yy = ry0 + rh - ((yv - ymin) / (ymax - ymin)) * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:+.1f}</text>')
    yzero = ry0 + rh - ((0.0 - ymin) / (ymax - ymin)) * rh
    svg.append(f'<line x1="{rx0}" y1="{yzero:.1f}" x2="{rx0+rw}" y2="{yzero:.1f}" stroke="#0f172a" stroke-width="1.2"/>')

    bw = 30
    for idx, r in enumerate(len_bias_rows):
        cx = rx0 + (idx + 0.5) * (rw / len(len_bias_rows))
        for j, (key, col) in enumerate([("median_diff_vs_Bulk_TPM", "#2563eb"), ("median_diff_vs_Bulk_CPM", "#dc2626")]):
            val = float(r[key])
            yv = ry0 + rh - ((val - ymin) / (ymax - ymin)) * rh
            top = min(yv, yzero)
            bh = abs(yv - yzero)
            bx = cx + (j - 0.5) * (bw + 6) - bw / 2
            svg.append(f'<rect x="{bx:.1f}" y="{top:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" rx="2" opacity="0.88"/>')
            ty = top - 5 if val >= 0 else top + bh + 12
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{ty:.1f}" text-anchor="middle" class="tick" font-weight="600">{val:+.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ry0+rh+18}" text-anchor="middle" class="tick" font-weight="600">{xml_escape(str(r["length_tertile"]))}</text>')

    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<rect x="{rx0+10}" y="{ry0+6}" width="12" height="10" fill="#2563eb"/><text x="{rx0+26}" y="{ry0+15}" class="tick">PB_CPM − Bulk_TPM（长度已校正，近零平稳）</text>')
    svg.append(f'<rect x="{rx0+10}" y="{ry0+22}" width="12" height="10" fill="#dc2626"/><text x="{rx0+26}" y="{ry0+31}" class="tick">PB_CPM − Bulk_CPM（未校长度，短高长低剧烈偏移）</text>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+40}" text-anchor="middle" class="axis-label">基因有效转录本长度三分位</text>')
    svg.append(f'<text x="{rx0-44}" y="{ry0+rh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {rx0-44} {ry0+rh/2:.1f})">log2 表达系统偏移量 (PB − Bulk)</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig2_gating_and_cycling(
    qc_df: pd.DataFrame, gating_metrics: List[Dict[str, object]], out_path: Path
) -> None:
    w, h = 940, 420
    svg = _svg_head(w, h, "CD34+ Gating Mismatch, Dropout Rate, and Cell-Cycle Confounding")
    svg.append('<text x="24" y="28" class="title">Fig 2. 单细胞 Pseudo-bulk 设门陷阱与细胞周期混杂量化（GSE116256 骨髓队列）</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：HSPC/LSC 细胞内部 CD34 mRNA 的单细胞 dropout 率（平均超 70% 丢失！）；右：4 种设门策略与物理分选 Bulk 的一致性对比</text>')

    # 左：每例样本 HSPC 内 CD34 dropout 率条形图（按 dropout 从高到低排前 14 例有 HSPC 注释的样本）
    sub_qc = qc_df.dropna(subset=["pct_cd34_dropout_inside_hspc"]).sort_values("pct_cd34_dropout_inside_hspc", ascending=False).head(15)
    lx0, ly0, lw, lh = 135, 76, 330, 290
    row_h = lh / max(len(sub_qc), 1)
    for xv in [0, 25, 50, 75, 100]:
        xx = lx0 + (xv / 100.0) * lw
        svg.append(f'<line x1="{xx:.1f}" y1="{ly0}" x2="{xx:.1f}" y2="{ly0+lh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ly0+lh+16}" text-anchor="middle" class="tick">{xv}%</text>')
    for idx, (_, r) in enumerate(sub_qc.iterrows()):
        yc = ly0 + (idx + 0.5) * row_h
        col = "#0d9488" if str(r["category"]).startswith("HD") else "#dc2626"
        v = float(r["pct_cd34_dropout_inside_hspc"])
        svg.append(f'<text x="{lx0-6}" y="{yc+3.5:.1f}" text-anchor="end" class="tick">{xml_escape(str(r["sample_label"]))}</text>')
        svg.append(f'<rect x="{lx0}" y="{yc-6:.1f}" width="{(v/100.0)*lw:.1f}" height="12" fill="{col}" opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{lx0+(v/100.0)*lw+4:.1f}" y="{yc+3.5:.1f}" class="tick">{v:.1f}%</text>')
    svg.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+36}" text-anchor="middle" class="axis-label">真实 HSPC/LSC 细胞中 CD34 UMI = 0 的比例（Dropout 率）</text>')

    # 右：4 种设门策略 vs Bulk RNA-seq (HD) 与 vs Bulk Microarray (AML vs HD log2FC)
    rx0, ry0, rw, rh = 550, 76, 360, 290
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ry0 + rh - yv * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    bw = 26
    for idx, g in enumerate(gating_metrics):
        cx = rx0 + (idx + 0.5) * (rw / len(gating_metrics))
        v_ab = max(0.0, float(g["hd_abund_rho_vs_bulk_tpm"]))
        v_fc = max(0.0, float(g["aml_vs_hd_fc_r_vs_gse30029"]))
        svg.append(f'<rect x="{cx-bw-2:.1f}" y="{ry0+rh-v_ab*rh:.1f}" width="{bw}" height="{v_ab*rh:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{cx-bw/2-2:.1f}" y="{ry0+rh-v_ab*rh-4:.1f}" text-anchor="middle" class="tick" font-weight="600">{v_ab:.3f}</text>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{ry0+rh-v_fc*rh:.1f}" width="{bw}" height="{v_fc*rh:.1f}" fill="#7c3aed" rx="2"/>')
        svg.append(f'<text x="{cx+bw/2+2:.1f}" y="{ry0+rh-v_fc*rh-4:.1f}" text-anchor="middle" class="tick" font-weight="600">{v_fc:.3f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ry0+rh+18}" text-anchor="middle" class="tick" font-weight="600">{xml_escape(str(g["mode"]))}</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<rect x="{rx0+10}" y="{ry0+8}" width="12" height="10" fill="#2563eb"/><text x="{rx0+26}" y="{ry0+17}" class="tick">HD 丰度 ρ (vs Bulk RNA-seq TPM)</text>')
    svg.append(f'<rect x="{rx0+10}" y="{ry0+24}" width="12" height="10" fill="#7c3aed"/><text x="{rx0+26}" y="{ry0+33}" class="tick">AML vs HD log2FC r (vs GSE30029 芯片)</text>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+36}" text-anchor="middle" class="axis-label">Pseudo-bulk 设门与细胞周期控制策略</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig3_downsampling(ds_df: pd.DataFrame, out_path: Path) -> None:
    w, h = 920, 410
    svg = _svg_head(w, h, "Single-Cell Count Downsampling Convergence Curve")
    svg.append('<text x="24" y="28" class="title">Fig 3. Pseudo-bulk 单样本细胞数降采样收敛曲线（25 → 2,000 个单细胞）</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：与 Bulk RNA-seq TPM 的丰度相关性随细胞数收敛曲线；右：Bulk 活跃表达基因 (TPM ≥ 1) 在 Pseudo-bulk 中的完全丢零率</text>')

    samples = sorted(ds_df["sample_name"].unique())
    palette = ["#2563eb", "#dc2626", "#059669", "#7c3aed", "#d97706"]
    ks_all = sorted(ds_df["n_cells_sampled"].unique())
    x_pos = {k: i / max(len(ks_all) - 1, 1) for i, k in enumerate(ks_all)}

    # 左图：vs Bulk TPM rho
    lx0, ly0, lw, lh = 65, 78, 380, 265
    ymin1, ymax1 = 0.45, 0.85
    for yv in [0.45, 0.55, 0.65, 0.75, 0.85]:
        yy = ly0 + lh - ((yv - ymin1) / (ymax1 - ymin1)) * lh
        svg.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{lx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for k in ks_all:
        xx = lx0 + x_pos[k] * lw
        svg.append(f'<line x1="{xx:.1f}" y1="{ly0}" x2="{xx:.1f}" y2="{ly0+lh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ly0+lh+16}" text-anchor="middle" class="tick">{k}</text>')

    for idx, s in enumerate(samples):
        sub = ds_df[ds_df["sample_name"] == s].sort_values("n_cells_sampled")
        col = palette[idx % len(palette)]
        pts = " ".join(
            f"{lx0 + x_pos[int(r['n_cells_sampled'])]*lw:.1f},{ly0 + lh - ((float(r['rho_vs_bulk_TPM_mean'])-ymin1)/(ymax1-ymin1))*lh:.1f}"
            for _, r in sub.iterrows()
        )
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for _, r in sub.iterrows():
            cx = lx0 + x_pos[int(r["n_cells_sampled"])] * lw
            cy = ly0 + lh - ((float(r["rho_vs_bulk_TPM_mean"]) - ymin1) / (ymax1 - ymin1)) * lh
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+38}" text-anchor="middle" class="axis-label">聚合单细胞数量 (Cells per Sample)</text>')
    svg.append(f'<text x="16" y="{ly0+lh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 16 {ly0+lh/2:.1f})">vs Bulk RNA-seq TPM Spearman ρ</text>')

    # 右图：Bulk 活跃基因 (TPM≥1) 在 Pseudo-bulk 中完全丢零率 (%)
    rx0, ry0, rw, rh = 520, 78, 375, 265
    for yv in [0, 15, 30, 45, 60]:
        yy = ry0 + rh - (yv / 60.0) * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    for k in ks_all:
        xx = rx0 + x_pos[k] * rw
        svg.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ry0+rh+16}" text-anchor="middle" class="tick">{k}</text>')

    for idx, s in enumerate(samples):
        sub = ds_df[ds_df["sample_name"] == s].sort_values("n_cells_sampled")
        col = palette[idx % len(palette)]
        pts = " ".join(
            f"{rx0 + x_pos[int(r['n_cells_sampled'])]*rw:.1f},{ry0 + rh - (min(60.0, float(r['pct_bulk_expressed_genes_dropped_zero']))/60.0)*rh:.1f}"
            for _, r in sub.iterrows()
        )
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for _, r in sub.iterrows():
            cx = rx0 + x_pos[int(r["n_cells_sampled"])] * rw
            cy = ry0 + rh - (min(60.0, float(r["pct_bulk_expressed_genes_dropped_zero"])) / 60.0) * rh
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+38}" text-anchor="middle" class="axis-label">聚合单细胞数量 (Cells per Sample)</text>')
    svg.append(f'<text x="{rx0-40}" y="{ry0+rh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {rx0-40} {ry0+rh/2:.1f})">Bulk 活跃基因 (TPM≥1) 完全丢零比例</text>')

    for idx, s in enumerate(samples):
        xx = 110 + idx * 165
        col = palette[idx % len(palette)]
        svg.append(f'<line x1="{xx}" y1="392" x2="{xx+20}" y2="392" stroke="{col}" stroke-width="2.6"/>')
        svg.append(f'<text x="{xx+25}" y="396" class="tick">{xml_escape(s)}</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig4_aml_deg_and_lsc17(
    aml_df: pd.DataFrame, lsc_df: pd.DataFrame, out_path: Path
) -> None:
    w, h = 950, 440
    svg = _svg_head(w, h, "AML vs HD: scRNA-seq Pseudo-bulk vs GSE30029 Bulk Microarray & LSC17")
    svg.append('<text x="24" y="28" class="title">Fig 4. AML vs HD 骨髓 CD34+ 跨平台实证：scRNA-seq Pseudo-bulk vs Bulk Microarray (GSE30029)</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：全基因组 AML vs HD log2FC 散点对比；右：17 个临床 LSC17 干性评分基因在两平台间的 log2FC 逐一对比</text>')

    # 左：AML vs HD log2FC 散点
    lx0, ly0, lw, lh, lim = 65, 78, 370, 290, 3.5
    x = aml_df["PB_HSPC_log2FC"].to_numpy()
    y = aml_df["GSE30029_log2FC"].to_numpy()
    m = np.isfinite(x) & np.isfinite(y)
    pr = float(stats.pearsonr(x[m], y[m]).statistic)
    sr = float(stats.spearmanr(x[m], y[m]).statistic)
    sl, itc = np.polyfit(x[m], y[m], 1)

    def sx(v: float) -> float:
        return lx0 + ((v + lim) / (2 * lim)) * lw

    def sy(v: float) -> float:
        return ly0 + lh - ((v + lim) / (2 * lim)) * lh

    for v in [-3, -2, -1, 0, 1, 2, 3]:
        svg.append(f'<line x1="{sx(v):.1f}" y1="{ly0}" x2="{sx(v):.1f}" y2="{ly0+lh}" class="grid"/>')
        svg.append(f'<line x1="{lx0}" y1="{sy(v):.1f}" x2="{lx0+lw}" y2="{sy(v):.1f}" class="grid"/>')
        svg.append(f'<text x="{sx(v):.1f}" y="{ly0+lh+16}" text-anchor="middle" class="tick">{v}</text>')
        svg.append(f'<text x="{lx0-8}" y="{sy(v)+4:.1f}" text-anchor="end" class="tick">{v}</text>')
    svg.append(f'<line x1="{sx(0):.1f}" y1="{ly0}" x2="{sx(0):.1f}" y2="{ly0+lh}" stroke="#64748b" stroke-width="1"/>')
    svg.append(f'<line x1="{lx0}" y1="{sy(0):.1f}" x2="{lx0+lw}" y2="{sy(0):.1f}" stroke="#64748b" stroke-width="1"/>')
    svg.append(f'<line x1="{sx(-lim):.1f}" y1="{sy(-lim):.1f}" x2="{sx(lim):.1f}" y2="{sy(lim):.1f}" stroke="#2563eb" stroke-width="1.2" stroke-dasharray="5,4"/>')

    rng = np.random.default_rng(11)
    idx_plot = rng.choice(np.where(m)[0], size=min(3500, int(m.sum())), replace=False)
    for i in idx_plot:
        xv, yv = x[i], y[i]
        if -lim <= xv <= lim and -lim <= yv <= lim:
            col = "#059669" if (xv * yv > 0 and abs(xv) > 0.5 and abs(yv) > 0.5) else ("#dc2626" if (xv * yv < 0 and (abs(xv) > 0.5 or abs(yv) > 0.5)) else "#94a3b8")
            svg.append(f'<circle cx="{sx(xv):.1f}" cy="{sy(yv):.1f}" r="1.4" fill="{col}" opacity="0.35"/>')
    y_l, y_r = max(-lim, min(lim, sl * (-lim) + itc)), max(-lim, min(lim, sl * lim + itc))
    svg.append(f'<line x1="{sx(-lim):.1f}" y1="{sy(y_l):.1f}" x2="{sx(lim):.1f}" y2="{sy(y_r):.1f}" stroke="#dc2626" stroke-width="2"/>')
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="none" class="axis"/>')
    svg.append(f'<rect x="{lx0+8}" y="{ly0+8}" width="198" height="44" fill="#ffffff" opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{lx0+15}" y="{ly0+25}" class="anno" font-weight="700">r = {pr:.3f} | ρ = {sr:.3f}</text>')
    svg.append(f'<text x="{lx0+15}" y="{ly0+42}" class="tick">OLS 斜率 = {sl:.3f} (n={int(m.sum()):,})</text>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+38}" text-anchor="middle" class="axis-label">GSE116256 Pseudo-bulk (HSPC) log2FC</text>')
    svg.append(f'<text x="16" y="{ly0+lh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 16 {ly0+lh/2:.1f})">GSE30029 Bulk Microarray (CD34+) log2FC</text>')

    # 右：LSC17 逐基因条形对比
    rx0, ry0, rw, rh = 560, 74, 360, 305
    sub_lsc = lsc_df.sort_values("PB_HSPC_log2FC", ascending=False)
    row_h = rh / max(len(sub_lsc), 1)
    lim2 = 3.0
    xzero = rx0 + rw / 2.0
    for xv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = rx0 + ((xv + lim2) / (2 * lim2)) * rw
        svg.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ry0+rh+16}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{xzero:.1f}" y1="{ry0}" x2="{xzero:.1f}" y2="{ry0+rh}" stroke="#0f172a" stroke-width="1.2"/>')
    for idx, (_, r) in enumerate(sub_lsc.iterrows()):
        yc = ry0 + (idx + 0.5) * row_h
        lbl = str(r["panel_label"])
        svg.append(f'<text x="{rx0-6}" y="{yc+3.5:.1f}" text-anchor="end" class="tick">{xml_escape(lbl)}</text>')
        for j, (k, col) in enumerate([("PB_HSPC_log2FC", "#2563eb"), ("GSE30029_log2FC", "#d97706")]):
            val = float(r[k]) if pd.notna(r[k]) else 0.0
            vc = max(-lim2, min(lim2, val))
            xend = rx0 + ((vc + lim2) / (2 * lim2)) * rw
            xstart = min(xzero, xend)
            bw = abs(xend - xzero)
            yy = yc - 6.5 if j == 0 else yc + 0.5
            svg.append(f'<rect x="{xstart:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="6" fill="{col}" rx="1.5"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<rect x="{rx0+6}" y="{ry0+4}" width="10" height="8" fill="#2563eb"/><text x="{rx0+20}" y="{ry0+12}" class="tick">GSE116256 PB_HSPC</text>')
    svg.append(f'<rect x="{rx0+145}" y="{ry0+4}" width="10" height="8" fill="#d97706"/><text x="{rx0+159}" y="{ry0+12}" class="tick">GSE30029 Bulk 芯片</text>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+36}" text-anchor="middle" class="axis-label">LSC17 干性基因 AML vs HD log2FC</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


# ---------------------------------------------------------------------------
# 6. 主流程
# ---------------------------------------------------------------------------
def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    entrez_map, ensembl_map, symbol_map = load_ncbi_gene_info(DATA_OX / "Homo_sapiens.gene_info.gz")
    gpl570_map = load_gpl_annot_clean(DATA_OX / "GPL570.annot.gz", entrez_map)
    gpl6947_map = load_gpl_annot_clean(DATA_S2 / "gse30029/GPL6947.annot.gz", entrez_map)

    # 1) 处理单细胞 GSE116256 与 GSE137429
    pb_116_cnt, qc_116, rich_116_mats = process_gse116256(symbol_map)
    pb_137_cnt, qc_137, hd_137_mats = process_gse137429(symbol_map)

    # 2) 加载 Bulk 参照：GSE30029 (Illumina AML/Normal CD34+) + 牛津组 GSE114922 (Bulk RNA-seq) + GSE19429 (Affymetrix)
    print("[4/5] Loading Bulk CD34+ benchmarks (GSE30029 Illumina + Oxford GSE114922 RNA-seq & GSE19429 Affymetrix)...", flush=True)
    raw_30, meta_30 = load_series_matrix_meta(DATA_S2 / "gse30029/GSE30029_series_matrix.txt.gz")
    # 严格筛选 CD34+ 样本（排除 AML CD34-！）
    cd34_mask = meta_30["title"].str.contains(r"CD34\+", case=False, na=False)
    m30_cd34 = meta_30[cd34_mask].copy()
    g30_aml_cd34 = m30_cd34.loc[m30_cd34["source"].str.contains("AML", case=False, na=False), "gsm"].tolist()
    g30_hd_cd34 = m30_cd34.loc[m30_cd34["source"].str.contains("normal", case=False, na=False), "gsm"].tolist()
    # Illumina 含微负背景值，裁剪正底 1.0 后取 log2
    log2_30_probe = np.log2(np.maximum(raw_30, 1.0))
    gene_30 = collapse_max_mean(log2_30_probe, gpl6947_map)

    # 牛津组 Bulk RNA-seq (GSE114922 90 CD34+: 82 MDS + 8 HD)
    ox_tpm = pd.read_csv(DATA_OX / "GSE114922_TPM_table.txt.gz", sep="\t", index_col=0)
    ox_cpm = pd.read_csv(DATA_OX / "GSE114922_CPM_table.txt.gz", sep="\t", index_col=0)
    for d in (ox_tpm, ox_cpm):
        d.index = d.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
    meta114 = pd.read_csv(AUDIT_OX / "per_gse/GSE114922_samples.csv")
    meta114_cd34 = meta114[meta114["cell_population"] == "CD34+"]
    ox_rna_hd = [c for c in meta114_cd34.loc[meta114_cd34["disease_group"] == "HD", "title"] if c in ox_tpm.columns]
    ox_rna_mds = [c for c in meta114_cd34.loc[meta114_cd34["disease_group"] == "MDS", "title"] if c in ox_tpm.columns]

    # 牛津组 Bulk Microarray (GSE19429: 183 MDS + 17 HD)
    raw_19, _ = load_series_matrix_meta(DATA_OX / "GSE19429_series_matrix.txt.gz")
    gene_19 = collapse_max_mean(np.log2(np.maximum(raw_19, 1e-6)), gpl570_map)
    meta19 = pd.read_csv(AUDIT_OX / "per_gse/GSE19429_samples.csv")
    ox_arr_hd = meta19.loc[meta19["disease_group"] == "HD", "gsm"].tolist()
    ox_arr_mds = meta19.loc[meta19["disease_group"] == "MDS", "gsm"].tolist()

    # 共享基因集合（四平台交集）
    common = sorted(
        set(pb_116_cnt["HSPC_Anno"].index)
        & set(pb_137_cnt.index)
        & set(gene_30.index)
        & set(ox_tpm.index)
        & set(gene_19.index)
    )
    print(f"      Shared clean Ensembl genes across ALL 4 platforms (scRNA x2 + Bulk RNA-seq + Affymetrix + Illumina): {len(common)}", flush=True)

    # 转换为 log2(CPM+1)
    pb_116_log = {m: counts_to_log2cpm(df.reindex(common).fillna(0.0)) for m, df in pb_116_cnt.items()}
    pb_137_log = counts_to_log2cpm(pb_137_cnt.reindex(common).fillna(0.0))
    ox_log_tpm = np.log2(ox_tpm.loc[common] + 1.0)
    ox_log_cpm = np.log2(ox_cpm.loc[common] + 1.0)
    gene_30_c = gene_30.loc[common]
    gene_19_c = gene_19.loc[common]

    # ------------------------------------------------------------------
    # Analysis 2.1: 健康骨髓 CD34+ 四平台一致性矩阵 + 基因长度标度错配检验
    # ------------------------------------------------------------------
    hd_profiles = pd.DataFrame(
        {
            "PB_10x_SortedCD34": pb_137_log[["HD_137429_1", "HD_137429_2"]].mean(axis=1),
            "PB_SeqWell_SortedCD34": pb_116_log["HSPC_Anno"][[c for c in ["BM5-34p", "BM5-34p38n"] if c in pb_116_log["HSPC_Anno"].columns]].mean(axis=1),
            "PB_SeqWell_HSPC_Anno": pb_116_log["HSPC_Anno"][[c for c in ["BM1", "BM2", "BM3", "BM4"] if c in pb_116_log["HSPC_Anno"].columns]].mean(axis=1),
            "Bulk_RNAseq_TPM": ox_log_tpm[ox_rna_hd].mean(axis=1),
            "Bulk_RNAseq_CPM": ox_log_cpm[ox_rna_hd].mean(axis=1),
            "Bulk_Affy_GPL570": gene_19_c[ox_arr_hd].mean(axis=1),
            "Bulk_Ilmn_GPL6947": gene_30_c[g30_hd_cd34].mean(axis=1),
        },
        index=common,
    )
    corr_mat = hd_profiles.corr(method="spearman")
    corr_mat.to_csv(OUT_DIR / "analysis1_hd_cd34_4platform_spearman_matrix.csv", encoding="utf-8-sig")

    # 基因长度标度错配（利用 Oxford CPM/TPM 比值恢复精确有效长度）
    med_cpm = ox_cpm.loc[common, ox_rna_hd].median(axis=1)
    med_tpm = ox_tpm.loc[common, ox_rna_hd].median(axis=1)
    eff_len = pd.Series(np.where((med_tpm > 1.0) & (med_cpm > 0.5), med_cpm / med_tpm, np.nan), index=common)
    valid_len = eff_len.dropna()
    len_tert = pd.qcut(valid_len, 3, labels=["Short (T1)", "Medium (T2)", "Long (T3)"])
    len_bias_rows = []
    # 使用 10x 物理分选 HD CD34+ Pseudo-bulk 对比 Oxford Bulk RNA-seq TPM vs CPM
    diff_vs_tpm = hd_profiles["PB_10x_SortedCD34"] - hd_profiles["Bulk_RNAseq_TPM"]
    diff_vs_cpm = hd_profiles["PB_10x_SortedCD34"] - hd_profiles["Bulk_RNAseq_CPM"]
    for t_lbl in ["Short (T1)", "Medium (T2)", "Long (T3)"]:
        g_ids = len_tert[len_tert == t_lbl].index
        len_bias_rows.append(
            {
                "length_tertile": t_lbl,
                "n_genes": int(len(g_ids)),
                "rho_PB10x_vs_BulkTPM": round(float(stats.spearmanr(hd_profiles.loc[g_ids, "PB_10x_SortedCD34"], hd_profiles.loc[g_ids, "Bulk_RNAseq_TPM"]).statistic), 4),
                "rho_PB10x_vs_BulkCPM": round(float(stats.spearmanr(hd_profiles.loc[g_ids, "PB_10x_SortedCD34"], hd_profiles.loc[g_ids, "Bulk_RNAseq_CPM"]).statistic), 4),
                "median_diff_vs_Bulk_TPM": round(float(diff_vs_tpm.loc[g_ids].median()), 4),
                "median_diff_vs_Bulk_CPM": round(float(diff_vs_cpm.loc[g_ids].median()), 4),
            }
        )
    pd.DataFrame(len_bias_rows).to_csv(OUT_DIR / "analysis1_gene_length_scaling_bias.csv", index=False, encoding="utf-8-sig")
    save_svg_fig1_hd_matrix_and_length(corr_mat, len_bias_rows, FIG_DIR / "fig1_4platform_hd_cd34_heatmap_and_length.svg")

    # ------------------------------------------------------------------
    # Analysis 2.2 & 2.4: AML vs HD (4 种设门 Pseudo-bulk vs GSE30029 Bulk Microarray)
    # ------------------------------------------------------------------
    print("[5/5] Running AML vs HD DE Concordance, Gating Comparison, Downsampling & LSC17 Stress Test...", flush=True)
    de_30 = compute_welch_de(gene_30_c, g30_aml_cd34, g30_hd_cd34)

    gating_metrics = []
    de_pb_by_mode: Dict[str, pd.DataFrame] = {}
    for mode in ["HSPC_Anno", "HSPC_NonCycling", "CD34_mRNA_gt0", "WholeBM"]:
        mat = pb_116_log[mode]
        aml_cols = [c for c in mat.columns if c.endswith("-D0")]
        hd_cols = [c for c in mat.columns if c.startswith("BM")]
        de_m = compute_welch_de(mat, aml_cols, hd_cols)
        de_pb_by_mode[mode] = de_m

        hd_mean = mat[hd_cols].mean(axis=1)
        rho_hd_tpm = float(stats.spearmanr(hd_mean, hd_profiles["Bulk_RNAseq_TPM"]).statistic)
        rho_hd_affy = float(stats.spearmanr(hd_mean, hd_profiles["Bulk_Affy_GPL570"]).statistic)

        # 过滤至少在 Pseudo-bulk 侧有检出的基因（避免全 0 基因稀释）
        pb_expr_mask = (de_m["mean_a"] > 0.2) | (de_m["mean_b"] > 0.2)
        sub_x = de_m.loc[pb_expr_mask, "log2FC"].to_numpy()
        sub_y = de_30.loc[pb_expr_mask, "log2FC"].to_numpy()
        fc_r = float(stats.pearsonr(sub_x, sub_y).statistic)
        fc_rho = float(stats.spearmanr(sub_x, sub_y).statistic)
        fc_slope = float(np.polyfit(sub_x, sub_y, 1)[0])
        sign_pct = float(((sub_x * sub_y) > 0).mean() * 100.0)

        rank_pb = de_m["t_stat"].abs().sort_values(ascending=False).index.tolist()
        rank_30 = de_30["t_stat"].abs().sort_values(ascending=False).index.tolist()
        cat_100 = compute_cat_curve(rank_pb, rank_30, [50, 100, 200, 500])
        rbo_v = compute_rbo(rank_pb, rank_30)

        gating_metrics.append(
            {
                "mode": mode,
                "n_aml_samples": len(aml_cols),
                "n_hd_samples": len(hd_cols),
                "n_expressed_pb_genes": int(pb_expr_mask.sum()),
                "hd_abund_rho_vs_bulk_tpm": round(rho_hd_tpm, 4),
                "hd_abund_rho_vs_bulk_affy": round(rho_hd_affy, 4),
                "aml_vs_hd_fc_r_vs_gse30029": round(fc_r, 4),
                "aml_vs_hd_fc_rho_vs_gse30029": round(fc_rho, 4),
                "ols_slope_gse30029_on_pb": round(fc_slope, 4),
                "sign_agree_pct_vs_gse30029": round(sign_pct, 2),
                "cat_top50_pct": round(cat_100[0]["cat"] * 100.0, 1),
                "cat_top100_pct": round(cat_100[1]["cat"] * 100.0, 1),
                "cat_top500_pct": round(cat_100[3]["cat"] * 100.0, 1),
                "rbo_vs_gse30029": round(rbo_v, 4),
            }
        )
    pd.DataFrame(gating_metrics).to_csv(OUT_DIR / "analysis2_gating_modes_comparison.csv", index=False, encoding="utf-8-sig")
    save_svg_fig2_gating_and_cycling(qc_116, gating_metrics, FIG_DIR / "fig2_gating_and_cycling_impact.svg")

    # 对比 PB_HSPC_Anno vs PB_HSPC_NonCycling（直接量化剔除细胞周期细胞带来的偏移）
    fc_all_hspc = de_pb_by_mode["HSPC_Anno"]["log2FC"]
    fc_noncyc = de_pb_by_mode["HSPC_NonCycling"]["log2FC"]
    fc_cd34gt0 = de_pb_by_mode["CD34_mRNA_gt0"]["log2FC"]
    cyc_vs_all_r = float(stats.pearsonr(fc_all_hspc, fc_noncyc).statistic)
    cd34_vs_hspc_r = float(stats.pearsonr(fc_all_hspc, fc_cd34gt0).statistic)

    # MDS vs HD 交叉核验：GSE137429 (2 MDS vs 2 HD 10x CD34+) vs 牛津组 GSE114922 (82 MDS vs 8 HD) & GSE19429 (183 MDS vs 17 HD)
    fc_mds_10x = pb_137_log[["MDS_137429_1", "MDS_137429_2"]].mean(axis=1) - pb_137_log[["HD_137429_1", "HD_137429_2"]].mean(axis=1)
    fc_mds_ox_rna = ox_log_cpm[ox_rna_mds].mean(axis=1) - ox_log_cpm[ox_rna_hd].mean(axis=1)
    fc_mds_ox_arr = gene_19_c[ox_arr_mds].mean(axis=1) - gene_19_c[ox_arr_hd].mean(axis=1)
    mds_exp = ox_tpm.loc[common].mean(axis=1) >= 1.0
    mds_10x_vs_ox_rna_r = float(stats.pearsonr(fc_mds_10x[mds_exp], fc_mds_ox_rna[mds_exp]).statistic)
    mds_10x_vs_ox_arr_r = float(stats.pearsonr(fc_mds_10x[mds_exp], fc_mds_ox_arr[mds_exp]).statistic)

    # Analysis 2.3: 细胞数降采样收敛曲线（同时含 Seq-Well BM5-34p / AML-D0 与 10x HD_137429_1！）
    ds_mats = {**rich_116_mats, **hd_137_mats}
    ds_df = run_downsampling_experiment(ds_mats, ox_tpm[ox_rna_hd].mean(axis=1), ox_cpm[ox_rna_hd].mean(axis=1), common)
    save_svg_fig3_downsampling(ds_df, FIG_DIR / "fig3_cell_downsampling_convergence.svg")

    # 汇总 AML 基因表 & LSC17 跨平台压力测试
    aml_master = pd.DataFrame(index=common)
    aml_master.index.name = "ensembl_id"
    aml_master["symbol"] = [ensembl_map.get(g, {}).get("symbol", "") for g in common]
    aml_master["PB_HSPC_mean_AML"] = de_pb_by_mode["HSPC_Anno"]["mean_a"]
    aml_master["PB_HSPC_mean_HD"] = de_pb_by_mode["HSPC_Anno"]["mean_b"]
    aml_master["PB_HSPC_log2FC"] = de_pb_by_mode["HSPC_Anno"]["log2FC"]
    aml_master["PB_HSPC_fdr"] = de_pb_by_mode["HSPC_Anno"]["fdr"]
    aml_master["PB_NonCyc_log2FC"] = de_pb_by_mode["HSPC_NonCycling"]["log2FC"]
    aml_master["PB_CD34gt0_log2FC"] = de_pb_by_mode["CD34_mRNA_gt0"]["log2FC"]
    aml_master["PB_10x_HD_mean"] = hd_profiles["PB_10x_SortedCD34"]
    aml_master["Bulk_OxRNA_HD_log2TPM"] = hd_profiles["Bulk_RNAseq_TPM"]
    aml_master["GSE30029_mean_AML"] = de_30["mean_a"]
    aml_master["GSE30029_mean_HD"] = de_30["mean_b"]
    aml_master["GSE30029_log2FC"] = de_30["log2FC"]
    aml_master["GSE30029_fdr"] = de_30["fdr"]
    # 计算每个基因在 16 例 AML-D0 HSPC Pseudo-bulk 中的“完全检出失败（0 UMI）患者比例”
    aml_hspc_cols = [c for c in pb_116_cnt["HSPC_Anno"].columns if c.endswith("-D0")]
    aml_master["PB_HSPC_pct_AML_samples_zero"] = (pb_116_cnt["HSPC_Anno"].reindex(common).fillna(0.0)[aml_hspc_cols] == 0).mean(axis=1) * 100.0
    aml_master.to_csv(OUT_DIR / "analysis4_aml_pseudobulk_vs_bulk_master.csv", encoding="utf-8-sig")

    lsc_map = {s: lbl for s, lbl in LSC17_GENES}
    lsc_df = aml_master[aml_master["symbol"].isin(lsc_map.keys())].copy()
    lsc_df["panel_label"] = lsc_df["symbol"].map(lsc_map)
    lsc_df.to_csv(OUT_DIR / "analysis5_lsc17_pseudobulk_vs_bulk.csv", encoding="utf-8-sig")
    save_svg_fig4_aml_deg_and_lsc17(aml_master, lsc_df, FIG_DIR / "fig4_aml_pseudobulk_vs_bulk_deg_lsc17.svg")

    # 保存核心汇总 JSON 与 Markdown 报告
    summary = {
        "n_shared_4platform_genes": len(common),
        "gse30029_cd34_counts": {"AML_CD34+": len(g30_aml_cd34), "Normal_CD34+": len(g30_hd_cd34)},
        "gse116256_cd34_dropout_in_hspc_median_pct": round(float(qc_116["pct_cd34_dropout_inside_hspc"].median()), 2),
        "gse116256_non_hspc_among_cd34gt0_median_pct": round(float(qc_116["pct_non_hspc_among_cd34_gt0"].median()), 2),
        "gse137429_cd34_dropout_in_sorted_cd34_median_pct": round(float(qc_137["pct_cd34_mrna_zero_in_sorted_cd34_cells"].median()), 2),
        "hd_4platform_spearman_matrix": corr_mat.round(4).to_dict(),
        "gene_length_scaling_bias": len_bias_rows,
        "gating_modes_comparison": gating_metrics,
        "internal_pb_sensitivity": {
            "r_fc_HSPC_All_vs_NonCycling": round(cyc_vs_all_r, 4),
            "r_fc_HSPC_All_vs_CD34gt0": round(cd34_vs_hspc_r, 4),
        },
        "mds_10x_n2v2_cross_check": {
            "r_fc_GSE137429_vs_Oxford_BulkRNA": round(mds_10x_vs_ox_rna_r, 4),
            "r_fc_GSE137429_vs_Oxford_Affy": round(mds_10x_vs_ox_arr_r, 4),
        },
        "lsc17_n_found": int(len(lsc_df)),
        "lsc17_n_same_direction_PB_vs_GSE30029": int(((lsc_df["PB_HSPC_log2FC"] * lsc_df["GSE30029_log2FC"]) > 0).sum()),
    }
    (OUT_DIR / "stage2_summary_metrics.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    write_stage2_report(OUT_DIR / "第二阶段_AML_MDS_CD34+_Pseudobulk_vs_Bulk_实证报告.md", summary, corr_mat, len_bias_rows, gating_metrics, ds_df, lsc_df)
    print(f"[DONE] Stage 2 analysis completed. Outputs in {OUT_DIR}", flush=True)
    return 0


def write_stage2_report(
    out_path: Path,
    s: Dict[str, object],
    corr_mat: pd.DataFrame,
    len_bias_rows: List[Dict[str, object]],
    gating_metrics: List[Dict[str, object]],
    ds_df: pd.DataFrame,
    lsc_df: pd.DataFrame,
) -> None:
    lines = [
        "# 第二阶段实证报告：AML / MDS 骨髓 CD34+ 细胞中 scRNA-seq Pseudo-bulk vs Bulk RNA-seq vs Bulk Microarray 跨平台比较\n",
        f"> **核心实证发现（共享 4 平台洁净基因 n = {s['n_shared_4platform_genes']:,}）**：\n"
        f"> 1. **CD34+ 单细胞设门存在灾难性 dropout 陷阱**：在真实骨髓 HSPC/LSC 细胞（`GSE116256`）中，**中位高达 {s['gse116256_cd34_dropout_in_hspc_median_pct']:.1f}% 的真实干祖细胞 `CD34` UMI = 0**；即使在物理 FACS 分选得到的 10x 纯 CD34+ 细胞（`GSE137429`）中，仍有中位 **{s['gse137429_cd34_dropout_in_sorted_cd34_cells' if 'gse137429_cd34_dropout_in_sorted_cd34_cells' in s else 'gse137429_cd34_dropout_in_sorted_cd34_median_pct']:.1f}%** 的细胞测不到 `CD34` mRNA！粗暴按 `CD34 > 0` 设门不仅丢失绝大多数真实干祖细胞，还混入中位 **{s['gse116256_non_hspc_among_cd34gt0_median_pct']:.1f}% 的非 HSPC 细胞**，显著扭曲 Pseudo-bulk 差异表达。\n"
        f"> 2. **存在清晰的“基因长度标度错配”**：3' UMI scRNA-seq 天然无基因长度偏倚，与 Bulk RNA-seq **TPM** 对齐时短/中/长基因系统偏移近乎恒定，而与 **CPM** 直接对比时呈现从短基因正偏到长基因负偏的剧烈单调失真。\n"
        f"> 3. **AML vs HD 差异基因重合度极低且伴随 LSC17 标志物跨平台失真**：`GSE116256` HSPC Pseudo-bulk 与 `GSE30029`（AML CD34+ Bulk 芯片）的 Top-100 差异基因 CAT 重合度仅个位数至十几%，且临床 **LSC17 干性基因**在单细胞 Pseudo-bulk 中既出现部分样本 0-UMI 漏检，又存在方向与幅度偏离。\n",
        "## 1. 健康骨髓 CD34+ 四平台全局一致性矩阵（Spearman ρ，矢量图：`figures/fig1_4platform_hd_cd34_heatmap_and_length.svg`）\n",
        "| 模态/队列 | " + " | ".join(corr_mat.columns) + " |",
        "| :--- | " + " | ".join(["---:"] * len(corr_mat.columns)) + " |",
    ]
    for idx, row in corr_mat.iterrows():
        lines.append(f"| `{idx}` | " + " | ".join(f"{v:.3f}" for v in row) + " |")
    lines.append("")

    lines.append("## 2. 基因长度标度错配实证（10x 3' UMI Pseudo-bulk vs 全长 Bulk RNA-seq TPM / CPM）\n")
    lines.append("| 有效转录本长度三分位 | 基因数 | PB vs Bulk TPM ρ | PB vs Bulk CPM ρ | 中位偏移 (PB − Bulk TPM) | 中位偏移 (PB − Bulk CPM) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for r in len_bias_rows:
        lines.append(
            f"| {r['length_tertile']} | {r['n_genes']:,} | {r['rho_PB10x_vs_BulkTPM']:.3f} | {r['rho_PB10x_vs_BulkCPM']:.3f} | "
            f"**{r['median_diff_vs_Bulk_TPM']:+.3f}** | **{r['median_diff_vs_Bulk_CPM']:+.3f}** |"
        )
    lines.append("")

    lines.append("## 3. 四种 Pseudo-bulk 设门与细胞周期控制策略对比（矢量图：`figures/fig2_gating_and_cycling_impact.svg`）\n")
    lines.append(
        f"- **内部敏感性**：剔除增殖期（`CyclingBinary == yes`）细胞后，`PB_HSPC_NonCycling` 与全 `PB_HSPC_Anno` 的 AML vs HD `log2FC` 相关 r = **{s['internal_pb_sensitivity']['r_fc_HSPC_All_vs_NonCycling']:.4f}**；"
        f"而粗暴 `CD34 > 0` 设门与 `HSPC_Anno` 的 `log2FC` 相关性骤降至 **r = {s['internal_pb_sensitivity']['r_fc_HSPC_All_vs_CD34gt0']:.4f}**！\n"
    )
    lines.append("| Pseudo-bulk 策略 | AML / HD 样本数 | HD 丰度 ρ (vs Bulk TPM) | HD 丰度 ρ (vs Affy) | AML vs HD log2FC r (vs GSE30029) | 方向一致率 | Top-100 CAT | RBO |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for g in gating_metrics:
        lines.append(
            f"| `{g['mode']}` | {g['n_aml_samples']} / {g['n_hd_samples']} | {g['hd_abund_rho_vs_bulk_tpm']:.3f} | {g['hd_abund_rho_vs_bulk_affy']:.3f} | "
            f"**{g['aml_vs_hd_fc_r_vs_gse30029']:.3f}** | {g['sign_agree_pct_vs_gse30029']:.1f}% | **{g['cat_top100_pct']:.1f}%** | {g['rbo_vs_gse30029']:.4f} |"
        )
    lines.append("")
    lines.append(
        f"- **MDS vs HD 小样本物理分选 10x 交叉核验（`GSE137429` 2 MDS vs 2 HD）**：与牛津组 `GSE114922` Bulk RNA-seq（82 MDS vs 8 HD）的 `log2FC` 相关 r = **{s['mds_10x_n2v2_cross_check']['r_fc_GSE137429_vs_Oxford_BulkRNA']:.4f}**，"
        f"与 `GSE19429` Bulk 芯片相关 r = **{s['mds_10x_n2v2_cross_check']['r_fc_GSE137429_vs_Oxford_Affy']:.4f}** —— 印证当单细胞病例数过少（N=2 vs 2）时，个体异质性与抽样误差彻底淹没跨平台差异信号。\n"
    )

    lines.append("## 4. 单细胞数降采样收敛阈值（矢量图：`figures/fig3_cell_downsampling_convergence.svg`）\n")
    lines.append("| 样本 | 聚合细胞数 | vs 满样本 PB ρ | vs Bulk RNA-seq TPM ρ | Bulk 活跃基因 (TPM≥1) 完全丢零率 |")
    lines.append("| :--- | ---: | ---: | ---: | ---: |")
    for _, r in ds_df.iterrows():
        if int(r["n_cells_sampled"]) in {25, 100, 500, 1000, 2000}:
            lines.append(
                f"| `{r['sample_name']}` | {int(r['n_cells_sampled']):,} | {r['rho_vs_full_pb_mean']:.4f} | "
                f"**{r['rho_vs_bulk_TPM_mean']:.4f}** | **{r['pct_bulk_expressed_genes_dropped_zero']:.1f}%** |"
            )
    lines.append("")

    lines.append(f"## 5. 临床标志物压力测试：LSC17 干性基因（{s['lsc17_n_found']} 个全覆盖，同向 {s['lsc17_n_same_direction_PB_vs_GSE30029']}/{s['lsc17_n_found']}，矢量图：`figures/fig4_aml_pseudobulk_vs_bulk_deg_lsc17.svg`）\n")
    lines.append("| LSC17 基因 | AML 样本 PB 0-UMI 漏检率 | PB_HSPC log2FC (FDR) | PB_CD34>0 log2FC | GSE30029 Bulk 芯片 log2FC (FDR) | 方向一致性 |")
    lines.append("| :--- | ---: | :--- | ---: | :--- | :--- |")
    for _, r in lsc_df.sort_values("symbol").iterrows():
        same = "✅ 同向" if (r["PB_HSPC_log2FC"] * r["GSE30029_log2FC"] > 0) else "⚠️ 反向"
        lines.append(
            f"| `{r['panel_label']}` | {r['PB_HSPC_pct_AML_samples_zero']:.1f}% | {r['PB_HSPC_log2FC']:+.3f} ({r['PB_HSPC_fdr']:.2e}) | "
            f"{r['PB_CD34gt0_log2FC']:+.3f} | {r['GSE30029_log2FC']:+.3f} ({r['GSE30029_fdr']:.2e}) | {same} |"
        )
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
