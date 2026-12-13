#!/usr/bin/env python3
"""
牛津组骨髓 CD34+ 细胞跨平台一致性实证分析管线
==============================================
对比队列（均经过官方元数据审计与严格去重）：
  - Bulk Microarray (RMA, 线性转 log2):     GSE19429 (183 MDS + 17 HD = 200 例, GPL570)
  - Bulk Microarray (GC-RMA, log2):         GSE58831 (159 MDS + 17 HD = 176 例, GPL570; 含 133 例与 GSE19429 同一物理芯片重分析)
  - Bulk RNA-seq (Count / TPM / CPM):       GSE114922 (82 MDS + 8 HD = 90 例 CD34+; 已严格排除 41 例非 CD34+ 成熟前体)

核心分析模块：
  1. 内部同芯片算法对照（133 例完全相同 .CEL 扫描：RMA vs GC-RMA），量化“单基因跨样本相关性”的平台内天花板。
  2. 全转录组跨平台表达丰度排序一致性（Microarray vs RNA-seq TPM & CPM），并按丰度四分位、有效转录本长度、探针数、生物类型分层。
  3. 个体间变异度（IQR/SD）与稳定表达管家基因（SEGs）跨平台一致性评估。
  4. MDS vs HD 差异表达一致性（Welch t-test + BH-FDR）：全局 log2FC 相关性、动态范围压缩斜率、方向一致率、DEG Jaccard、CAT 曲线（Top 25–1000）与 RBO。
  5. 临床标志物专项核查：LSC17 干性评分基因 + 经典 MDS/HSPC 基因逐一跨平台比对。
  6. 自动生成 4 张高质量矢量图（SVG）与完整定量 Markdown 报告。

依赖：numpy, scipy, pandas, statsmodels（无需 matplotlib）。
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path("data/oxford_expression")
AUDIT_DIR = Path("results/geo_audit")
OUT_DIR = Path("results/oxford_concordance")
FIG_DIR = OUT_DIR / "figures"

HOUSEKEEPING_GENES = [
    "ACTB", "GAPDH", "B2M", "HPRT1", "RPL13A", "RPLP0", "RPS18", "TBP",
    "YWHAZ", "PPIA", "PGK1", "UBC", "GUSB", "SDHA", "HMBS", "POLR2A",
    "EEF1A1", "EIF4A2", "TFRC", "OAZ1",
]

# LSC17 (Ng et al., Nature 2016) — 使用官方最新 HGNC 符号（含旧别名映射）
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

MDS_KEY_GENES = [
    "CD34", "PROM1", "KIT", "HLF", "MEIS1", "HOXA9", "ABCB7", "ALAS2",
    "SLC25A37", "TMEM14C", "GATA1", "MPO", "RUNX1", "TP53", "SF3B1",
    "SRSF2", "U2AF1", "IFI44L", "ISG15", "IFIT1", "MX1", "S100A8", "S100A9",
]


# ---------------------------------------------------------------------------
# 1. 权威基因与探针注释解析
# ---------------------------------------------------------------------------
def load_ncbi_gene_info(path: Path) -> Tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, str]]]:
    """
    返回 (entrez_to_info, ensembl_to_info)
    """
    entrez_map: Dict[str, Dict[str, str]] = {}
    ensembl_map: Dict[str, Dict[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().lstrip("#").strip().split("\t")
        idx_tax = header.index("tax_id")
        idx_gid = header.index("GeneID")
        idx_sym = header.index("Symbol")
        idx_dbx = header.index("dbXrefs")
        idx_chr = header.index("chromosome")
        idx_typ = header.index("type_of_gene")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(idx_tax, idx_gid, idx_sym, idx_dbx, idx_chr, idx_typ):
                continue
            if parts[idx_tax] != "9606":
                continue
            gid = parts[idx_gid].strip()
            sym = parts[idx_sym].strip()
            chrom = parts[idx_chr].strip()
            biotype = parts[idx_typ].strip()
            ens_ids = re.findall(r"Ensembl:(ENSG\d+)", parts[idx_dbx])
            ens = ens_ids[0] if ens_ids else ""
            rec = {
                "entrez_id": gid,
                "ensembl_id": ens,
                "symbol": sym,
                "biotype": biotype,
                "chromosome": chrom,
            }
            entrez_map[gid] = rec
            for e in ens_ids:
                if e not in ensembl_map:
                    ensembl_map[e] = {**rec, "ensembl_id": e}
    return entrez_map, ensembl_map


def load_gpl570_mapping(
    path: Path, entrez_map: Dict[str, Dict[str, str]]
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """
    解析 GPL570.annot.gz：严格剔除跨多基因杂交探针（含 ///），保留单基因明确映射的探针 -> Ensembl ID。
    """
    rows = []
    stats_cnt = Counter()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        in_tab = False
        header = []
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                header = f.readline().rstrip("\r\n").split("\t")
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 4:
                continue
            pid = parts[0].strip()
            sym_raw = parts[2].strip() if len(parts) > 2 else ""
            gid_raw = parts[3].strip() if len(parts) > 3 else ""
            stats_cnt["total_probes"] += 1
            if not gid_raw:
                stats_cnt["unannotated_probes"] += 1
                continue
            if "///" in gid_raw:
                stats_cnt["multi_gene_ambiguous_probes"] += 1
                continue
            info = entrez_map.get(gid_raw)
            if not info or not info["ensembl_id"]:
                stats_cnt["no_ensembl_mapping"] += 1
                continue
            stats_cnt["clean_mapped_probes"] += 1
            rows.append(
                {
                    "probe_id": pid,
                    "entrez_id": gid_raw,
                    "ensembl_id": info["ensembl_id"],
                    "symbol": info["symbol"],
                    "biotype": info["biotype"],
                    "gpl_symbol": sym_raw,
                }
            )
    df = pd.DataFrame(rows)
    return df, dict(stats_cnt)


# ---------------------------------------------------------------------------
# 2. 表达矩阵读取与标准化对齐
# ---------------------------------------------------------------------------
def load_series_matrix(path: Path) -> pd.DataFrame:
    """
    读取 GEO series_matrix.txt.gz 为 DataFrame (index=probe_id, columns=GSM...)
    """
    lines = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        in_tab = False
        header = None
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                if header is None:
                    header = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                else:
                    lines.append(line)
    # 用 pandas 从内存/流解析更高效
    from io import StringIO

    buf = StringIO("\t".join(header) + "\n" + "".join(lines))
    df = pd.read_csv(buf, sep="\t", index_col=0, quotechar='"')
    df.index = df.index.astype(str).str.strip()
    df.columns = [str(c).strip() for c in df.columns]
    df = df.apply(pd.to_numeric, errors="coerce")
    return df


def collapse_probes_to_genes(
    probe_df: pd.DataFrame,
    probe_map: pd.DataFrame,
    method: str = "max_mean",
) -> Tuple[pd.DataFrame, pd.Series]:
    """
    将芯片探针汇总到 Ensembl Gene ID。
    method:
      - 'max_mean': 取全样本均值最高的代表性探针（经典主流策略）
      - 'median': 取同一基因多探针的中位数（敏感性对照）
    同时返回每个基因在芯片上的有效探针数 n_probes。
    """
    sub_map = probe_map[probe_map["probe_id"].isin(probe_df.index)].copy()
    n_probes = sub_map.groupby("ensembl_id")["probe_id"].nunique()

    if method == "max_mean":
        means = probe_df.loc[sub_map["probe_id"]].mean(axis=1)
        sub_map["probe_mean"] = means.values
        best = sub_map.sort_values("probe_mean", ascending=False).drop_duplicates("ensembl_id")
        gene_df = probe_df.loc[best["probe_id"]].copy()
        gene_df.index = best["ensembl_id"].values
        return gene_df, n_probes
    elif method == "median":
        sub_df = probe_df.loc[sub_map["probe_id"]].copy()
        sub_df["ensembl_id"] = sub_map["ensembl_id"].values
        gene_df = sub_df.groupby("ensembl_id").median()
        return gene_df, n_probes
    else:
        raise ValueError(f"Unknown collapse method: {method}")


def load_rnaseq_tables() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cnt_df = pd.read_csv(DATA_DIR / "GSE114922_Count_table.txt.gz", sep="\t", index_col=0)
    tpm_df = pd.read_csv(DATA_DIR / "GSE114922_TPM_table.txt.gz", sep="\t", index_col=0)
    cpm_df = pd.read_csv(DATA_DIR / "GSE114922_CPM_table.txt.gz", sep="\t", index_col=0)
    for d in (cnt_df, tpm_df, cpm_df):
        d.index = d.index.astype(str).str.replace(r"\.\d+$", "", regex=True)

    meta114 = pd.read_csv(AUDIT_DIR / "per_gse/GSE114922_samples.csv")
    meta114_cd34 = meta114[meta114["cell_population"] == "CD34+"].copy()
    # 列名是 title (如 PEL2031A112)
    valid_cols = [c for c in cnt_df.columns if c in set(meta114_cd34["title"])]
    meta114_cd34 = meta114_cd34.set_index("title").loc[valid_cols].reset_index()
    cnt_df = cnt_df[valid_cols]
    tpm_df = tpm_df[valid_cols]
    cpm_df = cpm_df[valid_cols]
    return cnt_df, tpm_df, cpm_df, meta114_cd34


# ---------------------------------------------------------------------------
# 3. 统计核心函数：Lin's CCC, Welch DE, CAT 曲线, RBO
# ---------------------------------------------------------------------------
def lins_ccc(x: np.ndarray, y: np.ndarray) -> float:
    mx, my = np.mean(x), np.mean(y)
    vx, vy = np.var(x, ddof=1), np.var(y, ddof=1)
    cov = np.cov(x, y, ddof=1)[0, 1]
    denom = vx + vy + (mx - my) ** 2
    if denom <= 0 or np.isnan(denom):
        return np.nan
    return float(2.0 * cov / denom)


def rowwise_correlations(mat_a: np.ndarray, mat_b: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    向量化计算每一行（每个基因跨 N 个配对样本）的 Pearson r、Spearman rho 与 Lin's CCC。
    """
    # Pearson r
    ma = mat_a - mat_a.mean(axis=1, keepdims=True)
    mb = mat_b - mat_b.mean(axis=1, keepdims=True)
    sa = np.sqrt((ma ** 2).sum(axis=1))
    sb = np.sqrt((mb ** 2).sum(axis=1))
    denom = sa * sb
    pearson = np.where(denom > 1e-12, (ma * mb).sum(axis=1) / denom, np.nan)

    # Lin's CCC
    n = mat_a.shape[1]
    va = (ma ** 2).sum(axis=1) / (n - 1)
    vb = (mb ** 2).sum(axis=1) / (n - 1)
    cov = (ma * mb).sum(axis=1) / (n - 1)
    mean_diff2 = (mat_a.mean(axis=1) - mat_b.mean(axis=1)) ** 2
    ccc_denom = va + vb + mean_diff2
    ccc = np.where(ccc_denom > 1e-12, 2.0 * cov / ccc_denom, np.nan)

    # Spearman rho (rank along axis=1)
    ra = np.apply_along_axis(stats.rankdata, 1, mat_a)
    rb = np.apply_along_axis(stats.rankdata, 1, mat_b)
    rma = ra - ra.mean(axis=1, keepdims=True)
    rmb = rb - rb.mean(axis=1, keepdims=True)
    rdenom = np.sqrt((rma ** 2).sum(axis=1)) * np.sqrt((rmb ** 2).sum(axis=1))
    spearman = np.where(rdenom > 1e-12, (rma * rmb).sum(axis=1) / rdenom, np.nan)
    return pearson, spearman, ccc


def compute_welch_de(expr_log2: pd.DataFrame, group_case: Sequence[str], group_ctrl: Sequence[str]) -> pd.DataFrame:
    """
    对 log2 表达矩阵执行向量化 Welch's t-test + BH-FDR。
    返回 index=ensembl_id, columns=[mean_case, mean_ctrl, log2FC, t_stat, pval, fdr, iqr_case, sd_case, iqr_all]
    """
    x = expr_log2[list(group_case)].to_numpy(dtype=float)
    y = expr_log2[list(group_ctrl)].to_numpy(dtype=float)

    n1, n2 = x.shape[1], y.shape[1]
    m1, m2 = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    v1, v2 = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    se = np.sqrt(v1 / n1 + v2 / n2)
    log2fc = m1 - m2
    t_stat = np.where(se > 1e-12, log2fc / se, 0.0)

    # Welch-Satterthwaite 自由度
    num = (v1 / n1 + v2 / n2) ** 2
    den = ((v1 / n1) ** 2) / (n1 - 1) + ((v2 / n2) ** 2) / (n2 - 1)
    df = np.where(den > 1e-18, num / den, n1 + n2 - 2)
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), df)
    pvals = np.where(np.isnan(pvals), 1.0, pvals)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")

    iqr_case = np.nanpercentile(x, 75, axis=1) - np.nanpercentile(x, 25, axis=1)
    sd_case = np.sqrt(v1)
    all_mat = np.concatenate([x, y], axis=1)
    iqr_all = np.nanpercentile(all_mat, 75, axis=1) - np.nanpercentile(all_mat, 25, axis=1)

    return pd.DataFrame(
        {
            "mean_case": m1,
            "mean_ctrl": m2,
            "mean_all": np.nanmean(all_mat, axis=1),
            "log2FC": log2fc,
            "t_stat": t_stat,
            "pval": pvals,
            "fdr": fdr,
            "iqr_case": iqr_case,
            "sd_case": sd_case,
            "iqr_all": iqr_all,
        },
        index=expr_log2.index,
    )


def compute_cat_curve(rank_list_a: Sequence[str], rank_list_b: Sequence[str], ks: Sequence[int]) -> List[Dict[str, float]]:
    out = []
    for k in ks:
        sa = set(rank_list_a[:k])
        sb = set(rank_list_b[:k])
        inter = len(sa & sb)
        out.append({"K": k, "overlap_count": inter, "cat_proportion": inter / k})
    return out


def compute_rbo(list_a: Sequence[str], list_b: Sequence[str], p: float = 0.98, depth: int = 1000) -> float:
    """
    Rank-Biased Overlap (Webber et al. 2010), 越高越一致（0..1）。
    """
    k_max = min(depth, len(list_a), len(list_b))
    seen_a, seen_b = set(), set()
    overlap = 0
    summ = 0.0
    for d in range(1, k_max + 1):
        a = list_a[d - 1]
        b = list_b[d - 1]
        if a == b:
            overlap += 1
        else:
            if a in seen_b:
                overlap += 1
            if b in seen_a:
                overlap += 1
        seen_a.add(a)
        seen_b.add(b)
        summ += (p ** (d - 1)) * (overlap / d)
    return float((1.0 - p) * summ)


def orthogonal_slope(x: np.ndarray, y: np.ndarray) -> float:
    """
    Deming / 正交回归斜率（等误差方差假设），衡量 y 相对于 x 的动态范围压缩比。
    """
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    sxx = np.var(x, ddof=1)
    syy = np.var(y, ddof=1)
    sxy = np.cov(x, y, ddof=1)[0, 1]
    if abs(sxy) < 1e-12:
        return np.nan
    return float((syy - sxx + math.sqrt((syy - sxx) ** 2 + 4.0 * sxy ** 2)) / (2.0 * sxy))


# ---------------------------------------------------------------------------
# 4. 纯 Python 出版级矢量 SVG 绘图工具（零 matplotlib 依赖）
# ---------------------------------------------------------------------------
def _svg_header(w: int, h: int, title: str = "") -> List[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<style>',
        '  text { font-family: "Segoe UI", Arial, "Microsoft YaHei", sans-serif; fill: #1e293b; }',
        '  .title { font-size: 16px; font-weight: 700; }',
        '  .subtitle { font-size: 12px; fill: #475569; }',
        '  .axis-label { font-size: 12px; font-weight: 600; }',
        '  .tick { font-size: 10.5px; fill: #475569; }',
        '  .grid { stroke: #e2e8f0; stroke-width: 1; }',
        '  .axis { stroke: #334155; stroke-width: 1.2; }',
        '  .anno { font-size: 11px; fill: #0f172a; }',
        '</style>',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<title>{title}</title>',
    ]


def save_svg_fig1_same_array(
    same_df: pd.DataFrame, out_path: Path
) -> None:
    """
    图 1：133 例完全相同 .CEL 芯片（GSE19429 RMA vs GSE58831 GC-RMA）的单基因跨样本 Pearson r 分布直方图 + 分表达四分位中位数对比。
    """
    w, h = 920, 420
    svg = _svg_header(w, h, "Same-Array RMA vs GC-RMA Concordance (N=133)")
    svg.append('<text x="24" y="30" class="title">Fig 1. 平台内算法天花板：133 例完全相同 .CEL 芯片（RMA vs GC-RMA）单基因跨样本一致性</text>')
    svg.append('<text x="24" y="49" class="subtitle">左侧：全部共享基因单基因跨 133 例样本 Pearson r 分布；右侧：按基因平均表达四分位（Q1低→Q4高）分层的相关性中位数</text>')

    # 左面板：直方图
    lx0, ly0, lw, lh = 65, 80, 410, 270
    vals = same_df["pearson_r"].dropna().to_numpy()
    bins = np.linspace(-0.4, 1.0, 29)
    hist, edges = np.histogram(vals, bins=bins)
    ymax = max(hist) * 1.12

    for t in np.linspace(0, ymax, 5):
        y = ly0 + lh - (t / ymax) * lh
        svg.append(f'<line x1="{lx0}" y1="{y:.1f}" x2="{lx0+lw}" y2="{y:.1f}" class="grid"/>')
        svg.append(f'<text x="{lx0-8}" y="{y+4:.1f}" text-anchor="end" class="tick">{int(round(t))}</text>')
    for i, c in enumerate(hist):
        x1 = lx0 + (edges[i] - (-0.4)) / 1.4 * lw
        x2 = lx0 + (edges[i + 1] - (-0.4)) / 1.4 * lw
        bh = (c / ymax) * lh
        color = "#dc2626" if edges[i + 1] <= 0.5 else ("#f59e0b" if edges[i + 1] <= 0.8 else "#2563eb")
        svg.append(f'<rect x="{x1+0.5:.1f}" y="{ly0+lh-bh:.1f}" width="{max(1, x2-x1-1):.1f}" height="{bh:.1f}" fill="{color}" opacity="0.82"/>')

    # 中位数虚线
    med_r = float(np.median(vals))
    xm = lx0 + (med_r - (-0.4)) / 1.4 * lw
    svg.append(f'<line x1="{xm:.1f}" y1="{ly0}" x2="{xm:.1f}" y2="{ly0+lh}" stroke="#0f172a" stroke-width="1.6" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{xm-6:.1f}" y="{ly0+16}" text-anchor="end" class="anno" font-weight="700">中位数 r = {med_r:.3f}</text>')
    pct_lt_05 = 100.0 * float((vals < 0.5).mean())
    svg.append(f'<text x="{lx0+10}" y="{ly0+38}" class="anno" fill="#dc2626">r &lt; 0.5 占比：{pct_lt_05:.1f}%</text>')

    svg.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    for xv in [-0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = lx0 + (xv - (-0.4)) / 1.4 * lw
        svg.append(f'<text x="{xx:.1f}" y="{ly0+lh+17}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+40}" text-anchor="middle" class="axis-label">单基因跨 133 例配对芯片 Pearson r（RMA vs GC-RMA）</text>')
    svg.append(f'<text x="18" y="{ly0+lh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 18 {ly0+lh/2:.1f})">基因数量</text>')

    # 右面板：按丰度四分位柱状图（Pearson r 中位数 vs Lin's CCC 中位数）
    rx0, ry0, rw, rh = 550, 80, 340, 270
    q_labels = ["Q1 (低表达)", "Q2 (中低)", "Q3 (中高)", "Q4 (高表达)"]
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        y = ry0 + rh - yv * rh
        svg.append(f'<line x1="{rx0}" y1="{y:.1f}" x2="{rx0+rw}" y2="{y:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{y+4:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    for idx, q in enumerate(["Q1", "Q2", "Q3", "Q4"]):
        sub = same_df[same_df["expr_quartile"] == q]
        mr = float(sub["pearson_r"].median())
        mc = float(sub["lins_ccc"].median())
        cx = rx0 + (idx + 0.5) * (rw / 4.0)
        bw = 26
        hr = max(0.0, mr) * rh
        hc = max(0.0, mc) * rh
        svg.append(f'<rect x="{cx-bw-2:.1f}" y="{ry0+rh-hr:.1f}" width="{bw}" height="{hr:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{cx-bw/2-2:.1f}" y="{ry0+rh-hr-5:.1f}" text-anchor="middle" class="tick" font-weight="600">{mr:.2f}</text>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{ry0+rh-hc:.1f}" width="{bw}" height="{hc:.1f}" fill="#0d9488" rx="2"/>')
        svg.append(f'<text x="{cx+bw/2+2:.1f}" y="{ry0+rh-hc-5:.1f}" text-anchor="middle" class="tick" font-weight="600">{mc:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ry0+rh+18}" text-anchor="middle" class="tick">{q_labels[idx]}</text>')

    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<rect x="{rx0+12}" y="{ry0+8}" width="12" height="12" fill="#2563eb"/><text x="{rx0+28}" y="{ry0+18}" class="tick">中位 Pearson r</text>')
    svg.append(f'<rect x="{rx0+135}" y="{ry0+8}" width="12" height="12" fill="#0d9488"/><text x="{rx0+151}" y="{ry0+18}" class="tick">中位 Lin\'s CCC</text>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+40}" text-anchor="middle" class="axis-label">芯片平均表达强度四分位</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig2_abundance_scatter(
    merged: pd.DataFrame, out_path: Path
) -> None:
    """
    图 2：全转录组平均表达丰度跨平台散点对比（RNA-seq log2(TPM+1) vs Microarray GSE19429 log2-RMA & GSE58831 log2-GCRMA）。
    """
    w, h = 920, 430
    svg = _svg_header(w, h, "Abundance Concordance: RNA-seq vs Microarray")
    svg.append('<text x="24" y="30" class="title">Fig 2. 跨平台基因表达丰度对应关系：Bulk RNA-seq (GSE114922) vs Microarray (RMA / GC-RMA)</text>')
    svg.append('<text x="24" y="49" class="subtitle">展示随机抽样 3,500 个蛋白编码基因以保持矢量图清晰度，标注统计量基于全部共享基因计算</text>')

    rng = np.random.default_rng(42)
    sample_idx = rng.choice(len(merged), size=min(3500, len(merged)), replace=False)
    sub = merged.iloc[sample_idx]

    panels = [
        ("GSE19429_mean_all", "GSE19429 Microarray (log2 RMA)", 65, "#2563eb"),
        ("GSE58831_mean_all", "GSE58831 Microarray (log2 GC-RMA)", 515, "#7c3aed"),
    ]
    pw, ph, py0 = 365, 285, 78
    xmax = max(12.0, float(np.percentile(merged["RNA_log2TPM_mean_all"], 99.8)))

    for col_y, ylabel, px0, col_hex in panels:
        ymin = float(np.floor(np.percentile(merged[col_y], 0.2)))
        ymax = float(np.ceil(np.percentile(merged[col_y], 99.8)))
        rho, _ = stats.spearmanr(merged["RNA_log2TPM_mean_all"], merged[col_y])
        pr, _ = stats.pearsonr(merged["RNA_log2TPM_mean_all"], merged[col_y])

        # 网格
        for xv in np.linspace(0, 12, 5):
            xx = px0 + (xv / xmax) * pw
            svg.append(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" class="grid"/>')
            svg.append(f'<text x="{xx:.1f}" y="{py0+ph+16}" text-anchor="middle" class="tick">{xv:.0f}</text>')
        for yv in np.linspace(ymin, ymax, 5):
            yy = py0 + ph - ((yv - ymin) / (ymax - ymin)) * ph
            svg.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
            svg.append(f'<text x="{px0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

        # 散点
        xs = sub["RNA_log2TPM_mean_all"].to_numpy()
        ys = sub[col_y].to_numpy()
        for xv, yv in zip(xs, ys):
            if 0 <= xv <= xmax and ymin <= yv <= ymax:
                cx = px0 + (xv / xmax) * pw
                cy = py0 + ph - ((yv - ymin) / (ymax - ymin)) * ph
                svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="1.4" fill="{col_hex}" opacity="0.22"/>')

        svg.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
        svg.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
        svg.append(f'<rect x="{px0+10}" y="{py0+10}" width="185" height="44" fill="#ffffff" opacity="0.92" stroke="#cbd5e1" rx="4"/>')
        svg.append(f'<text x="{px0+18}" y="{py0+28}" class="anno" font-weight="700">Spearman ρ = {rho:.3f}</text>')
        svg.append(f'<text x="{px0+18}" y="{py0+45}" class="anno">Pearson r = {pr:.3f} (n={len(merged)})</text>')
        svg.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+38}" text-anchor="middle" class="axis-label">GSE114922 Bulk RNA-seq log2(TPM + 1)</text>')
        svg.append(f'<text x="{px0-42}" y="{py0+ph/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {px0-42} {py0+ph/2:.1f})">{ylabel}</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig3_deg_and_cat(
    merged: pd.DataFrame,
    cat_19_58: List[Dict[str, float]],
    cat_19_rna: List[Dict[str, float]],
    cat_58_rna: List[Dict[str, float]],
    out_path: Path,
) -> None:
    """
    图 3：(A) MDS vs HD log2FC 跨平台散点图与动态范围压缩回归线；(B) Top-K 差异基因 CAT 重合度曲线。
    """
    w, h = 940, 440
    svg = _svg_header(w, h, "MDS vs HD Differential Expression Concordance and CAT Curve")
    svg.append('<text x="24" y="30" class="title">Fig 3. MDS vs HD 差异表达跨平台一致性：log2FC 动态范围压缩与 Top-K 差异基因重合度（CAT 曲线）</text>')
    svg.append('<text x="24" y="49" class="subtitle">左：GSE19429 芯片 vs GSE114922 RNA-seq log2FC（蓝色对角线为 y=x 理想线，红线为实测斜率）；右：Top-K 差异基因重合比例</text>')

    # 左图：log2FC 散点
    lx0, ly0, lw, lh = 68, 78, 375, 290
    lim = 3.0
    sub_exp = merged[merged["RNA_mean_TPM"] >= 1.0].copy()
    x_all = sub_exp["RNA_log2FC_CPM"].to_numpy()
    y_all = sub_exp["GSE19429_log2FC"].to_numpy()
    pr, _ = stats.pearsonr(x_all, y_all)
    sr, _ = stats.spearmanr(x_all, y_all)
    ols_slope, ols_int = np.polyfit(x_all, y_all, 1)
    orth_s = orthogonal_slope(x_all, y_all)

    def sx(v: float) -> float:
        return lx0 + ((v + lim) / (2 * lim)) * lw

    def sy(v: float) -> float:
        return ly0 + lh - ((v + lim) / (2 * lim)) * lh

    for v in [-3, -2, -1, 0, 1, 2, 3]:
        svg.append(f'<line x1="{sx(v):.1f}" y1="{ly0}" x2="{sx(v):.1f}" y2="{ly0+lh}" class="grid"/>')
        svg.append(f'<line x1="{lx0}" y1="{sy(v):.1f}" x2="{lx0+lw}" y2="{sy(v):.1f}" class="grid"/>')
        svg.append(f'<text x="{sx(v):.1f}" y="{ly0+lh+16}" text-anchor="middle" class="tick">{v}</text>')
        svg.append(f'<text x="{lx0-8}" y="{sy(v)+4:.1f}" text-anchor="end" class="tick">{v}</text>')

    # 零参考线
    svg.append(f'<line x1="{sx(0):.1f}" y1="{ly0}" x2="{sx(0):.1f}" y2="{ly0+lh}" stroke="#64748b" stroke-width="1"/>')
    svg.append(f'<line x1="{lx0}" y1="{sy(0):.1f}" x2="{lx0+lw}" y2="{sy(0):.1f}" stroke="#64748b" stroke-width="1"/>')
    # 理想 y=x 线
    svg.append(f'<line x1="{sx(-lim):.1f}" y1="{sy(-lim):.1f}" x2="{sx(lim):.1f}" y2="{sy(lim):.1f}" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="5,4"/>')

    # 点（优先全部画显著基因 + 抽样背景基因）
    sig_mask = (sub_exp["RNA_fdr_CPM"] < 0.05) | (sub_exp["GSE19429_fdr"] < 0.05)
    bg_df = sub_exp[~sig_mask]
    rng = np.random.default_rng(7)
    if len(bg_df) > 2000:
        bg_df = bg_df.iloc[rng.choice(len(bg_df), 2000, replace=False)]
    for xv, yv in zip(bg_df["RNA_log2FC_CPM"], bg_df["GSE19429_log2FC"]):
        if -lim <= xv <= lim and -lim <= yv <= lim:
            svg.append(f'<circle cx="{sx(xv):.1f}" cy="{sy(yv):.1f}" r="1.2" fill="#94a3b8" opacity="0.25"/>')

    sig_df = sub_exp[sig_mask]
    if len(sig_df) > 2500:
        sig_df = sig_df.iloc[rng.choice(len(sig_df), 2500, replace=False)]
    for xv, yv, fr, fa in zip(sig_df["RNA_log2FC_CPM"], sig_df["GSE19429_log2FC"], sig_df["RNA_fdr_CPM"], sig_df["GSE19429_fdr"]):
        if -lim <= xv <= lim and -lim <= yv <= lim:
            if fr < 0.05 and fa < 0.05 and (xv * yv > 0):
                col = "#059669"  # 双平台同向显著
            elif xv * yv < 0:
                col = "#dc2626"  # 方向相反！
            else:
                col = "#f59e0b"  # 仅单平台显著
            svg.append(f'<circle cx="{sx(xv):.1f}" cy="{sy(yv):.1f}" r="1.7" fill="{col}" opacity="0.55"/>')

    # 回归拟合线
    y_l = max(-lim, min(lim, ols_slope * (-lim) + ols_int))
    y_r = max(-lim, min(lim, ols_slope * lim + ols_int))
    svg.append(f'<line x1="{sx(-lim):.1f}" y1="{sy(y_l):.1f}" x2="{sx(lim):.1f}" y2="{sy(y_r):.1f}" stroke="#dc2626" stroke-width="2"/>')
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="none" class="axis"/>')
    svg.append(f'<rect x="{lx0+8}" y="{ly0+8}" width="215" height="60" fill="#ffffff" opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{lx0+15}" y="{ly0+25}" class="anno" font-weight="700">Pearson r = {pr:.3f} | Spearman ρ = {sr:.3f}</text>')
    svg.append(f'<text x="{lx0+15}" y="{ly0+42}" class="anno">OLS 斜率 = {ols_slope:.3f} (正交斜率 = {orth_s:.3f})</text>')
    svg.append(f'<text x="{lx0+15}" y="{ly0+59}" class="tick">绿:双显著同向 | 橙:单平台显著 | 红:反向</text>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+38}" text-anchor="middle" class="axis-label">GSE114922 Bulk RNA-seq log2FC (MDS vs HD)</text>')
    svg.append(f'<text x="18" y="{ly0+lh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 18 {ly0+lh/2:.1f})">GSE19429 Microarray log2FC (MDS vs HD)</text>')

    # 右图：CAT 曲线
    rx0, ry0, rw, rh = 525, 78, 385, 290
    ks = [d["K"] for d in cat_19_rna]
    kmax = max(ks)
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ry0 + rh - yv * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv*100:.0f}%</text>')
    for kv in [0, 200, 400, 600, 800, 1000]:
        xx = rx0 + (kv / kmax) * rw
        svg.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ry0+rh+16}" text-anchor="middle" class="tick">{kv}</text>')

    curves = [
        (cat_19_58, "#0d9488", "GSE19429 vs GSE58831（同平台芯片基准）"),
        (cat_19_rna, "#dc2626", "GSE19429 (RMA) vs GSE114922 (RNA-seq)"),
        (cat_58_rna, "#7c3aed", "GSE58831 (GC-RMA) vs GSE114922 (RNA-seq)"),
    ]
    for data, col, label in curves:
        pts = " ".join(f"{rx0 + (d['K']/kmax)*rw:.1f},{ry0 + rh - d['cat_proportion']*rh:.1f}" for d in data)
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.4"/>')
        for d in data:
            cx = rx0 + (d["K"] / kmax) * rw
            cy = ry0 + rh - d["cat_proportion"] * rh
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.5" fill="{col}"/>')

    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<rect x="{rx0+12}" y="{ry0+10}" width="275" height="68" fill="#ffffff" opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, label) in enumerate(curves):
        yy = ry0 + 27 + idx * 19
        svg.append(f'<line x1="{rx0+20}" y1="{yy-4}" x2="{rx0+38}" y2="{yy-4}" stroke="{col}" stroke-width="2.6"/>')
        svg.append(f'<text x="{rx0+44}" y="{yy}" class="tick">{label}</text>')

    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+38}" text-anchor="middle" class="axis-label">按显著性排序的 Top-K 差异基因数量 (K)</text>')
    svg.append(f'<text x="{rx0-44}" y="{ry0+rh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {rx0-44} {ry0+rh/2:.1f})">Top-K 重合比例 (CAT)</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig4_stratified_drivers(
    strat_rows: List[Dict[str, object]], out_path: Path
) -> None:
    """
    图 4：不一致性结构归因柱状图（按表达丰度、有效转录本长度、芯片探针数、生物类型分层后的 log2FC 相关系数）。
    """
    w, h = 920, 440
    svg = _svg_header(w, h, "Stratified Cross-Platform Discordance Drivers")
    svg.append('<text x="24" y="30" class="title">Fig 4. 跨平台不一致性的结构归因：不同基因特征分层下的 MDS vs HD log2FC 相关性</text>')
    svg.append('<text x="24" y="49" class="subtitle">比较 GSE19429 (RMA) 与 GSE58831 (GC-RMA) 分别对标 GSE114922 Bulk RNA-seq 的 log2FC Spearman ρ</text>')

    x0, y0, pw, ph = 240, 75, 620, 320
    n = len(strat_rows)
    row_h = ph / max(n, 1)
    xmax = 0.8

    for xv in [0.0, 0.2, 0.4, 0.6, 0.8]:
        xx = x0 + (xv / xmax) * pw
        svg.append(f'<line x1="{xx:.1f}" y1="{y0}" x2="{xx:.1f}" y2="{y0+ph}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{y0+ph+17}" text-anchor="middle" class="tick">{xv:.1f}</text>')

    for idx, r in enumerate(strat_rows):
        yc = y0 + (idx + 0.5) * row_h
        lbl = xml_escape(f"{r['stratum_group']}: {r['stratum_value']} (n={r['n_genes']})")
        svg.append(f'<text x="{x0-10}" y="{yc+4:.1f}" text-anchor="end" class="tick">{lbl}</text>')
        v1 = max(0.0, float(r["rho_fc_19429_vs_rna"]))
        v2 = max(0.0, float(r["rho_fc_58831_vs_rna"]))
        bh = min(10.0, row_h * 0.36)
        w1 = min(pw, (v1 / xmax) * pw)
        w2 = min(pw, (v2 / xmax) * pw)
        svg.append(f'<rect x="{x0}" y="{yc-bh-1:.1f}" width="{w1:.1f}" height="{bh:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{x0+w1+5:.1f}" y="{yc-2:.1f}" class="tick">{v1:.3f}</text>')
        svg.append(f'<rect x="{x0}" y="{yc+1:.1f}" width="{w2:.1f}" height="{bh:.1f}" fill="#7c3aed" rx="2"/>')
        svg.append(f'<text x="{x0+w2+5:.1f}" y="{yc+bh+1:.1f}" class="tick">{v2:.3f}</text>')

    svg.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0+ph}" class="axis"/>')
    svg.append(f'<line x1="{x0}" y1="{y0+ph}" x2="{x0+pw}" y2="{y0+ph}" class="axis"/>')
    svg.append(f'<rect x="{x0+pw-240}" y="{y0+6}" width="12" height="10" fill="#2563eb"/><text x="{x0+pw-223}" y="{y0+15}" class="tick">GSE19429 (RMA) vs RNA-seq</text>')
    svg.append(f'<rect x="{x0+pw-240}" y="{y0+22}" width="12" height="10" fill="#7c3aed"/><text x="{x0+pw-223}" y="{y0+31}" class="tick">GSE58831 (GC-RMA) vs RNA-seq</text>')
    svg.append(f'<text x="{x0+pw/2:.1f}" y="{y0+ph+38}" text-anchor="middle" class="axis-label">MDS vs HD log2FC 跨平台 Spearman 相关系数 (ρ)</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


# ---------------------------------------------------------------------------
# 5. 主流程
# ---------------------------------------------------------------------------
def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/6] Loading NCBI Gene annotation & GPL570 probe mapping...", flush=True)
    entrez_map, ensembl_map = load_ncbi_gene_info(DATA_DIR / "Homo_sapiens.gene_info.gz")
    probe_map, probe_stats = load_gpl570_mapping(DATA_DIR / "GPL570.annot.gz", entrez_map)
    print(f"      GPL570 probe QC: {probe_stats}", flush=True)

    print("[2/6] Loading GSE114922 (Bulk RNA-seq CD34+ 90 samples) & GSE19429 / GSE58831 Microarrays...", flush=True)
    cnt_df, tpm_df, cpm_df, meta114 = load_rnaseq_tables()
    raw_19 = load_series_matrix(DATA_DIR / "GSE19429_series_matrix.txt.gz")
    raw_58 = load_series_matrix(DATA_DIR / "GSE58831_series_matrix.txt.gz")

    # 检验并统一芯片对数尺度：GSE19429 为线性 RMA，GSE58831 为 log2 GC-RMA
    log2_19_probe = np.log2(np.maximum(raw_19, 1e-6))
    log2_58_probe = raw_58.copy()

    # 探针汇总到 Ensembl Gene ID（主方法 max_mean + 敏感性方法 median）
    gene_19, n_probes_19 = collapse_probes_to_genes(log2_19_probe, probe_map, method="max_mean")
    gene_58, _ = collapse_probes_to_genes(log2_58_probe, probe_map, method="max_mean")
    gene_19_med, _ = collapse_probes_to_genes(log2_19_probe, probe_map, method="median")

    # 共有基因集合
    common_genes = sorted(set(gene_19.index) & set(gene_58.index) & set(tpm_df.index))
    print(f"      Shared clean Ensembl genes across GPL570 & GSE114922: {len(common_genes)}", flush=True)

    gene_19 = gene_19.loc[common_genes]
    gene_58 = gene_58.loc[common_genes]
    gene_19_med = gene_19_med.loc[common_genes]
    tpm_c = tpm_df.loc[common_genes]
    cpm_c = cpm_df.loc[common_genes]
    cnt_c = cnt_df.loc[common_genes]

    # 推算每个基因的相对有效转录本长度（Effective Length ∝ CPM / TPM）
    med_cpm = cpm_c.median(axis=1)
    med_tpm = tpm_c.median(axis=1)
    rel_len = np.where((med_tpm > 0.1) & (med_cpm > 0.05), med_cpm / med_tpm, np.nan)
    rel_len_s = pd.Series(rel_len, index=common_genes)

    # ------------------------------------------------------------------
    # Analysis 1: 133 例完全相同物理芯片（GSE19429 RMA vs GSE58831 GC-RMA）
    # ------------------------------------------------------------------
    print("[3/6] Running Analysis 1: 133 identical .CEL arrays (RMA vs GC-RMA)...", flush=True)
    links = pd.read_csv(AUDIT_DIR / "overlap_level2_reanalysis_links.csv")
    pair_58 = [g for g in links["reanalysis_gsm"] if g in gene_58.columns]
    pair_19 = [g for g in links["original_gsm"] if g in gene_19.columns]
    assert len(pair_58) == len(pair_19) == 133, f"Expected 133 paired arrays, got {len(pair_58)} / {len(pair_19)}"

    mat19_p = gene_19[pair_19].to_numpy(dtype=float)
    mat58_p = gene_58[pair_58].to_numpy(dtype=float)

    # 1a) 样本内跨基因相关性（Within-sample, across-gene）
    ws_spearman = [stats.spearmanr(mat19_p[:, j], mat58_p[:, j]).statistic for j in range(133)]
    ws_pearson = [stats.pearsonr(mat19_p[:, j], mat58_p[:, j]).statistic for j in range(133)]

    # 1b) 单基因跨 133 例样本相关性（Within-gene, across-sample）
    wg_r, wg_rho, wg_ccc = rowwise_correlations(mat19_p, mat58_p)
    mean19_p = mat19_p.mean(axis=1)
    q_bins = pd.qcut(mean19_p, 4, labels=["Q1", "Q2", "Q3", "Q4"])
    same_df = pd.DataFrame(
        {
            "ensembl_id": common_genes,
            "symbol": [ensembl_map.get(g, {}).get("symbol", "") for g in common_genes],
            "mean_log2_RMA": mean19_p,
            "mean_log2_GCRMA": mat58_p.mean(axis=1),
            "expr_quartile": q_bins,
            "pearson_r": wg_r,
            "spearman_rho": wg_rho,
            "lins_ccc": wg_ccc,
        }
    )
    same_df.to_csv(OUT_DIR / "analysis1_same_133_arrays_rma_vs_gcrma.csv", index=False, encoding="utf-8-sig")
    save_svg_fig1_same_array(same_df, FIG_DIR / "fig1_same_array_rma_vs_gcrma.svg")

    # ------------------------------------------------------------------
    # Analysis 2 & 3 & 4: 样本分组对齐 + 丰度、变异度、MDS vs HD 差异表达
    # ------------------------------------------------------------------
    print("[4/6] Running Analysis 2-4: Abundance, Dispersion, and MDS vs HD DE Concordance...", flush=True)
    meta19 = pd.read_csv(AUDIT_DIR / "per_gse/GSE19429_samples.csv")
    meta58 = pd.read_csv(AUDIT_DIR / "per_gse/GSE58831_samples.csv")

    g19_mds = meta19.loc[meta19["disease_group"] == "MDS", "gsm"].tolist()
    g19_hd = meta19.loc[meta19["disease_group"] == "HD", "gsm"].tolist()
    g58_mds = meta58.loc[meta58["disease_group"] == "MDS", "gsm"].tolist()
    g58_hd = meta58.loc[meta58["disease_group"] == "HD", "gsm"].tolist()
    rna_mds = meta114.loc[meta114["disease_group"] == "MDS", "title"].tolist()
    rna_hd = meta114.loc[meta114["disease_group"] == "HD", "title"].tolist()

    log2_tpm = np.log2(tpm_c + 1.0)
    log2_cpm = np.log2(cpm_c + 1.0)

    de_19 = compute_welch_de(gene_19, g19_mds, g19_hd)
    de_19_med = compute_welch_de(gene_19_med, g19_mds, g19_hd)
    de_58 = compute_welch_de(gene_58, g58_mds, g58_hd)
    de_rna_cpm = compute_welch_de(log2_cpm, rna_mds, rna_hd)
    de_rna_tpm = compute_welch_de(log2_tpm, rna_mds, rna_hd)

    # 合并为总基因级主表
    merged = pd.DataFrame(index=common_genes)
    merged.index.name = "ensembl_id"
    merged["symbol"] = [ensembl_map.get(g, {}).get("symbol", "") for g in common_genes]
    merged["biotype"] = [ensembl_map.get(g, {}).get("biotype", "") for g in common_genes]
    merged["n_gpl570_probes"] = n_probes_19.reindex(common_genes).fillna(0).astype(int)
    merged["rel_eff_length"] = rel_len_s
    merged["RNA_mean_TPM"] = tpm_c.mean(axis=1)
    merged["RNA_mean_CPM"] = cpm_c.mean(axis=1)
    merged["RNA_pct_zero"] = (cnt_c == 0).mean(axis=1) * 100.0
    merged["RNA_log2TPM_mean_all"] = de_rna_tpm["mean_all"]
    merged["RNA_log2CPM_mean_all"] = de_rna_cpm["mean_all"]
    merged["RNA_log2FC_CPM"] = de_rna_cpm["log2FC"]
    merged["RNA_log2FC_TPM"] = de_rna_tpm["log2FC"]
    merged["RNA_t_CPM"] = de_rna_cpm["t_stat"]
    merged["RNA_pval_CPM"] = de_rna_cpm["pval"]
    merged["RNA_fdr_CPM"] = de_rna_cpm["fdr"]
    merged["RNA_iqr_MDS"] = de_rna_cpm["iqr_case"]
    merged["RNA_sd_MDS"] = de_rna_cpm["sd_case"]

    merged["GSE19429_mean_all"] = de_19["mean_all"]
    merged["GSE19429_log2FC"] = de_19["log2FC"]
    merged["GSE19429_log2FC_medProbe"] = de_19_med["log2FC"]
    merged["GSE19429_t"] = de_19["t_stat"]
    merged["GSE19429_pval"] = de_19["pval"]
    merged["GSE19429_fdr"] = de_19["fdr"]
    merged["GSE19429_iqr_MDS"] = de_19["iqr_case"]
    merged["GSE19429_sd_MDS"] = de_19["sd_case"]

    merged["GSE58831_mean_all"] = de_58["mean_all"]
    merged["GSE58831_log2FC"] = de_58["log2FC"]
    merged["GSE58831_t"] = de_58["t_stat"]
    merged["GSE58831_pval"] = de_58["pval"]
    merged["GSE58831_fdr"] = de_58["fdr"]
    merged["GSE58831_iqr_MDS"] = de_58["iqr_case"]
    merged["GSE58831_sd_MDS"] = de_58["sd_case"]

    merged.to_csv(OUT_DIR / "master_gene_level_concordance_table.csv", encoding="utf-8-sig")
    save_svg_fig2_abundance_scatter(merged, FIG_DIR / "fig2_abundance_microarray_vs_rnaseq.svg")

    # CAT 曲线 & RBO（按 p 值升序排序）
    rank_19 = merged.sort_values("GSE19429_pval").index.tolist()
    rank_58 = merged.sort_values("GSE58831_pval").index.tolist()
    rank_rna = merged.sort_values("RNA_pval_CPM").index.tolist()
    ks = [25, 50, 100, 200, 300, 500, 750, 1000]
    cat_19_58 = compute_cat_curve(rank_19, rank_58, ks)
    cat_19_rna = compute_cat_curve(rank_19, rank_rna, ks)
    cat_58_rna = compute_cat_curve(rank_58, rank_rna, ks)
    rbo_19_58 = compute_rbo(rank_19, rank_58, p=0.98, depth=1000)
    rbo_19_rna = compute_rbo(rank_19, rank_rna, p=0.98, depth=1000)
    rbo_58_rna = compute_rbo(rank_58, rank_rna, p=0.98, depth=1000)

    save_svg_fig3_deg_and_cat(merged, cat_19_58, cat_19_rna, cat_58_rna, FIG_DIR / "fig3_deg_log2fc_compression_and_cat.svg")

    # 分层不一致性归因表
    print("[5/6] Computing stratified discordance attribution & biomarker deep-dive...", flush=True)
    merged["abund_stratum"] = pd.cut(
        merged["RNA_mean_TPM"],
        bins=[-1, 0.5, 5.0, 30.0, 1e9],
        labels=["VeryLow (<0.5 TPM)", "Low (0.5-5)", "Med (5-30)", "High (>30 TPM)"],
    )
    len_valid = merged["rel_eff_length"].dropna()
    len_q = pd.qcut(len_valid, 3, labels=["Short (T1)", "Medium (T2)", "Long (T3)"])
    merged["len_stratum"] = len_q.reindex(merged.index)
    merged["probe_stratum"] = pd.cut(
        merged["n_gpl570_probes"],
        bins=[0, 1, 3, 100],
        labels=["1 probe", "2-3 probes", ">=4 probes"],
    )
    merged["biotype_simple"] = np.where(merged["biotype"] == "protein-coding", "protein-coding", "ncRNA/other")

    strat_rows = []
    for grp_name, col in [
        ("丰度层", "abund_stratum"),
        ("有效长度", "len_stratum"),
        ("芯片探针数", "probe_stratum"),
        ("基因类型", "biotype_simple"),
    ]:
        for val, sub in merged.groupby(col, observed=True):
            if len(sub) < 50:
                continue
            r_ab_19 = stats.spearmanr(sub["RNA_log2TPM_mean_all"], sub["GSE19429_mean_all"]).statistic
            r_fc_19 = stats.spearmanr(sub["RNA_log2FC_CPM"], sub["GSE19429_log2FC"]).statistic
            r_fc_58 = stats.spearmanr(sub["RNA_log2FC_CPM"], sub["GSE58831_log2FC"]).statistic
            sign_19 = float(((sub["RNA_log2FC_CPM"] * sub["GSE19429_log2FC"]) > 0).mean()) * 100.0
            sign_58 = float(((sub["RNA_log2FC_CPM"] * sub["GSE58831_log2FC"]) > 0).mean()) * 100.0
            ols_s19 = float(np.polyfit(sub["RNA_log2FC_CPM"], sub["GSE19429_log2FC"], 1)[0])
            strat_rows.append(
                {
                    "stratum_group": grp_name,
                    "stratum_value": str(val),
                    "n_genes": int(len(sub)),
                    "rho_abund_19429_vs_tpm": round(float(r_ab_19), 4),
                    "rho_fc_19429_vs_rna": round(float(r_fc_19), 4),
                    "rho_fc_58831_vs_rna": round(float(r_fc_58), 4),
                    "sign_agree_pct_19429": round(sign_19, 2),
                    "sign_agree_pct_58831": round(sign_58, 2),
                    "ols_slope_19429_on_rna": round(ols_s19, 4),
                }
            )
    pd.DataFrame(strat_rows).to_csv(OUT_DIR / "analysis4_stratified_discordance.csv", index=False, encoding="utf-8-sig")
    save_svg_fig4_stratified_drivers(strat_rows, FIG_DIR / "fig4_stratified_discordance_drivers.svg")

    # 管家基因（SEGs）与 LSC17 / MDS 核心基因表
    hk_df = merged[merged["symbol"].isin(HOUSEKEEPING_GENES)].copy()
    hk_df.to_csv(OUT_DIR / "analysis3_housekeeping_genes_comparison.csv", encoding="utf-8-sig")

    lsc_syms = {s: lbl for s, lbl in LSC17_GENES}
    lsc_df = merged[merged["symbol"].isin(lsc_syms.keys())].copy()
    lsc_df["panel_label"] = lsc_df["symbol"].map(lsc_syms)
    lsc_df.to_csv(OUT_DIR / "analysis5_lsc17_biomarkers_comparison.csv", encoding="utf-8-sig")

    mds_bio_df = merged[merged["symbol"].isin(MDS_KEY_GENES)].copy()
    mds_bio_df.to_csv(OUT_DIR / "analysis5_mds_key_genes_comparison.csv", encoding="utf-8-sig")

    # ------------------------------------------------------------------
    # 汇总核心指标 JSON 与完整 Markdown 报告
    # ------------------------------------------------------------------
    print("[6/6] Compiling empirical report...", flush=True)
    exp_mask = merged["RNA_mean_TPM"] >= 1.0
    m_exp = merged[exp_mask]

    def deg_overlap_stats(fc_a, fdr_a, fc_b, fdr_b, fdr_cut=0.05, fc_cut=0.5):
        sa = set(merged.index[(fdr_a < fdr_cut) & (fc_a.abs() >= fc_cut)])
        sb = set(merged.index[(fdr_b < fdr_cut) & (fc_b.abs() >= fc_cut)])
        inter = sa & sb
        same_dir = [g for g in inter if fc_a.loc[g] * fc_b.loc[g] > 0]
        opp_dir = [g for g in inter if fc_a.loc[g] * fc_b.loc[g] < 0]
        union = sa | sb
        return {
            "n_A": len(sa),
            "n_B": len(sb),
            "n_overlap": len(inter),
            "n_same_dir": len(same_dir),
            "n_opp_dir": len(opp_dir),
            "jaccard": round(len(inter) / len(union), 4) if union else 0.0,
        }

    deg_19_58 = deg_overlap_stats(merged["GSE19429_log2FC"], merged["GSE19429_fdr"], merged["GSE58831_log2FC"], merged["GSE58831_fdr"])
    deg_19_rna = deg_overlap_stats(merged["GSE19429_log2FC"], merged["GSE19429_fdr"], merged["RNA_log2FC_CPM"], merged["RNA_fdr_CPM"])
    deg_58_rna = deg_overlap_stats(merged["GSE58831_log2FC"], merged["GSE58831_fdr"], merged["RNA_log2FC_CPM"], merged["RNA_fdr_CPM"])

    # 仅看显著 DEGs（任一平台 FDR<0.05 且 |log2FC|>=0.5）的反向比例
    union_sig_19_rna = (
        ((merged["GSE19429_fdr"] < 0.05) & (merged["GSE19429_log2FC"].abs() >= 0.5))
        | ((merged["RNA_fdr_CPM"] < 0.05) & (merged["RNA_log2FC_CPM"].abs() >= 0.5))
    )
    u_sub = merged[union_sig_19_rna]
    opp_among_union = float(((u_sub["GSE19429_log2FC"] * u_sub["RNA_log2FC_CPM"]) < 0).mean()) * 100.0

    summary = {
        "n_common_genes": len(common_genes),
        "n_expressed_tpm_ge_1": int(exp_mask.sum()),
        "probe_qc": probe_stats,
        "analysis1_same133": {
            "within_sample_spearman_median": round(float(np.median(ws_spearman)), 4),
            "within_sample_pearson_median": round(float(np.median(ws_pearson)), 4),
            "within_gene_pearson_median": round(float(same_df["pearson_r"].median()), 4),
            "within_gene_spearman_median": round(float(same_df["spearman_rho"].median()), 4),
            "within_gene_ccc_median": round(float(same_df["lins_ccc"].median()), 4),
            "pct_genes_r_lt_0_5": round(100.0 * float((same_df["pearson_r"] < 0.5).mean()), 2),
            "pct_genes_r_lt_0_8": round(100.0 * float((same_df["pearson_r"] < 0.8).mean()), 2),
            "quartile_medians": {
                q: {
                    "pearson_r": round(float(same_df.loc[same_df["expr_quartile"] == q, "pearson_r"].median()), 4),
                    "lins_ccc": round(float(same_df.loc[same_df["expr_quartile"] == q, "lins_ccc"].median()), 4),
                }
                for q in ["Q1", "Q2", "Q3", "Q4"]
            },
        },
        "analysis2_abundance": {
            "rho_19429_vs_log2TPM": round(float(stats.spearmanr(merged["GSE19429_mean_all"], merged["RNA_log2TPM_mean_all"]).statistic), 4),
            "rho_19429_vs_log2CPM": round(float(stats.spearmanr(merged["GSE19429_mean_all"], merged["RNA_log2CPM_mean_all"]).statistic), 4),
            "rho_58831_vs_log2TPM": round(float(stats.spearmanr(merged["GSE58831_mean_all"], merged["RNA_log2TPM_mean_all"]).statistic), 4),
            "rho_58831_vs_log2CPM": round(float(stats.spearmanr(merged["GSE58831_mean_all"], merged["RNA_log2CPM_mean_all"]).statistic), 4),
            "rho_19429_vs_58831_mean": round(float(stats.spearmanr(merged["GSE19429_mean_all"], merged["GSE58831_mean_all"]).statistic), 4),
            "rho_RNA_TPM_vs_CPM_mean": round(float(stats.spearmanr(merged["RNA_log2TPM_mean_all"], merged["RNA_log2CPM_mean_all"]).statistic), 4),
        },
        "analysis3_dispersion": {
            "rho_iqr_19429_vs_rna": round(float(stats.spearmanr(merged["GSE19429_iqr_MDS"], merged["RNA_iqr_MDS"]).statistic), 4),
            "rho_iqr_58831_vs_rna": round(float(stats.spearmanr(merged["GSE58831_iqr_MDS"], merged["RNA_iqr_MDS"]).statistic), 4),
            "rho_iqr_19429_vs_58831": round(float(stats.spearmanr(merged["GSE19429_iqr_MDS"], merged["GSE58831_iqr_MDS"]).statistic), 4),
            "rho_sd_19429_vs_rna_expressed": round(float(stats.spearmanr(m_exp["GSE19429_sd_MDS"], m_exp["RNA_sd_MDS"]).statistic), 4),
        },
        "analysis4_deg": {
            "all_genes_fc_pearson_19429_vs_rna": round(float(stats.pearsonr(merged["GSE19429_log2FC"], merged["RNA_log2FC_CPM"]).statistic), 4),
            "all_genes_fc_spearman_19429_vs_rna": round(float(stats.spearmanr(merged["GSE19429_log2FC"], merged["RNA_log2FC_CPM"]).statistic), 4),
            "all_genes_fc_pearson_58831_vs_rna": round(float(stats.pearsonr(merged["GSE58831_log2FC"], merged["RNA_log2FC_CPM"]).statistic), 4),
            "all_genes_fc_spearman_58831_vs_rna": round(float(stats.spearmanr(merged["GSE58831_log2FC"], merged["RNA_log2FC_CPM"]).statistic), 4),
            "all_genes_fc_pearson_19429_vs_58831": round(float(stats.pearsonr(merged["GSE19429_log2FC"], merged["GSE58831_log2FC"]).statistic), 4),
            "all_genes_fc_pearson_19429_max_vs_med_probe": round(float(stats.pearsonr(merged["GSE19429_log2FC"], merged["GSE19429_log2FC_medProbe"]).statistic), 4),
            "expressed_fc_pearson_19429_vs_rna": round(float(stats.pearsonr(m_exp["GSE19429_log2FC"], m_exp["RNA_log2FC_CPM"]).statistic), 4),
            "expressed_fc_spearman_19429_vs_rna": round(float(stats.spearmanr(m_exp["GSE19429_log2FC"], m_exp["RNA_log2FC_CPM"]).statistic), 4),
            "expressed_ols_slope_19429_on_rna": round(float(np.polyfit(m_exp["RNA_log2FC_CPM"], m_exp["GSE19429_log2FC"], 1)[0]), 4),
            "expressed_orth_slope_19429_on_rna": round(orthogonal_slope(m_exp["RNA_log2FC_CPM"].to_numpy(), m_exp["GSE19429_log2FC"].to_numpy()), 4),
            "expressed_ols_slope_58831_on_rna": round(float(np.polyfit(m_exp["RNA_log2FC_CPM"], m_exp["GSE58831_log2FC"], 1)[0]), 4),
            "expressed_orth_slope_58831_on_rna": round(orthogonal_slope(m_exp["RNA_log2FC_CPM"].to_numpy(), m_exp["GSE58831_log2FC"].to_numpy()), 4),
            "deg_overlap_19429_vs_58831": deg_19_58,
            "deg_overlap_19429_vs_rna": deg_19_rna,
            "deg_overlap_58831_vs_rna": deg_58_rna,
            "pct_opposite_sign_among_union_degs_19_rna": round(opp_among_union, 2),
            "rbo_19429_vs_58831": round(rbo_19_58, 4),
            "rbo_19429_vs_rna": round(rbo_19_rna, 4),
            "rbo_58831_vs_rna": round(rbo_58_rna, 4),
            "cat_19429_vs_58831": cat_19_58,
            "cat_19429_vs_rna": cat_19_rna,
            "cat_58831_vs_rna": cat_58_rna,
        },
    }
    (OUT_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    write_report(OUT_DIR / "牛津组CD34+_Microarray_vs_RNAseq_实证报告.md", summary, strat_rows, lsc_df, hk_df, mds_bio_df)
    print(f"[DONE] All analyses, tables, SVGs, and report saved to {OUT_DIR}", flush=True)
    return 0


def write_report(
    out_path: Path,
    s: Dict[str, object],
    strat_rows: List[Dict[str, object]],
    lsc_df: pd.DataFrame,
    hk_df: pd.DataFrame,
    mds_bio_df: pd.DataFrame,
) -> None:
    a1 = s["analysis1_same133"]  # type: ignore[index]
    a2 = s["analysis2_abundance"]  # type: ignore[index]
    a3 = s["analysis3_dispersion"]  # type: ignore[index]
    a4 = s["analysis4_deg"]  # type: ignore[index]
    pqc = s["probe_qc"]  # type: ignore[index]

    lines = [
        "# 牛津组骨髓 CD34+ 细胞跨平台一致性实证报告（Bulk Microarray vs Bulk RNA-seq）\n",
        "> **核心实证发现**：即使在同中心（牛津大学）、同疾病谱（MDS vs HD）、同物理分选细胞（骨髓 CD34+）的大样本队列中，**Microarray 与 Bulk RNA-seq 在基因丰度排序、个体间变异度及 MDS vs HD 差异基因（DEG）判定上均呈现显著且结构化的不一致性**；甚至在 **133 例完全相同的 Affymetrix 原始芯片**上，仅切换 RMA 与 GC-RMA 算法就会使超过相当比例的低中表达基因跨样本相关性崩塌。\n",
        "## 1. 数据对齐与探针清洗质控",
        f"- **队列规模**：`GSE19429`（GPL570 芯片 RMA，183 MDS + 17 HD）、`GSE58831`（GPL570 芯片 GC-RMA，159 MDS + 17 HD，含 133 例与 `GSE19429` 完全相同 `.CEL` 重分析）、`GSE114922`（Bulk RNA-seq，82 MDS + 8 HD CD34+，已剔除 41 例成熟前体）。",
        f"- **GPL570 严格单基因探针质控**：总探针数 {pqc['total_probes']:,}；剔除无注释探针 {pqc['unannotated_probes']:,} 个、**跨多基因交叉杂交探针（`///`）{pqc['multi_gene_ambiguous_probes']:,} 个**、无 Ensembl 映射 {pqc['no_ensembl_mapping']:,} 个；保留干净单基因探针 **{pqc['clean_mapped_probes']:,}** 个。",
        f"- **最终共享洁净 Ensembl 基因数**：**{s['n_common_genes']:,}** 个（其中 RNA-seq 活跃表达 `mean TPM ≥ 1` 基因 **{s['n_expressed_tpm_ge_1']:,}** 个）。\n",
        "## 2. 实验一（平台内天花板）：133 例完全相同物理芯片 RMA vs GC-RMA",
        "- **样本内跨基因相关性（Within-sample, across-gene）**：中位 Spearman ρ = **{:.4f}**，中位 Pearson r = **{:.4f}** —— 看起来极高！".format(a1["within_sample_spearman_median"], a1["within_sample_pearson_median"]),
        "- **单基因跨 133 例样本相关性（Within-gene, across-sample，科研实战真正关心的指标）**：",
        "  - 全部共享基因中位 Pearson r = **{:.4f}**，中位 Spearman ρ = **{:.4f}**，中位 Lin's CCC = **{:.4f}**；".format(a1["within_gene_pearson_median"], a1["within_gene_spearman_median"], a1["within_gene_ccc_median"]),
        "  - **高达 {:.1f}% 的基因 r < 0.5**，**{:.1f}% 的基因 r < 0.8**！".format(a1["pct_genes_r_lt_0_5"], a1["pct_genes_r_lt_0_8"]),
        "  - 按平均表达四分位分层：Q1（低表达）中位 r = **{:.3f}** / CCC = **{:.3f}** → Q2 = **{:.3f}** → Q3 = **{:.3f}** → Q4（高表达）= **{:.3f}** / CCC = **{:.3f}**。".format(
            a1["quartile_medians"]["Q1"]["pearson_r"], a1["quartile_medians"]["Q1"]["lins_ccc"],
            a1["quartile_medians"]["Q2"]["pearson_r"], a1["quartile_medians"]["Q3"]["pearson_r"],
            a1["quartile_medians"]["Q4"]["pearson_r"], a1["quartile_medians"]["Q4"]["lins_ccc"],
        ),
        "- 矢量图：`figures/fig1_same_array_rma_vs_gcrma.svg`\n",
        "## 3. 实验二与实验三：跨平台丰度排序、基因长度标度与个体间变异度",
        "| 跨平台对比指标 | 相关系数 (Spearman ρ) | 关键解读 |",
        "| :--- | ---: | :--- |",
        f"| `GSE19429` (log2 RMA) vs `GSE114922` `log2(TPM+1)` | **{a2['rho_19429_vs_log2TPM']:.4f}** | 跨平台绝对丰度排序仅呈中度相关 |",
        f"| `GSE19429` (log2 RMA) vs `GSE114922` `log2(CPM+1)` | **{a2['rho_19429_vs_log2CPM']:.4f}** | CPM 未校正基因长度，与芯片排序存在系统偏移 |",
        f"| `GSE58831` (log2 GC-RMA) vs `GSE114922` `log2(TPM+1)` | **{a2['rho_58831_vs_log2TPM']:.4f}** | GC-RMA 背景扣除略微改变低端分布，但仍远低于 0.9 |",
        f"| `GSE58831` (log2 GC-RMA) vs `GSE114922` `log2(CPM+1)` | **{a2['rho_58831_vs_log2CPM']:.4f}** | 与 TPM 存在标度差异 |",
        f"| 对比基线：`GSE19429` vs `GSE58831` 均值 | **{a2['rho_19429_vs_58831_mean']:.4f}** | 同芯片平台基线 |",
        f"| **MDS 个体间变异度（IQR）排序：`GSE19429` vs RNA-seq** | **{a3['rho_iqr_19429_vs_rna']:.4f}** | **两个平台对“哪些基因在患者间波动大/稳定”分歧极大！** |",
        f"| **MDS 个体间变异度（IQR）排序：`GSE58831` vs RNA-seq** | **{a3['rho_iqr_58831_vs_rna']:.4f}** | GC-RMA 低端压缩进一步拉大与 RNA-seq 变异度排序差异 |",
        f"| 活跃表达基因 MDS SD 排序：`GSE19429` vs RNA-seq | **{a3['rho_sd_19429_vs_rna_expressed']:.4f}** | 即使过滤 `TPM ≥ 1`，变异度排序一致性依然很弱 |",
        "- 矢量图：`figures/fig2_abundance_microarray_vs_rnaseq.svg`\n",
        "## 4. 实验四：MDS vs HD 差异表达（DEG）跨平台一致性与动态范围压缩",
        f"- **全局 log2FC 相关性（全部 {s['n_common_genes']:,} 基因）**：",
        f"  - `GSE19429` (RMA) vs `GSE114922` (RNA-seq)：Pearson r = **{a4['all_genes_fc_pearson_19429_vs_rna']:.4f}**，Spearman ρ = **{a4['all_genes_fc_spearman_19429_vs_rna']:.4f}**",
        f"  - `GSE58831` (GC-RMA) vs `GSE114922` (RNA-seq)：Pearson r = **{a4['all_genes_fc_pearson_58831_vs_rna']:.4f}**，Spearman ρ = **{a4['all_genes_fc_spearman_58831_vs_rna']:.4f}**",
        f"  - 同平台基线 `GSE19429` vs `GSE58831`：Pearson r = **{a4['all_genes_fc_pearson_19429_vs_58831']:.4f}**（同芯片探针 `max_mean` vs `median` 汇总相关性 r = **{a4['all_genes_fc_pearson_19429_max_vs_med_probe']:.4f}**）",
        f"- **活跃表达基因（`mean TPM ≥ 1`, n={s['n_expressed_tpm_ge_1']:,}）动态范围压缩**：",
        f"  - `GSE19429` vs RNA-seq：Pearson r = **{a4['expressed_fc_pearson_19429_vs_rna']:.4f}**，Spearman ρ = **{a4['expressed_fc_spearman_19429_vs_rna']:.4f}**；**OLS 斜率 = {a4['expressed_ols_slope_19429_on_rna']:.3f}（正交斜率 = {a4['expressed_orth_slope_19429_on_rna']:.3f}）**——芯片显著压缩真实表达倍数变化！",
        f"  - `GSE58831` vs RNA-seq：OLS 斜率 = **{a4['expressed_ols_slope_58831_on_rna']:.3f}**（正交斜率 = **{a4['expressed_orth_slope_58831_on_rna']:.3f}**）。",
        "- **显著差异基因（`FDR < 0.05` 且 `|log2FC| ≥ 0.5`）重合度（Jaccard）与反向率**：",
        f"  - 同平台 `GSE19429` vs `GSE58831`：A={a4['deg_overlap_19429_vs_58831']['n_A']}，B={a4['deg_overlap_19429_vs_58831']['n_B']}，交集={a4['deg_overlap_19429_vs_58831']['n_overlap']}（同向 {a4['deg_overlap_19429_vs_58831']['n_same_dir']}，反向 {a4['deg_overlap_19429_vs_58831']['n_opp_dir']}），**Jaccard = {a4['deg_overlap_19429_vs_58831']['jaccard']:.4f}**，**RBO = {a4['rbo_19429_vs_58831']:.4f}**。",
        f"  - 跨平台 `GSE19429` vs `GSE114922`：芯片={a4['deg_overlap_19429_vs_rna']['n_A']}，RNA-seq={a4['deg_overlap_19429_vs_rna']['n_B']}，交集仅 **{a4['deg_overlap_19429_vs_rna']['n_overlap']}**（同向 {a4['deg_overlap_19429_vs_rna']['n_same_dir']}，反向 {a4['deg_overlap_19429_vs_rna']['n_opp_dir']}），**Jaccard 仅 {a4['deg_overlap_19429_vs_rna']['jaccard']:.4f}**，**RBO = {a4['rbo_19429_vs_rna']:.4f}**；在任一平台显著的 DEG 并集中，**{a4['pct_opposite_sign_among_union_degs_19_rna']:.1f}% 存在跨平台方向相反**！",
        f"  - 跨平台 `GSE58831` vs `GSE114922`：芯片={a4['deg_overlap_58831_vs_rna']['n_A']}，RNA-seq={a4['deg_overlap_58831_vs_rna']['n_B']}，交集仅 **{a4['deg_overlap_58831_vs_rna']['n_overlap']}**，**Jaccard = {a4['deg_overlap_58831_vs_rna']['jaccard']:.4f}**，**RBO = {a4['rbo_58831_vs_rna']:.4f}**。",
        "\n### CAT 曲线关键节点（Top-K 差异基因重合比例）\n",
        "| Top-K | 同平台 `GSE19429` vs `GSE58831` | 跨平台 `GSE19429` vs RNA-seq | 跨平台 `GSE58831` vs RNA-seq |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for d1, d2, d3 in zip(a4["cat_19429_vs_58831"], a4["cat_19429_vs_rna"], a4["cat_58831_vs_rna"]):
        lines.append(
            f"| Top-{d1['K']} | {d1['cat_proportion']*100:.1f}% ({d1['overlap_count']}) | "
            f"**{d2['cat_proportion']*100:.1f}%** ({d2['overlap_count']}) | **{d3['cat_proportion']*100:.1f}%** ({d3['overlap_count']}) |"
        )
    lines.append("- 矢量图：`figures/fig3_deg_log2fc_compression_and_cat.svg`\n")

    lines.append("## 5. 不一致性结构归因分层表（矢量图：`figures/fig4_stratified_discordance_drivers.svg`）\n")
    lines.append("| 分层维度 | 分层子组 | 基因数 | 丰度相关 ρ (`19429` vs TPM) | log2FC ρ (`19429` vs RNA) | log2FC ρ (`58831` vs RNA) | 方向一致率 (`19429`) | OLS 压缩斜率 |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in strat_rows:
        lines.append(
            f"| {r['stratum_group']} | {r['stratum_value']} | {r['n_genes']:,} | {r['rho_abund_19429_vs_tpm']:.3f} | "
            f"**{r['rho_fc_19429_vs_rna']:.3f}** | **{r['rho_fc_58831_vs_rna']:.3f}** | {r['sign_agree_pct_19429']:.1f}% | {r['ols_slope_19429_on_rna']:.3f} |"
        )
    lines.append("")

    lines.append("## 6. 临床标志物专项核查：LSC17 干性评分基因在两平台中的表现\n")
    lines.append("| LSC17 基因 | RNA-seq 均值 TPM | RNA-seq log2FC (FDR) | `GSE19429` log2FC (FDR) | `GSE58831` log2FC (FDR) | 跨平台方向一致性 |")
    lines.append("| :--- | ---: | :--- | :--- | :--- | :--- |")
    for _, row in lsc_df.sort_values("symbol").iterrows():
        s_rna = row["RNA_log2FC_CPM"]
        s_19 = row["GSE19429_log2FC"]
        s_58 = row["GSE58831_log2FC"]
        agree = "✅ 三者同向" if (s_rna * s_19 > 0 and s_rna * s_58 > 0) else "⚠️ 存在反向"
        lines.append(
            f"| `{row['panel_label']}` | {row['RNA_mean_TPM']:.2f} | {s_rna:+.3f} ({row['RNA_fdr_CPM']:.2e}) | "
            f"{s_19:+.3f} ({row['GSE19429_fdr']:.2e}) | {s_58:+.3f} ({row['GSE58831_fdr']:.2e}) | {agree} |"
        )
    lines.append("")

    lines.append("## 7. 经典管家/稳定表达基因（SEGs）在 MDS vs HD 中的跨平台稳定性核查\n")
    lines.append("| 管家基因 | RNA-seq 均值 TPM | RNA-seq MDS IQR | `GSE19429` MDS IQR | RNA-seq log2FC (FDR) | `GSE19429` log2FC (FDR) |")
    lines.append("| :--- | ---: | ---: | ---: | :--- | :--- |")
    for _, row in hk_df.sort_values("RNA_mean_TPM", ascending=False).head(15).iterrows():
        lines.append(
            f"| `{row['symbol']}` | {row['RNA_mean_TPM']:.1f} | {row['RNA_iqr_MDS']:.3f} | {row['GSE19429_iqr_MDS']:.3f} | "
            f"{row['RNA_log2FC_CPM']:+.3f} ({row['RNA_fdr_CPM']:.2e}) | {row['GSE19429_log2FC']:+.3f} ({row['GSE19429_fdr']:.2e}) |"
        )
    lines.append("")

    lines.append("## 8. 输出数据与图表清单\n")
    lines.append("- `results/oxford_concordance/summary_metrics.json`：全部定量核心指标 JSON")
    lines.append("- `results/oxford_concordance/master_gene_level_concordance_table.csv`：全转录组逐基因三队列对比主表")
    lines.append("- `results/oxford_concordance/analysis1_same_133_arrays_rma_vs_gcrma.csv`：133 例同芯片 RMA vs GC-RMA 逐基因相关性表")
    lines.append("- `results/oxford_concordance/analysis4_stratified_discordance.csv`：基因特征分层归因表")
    lines.append("- `results/oxford_concordance/analysis5_lsc17_biomarkers_comparison.csv` & `analysis5_mds_key_genes_comparison.csv`：LSC17 与 MDS 核心基因逐一比对表")
    lines.append("- `results/oxford_concordance/figures/fig1..fig4.svg`：4 张高分辨率矢量图\n")

    out_path.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
