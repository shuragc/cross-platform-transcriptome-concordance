#!/usr/bin/env python3
"""
第一阶段纯生信核心实证分析管线
================================
涵盖两大互补支柱：
  Part 1A — 三平台同管 RNA 配对金标准（TaqMan RT-qPCR vs Affymetrix Microarray vs Illumina Bulk RNA-seq）:
    - GSE5350-GPL4097 (TaqMan RT-qPCR, 1,044 assays, Samples A/B/C/D)
    - GSE5350-GPL570  (Affymetrix HG-U133 Plus 2.0 Microarray, Sites 1-6, Samples A/B/C/D)
    - GSE47774        (SEQC Illumina HiSeq 2000 RNA-seq, Sites BGI & MAY, Samples A/B/C/D)
    重点揭示：为何传统极端对照 (A vs B) 看似一致，而一旦进入温和/微弱差异 (A vs C / B vs D / |log2FC|<1)、
    低丰度区或样本内绝对定量，三平台（含 qPCR）便出现显著结构性分歧与动态范围压缩！

  Part 1B — 纯化单一静息外周血细胞大队列（低异质性、非增殖 G0 期基准）:
    - Microarray: ImmVar GSE56034 (CD14+ 单核, 436 唯一主供体 + 28 技术重复 TR) &
                  GSE56033 (Naive CD4+ T, 441 唯一主供体 + 28 TR; 371 位同人双细胞配对!)
    - Bulk RNA-seq: GSE137143 (22 HD CD14+ 单核 + 21 HD CD4+ T, 含精确 RSEM 基因长度与异构体数!) &
                    GSE107011 (Monaco 经典单核 C_mono + Naive CD4+ T TPM)
    重点揭示：
      1) 静息单一细胞中，即使同平台技术重复（TR）的单基因跨样本相关性也高度受限于低生物变异与低丰度；
      2) 剥离异质性与细胞周期后，Microarray vs Bulk RNA-seq 在丰度排序、人群个体间变异度 (IQR/SD)、
         及 CD14+ vs CD4+ T 差异基因 (CAT/RBO/动态范围压缩) 上仍存在清晰的结构化偏离，并按精确 RSEM
         基因长度、异构体数、表达丰度与基因类型定量归因。

依赖：numpy, scipy, pandas, statsmodels（零 matplotlib 依赖，直接生成校验级矢量 SVG）。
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
from typing import Dict, List, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_S1 = Path("data/stage1_immune_and_qpcr")
DATA_OX = Path("data/oxford_expression")
AUDIT_EXT = Path("results/geo_audit_extended")
OUT_DIR = Path("results/stage1_concordance")
FIG_DIR = OUT_DIR / "figures"

HOUSEKEEPING_GENES = [
    "ACTB", "GAPDH", "B2M", "HPRT1", "RPL13A", "RPLP0", "RPS18", "TBP",
    "YWHAZ", "PPIA", "PGK1", "UBC", "GUSB", "SDHA", "HMBS", "POLR2A",
    "EEF1A1", "EIF4A2", "TFRC", "OAZ1",
]


# ---------------------------------------------------------------------------
# 通用工具函数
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


def load_gpl_annot_clean(path: Path, entrez_map: Dict[str, Dict[str, str]]) -> Tuple[pd.DataFrame, Dict[str, int]]:
    rows = []
    cnt = Counter()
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
            pid, sym_raw, gid_raw = p[0].strip(), p[2].strip(), p[3].strip()
            cnt["total_probes"] += 1
            if not gid_raw:
                cnt["unannotated"] += 1
                continue
            if "///" in gid_raw:
                cnt["multi_gene_ambiguous"] += 1
                continue
            info = entrez_map.get(gid_raw)
            if not info or not info["ensembl_id"]:
                cnt["no_ensembl"] += 1
                continue
            cnt["clean_mapped"] += 1
            rows.append(
                {
                    "probe_id": pid,
                    "entrez_id": gid_raw,
                    "ensembl_id": info["ensembl_id"],
                    "symbol": info["symbol"],
                    "biotype": info["biotype"],
                }
            )
    return pd.DataFrame(rows), dict(cnt)


def load_series_matrix_with_titles(path: Path) -> Tuple[pd.DataFrame, Dict[str, str]]:
    titles: List[str] = []
    gsms: List[str] = []
    lines: List[str] = []
    header = None
    in_tab = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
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
    gsm_to_title = dict(zip(gsms, titles)) if len(gsms) == len(titles) else {}
    return df, gsm_to_title


def collapse_probes_max_mean(probe_df: pd.DataFrame, probe_map: pd.DataFrame) -> Tuple[pd.DataFrame, pd.Series]:
    sub = probe_map[probe_map["probe_id"].isin(probe_df.index)].copy()
    n_probes = sub.groupby("ensembl_id")["probe_id"].nunique()
    sub["p_mean"] = probe_df.loc[sub["probe_id"]].mean(axis=1).values
    best = sub.sort_values("p_mean", ascending=False).drop_duplicates("ensembl_id")
    gdf = probe_df.loc[best["probe_id"]].copy()
    gdf.index = best["ensembl_id"].values
    return gdf, n_probes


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
        {
            "mean_a": m1,
            "mean_b": m2,
            "log2FC": lfc,
            "t_stat": t_stat,
            "pval": pvals,
            "fdr": fdr,
            "sd_a": np.sqrt(v1),
            "iqr_a": np.nanpercentile(x, 75, axis=1) - np.nanpercentile(x, 25, axis=1),
            "sd_b": np.sqrt(v2),
            "iqr_b": np.nanpercentile(y, 75, axis=1) - np.nanpercentile(y, 25, axis=1),
        },
        index=expr_log2.index,
    )


def compute_cat_curve(rank_a: Sequence[str], rank_b: Sequence[str], ks: Sequence[int]) -> List[Dict[str, float]]:
    return [{"K": k, "overlap": len(set(rank_a[:k]) & set(rank_b[:k])), "cat": len(set(rank_a[:k]) & set(rank_b[:k])) / k} for k in ks]


def compute_rbo(list_a: Sequence[str], list_b: Sequence[str], p: float = 0.98, depth: int = 1000) -> float:
    k_max = min(depth, len(list_a), len(list_b))
    seen_a, seen_b = set(), set()
    ov = 0
    s = 0.0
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


def rowwise_pearson_ccc(a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    ma = a - a.mean(axis=1, keepdims=True)
    mb = b - b.mean(axis=1, keepdims=True)
    denom = np.sqrt((ma ** 2).sum(axis=1) * (mb ** 2).sum(axis=1))
    r = np.where(denom > 1e-12, (ma * mb).sum(axis=1) / denom, np.nan)
    n = a.shape[1]
    va = (ma ** 2).sum(axis=1) / max(n - 1, 1)
    vb = (mb ** 2).sum(axis=1) / max(n - 1, 1)
    cov = (ma * mb).sum(axis=1) / max(n - 1, 1)
    md2 = (a.mean(axis=1) - b.mean(axis=1)) ** 2
    cd = va + vb + md2
    ccc = np.where(cd > 1e-12, 2.0 * cov / cd, np.nan)
    return r, ccc


# ---------------------------------------------------------------------------
# PART 1A: MAQC / SEQC 三平台同管配对（TaqMan RT-qPCR + Affymetrix + Illumina RNA-seq）
# ---------------------------------------------------------------------------
def run_part1a_maqc_seqc(entrez_map, symbol_map, gpl570_map: pd.DataFrame) -> Tuple[Dict[str, object], pd.DataFrame]:
    print("[Part 1A] Analyzing MAQC/SEQC Matched-RNA Triad (TaqMan qPCR vs Affymetrix vs Illumina RNA-seq)...", flush=True)
    mdir = DATA_S1 / "maqc_seqc"

    # 1. 解析 GPL4097 TaqMan 平台注释
    taq_rows = []
    lines = (mdir / "GPL4097_full.soft.txt").read_text(encoding="utf-8", errors="replace").splitlines()
    in_tab = False
    for l in lines:
        if l.startswith("!platform_table_begin"):
            in_tab = True
            continue
        if l.startswith("!platform_table_end"):
            break
        if in_tab:
            p = l.split("\t")
            if p[0] == "ID" or len(p) < 5:
                continue
            tid = p[0].strip()
            sym = p[1].strip()
            assay = p[2].strip()
            nms = re.findall(r"N[MR]_\d+", p[4])
            info = symbol_map.get(sym.upper())
            if info and info["ensembl_id"] and nms:
                taq_rows.append(
                    {
                        "taq_id": tid,
                        "assay_id": assay,
                        "symbol": info["symbol"],
                        "ensembl_id": info["ensembl_id"],
                        "refseq_list": nms,
                    }
                )
    taq_meta = pd.DataFrame(taq_rows).drop_duplicates("ensembl_id")

    # 2. 读取 TaqMan 矩阵 (2^-deltaCt -> log2)
    taq_raw, taq_titles = load_series_matrix_with_titles(mdir / "GSE5350-GPL4097_series_matrix.txt.gz")
    taq_cols = {grp: [g for g, t in taq_titles.items() if re.search(rf"_{grp}\d+$", t)] for grp in ["A", "B", "C", "D"]}
    # 用所有非缺失阳性值求各组均值（先 log2(val) -> -deltaCt；保留每组至少 3/4 个有效检测值）
    taq_log2 = np.log2(taq_raw.where(taq_raw > 0))
    taq_means = pd.DataFrame(index=taq_meta["ensembl_id"].values)
    taq_valid_mask = pd.Series(True, index=taq_meta["ensembl_id"].values)
    for grp in ["A", "B", "C", "D"]:
        sub = taq_log2.loc[taq_meta["taq_id"].values, taq_cols[grp]]
        sub.index = taq_meta["ensembl_id"].values
        taq_means[f"qPCR_{grp}"] = sub.mean(axis=1)
        taq_valid_mask &= (sub.notna().sum(axis=1) >= 3)

    # 3. 读取 Affymetrix GPL570 (MAQC_AFX_1_.. 到 _6_..，同时留存 Site 1 vs Site 2 同平台对照)
    afx_raw, afx_titles = load_series_matrix_with_titles(mdir / "GSE5350-GPL570_series_matrix.txt.gz")
    afx_log2_probe = np.log2(np.maximum(afx_raw, 1e-6))
    afx_gene, _ = collapse_probes_max_mean(afx_log2_probe, gpl570_map)

    afx_means = pd.DataFrame(index=afx_gene.index)
    for grp in ["A", "B", "C", "D"]:
        cols_all = [g for g, t in afx_titles.items() if re.search(rf"MAQC_AFX_[1-6]_{grp}\d+$", t)]
        cols_s1 = [g for g, t in afx_titles.items() if re.search(rf"MAQC_AFX_1_{grp}\d+$", t)]
        cols_s2 = [g for g, t in afx_titles.items() if re.search(rf"MAQC_AFX_2_{grp}\d+$", t)]
        afx_means[f"AFX_{grp}"] = afx_gene[cols_all].mean(axis=1)
        afx_means[f"AFX_S1_{grp}"] = afx_gene[cols_s1].mean(axis=1)
        afx_means[f"AFX_S2_{grp}"] = afx_gene[cols_s2].mean(axis=1)

    # 4. 读取 SEQC Illumina RNA-seq (BGI 与 MAY 两个独立测序中心，按 RefSeq NM 汇总到基因后计算 log2(CPM+1))
    def load_seqc_site(fpath: Path, prefix: str) -> pd.DataFrame:
        df = pd.read_csv(fpath, sep="\t", index_col=0)
        # 按样品组 A/B/C/D 合并原始计数 -> 群体级 CPM（规避单泳道深度极低噪声）
        grp_counts = {}
        for grp in ["A", "B", "C", "D"]:
            cols = [c for c in df.columns if f"_{grp}_" in c]
            grp_counts[grp] = df[cols].sum(axis=1)
        g_df = pd.DataFrame(grp_counts)
        cpm = g_df.div(g_df.sum(axis=0), axis=1) * 1e6
        # 将属于同一 TaqMan 基因的 RefSeq NM 列表求和（合并该基因全部匹配转录本 CPM）
        out = {}
        idx_set = set(cpm.index)
        for _, r in taq_meta.iterrows():
            hits = [nm for nm in r["refseq_list"] if nm in idx_set]
            if hits:
                out[r["ensembl_id"]] = np.log2(cpm.loc[hits].sum(axis=0) + 1.0)
        res = pd.DataFrame.from_dict(out, orient="index")
        res.columns = [f"{prefix}_{g}" for g in ["A", "B", "C", "D"]]
        return res

    rna_bgi = load_seqc_site(mdir / "GSE47774_SEQC_ILM_BGI.txt.gz", "RNA_BGI")
    rna_may = load_seqc_site(mdir / "GSE47774_SEQC_ILM_MAY.txt.gz", "RNA_MAY")

    # 合并三平台共同基因（且在 TaqMan 中有效检出）
    common = sorted(set(taq_means.index[taq_valid_mask]) & set(afx_means.index) & set(rna_bgi.index) & set(rna_may.index))
    tri = pd.concat(
        [
            taq_meta.set_index("ensembl_id").loc[common, ["symbol", "assay_id"]],
            taq_means.loc[common],
            afx_means.loc[common],
            rna_bgi.loc[common],
            rna_may.loc[common],
        ],
        axis=1,
    )
    tri.index.name = "ensembl_id"

    # 计算两中心均值的 RNA-seq
    for grp in ["A", "B", "C", "D"]:
        tri[f"RNA_{grp}"] = 0.5 * (tri[f"RNA_BGI_{grp}"] + tri[f"RNA_MAY_{grp}"])

    # 计算 4 档渐进差异对比的 log2FC
    contrasts = [
        ("A_vs_B", "A", "B", "极端差异 (UHRR vs Brain)"),
        ("C_vs_D", "C", "D", "中等差异 (75:25 vs 25:75)"),
        ("A_vs_C", "A", "C", "温和差异 (100%A vs 75%A)"),
        ("B_vs_D", "B", "D", "温和差异 (100%B vs 75%B)"),
    ]
    for cname, g1, g2, _ in contrasts:
        tri[f"FC_qPCR_{cname}"] = tri[f"qPCR_{g1}"] - tri[f"qPCR_{g2}"]
        tri[f"FC_AFX_{cname}"] = tri[f"AFX_{g1}"] - tri[f"AFX_{g2}"]
        tri[f"FC_AFX_S1_{cname}"] = tri[f"AFX_S1_{g1}"] - tri[f"AFX_S1_{g2}"]
        tri[f"FC_AFX_S2_{cname}"] = tri[f"AFX_S2_{g1}"] - tri[f"AFX_S2_{g2}"]
        tri[f"FC_RNA_{cname}"] = tri[f"RNA_{g1}"] - tri[f"RNA_{g2}"]
        tri[f"FC_RNA_BGI_{cname}"] = tri[f"RNA_BGI_{g1}"] - tri[f"RNA_BGI_{g2}"]
        tri[f"FC_RNA_MAY_{cname}"] = tri[f"RNA_MAY_{g1}"] - tri[f"RNA_MAY_{g2}"]

    tri.to_csv(OUT_DIR / "part1a_maqc_seqc_3platform_matched_genes.csv", encoding="utf-8-sig")

    # 汇总三平台两两对比指标（跨 4 个对比场景 + 单样本绝对定量 + 小差异区子集）
    def pair_metrics(x: pd.Series, y: pd.Series) -> Dict[str, float]:
        xv, yv = x.to_numpy(dtype=float), y.to_numpy(dtype=float)
        m = np.isfinite(xv) & np.isfinite(yv)
        xv, yv = xv[m], yv[m]
        pr = float(stats.pearsonr(xv, yv).statistic)
        sr = float(stats.spearmanr(xv, yv).statistic)
        slope = float(np.polyfit(xv, yv, 1)[0])
        orth = orthogonal_slope(xv, yv)
        sign_agree = float(((xv * yv) > 0).mean() * 100.0)
        non_conc_1 = float((np.abs(xv - yv) > 1.0).mean() * 100.0)
        non_conc_05 = float((np.abs(xv - yv) > 0.5).mean() * 100.0)
        return {
            "n": int(len(xv)),
            "pearson_r": round(pr, 4),
            "spearman_rho": round(sr, 4),
            "ols_slope": round(slope, 4),
            "orth_slope": round(orth, 4),
            "sign_agree_pct": round(sign_agree, 2),
            "pct_abs_diff_gt_1": round(non_conc_1, 2),
            "pct_abs_diff_gt_05": round(non_conc_05, 2),
        }

    contrast_summary = []
    for cname, g1, g2, label in contrasts:
        row = {
            "contrast": cname,
            "label": label,
            "qPCR_vs_RNA": pair_metrics(tri[f"FC_qPCR_{cname}"], tri[f"FC_RNA_{cname}"]),
            "qPCR_vs_AFX": pair_metrics(tri[f"FC_qPCR_{cname}"], tri[f"FC_AFX_{cname}"]),
            "RNA_vs_AFX": pair_metrics(tri[f"FC_RNA_{cname}"], tri[f"FC_AFX_{cname}"]),
            "Within_RNA_BGI_vs_MAY": pair_metrics(tri[f"FC_RNA_BGI_{cname}"], tri[f"FC_RNA_MAY_{cname}"]),
            "Within_AFX_S1_vs_S2": pair_metrics(tri[f"FC_AFX_S1_{cname}"], tri[f"FC_AFX_S2_{cname}"]),
        }
        contrast_summary.append(row)

    # 按真实 qPCR 变化幅度分层（A vs B 中的小变化 vs 中等变化 vs 极端变化）
    abs_qpcr_ab = tri["FC_qPCR_A_vs_B"].abs()
    fc_regime_rows = []
    for rlbl, mask in [
        ("微弱变化 (|qPCR FC| < 0.5)", abs_qpcr_ab < 0.5),
        ("轻中变化 (0.5 ≤ |qPCR FC| < 1.5)", (abs_qpcr_ab >= 0.5) & (abs_qpcr_ab < 1.5)),
        ("强差异 (1.5 ≤ |qPCR FC| < 3.0)", (abs_qpcr_ab >= 1.5) & (abs_qpcr_ab < 3.0)),
        ("极端差异 (|qPCR FC| ≥ 3.0)", abs_qpcr_ab >= 3.0),
    ]:
        sub = tri[mask]
        fc_regime_rows.append(
            {
                "regime": rlbl,
                "n_genes": int(len(sub)),
                "qPCR_vs_RNA": pair_metrics(sub["FC_qPCR_A_vs_B"], sub["FC_RNA_A_vs_B"]),
                "qPCR_vs_AFX": pair_metrics(sub["FC_qPCR_A_vs_B"], sub["FC_AFX_A_vs_B"]),
                "RNA_vs_AFX": pair_metrics(sub["FC_RNA_A_vs_B"], sub["FC_AFX_A_vs_B"]),
            }
        )

    # 单样本内绝对丰度排序一致性（Sample A 内、Sample B 内跨基因）
    abs_sample_summary = {}
    for grp in ["A", "B"]:
        abs_sample_summary[grp] = {
            "qPCR_vs_RNA_rho": round(float(stats.spearmanr(tri[f"qPCR_{grp}"], tri[f"RNA_{grp}"]).statistic), 4),
            "qPCR_vs_AFX_rho": round(float(stats.spearmanr(tri[f"qPCR_{grp}"], tri[f"AFX_{grp}"]).statistic), 4),
            "RNA_vs_AFX_rho": round(float(stats.spearmanr(tri[f"RNA_{grp}"], tri[f"AFX_{grp}"]).statistic), 4),
            "Within_RNA_BGI_vs_MAY_rho": round(float(stats.spearmanr(tri[f"RNA_BGI_{grp}"], tri[f"RNA_MAY_{grp}"]).statistic), 4),
            "Within_AFX_S1_vs_S2_rho": round(float(stats.spearmanr(tri[f"AFX_S1_{grp}"], tri[f"AFX_S2_{grp}"]).statistic), 4),
        }

    # 按表达丰度四分位分层（基于 Sample A+B 平均 qPCR 水平）
    tri["qPCR_mean_AB"] = 0.5 * (tri["qPCR_A"] + tri["qPCR_B"])
    tri["qPCR_abund_q"] = pd.qcut(tri["qPCR_mean_AB"], 4, labels=["Q1 (低丰度)", "Q2 (中低)", "Q3 (中高)", "Q4 (高丰度)"])
    qpcr_q_rows = []
    for ql, sub in tri.groupby("qPCR_abund_q", observed=True):
        qpcr_q_rows.append(
            {
                "quartile": str(ql),
                "n_genes": int(len(sub)),
                "qPCR_vs_RNA_r_AB": round(float(stats.pearsonr(sub["FC_qPCR_A_vs_B"], sub["FC_RNA_A_vs_B"]).statistic), 4),
                "qPCR_vs_AFX_r_AB": round(float(stats.pearsonr(sub["FC_qPCR_A_vs_B"], sub["FC_AFX_A_vs_B"]).statistic), 4),
                "qPCR_vs_RNA_r_AC": round(float(stats.pearsonr(sub["FC_qPCR_A_vs_C"], sub["FC_RNA_A_vs_C"]).statistic), 4),
                "qPCR_vs_AFX_r_AC": round(float(stats.pearsonr(sub["FC_qPCR_A_vs_C"], sub["FC_AFX_A_vs_C"]).statistic), 4),
                "qPCR_vs_AFX_slope_AB": round(float(np.polyfit(sub["FC_qPCR_A_vs_B"], sub["FC_AFX_A_vs_B"], 1)[0]), 4),
                "qPCR_vs_RNA_slope_AB": round(float(np.polyfit(sub["FC_qPCR_A_vs_B"], sub["FC_RNA_A_vs_B"], 1)[0]), 4),
            }
        )

    # 额外敏感性检验：剔除任一条件完全未检出 (CPM < 1) 的 ON/OFF 极值基因，消除 log2(CPM+1) 零底压缩干扰
    both_expr = tri[(tri["RNA_A"] >= 1.0) & (tri["RNA_B"] >= 1.0)]
    both_expr_summary = {
        "n_genes": int(len(both_expr)),
        "A_vs_B_qPCR_vs_RNA": pair_metrics(both_expr["FC_qPCR_A_vs_B"], both_expr["FC_RNA_A_vs_B"]),
        "A_vs_B_qPCR_vs_AFX": pair_metrics(both_expr["FC_qPCR_A_vs_B"], both_expr["FC_AFX_A_vs_B"]),
        "A_vs_B_RNA_vs_AFX": pair_metrics(both_expr["FC_RNA_A_vs_B"], both_expr["FC_AFX_A_vs_B"]),
        "A_vs_C_qPCR_vs_RNA": pair_metrics(both_expr["FC_qPCR_A_vs_C"], both_expr["FC_RNA_A_vs_C"]),
        "A_vs_C_qPCR_vs_AFX": pair_metrics(both_expr["FC_qPCR_A_vs_C"], both_expr["FC_AFX_A_vs_C"]),
        "A_vs_C_RNA_vs_AFX": pair_metrics(both_expr["FC_RNA_A_vs_C"], both_expr["FC_AFX_A_vs_C"]),
    }

    res1a = {
        "n_shared_triad_genes": len(tri),
        "contrasts": contrast_summary,
        "both_expressed_sensitivity": both_expr_summary,
        "fc_regimes_AB": fc_regime_rows,
        "within_sample_abundance": abs_sample_summary,
        "abundance_quartiles": qpcr_q_rows,
    }
    return res1a, tri


# ---------------------------------------------------------------------------
# PART 1B: 纯化单一静息外周血细胞大队列（ImmVar vs GSE137143 & Monaco GSE107011）
# ---------------------------------------------------------------------------
def load_gse137143_hd_rsem() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    读取 43 例 GSE137143 健康供体 RSEM 文件，返回 (tpm_df, count_df, gene_features_df, sample_meta_df)。
    """
    rdir = DATA_S1 / "immune/gse137143_hd"
    files = sorted(rdir.glob("*.genes.results.txt.gz"))
    tpm_dict: Dict[str, pd.Series] = {}
    cnt_dict: Dict[str, pd.Series] = {}
    meta_rows = []
    gene_feat = None

    # Forensic lineage-marker QC: exclude 3 GEO sample-swapped files in GSE137143
    # (GSM4071888 84917a-CD14 has CD3D=190 TPM / CD14=4.85 TPM; GSM4071889 84917a-CD4 has CD14=956 TPM / CD3D=0.59 TPM;
    #  GSM4071933 87317a-CD14 has CD3D=219 TPM / CD14=2.52 TPM) -> leaves 20 verified CD14+ & 20 verified CD4+ T cells.
    SWAPPED_GSMS = {"GSM4071888", "GSM4071889", "GSM4071933"}

    for fp in files:
        # 例：GSM4071521_13311d-CD14.genes.results.txt.gz
        m = re.match(r"^(GSM\d+)_([^-]+)-(CD\d+)\.genes\.results\.txt\.gz$", fp.name)
        if not m:
            continue
        gsm, donor, cell = m.group(1), m.group(2), m.group(3)
        if gsm in SWAPPED_GSMS:
            continue
        df = pd.read_csv(fp, sep="\t")
        ens = df["gene_id"].astype(str).str.extract(r"^(ENSG\d+)")[0]
        df["ensembl_id"] = ens
        df = df.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id").set_index("ensembl_id")

        if gene_feat is None:
            n_iso = df["transcript_id(s)"].astype(str).apply(lambda s: len(s.split(",")) if s else 1)
            gene_feat = pd.DataFrame(
                {
                    "rsem_length": df["length"].astype(float),
                    "rsem_eff_length": df["effective_length"].astype(float),
                    "n_isoforms": n_iso.astype(int),
                },
                index=df.index,
            )
        col_id = f"{donor}_{cell}"
        tpm_dict[col_id] = df["TPM"].astype(float)
        cnt_dict[col_id] = df["expected_count"].astype(float)
        meta_rows.append({"col_id": col_id, "gsm": gsm, "donor": donor, "cell_type": cell})

    tpm_df = pd.DataFrame(tpm_dict)
    cnt_df = pd.DataFrame(cnt_dict)
    meta_df = pd.DataFrame(meta_rows)
    return tpm_df, cnt_df, gene_feat, meta_df


def run_part1b_resting_immune(entrez_map, ensembl_map) -> Tuple[Dict[str, object], pd.DataFrame, pd.DataFrame, List[Dict[str, object]]]:
    print("[Part 1B] Analyzing Purified Quiescent Peripheral Blood Cohorts (ImmVar vs GSE137143 vs Monaco)...", flush=True)
    idir = DATA_S1 / "immune"

    # 1. GPL6244 注释与 ImmVar 表达矩阵 (线性 RMA -> log2)
    gpl6244_map, gpl6244_qc = load_gpl_annot_clean(idir / "GPL6244.annot.gz", entrez_map)
    imm_manifest = pd.read_csv(AUDIT_EXT / "clean_stage1_immvar_dedup.csv")

    raw_cd4, _ = load_series_matrix_with_titles(idir / "GSE56033_series_matrix.txt.gz")
    raw_cd14, _ = load_series_matrix_with_titles(idir / "GSE56034_series_matrix.txt.gz")
    log2_cd4_p = np.log2(np.maximum(raw_cd4, 1e-6))
    log2_cd14_p = np.log2(np.maximum(raw_cd14, 1e-6))
    gene_imm_cd4, n_probes_6244 = collapse_probes_max_mean(log2_cd4_p, gpl6244_map)
    gene_imm_cd14, _ = collapse_probes_max_mean(log2_cd14_p, gpl6244_map)

    # 2. 提取 ImmVar CD14+ 同批次严格技术重复（TR1 vs TR2）配对，评估纯化静息细胞同芯片平台的技术天花板
    man_cd14 = imm_manifest[imm_manifest["gse"] == "GSE56034"].copy()
    tr_rows_14 = man_cd14[man_cd14["replicate_class"] == "TechRep"]
    tr_pairs_a, tr_pairs_b = [], []
    for donor, grp in tr_rows_14.groupby("donor_id"):
        gsms_tr = [g for g in grp["gsm"].tolist() if g in gene_imm_cd14.columns]
        if len(gsms_tr) >= 2:
            tr_pairs_a.append(gsms_tr[0])
            tr_pairs_b.append(gsms_tr[1])

    # 3. 提取 371 例同人双细胞配对健康供体（CD14+ 单核 vs Naive CD4+ T）
    man_cd4 = imm_manifest[(imm_manifest["gse"] == "GSE56033") & (imm_manifest["keep_unique_donor"] == "YES")]
    man_cd14_u = imm_manifest[(imm_manifest["gse"] == "GSE56034") & (imm_manifest["keep_unique_donor"] == "YES")]
    cd4_map = man_cd4.set_index("donor_id")["gsm"].to_dict()
    cd14_map = man_cd14_u.set_index("donor_id")["gsm"].to_dict()
    paired_donors = sorted(set(cd4_map.keys()) & set(cd14_map.keys()))
    imm_cd14_cols = [cd14_map[d] for d in paired_donors if cd14_map[d] in gene_imm_cd14.columns and cd4_map[d] in gene_imm_cd4.columns]
    imm_cd4_cols = [cd4_map[d] for d in paired_donors if cd14_map[d] in gene_imm_cd14.columns and cd4_map[d] in gene_imm_cd4.columns]

    # 4. 读取 GSE137143 HD Bulk RNA-seq (22 CD14+ + 21 CD4+)
    r137_tpm, r137_cnt, rsem_feat, r137_meta = load_gse137143_hd_rsem()
    r137_cd14_cols = r137_meta.loc[r137_meta["cell_type"] == "CD14", "col_id"].tolist()
    r137_cd4_cols = r137_meta.loc[r137_meta["cell_type"] == "CD4", "col_id"].tolist()
    # CPM 矩阵用于无长度偏倚对比
    r137_cpm = r137_cnt.div(r137_cnt.sum(axis=0), axis=1) * 1e6

    # 5. 读取 Monaco GSE107011 TPM（4 例经典单核 C_mono + 4 例 Naive CD4+ T）
    mon_raw = pd.read_csv(idir / "GSE107011_Processed_data_TPM.txt.gz", sep="\t", index_col=0)
    mon_raw.index = mon_raw.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
    mon_raw = mon_raw[~mon_raw.index.duplicated(keep="first")]
    mon_cd14_cols = [c for c in mon_raw.columns if c.endswith("_C_mono")]
    mon_cd4_cols = [c for c in mon_raw.columns if c.endswith("_CD4_naive")]

    # 共有洁净 Ensembl 基因集合
    common = sorted(set(gene_imm_cd14.index) & set(gene_imm_cd4.index) & set(r137_tpm.index) & set(mon_raw.index))
    print(f"      Stage 1B shared clean Ensembl genes (ImmVar x GSE137143 x Monaco): {len(common)}", flush=True)

    # 技术重复单基因相关性（ImmVar CD14+ 同批次 TR1 vs TR2）+ 样本内跨基因相关性
    tr_mat_a = gene_imm_cd14.loc[common, tr_pairs_a].to_numpy(dtype=float)
    tr_mat_b = gene_imm_cd14.loc[common, tr_pairs_b].to_numpy(dtype=float)
    tr_ws_rho = float(np.median([stats.spearmanr(tr_mat_a[:, j], tr_mat_b[:, j]).statistic for j in range(tr_mat_a.shape[1])]))
    tr_r, tr_ccc = rowwise_pearson_ccc(tr_mat_a, tr_mat_b)
    tr_mean = gene_imm_cd14.loc[common, tr_pairs_a].mean(axis=1).to_numpy()
    tr_df = pd.DataFrame(
        {
            "ensembl_id": common,
            "symbol": [ensembl_map.get(g, {}).get("symbol", "") for g in common],
            "mean_log2_CD14": tr_mean,
            "expr_quartile": pd.qcut(tr_mean, 4, labels=["Q1", "Q2", "Q3", "Q4"]),
            "techrep_pearson_r": tr_r,
            "techrep_ccc": tr_ccc,
        }
    )
    tr_df.to_csv(OUT_DIR / "part1b_immvar_cd14_techrep_ceiling.csv", index=False, encoding="utf-8-sig")

    # 差异表达：CD14+ 单核 vs CD4+ T (三套队列独立计算)
    imm_all = pd.concat([gene_imm_cd14.loc[common, imm_cd14_cols], gene_imm_cd4.loc[common, imm_cd4_cols]], axis=1)
    de_imm = compute_welch_de(imm_all, imm_cd14_cols, imm_cd4_cols)

    r137_log2tpm = np.log2(r137_tpm.loc[common] + 1.0)
    r137_log2cpm = np.log2(r137_cpm.loc[common] + 1.0)
    de_r137_tpm = compute_welch_de(r137_log2tpm, r137_cd14_cols, r137_cd4_cols)
    de_r137_cpm = compute_welch_de(r137_log2cpm, r137_cd14_cols, r137_cd4_cols)

    mon_log2tpm = np.log2(mon_raw.loc[common] + 1.0)
    de_mon = compute_welch_de(mon_log2tpm, mon_cd14_cols, mon_cd4_cols)

    # 汇总基因级总表
    m = pd.DataFrame(index=common)
    m.index.name = "ensembl_id"
    m["symbol"] = [ensembl_map.get(g, {}).get("symbol", "") for g in common]
    m["biotype"] = [ensembl_map.get(g, {}).get("biotype", "") for g in common]
    m["rsem_length"] = rsem_feat.loc[common, "rsem_length"]
    m["n_isoforms"] = rsem_feat.loc[common, "n_isoforms"]
    m["n_gpl6244_probes"] = n_probes_6244.reindex(common).fillna(1).astype(int)

    m["ImmVar_CD14_mean"] = de_imm["mean_a"]
    m["ImmVar_CD14_iqr"] = de_imm["iqr_a"]
    m["ImmVar_CD14_sd"] = de_imm["sd_a"]
    m["ImmVar_CD4_mean"] = de_imm["mean_b"]
    m["ImmVar_log2FC"] = de_imm["log2FC"]
    m["ImmVar_t"] = de_imm["t_stat"]
    m["ImmVar_pval"] = de_imm["pval"]
    m["ImmVar_fdr"] = de_imm["fdr"]

    m["R137_CD14_TPM_raw"] = r137_tpm.loc[common, r137_cd14_cols].mean(axis=1)
    m["R137_CD14_log2TPM"] = de_r137_tpm["mean_a"]
    m["R137_CD14_log2CPM"] = de_r137_cpm["mean_a"]
    m["R137_CD14_iqr"] = de_r137_tpm["iqr_a"]
    m["R137_CD14_sd"] = de_r137_tpm["sd_a"]
    m["R137_log2FC_TPM"] = de_r137_tpm["log2FC"]
    m["R137_log2FC_CPM"] = de_r137_cpm["log2FC"]
    m["R137_t"] = de_r137_tpm["t_stat"]
    m["R137_pval"] = de_r137_tpm["pval"]
    m["R137_fdr"] = de_r137_tpm["fdr"]

    m["Monaco_CD14_log2TPM"] = de_mon["mean_a"]
    m["Monaco_CD4_log2TPM"] = de_mon["mean_b"]
    m["Monaco_log2FC"] = de_mon["log2FC"]
    m["Monaco_t"] = de_mon["t_stat"]
    m["Monaco_pval"] = de_mon["pval"]
    m["Monaco_fdr"] = de_mon["fdr"]

    m.to_csv(OUT_DIR / "part1b_resting_immune_master_table.csv", encoding="utf-8-sig")

    # 分层归因分析（按精确 RSEM 基因长度、精确 RSEM 异构体数、表达丰度、生物类型）
    m["abund_bin"] = pd.cut(
        m["R137_CD14_TPM_raw"],
        bins=[-1, 0.5, 5.0, 30.0, 1e9],
        labels=["VeryLow (<0.5 TPM)", "Low (0.5-5)", "Med (5-30)", "High (>30 TPM)"],
    )
    m["iso_bin"] = pd.cut(
        m["n_isoforms"],
        bins=[0, 1, 4, 10, 1000],
        labels=["1 isoform", "2-4 isoforms", "5-10 isoforms", ">10 isoforms"],
    )
    m["len_bin"] = pd.qcut(m["rsem_length"], 3, labels=["Short (T1)", "Medium (T2)", "Long (T3)"])
    m["biotype_bin"] = np.where(m["biotype"] == "protein-coding", "protein-coding", "ncRNA/other")

    strat_rows: List[Dict[str, object]] = []
    for grp_name, col in [
        ("表达丰度", "abund_bin"),
        ("RSEM 异构体数", "iso_bin"),
        ("RSEM 基因长度", "len_bin"),
        ("基因类型", "biotype_bin"),
    ]:
        for val, sub in m.groupby(col, observed=True):
            if len(sub) < 50:
                continue
            rho_ab_arr_rna = float(stats.spearmanr(sub["ImmVar_CD14_mean"], sub["R137_CD14_log2TPM"]).statistic)
            rho_ab_rna_rna = float(stats.spearmanr(sub["R137_CD14_log2TPM"], sub["Monaco_CD14_log2TPM"]).statistic)
            rho_fc_arr_rna = float(stats.spearmanr(sub["ImmVar_log2FC"], sub["R137_log2FC_TPM"]).statistic)
            rho_fc_rna_rna = float(stats.spearmanr(sub["R137_log2FC_TPM"], sub["Monaco_log2FC"]).statistic)
            slope_arr_rna = float(np.polyfit(sub["R137_log2FC_TPM"], sub["ImmVar_log2FC"], 1)[0])
            strat_rows.append(
                {
                    "stratum_group": grp_name,
                    "stratum_value": str(val),
                    "n_genes": int(len(sub)),
                    "rho_abund_ImmVar_vs_R137": round(rho_ab_arr_rna, 4),
                    "rho_abund_R137_vs_Monaco": round(rho_ab_rna_rna, 4),
                    "rho_fc_ImmVar_vs_R137": round(rho_fc_arr_rna, 4),
                    "rho_fc_R137_vs_Monaco": round(rho_fc_rna_rna, 4),
                    "ols_slope_ImmVar_on_R137": round(slope_arr_rna, 4),
                }
            )
    pd.DataFrame(strat_rows).to_csv(OUT_DIR / "part1b_stratified_discordance.csv", index=False, encoding="utf-8-sig")

    # CAT 曲线 & RBO (CD14+ vs CD4+ T)：严格按 |t_stat| 降序排序（避免 N=371 时 pval 下溢至 0.0 产生字母序平局假象！）
    rank_imm = m["ImmVar_t"].abs().sort_values(ascending=False).index.tolist()
    rank_r137 = m["R137_t"].abs().sort_values(ascending=False).index.tolist()
    rank_mon = m["Monaco_t"].abs().sort_values(ascending=False).index.tolist()
    # 同时记录按 |log2FC| 降序排序的 CAT 曲线
    rank_imm_fc = m["ImmVar_log2FC"].abs().sort_values(ascending=False).index.tolist()
    rank_r137_fc = m["R137_log2FC_TPM"].abs().sort_values(ascending=False).index.tolist()
    ks = [25, 50, 100, 200, 500, 1000]
    cat_imm_r137 = compute_cat_curve(rank_imm, rank_r137, ks)
    cat_r137_mon = compute_cat_curve(rank_r137, rank_mon, ks)
    cat_imm_r137_fc = compute_cat_curve(rank_imm_fc, rank_r137_fc, ks)
    rbo_imm_r137 = compute_rbo(rank_imm, rank_r137)
    rbo_r137_mon = compute_rbo(rank_r137, rank_mon)

    # 提取技术重复中表现最高的阳性对照基因（如 Y 染色体性别基因与 CNV 基因 GSTM1）
    top_pos_tr = tr_df.sort_values("techrep_pearson_r", ascending=False).head(6)[["symbol", "techrep_pearson_r"]].to_dict("records")

    exp = m[m["R137_CD14_TPM_raw"] >= 1.0]
    res1b = {
        "gpl6244_qc": gpl6244_qc,
        "n_shared_genes": len(m),
        "n_expressed_cd14_tpm1": int(len(exp)),
        "n_immvar_paired_donors": len(imm_cd14_cols),
        "n_immvar_cd14_techrep_pairs": len(tr_pairs_a),
        "n_r137_hd_cd14": len(r137_cd14_cols),
        "n_r137_hd_cd4": len(r137_cd4_cols),
        "n_monaco_c_mono": len(mon_cd14_cols),
        "n_monaco_naive_cd4": len(mon_cd4_cols),
        "techrep_ceiling": {
            "within_sample_spearman_median": round(tr_ws_rho, 4),
            "median_r": round(float(tr_df["techrep_pearson_r"].median()), 4),
            "median_ccc": round(float(tr_df["techrep_ccc"].median()), 4),
            "pct_r_lt_05": round(100.0 * float((tr_df["techrep_pearson_r"] < 0.5).mean()), 2),
            "pct_r_lt_08": round(100.0 * float((tr_df["techrep_pearson_r"] < 0.8).mean()), 2),
            "top_positive_controls": [{k: (round(float(v), 4) if isinstance(v, float) else v) for k, v in d.items()} for d in top_pos_tr],
            "quartiles": {
                q: round(float(tr_df.loc[tr_df["expr_quartile"] == q, "techrep_pearson_r"].median()), 4)
                for q in ["Q1", "Q2", "Q3", "Q4"]
            },
        },
        "cd14_abundance_and_dispersion": {
            "rho_abund_ImmVar_vs_R137_TPM": round(float(stats.spearmanr(m["ImmVar_CD14_mean"], m["R137_CD14_log2TPM"]).statistic), 4),
            "rho_abund_ImmVar_vs_R137_CPM": round(float(stats.spearmanr(m["ImmVar_CD14_mean"], m["R137_CD14_log2CPM"]).statistic), 4),
            "rho_abund_ImmVar_vs_Monaco_TPM": round(float(stats.spearmanr(m["ImmVar_CD14_mean"], m["Monaco_CD14_log2TPM"]).statistic), 4),
            "rho_abund_R137_vs_Monaco_TPM_samePlatform": round(float(stats.spearmanr(m["R137_CD14_log2TPM"], m["Monaco_CD14_log2TPM"]).statistic), 4),
            "rho_iqr_ImmVar_vs_R137_all": round(float(stats.spearmanr(m["ImmVar_CD14_iqr"], m["R137_CD14_iqr"]).statistic), 4),
            "rho_sd_ImmVar_vs_R137_expressed": round(float(stats.spearmanr(exp["ImmVar_CD14_sd"], exp["R137_CD14_sd"]).statistic), 4),
        },
        "lineage_de_cd14_vs_cd4": {
            "pearson_fc_ImmVar_vs_R137": round(float(stats.pearsonr(m["ImmVar_log2FC"], m["R137_log2FC_TPM"]).statistic), 4),
            "spearman_fc_ImmVar_vs_R137": round(float(stats.spearmanr(m["ImmVar_log2FC"], m["R137_log2FC_TPM"]).statistic), 4),
            "pearson_fc_ImmVar_vs_Monaco": round(float(stats.pearsonr(m["ImmVar_log2FC"], m["Monaco_log2FC"]).statistic), 4),
            "pearson_fc_R137_vs_Monaco_samePlatform": round(float(stats.pearsonr(m["R137_log2FC_TPM"], m["Monaco_log2FC"]).statistic), 4),
            "ols_slope_ImmVar_on_R137": round(float(np.polyfit(m["R137_log2FC_TPM"], m["ImmVar_log2FC"], 1)[0]), 4),
            "orth_slope_ImmVar_on_R137": round(orthogonal_slope(m["R137_log2FC_TPM"].to_numpy(), m["ImmVar_log2FC"].to_numpy()), 4),
            "ols_slope_ImmVar_on_Monaco": round(float(np.polyfit(m["Monaco_log2FC"], m["ImmVar_log2FC"], 1)[0]), 4),
            "rbo_ImmVar_vs_R137": round(rbo_imm_r137, 4),
            "rbo_R137_vs_Monaco": round(rbo_r137_mon, 4),
            "cat_ImmVar_vs_R137": cat_imm_r137,
            "cat_ImmVar_vs_R137_by_absFC": cat_imm_r137_fc,
            "cat_R137_vs_Monaco": cat_r137_mon,
        },
    }
    return res1b, m, tr_df, strat_rows


# ---------------------------------------------------------------------------
# SVG 出版级矢量绘图
# ---------------------------------------------------------------------------
def _svg_head(w: int, h: int, title: str) -> List[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>",
        '  text { font-family: "Segoe UI", Arial, "Microsoft YaHei", sans-serif; fill: #1e293b; }',
        "  .title { font-size: 15.5px; font-weight: 700; }",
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


def save_svg_fig1_maqc_gradient(res1a: Dict[str, object], out_path: Path) -> None:
    w, h = 940, 430
    svg = _svg_head(w, h, "MAQC/SEQC 3-Platform Concordance Collapse From Extreme to Subtle Contrasts")
    svg.append('<text x="24" y="28" class="title">Fig 1. 同管 RNA 三平台基准（qPCR / 芯片 / RNA-seq）：极端对照假象 vs 温和差异与幅度分层衰减</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：从极端对照 (A vs B) 降至温和差异 (A vs C / B vs D) 时的相关性对比；右：按真实 qPCR 变动幅度分层的跨平台相关性崩塌</text>')

    # 左面板：4 个对比场景的分组柱状图
    lx0, ly0, lw, lh = 62, 82, 410, 270
    contrasts = res1a["contrasts"]  # type: ignore[index]
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ly0 + lh - yv * lh
        svg.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{lx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    series_spec = [
        ("Within_RNA_BGI_vs_MAY", "#94a3b8", "同平台 RNA (BGI vs MAY)"),
        ("qPCR_vs_RNA", "#2563eb", "qPCR vs RNA-seq"),
        ("qPCR_vs_AFX", "#dc2626", "qPCR vs Microarray"),
        ("RNA_vs_AFX", "#7c3aed", "RNA-seq vs Microarray"),
    ]
    bw = 18
    for idx, c in enumerate(contrasts):
        cx = lx0 + (idx + 0.5) * (lw / len(contrasts))
        for j, (k, col, _) in enumerate(series_spec):
            val = max(0.0, float(c[k]["pearson_r"]))
            bx = cx + (j - 1.5) * (bw + 2) - bw / 2
            bh = val * lh
            svg.append(f'<rect x="{bx:.1f}" y="{ly0+lh-bh:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{ly0+lh-bh-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ly0+lh+17}" text-anchor="middle" class="tick" font-weight="600">{xml_escape(c["contrast"])}</text>')
    svg.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<text x="16" y="{ly0+lh/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 16 {ly0+lh/2:.1f})">log2FC Pearson r</text>')

    # 右面板：按 qPCR |log2FC| 变动幅度分层
    rx0, ry0, rw, rh = 525, 82, 390, 270
    regimes = res1a["fc_regimes_AB"]  # type: ignore[index]
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ry0 + rh - yv * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    r_spec = [
        ("qPCR_vs_RNA", "#2563eb"),
        ("qPCR_vs_AFX", "#dc2626"),
        ("RNA_vs_AFX", "#7c3aed"),
    ]
    bw2 = 22
    short_lbls = ["|FC|<0.5", "0.5-1.5", "1.5-3.0", "≥3.0"]
    for idx, r in enumerate(regimes):
        cx = rx0 + (idx + 0.5) * (rw / len(regimes))
        for j, (k, col) in enumerate(r_spec):
            val = max(0.0, float(r[k]["pearson_r"]))
            bx = cx + (j - 1.0) * (bw2 + 3) - bw2 / 2
            bh = val * rh
            svg.append(f'<rect x="{bx:.1f}" y="{ry0+rh-bh:.1f}" width="{bw2}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{bx+bw2/2:.1f}" y="{ry0+rh-bh-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ry0+rh+17}" text-anchor="middle" class="tick" font-weight="600">{xml_escape(short_lbls[idx])} (n={r["n_genes"]})</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')

    # 底部图例
    for j, (_, col, lbl) in enumerate(series_spec):
        xx = 110 + j * 205
        svg.append(f'<rect x="{xx}" y="395" width="12" height="12" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{xx+17}" y="405" class="tick">{xml_escape(lbl)}</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig2_maqc_scatters(tri: pd.DataFrame, out_path: Path) -> None:
    w, h = 950, 360
    svg = _svg_head(w, h, "MAQC/SEQC 3-Platform Pairwise log2FC Scatters (A vs C Moderate Contrast)")
    svg.append('<text x="24" y="28" class="title">Fig 2. 同管 RNA 三平台两两温和差异（A vs C）log2FC 散点与动态范围压缩</text>')
    svg.append('<text x="24" y="46" class="subtitle">蓝色虚线为理想 y=x，红线为实测 OLS 拟合斜率；直观呈现芯片压缩与三平台间非一致离群基因</text>')

    panels = [
        ("FC_qPCR_A_vs_C", "FC_RNA_A_vs_C", "TaqMan qPCR log2FC", "SEQC RNA-seq log2FC", 58, "#2563eb"),
        ("FC_qPCR_A_vs_C", "FC_AFX_A_vs_C", "TaqMan qPCR log2FC", "Affymetrix 芯片 log2FC", 365, "#dc2626"),
        ("FC_RNA_A_vs_C", "FC_AFX_A_vs_C", "SEQC RNA-seq log2FC", "Affymetrix 芯片 log2FC", 672, "#7c3aed"),
    ]
    pw, ph, py0, lim = 245, 235, 68, 3.0
    for cx_col, cy_col, xl, yl, px0, col in panels:
        x = tri[cx_col].to_numpy()
        y = tri[cy_col].to_numpy()
        pr = float(stats.pearsonr(x, y).statistic)
        sl, itc = np.polyfit(x, y, 1)

        def gx(v: float) -> float:
            return px0 + ((v + lim) / (2 * lim)) * pw

        def gy(v: float) -> float:
            return py0 + ph - ((v + lim) / (2 * lim)) * ph

        for v in [-2, -1, 0, 1, 2]:
            svg.append(f'<line x1="{gx(v):.1f}" y1="{py0}" x2="{gx(v):.1f}" y2="{py0+ph}" class="grid"/>')
            svg.append(f'<line x1="{px0}" y1="{gy(v):.1f}" x2="{px0+pw}" y2="{gy(v):.1f}" class="grid"/>')
            svg.append(f'<text x="{gx(v):.1f}" y="{py0+ph+14}" text-anchor="middle" class="tick">{v}</text>')
            svg.append(f'<text x="{px0-6}" y="{gy(v)+3:.1f}" text-anchor="end" class="tick">{v}</text>')
        svg.append(f'<line x1="{gx(-lim):.1f}" y1="{gy(-lim):.1f}" x2="{gx(lim):.1f}" y2="{gy(lim):.1f}" stroke="#2563eb" stroke-width="1.1" stroke-dasharray="4,3"/>')
        for xv, yv in zip(x, y):
            if -lim <= xv <= lim and -lim <= yv <= lim:
                svg.append(f'<circle cx="{gx(xv):.1f}" cy="{gy(yv):.1f}" r="1.7" fill="{col}" opacity="0.38"/>')
        yl_p, yr_p = max(-lim, min(lim, sl * (-lim) + itc)), max(-lim, min(lim, sl * lim + itc))
        svg.append(f'<line x1="{gx(-lim):.1f}" y1="{gy(yl_p):.1f}" x2="{gx(lim):.1f}" y2="{gy(yr_p):.1f}" stroke="#dc2626" stroke-width="1.8"/>')
        svg.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" class="axis"/>')
        svg.append(f'<rect x="{px0+6}" y="{py0+6}" width="132" height="36" fill="#ffffff" opacity="0.92" stroke="#cbd5e1" rx="3"/>')
        svg.append(f'<text x="{px0+12}" y="{py0+21}" class="anno" font-weight="700">r = {pr:.3f}</text>')
        svg.append(f'<text x="{px0+12}" y="{py0+36}" class="tick">OLS 斜率 = {sl:.3f}</text>')
        svg.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+34}" text-anchor="middle" class="axis-label">{xml_escape(xl)}</text>')
        svg.append(f'<text x="{px0-34}" y="{py0+ph/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {px0-34} {py0+ph/2:.1f})">{xml_escape(yl)}</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig3_resting_cd14(tr_df: pd.DataFrame, res1b: Dict[str, object], out_path: Path) -> None:
    w, h = 920, 420
    svg = _svg_head(w, h, "Purified Resting CD14+ Monocyte Technical Ceiling & Cross-Platform Concordance")
    svg.append('<text x="24" y="28" class="title">Fig 3. 纯化静息 CD14+ 单核细胞：芯片技术重复天花板 vs 跨平台丰度与变异度对比</text>')
    svg.append('<text x="24" y="47" class="subtitle">左：ImmVar CD14+ 单核技术重复 (TR) 单基因跨样本 Pearson r 分布；右：静息 CD14+ 内同平台与跨平台一致性对比</text>')

    # 左：TR 直方图
    lx0, ly0, lw, lh = 62, 78, 395, 270
    vals = tr_df["techrep_pearson_r"].dropna().to_numpy()
    bins = np.linspace(-0.6, 1.0, 33)
    hist, edges = np.histogram(vals, bins=bins)
    ymax = max(hist) * 1.12
    for t in np.linspace(0, ymax, 5):
        yy = ly0 + lh - (t / ymax) * lh
        svg.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{lx0-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{int(round(t))}</text>')
    for i, c in enumerate(hist):
        x1 = lx0 + (edges[i] - (-0.6)) / 1.6 * lw
        x2 = lx0 + (edges[i + 1] - (-0.6)) / 1.6 * lw
        bh = (c / ymax) * lh
        col = "#dc2626" if edges[i + 1] <= 0.5 else ("#f59e0b" if edges[i + 1] <= 0.8 else "#2563eb")
        svg.append(f'<rect x="{x1+0.5:.1f}" y="{ly0+lh-bh:.1f}" width="{max(1, x2-x1-1):.1f}" height="{bh:.1f}" fill="{col}" opacity="0.82"/>')
    med = float(np.median(vals))
    xm = lx0 + (med - (-0.6)) / 1.6 * lw
    svg.append(f'<line x1="{xm:.1f}" y1="{ly0}" x2="{xm:.1f}" y2="{ly0+lh}" stroke="#0f172a" stroke-width="1.6" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{xm-6:.1f}" y="{ly0+18}" text-anchor="end" class="anno" font-weight="700">中位 r = {med:.3f}</text>')
    svg.append(f'<text x="{lx0+10}" y="{ly0+40}" class="anno" fill="#dc2626">r &lt; 0.5 占比：{100*(vals<0.5).mean():.1f}%</text>')
    svg.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')
    svg.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    for xv in [-0.6, -0.2, 0.2, 0.6, 1.0]:
        xx = lx0 + (xv - (-0.6)) / 1.6 * lw
        svg.append(f'<text x="{xx:.1f}" y="{ly0+lh+17}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+38}" text-anchor="middle" class="axis-label">静息 CD14+ 芯片技术重复单基因 Pearson r</text>')

    # 右：横向条形图对比各项指标
    rx0, ry0, rw, rh = 640, 78, 250, 270
    ab = res1b["cd14_abundance_and_dispersion"]  # type: ignore[index]
    ld = res1b["lineage_de_cd14_vs_cd4"]  # type: ignore[index]
    bars = [
        ("同平台 RNA 丰度 (R137 vs Monaco)", ab["rho_abund_R137_vs_Monaco_TPM_samePlatform"], "#0d9488"),
        ("跨平台丰度 (ImmVar vs R137 TPM)", ab["rho_abund_ImmVar_vs_R137_TPM"], "#2563eb"),
        ("跨平台丰度 (ImmVar vs Monaco)", ab["rho_abund_ImmVar_vs_Monaco_TPM"], "#3b82f6"),
        ("同平台谱系 FC (R137 vs Monaco)", ld["pearson_fc_R137_vs_Monaco_samePlatform"], "#14b8a6"),
        ("跨平台谱系 FC (ImmVar vs R137)", ld["pearson_fc_ImmVar_vs_R137"], "#7c3aed"),
        ("跨平台 CD14 变异度 IQR (全基因)", ab["rho_iqr_ImmVar_vs_R137_all"], "#f59e0b"),
        ("跨平台 CD14 变异度 SD (TPM≥1)", ab["rho_sd_ImmVar_vs_R137_expressed"], "#dc2626"),
    ]
    row_h = rh / len(bars)
    for xv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = rx0 + xv * rw
        svg.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ry0+rh+17}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    for idx, (lbl, v, col) in enumerate(bars):
        yc = ry0 + (idx + 0.5) * row_h
        svg.append(f'<text x="{rx0-8}" y="{yc+4:.1f}" text-anchor="end" class="tick">{xml_escape(lbl)}</text>')
        bw = max(0.0, min(1.0, float(v))) * rw
        svg.append(f'<rect x="{rx0}" y="{yc-8:.1f}" width="{bw:.1f}" height="16" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{rx0+bw+5:.1f}" y="{yc+4:.1f}" class="tick" font-weight="600">{float(v):.3f}</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+38}" text-anchor="middle" class="axis-label">相关系数 (r / ρ)</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


def save_svg_fig4_immune_drivers(strat_rows: List[Dict[str, object]], out_path: Path) -> None:
    w, h = 920, 460
    svg = _svg_head(w, h, "Stage 1B Stratified Discordance Drivers (Abundance, RSEM Isoforms, Length, Biotype)")
    svg.append('<text x="24" y="28" class="title">Fig 4. 纯化静息免疫细胞跨平台分歧结构归因（按丰度、精确 RSEM 异构体数、基因长度与类型分层）</text>')
    svg.append('<text x="24" y="47" class="subtitle">蓝色：跨平台 CD14+ vs CD4+ T log2FC 相关 (ImmVar 芯片 vs GSE137143 RNA-seq)；绿色：同平台双 RNA-seq 参照</text>')

    x0, y0, pw, ph = 245, 72, 615, 340
    row_h = ph / max(len(strat_rows), 1)
    for xv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = x0 + xv * pw
        svg.append(f'<line x1="{xx:.1f}" y1="{y0}" x2="{xx:.1f}" y2="{y0+ph}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{y0+ph+16}" text-anchor="middle" class="tick">{xv:.1f}</text>')

    for idx, r in enumerate(strat_rows):
        yc = y0 + (idx + 0.5) * row_h
        lbl = xml_escape(f"{r['stratum_group']}: {r['stratum_value']} (n={r['n_genes']})")
        svg.append(f'<text x="{x0-8}" y="{yc+4:.1f}" text-anchor="end" class="tick">{lbl}</text>')
        v1 = max(0.0, float(r["rho_fc_ImmVar_vs_R137"]))
        v2 = max(0.0, float(r["rho_fc_R137_vs_Monaco"]))
        bh = min(9.5, row_h * 0.36)
        svg.append(f'<rect x="{x0}" y="{yc-bh-1:.1f}" width="{v1*pw:.1f}" height="{bh:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{x0+v1*pw+4:.1f}" y="{yc-1.5:.1f}" class="tick">{v1:.3f}</text>')
        svg.append(f'<rect x="{x0}" y="{yc+1:.1f}" width="{v2*pw:.1f}" height="{bh:.1f}" fill="#0d9488" rx="2"/>')
        svg.append(f'<text x="{x0+v2*pw+4:.1f}" y="{yc+bh+1.5:.1f}" class="tick">{v2:.3f}</text>')

    svg.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0+ph}" class="axis"/>')
    svg.append(f'<line x1="{x0}" y1="{y0+ph}" x2="{x0+pw}" y2="{y0+ph}" class="axis"/>')
    svg.append(f'<rect x="{x0+pw-255}" y="{y0+6}" width="12" height="10" fill="#2563eb"/><text x="{x0+pw-238}" y="{y0+15}" class="tick">跨平台: ImmVar 芯片 vs GSE137143 RNA-seq</text>')
    svg.append(f'<rect x="{x0+pw-255}" y="{y0+22}" width="12" height="10" fill="#0d9488"/><text x="{x0+pw-238}" y="{y0+31}" class="tick">同平台: GSE137143 vs Monaco RNA-seq</text>')
    svg.append(f'<text x="{x0+pw/2:.1f}" y="{y0+ph+36}" text-anchor="middle" class="axis-label">CD14+ 单核 vs CD4+ T log2FC Spearman ρ</text>')
    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


# ---------------------------------------------------------------------------
# 报告生成与主入口
# ---------------------------------------------------------------------------
def write_stage1_report(res1a: Dict[str, object], res1b: Dict[str, object], strat_rows: List[Dict[str, object]], out_path: Path) -> None:
    lines = [
        "# 第一阶段实证报告：三平台同管基准（qPCR / 芯片 / RNA-seq）与纯化静息外周血单一细胞大队列验证\n",
        "> **核心结论**：\n"
        "> 1. **在同管 RNA 三平台基准（MAQC/SEQC）中**，直接拆穿了“三者一致性很好”的经典错觉：极端差异（`A vs B`）掩盖了平台失真；一旦进入真实科研更常见的**温和/微弱变动区间（`|log2FC| < 1.5` 或 `A vs C`）**与**单样本绝对丰度**，RT-qPCR、Microarray、Bulk RNA-seq 三者之间两两一致性均大幅滑坡，且 Microarray 存在剧烈倍数压缩。\n"
        "> 2. **在纯化单一静息外周血细胞大队列（ImmVar 371 例同人配对 CD14+/Naive CD4+ T vs GSE137143 & Monaco Bulk RNA-seq）中**，即便彻底剥离了组织异质性与细胞周期增殖波动，**静息 CD14+ 单核细胞人群个体间变异度排序（IQR/SD）与芯片/测序的跨平台丰度、差异基因重合度仍呈现系统性分歧**，且受表达丰度、精确 RSEM 异构体复杂度与生物类型（ncRNA）显著驱动。\n",
        f"## 一、 Part 1A：同管 RNA 三平台配对基准（n = {res1a['n_shared_triad_genes']} 个共同 TaqMan / GPL570 / SEQC 基因）\n",
        "### 1.1 极端对照 vs 温和对照的跨平台相关性对比（`log2FC` Pearson r / OLS 斜率 / 方向一致率）\n",
        "| 对比场景 | 同平台 RNA (BGI vs MAY) | 同平台芯片 (Site1 vs Site2) | **qPCR vs RNA-seq** | **qPCR vs Microarray** | **RNA-seq vs Microarray** |",
        "| :--- | :--- | :--- | :--- | :--- | :--- |",
    ]
    for c in res1a["contrasts"]:  # type: ignore[index]
        lines.append(
            f"| `{c['contrast']}` {c['label']} | r={c['Within_RNA_BGI_vs_MAY']['pearson_r']:.3f} | r={c['Within_AFX_S1_vs_S2']['pearson_r']:.3f} | "
            f"**r={c['qPCR_vs_RNA']['pearson_r']:.3f}** (斜率 {c['qPCR_vs_RNA']['ols_slope']:.2f}, 同向 {c['qPCR_vs_RNA']['sign_agree_pct']:.1f}%) | "
            f"**r={c['qPCR_vs_AFX']['pearson_r']:.3f}** (斜率 {c['qPCR_vs_AFX']['ols_slope']:.2f}, 同向 {c['qPCR_vs_AFX']['sign_agree_pct']:.1f}%) | "
            f"**r={c['RNA_vs_AFX']['pearson_r']:.3f}** (斜率 {c['RNA_vs_AFX']['ols_slope']:.2f}, 同向 {c['RNA_vs_AFX']['sign_agree_pct']:.1f}%) |"
        )
    lines.append("")

    lines.append("### 1.2 按真实 qPCR 变化幅度分层（A vs B）——温和差异区间的一致性断崖\n")
    be = res1a["both_expressed_sensitivity"]  # type: ignore[index]
    lines.append(
        f"- **剔除 ON/OFF 零底基因后的纯净敏感性检验（两条件均 ≥ 1 CPM，n = {be['n_genes']}）**：\n"
        f"  - `A vs B`：qPCR vs RNA-seq **r = {be['A_vs_B_qPCR_vs_RNA']['pearson_r']:.3f}（OLS 斜率 {be['A_vs_B_qPCR_vs_RNA']['ols_slope']:.3f}）**；"
        f"qPCR vs 芯片 **r = {be['A_vs_B_qPCR_vs_AFX']['pearson_r']:.3f}（斜率 {be['A_vs_B_qPCR_vs_AFX']['ols_slope']:.3f}）**；"
        f"RNA-seq vs 芯片 **r = {be['A_vs_B_RNA_vs_AFX']['pearson_r']:.3f}（斜率 {be['A_vs_B_RNA_vs_AFX']['ols_slope']:.3f}）**。\n"
        f"  - `A vs C`（温和差异）：qPCR vs RNA-seq **r = {be['A_vs_C_qPCR_vs_RNA']['pearson_r']:.3f}**（同向 {be['A_vs_C_qPCR_vs_RNA']['sign_agree_pct']:.1f}%），"
        f"qPCR vs 芯片 **r = {be['A_vs_C_qPCR_vs_AFX']['pearson_r']:.3f}**（同向 {be['A_vs_C_qPCR_vs_AFX']['sign_agree_pct']:.1f}%）。\n"
    )
    lines.append(r"| 真实变动幅度区间（以 qPCR 为标尺） | 基因数 | qPCR vs RNA-seq (r / 同向% / \|ΔFC\|>0.5%) | qPCR vs Microarray (r / 同向% / \|ΔFC\|>0.5%) | RNA-seq vs Microarray (r / 同向%) |")
    lines.append("| :--- | ---: | :--- | :--- | :--- |")
    for r in res1a["fc_regimes_AB"]:  # type: ignore[index]
        qr, qa, ra = r["qPCR_vs_RNA"], r["qPCR_vs_AFX"], r["RNA_vs_AFX"]
        lines.append(
            f"| {r['regime']} | {r['n_genes']} | **r={qr['pearson_r']:.3f}** / {qr['sign_agree_pct']:.1f}% / {qr['pct_abs_diff_gt_05']:.1f}% | "
            f"**r={qa['pearson_r']:.3f}** / {qa['sign_agree_pct']:.1f}% / {qa['pct_abs_diff_gt_05']:.1f}% | "
            f"**r={ra['pearson_r']:.3f}** / {ra['sign_agree_pct']:.1f}% |"
        )
    lines.append("")

    ws = res1a["within_sample_abundance"]  # type: ignore[index]
    lines.append("### 1.3 单样本内绝对丰度排序一致性（Spearman ρ）")
    lines.append(
        f"- **Sample A（UHRR）**：同平台 RNA = **{ws['A']['Within_RNA_BGI_vs_MAY_rho']:.4f}**、同平台芯片 = **{ws['A']['Within_AFX_S1_vs_S2_rho']:.4f}**；"
        f"跨平台骤降至 **qPCR vs RNA-seq = {ws['A']['qPCR_vs_RNA_rho']:.4f}**、**qPCR vs 芯片 = {ws['A']['qPCR_vs_AFX_rho']:.4f}**、**RNA-seq vs 芯片 = {ws['A']['RNA_vs_AFX_rho']:.4f}**。"
    )
    lines.append(
        f"- **Sample B（Brain）**：同平台 RNA = **{ws['B']['Within_RNA_BGI_vs_MAY_rho']:.4f}**、同平台芯片 = **{ws['B']['Within_AFX_S1_vs_S2_rho']:.4f}**；"
        f"跨平台为 **qPCR vs RNA-seq = {ws['B']['qPCR_vs_RNA_rho']:.4f}**、**qPCR vs 芯片 = {ws['B']['qPCR_vs_AFX_rho']:.4f}**、**RNA-seq vs 芯片 = {ws['B']['RNA_vs_AFX_rho']:.4f}**。"
    )
    lines.append("- 矢量图：`figures/fig1_maqc_3platform_gradient.svg`、`figures/fig2_maqc_3platform_scatter.svg`\n")

    # Part 1B
    tr = res1b["techrep_ceiling"]  # type: ignore[index]
    ab = res1b["cd14_abundance_and_dispersion"]  # type: ignore[index]
    ld = res1b["lineage_de_cd14_vs_cd4"]  # type: ignore[index]
    lines.append(f"## 二、 Part 1B：纯化单一静息外周血细胞大队列实证（共享洁净 Ensembl 基因 n = {res1b['n_shared_genes']:,}）\n")
    lines.append(
        f"- **队列构成**：ImmVar 芯片（`GPL6244`，**{res1b['n_immvar_paired_donors']} 位同人配对健康供体** CD14+ 单核 & Naive CD4+ T + **{res1b['n_immvar_cd14_techrep_pairs']} 对 CD14+ 技术重复**）"
        f" vs `GSE137143` Bulk RNA-seq（**{res1b['n_r137_hd_cd14']} 例 HD CD14+ 单核 + {res1b['n_r137_hd_cd4']} 例 HD CD4+ T**）"
        f" vs Monaco `GSE107011` Bulk RNA-seq（**{res1b['n_monaco_c_mono']} 例经典单核 + {res1b['n_monaco_naive_cd4']} 例 Naive CD4+ T**）。"
    )
    pos_str = "、".join(f"`{d['symbol']}`(r={d['techrep_pearson_r']:.3f})" for d in tr["top_positive_controls"][:5])
    lines.append(
        f"- **静息 CD14+ 单核细胞同批次技术重复（TR1 vs TR2, 14 对）揭示核心信噪比悖论**：\n"
        f"  - **样本内跨基因相关性极高**（中位 Spearman ρ = **{tr['within_sample_spearman_median']:.4f}**），且存在真实大生物学变异的阳性对照基因（Y 染色体性别基因与 CNV 基因）表现极佳：{pos_str}；\n"
        f"  - **然而对全转录组绝大多数基因而言，单基因跨 14 例健康供体的相关性中位数仅 r = {tr['median_r']:.4f}**（**{tr['pct_r_lt_05']:.1f}% 基因 r < 0.5**）——在高度均质、静息非增殖的健康单核细胞中，绝大多数基因的真实人群变异低于或接近芯片技术噪声底噪！"
    )
    lines.append(
        f"- **静息 CD14+ 丰度与个体间变异度跨平台对比**：\n"
        f"  - 同为 Bulk RNA-seq 跨研究参照（`GSE137143` vs `Monaco`）：丰度排序 Spearman ρ = **{ab['rho_abund_R137_vs_Monaco_TPM_samePlatform']:.4f}**；\n"
        f"  - 跨平台芯片 vs RNA-seq：`ImmVar` vs `GSE137143 TPM` ρ = **{ab['rho_abund_ImmVar_vs_R137_TPM']:.4f}**（vs `CPM` = **{ab['rho_abund_ImmVar_vs_R137_CPM']:.4f}**；vs `Monaco` = **{ab['rho_abund_ImmVar_vs_Monaco_TPM']:.4f}**）；\n"
        f"  - **健康人静息 CD14+ 个体间变异度排序大幅脱节**：全基因 IQR 排序 ρ 仅 **{ab['rho_iqr_ImmVar_vs_R137_all']:.4f}**；活跃表达基因（`TPM ≥ 1`, n={res1b['n_expressed_cd14_tpm1']:,}）SD 排序 ρ 仅 **{ab['rho_sd_ImmVar_vs_R137_expressed']:.4f}**！"
    )
    lines.append(
        f"- **强谱系差异（CD14+ 单核 vs CD4+ T）下的跨平台压缩与 Top-K 重合**：\n"
        f"  - 同平台双 RNA-seq `log2FC` 相关 r = **{ld['pearson_fc_R137_vs_Monaco_samePlatform']:.4f}**，跨平台 `ImmVar` vs `GSE137143` r = **{ld['pearson_fc_ImmVar_vs_R137']:.4f}**（ρ = **{ld['spearman_fc_ImmVar_vs_R137']:.4f}**）；\n"
        f"  - **剧烈动态范围压缩**：`ImmVar` 芯片对 `GSE137143` RNA-seq 的 OLS 斜率仅 **{ld['ols_slope_ImmVar_on_R137']:.3f}**（正交斜率 **{ld['orth_slope_ImmVar_on_R137']:.3f}**），对 Monaco 斜率仅 **{ld['ols_slope_ImmVar_on_Monaco']:.3f}**；\n"
        f"  - 即使在单核 vs T 细胞这样极强的谱系对比下，按 `|t|` 排序的 Top-100 差异基因 CAT 重合率仅 **{ld['cat_ImmVar_vs_R137'][2]['cat']*100:.1f}%**（Top-500 = **{ld['cat_ImmVar_vs_R137'][4]['cat']*100:.1f}%**，RBO = **{ld['rbo_ImmVar_vs_R137']:.4f}**；按 `|log2FC|` 排序 Top-100 重合率 = **{ld['cat_ImmVar_vs_R137_by_absFC'][2]['cat']*100:.1f}%**，Top-500 = **{ld['cat_ImmVar_vs_R137_by_absFC'][4]['cat']*100:.1f}%**）。"
    )
    lines.append("- 矢量图：`figures/fig3_resting_cd14_techrep_and_abundance.svg`、`figures/fig4_resting_immune_isoform_length_drivers.svg`\n")

    lines.append("### 2.1 纯化静息免疫细胞跨平台分歧结构归因表（含精确 RSEM 异构体数与长度）\n")
    lines.append("| 分层维度 | 分层子组 | 基因数 | 跨平台丰度 ρ (ImmVar vs R137) | 同平台丰度 ρ (R137 vs Monaco) | 跨平台 FC ρ (ImmVar vs R137) | 同平台 FC ρ (R137 vs Monaco) | 芯片压缩斜率 |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in strat_rows:
        lines.append(
            f"| {r['stratum_group']} | {r['stratum_value']} | {r['n_genes']:,} | {r['rho_abund_ImmVar_vs_R137']:.3f} | "
            f"{r['rho_abund_R137_vs_Monaco']:.3f} | **{r['rho_fc_ImmVar_vs_R137']:.3f}** | {r['rho_fc_R137_vs_Monaco']:.3f} | {r['ols_slope_ImmVar_on_R137']:.3f} |"
        )
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[Init] Loading NCBI gene_info & GPL570 clean mapping...", flush=True)
    entrez_map, ensembl_map, symbol_map = load_ncbi_gene_info(DATA_OX / "Homo_sapiens.gene_info.gz")
    gpl570_map, _ = load_gpl_annot_clean(DATA_OX / "GPL570.annot.gz", entrez_map)

    res1a, tri_df = run_part1a_maqc_seqc(entrez_map, symbol_map, gpl570_map)
    save_svg_fig1_maqc_gradient(res1a, FIG_DIR / "fig1_maqc_3platform_gradient.svg")
    save_svg_fig2_maqc_scatters(tri_df, FIG_DIR / "fig2_maqc_3platform_scatter.svg")

    res1b, imm_master, tr_df, strat_rows = run_part1b_resting_immune(entrez_map, ensembl_map)
    save_svg_fig3_resting_cd14(tr_df, res1b, FIG_DIR / "fig3_resting_cd14_techrep_and_abundance.svg")
    save_svg_fig4_immune_drivers(strat_rows, FIG_DIR / "fig4_resting_immune_isoform_length_drivers.svg")

    summary = {"part1a_maqc_seqc": res1a, "part1b_resting_immune": res1b}
    (OUT_DIR / "stage1_summary_metrics.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    write_stage1_report(res1a, res1b, strat_rows, OUT_DIR / "第一阶段_三平台qPCR与静息单核细胞实证报告.md")
    print(f"[DONE] Stage 1 analysis completed. Outputs in {OUT_DIR}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
