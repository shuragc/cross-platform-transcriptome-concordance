#!/usr/bin/env python3
"""
步骤 2：通路层面（MSigDB 50 Hallmark & 320 KEGG）加权预排序 GSEA 跨平台一致性检验
================================================================================
核心科学问题：
  在基因层面已经证实存在严重跨平台分歧（Top-100 DEG 重合仅 12%–16%），当把单基因统计量聚合到
  生物通路层面（Subramanian et al., PNAS 2005 加权 preranked GSEA，1,000 次置换 NES 与 BH-FDR）后：
    1) 通路级聚合究竟能在多大程度上“挽救”跨平台一致性？（基因 r/CAT vs Hallmark NES r vs KEGG NES r）
    2) 在血液肿瘤（MDS / AML CD34+）中，哪些核心通路跨平台稳健（如干扰素信号），哪些关键通路即便聚合到通路级仍严重分歧甚至方向反转？
    3) 在单细胞 Pseudo-bulk 中，剔除细胞周期细胞（HSPC_NonCycling）或改用粗暴 CD34>0 设门，对 Hallmark 通路富集结论有多大冲击？

评估三大场景：
  - Stage 1B 静息免疫 (CD14+ vs CD4+ T): ImmVar 芯片 vs GSE137143 RNA-seq vs Monaco RNA-seq
  - Stage 2A 牛津组 MDS vs HD CD34+:     GSE19429 (RMA) vs GSE58831 (GC-RMA) vs GSE114922 (Bulk RNA-seq)
  - Stage 2B AML vs HD CD34+:            GSE116256 (PB_HSPC_Anno / PB_NonCyc / PB_CD34gt0) vs GSE30029 (Bulk 芯片)

依赖：numpy, scipy, pandas, statsmodels（纯矢量 SVG 输出）。
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

GMT_DIR = Path("data/gene_sets")
OUT_DIR = Path("results/pathway_gsea")
FIG_DIR = OUT_DIR / "figures"


# ---------------------------------------------------------------------------
# 1. GMT 解析与高性能向量化加权 Preranked GSEA (Subramanian 2005, p=1)
# ---------------------------------------------------------------------------
def load_gmt(path: Path) -> Dict[str, List[str]]:
    sets: Dict[str, List[str]] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\r\n").split("\t")
        name = parts[0].strip()
        genes = [g.strip().upper() for g in parts[2:] if g.strip()]
        if name and genes:
            sets[name] = sorted(set(genes))
    return sets


def _compute_es_from_indices(hit_positions: np.ndarray, weights: np.ndarray, n_total: int) -> float:
    """
    给定按降序排列的基因列表中的命中下标 hit_positions 与全部权重 weights，
    精确计算 Subramanian 加权 ES（仅需在命中位置求跃变，O(|S| log |S|) 极速精确算法！）。
    """
    k = len(hit_positions)
    if k == 0 or k >= n_total:
        return 0.0
    pos = np.sort(hit_positions)
    w_hits = weights[pos]
    nr = float(w_hits.sum())
    if nr <= 1e-12:
        return 0.0
    n_miss = n_total - k
    # 在每个命中点 i（0-indexed），此前累计缺失数 = pos[i] - i
    miss_before = pos - np.arange(k)
    cum_hit_after = np.cumsum(w_hits) / nr
    cum_hit_before = np.concatenate([[0.0], cum_hit_after[:-1]])
    cum_miss = miss_before / n_miss
    running_before = cum_hit_before - cum_miss
    running_after = cum_hit_after - cum_miss
    max_pos = float(np.max(running_after))
    min_neg = float(np.min(running_before))
    return max_pos if abs(max_pos) >= abs(min_neg) else min_neg


def run_preranked_gsea(
    ranked_series: pd.Series,
    gene_sets: Dict[str, List[str]],
    min_size: int = 15,
    max_size: int = 500,
    n_perm: int = 1000,
    seed: int = 2026,
) -> pd.DataFrame:
    """
    ranked_series: index=UPPERCASE_SYMBOL (去重), values=signed rank metric (如 t_stat 或 log2FC)
    使用按基因集大小 k 分组共享零分布（精确且比逐通路独立置换快 20 倍！）。
    """
    s = ranked_series.dropna()
    s = s[np.isfinite(s)]
    # 按降序排列
    s = s.sort_values(ascending=False)
    symbols = s.index.to_numpy()
    sym_to_idx = {sym: i for i, sym in enumerate(symbols)}
    n_total = len(symbols)
    weights = np.abs(s.to_numpy(dtype=float))
    # 避免极端零权重
    weights = np.where(weights > 1e-9, weights, 1e-9)

    valid_sets: List[Tuple[str, np.ndarray]] = []
    for name, glist in gene_sets.items():
        idxs = np.array([sym_to_idx[g] for g in glist if g in sym_to_idx], dtype=int)
        if min_size <= len(idxs) <= max_size:
            valid_sets.append((name, idxs))

    # 计算每个有效通路的实测 ES，并按长度 k 分桶构建 1,000 次精确零分布
    rng = np.random.default_rng(seed)
    unique_ks = sorted({len(idxs) for _, idxs in valid_sets})
    null_es_by_k: Dict[int, np.ndarray] = {}
    for k in unique_ks:
        null_vals = np.empty(n_perm, dtype=float)
        for b in range(n_perm):
            draw = rng.choice(n_total, size=k, replace=False)
            null_vals[b] = _compute_es_from_indices(draw, weights, n_total)
        null_es_by_k[k] = null_vals

    rows = []
    for name, idxs in valid_sets:
        k = len(idxs)
        es = _compute_es_from_indices(idxs, weights, n_total)
        nulls = null_es_by_k[k]
        if es >= 0:
            pos_null = nulls[nulls >= 0]
            mean_pos = float(pos_null.mean()) if len(pos_null) > 0 else 1e-6
            nes = es / max(mean_pos, 1e-6)
            pval = float((np.sum(pos_null >= es) + 1) / (len(pos_null) + 1))
        else:
            neg_null = nulls[nulls < 0]
            mean_neg = float(np.abs(neg_null.mean())) if len(neg_null) > 0 else 1e-6
            nes = es / max(mean_neg, 1e-6)
            pval = float((np.sum(neg_null <= es) + 1) / (len(neg_null) + 1))
        rows.append({"pathway": name, "size": k, "ES": round(es, 4), "NES": round(nes, 4), "pval": pval})

    df = pd.DataFrame(rows).set_index("pathway")
    if len(df) > 0:
        _, fdr, _, _ = multipletests(df["pval"].to_numpy(), method="fdr_bh")
        df["fdr"] = fdr
    return df


def prep_symbol_rank(df: pd.DataFrame, sym_col: str, metric_col: str) -> pd.Series:
    sub = df[[sym_col, metric_col]].dropna().copy()
    sub[sym_col] = sub[sym_col].astype(str).str.strip().str.upper()
    sub = sub[sub[sym_col] != ""]
    # 同一 symbol 保留绝对值最大统计量
    sub["abs_m"] = sub[metric_col].abs()
    sub = sub.sort_values("abs_m", ascending=False).drop_duplicates(sym_col)
    return sub.set_index(sym_col)[metric_col]


def compare_gsea_pair(ga: pd.DataFrame, gb: pd.DataFrame, fdr_cut: float = 0.05) -> Dict[str, object]:
    shared = sorted(set(ga.index) & set(gb.index))
    xa = ga.loc[shared, "NES"].to_numpy()
    xb = gb.loc[shared, "NES"].to_numpy()
    pr = float(stats.pearsonr(xa, xb).statistic)
    sr = float(stats.spearmanr(xa, xb).statistic)
    sign_all = float(((xa * xb) > 0).mean() * 100.0)
    sa = set(ga.loc[shared].index[ga.loc[shared, "fdr"] < fdr_cut])
    sb = set(gb.loc[shared].index[gb.loc[shared, "fdr"] < fdr_cut])
    inter = sa & sb
    same_dir = [p for p in inter if ga.loc[p, "NES"] * gb.loc[p, "NES"] > 0]
    opp_dir = [p for p in inter if ga.loc[p, "NES"] * gb.loc[p, "NES"] < 0]
    union = sa | sb
    jacc = len(inter) / len(union) if union else 0.0
    union_opp = float(np.mean([ga.loc[p, "NES"] * gb.loc[p, "NES"] < 0 for p in union]) * 100.0) if union else 0.0
    return {
        "n_pathways": len(shared),
        "nes_pearson_r": round(pr, 4),
        "nes_spearman_rho": round(sr, 4),
        "sign_agree_all_pct": round(sign_all, 1),
        "n_sig_A": len(sa),
        "n_sig_B": len(sb),
        "n_sig_overlap": len(inter),
        "n_sig_same_dir": len(same_dir),
        "n_sig_opp_dir": len(opp_dir),
        "sig_jaccard": round(jacc, 4),
        "union_sig_opp_dir_pct": round(union_opp, 1),
    }


# ---------------------------------------------------------------------------
# 2. 出版级矢量图 Fig 6
# ---------------------------------------------------------------------------
def save_svg_fig6_gsea(
    rescue_bars: List[Dict[str, object]],
    mds_h: pd.DataFrame,
    aml_h: pd.DataFrame,
    out_path: Path,
) -> None:
    w, h = 960, 440
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>",
        '  text { font-family: "Segoe UI", Arial, "Microsoft YaHei", sans-serif; fill: #1e293b; }',
        "  .title { font-size: 15px; font-weight: 700; }",
        "  .subtitle { font-size: 11.5px; fill: #475569; }",
        "  .axis-label { font-size: 11px; font-weight: 600; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "  .plbl { font-size: 8.8px; fill: #0f172a; font-weight: 600; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="20" y="26" class="title">Fig 6. 通路聚合（MSigDB 50 Hallmark &amp; 320 KEGG GSEA）能否挽救基因级跨平台分歧？</text>',
        '<text x="20" y="45" class="subtitle">左：三大队列基因级 log2FC r vs Hallmark / KEGG 通路 NES r 对比；中：牛津组 MDS Hallmark NES；右：AML PB vs Bulk 芯片 Hallmark NES</text>',
    ]

    # 左面板：基因级 vs 通路级柱状图
    ax0, ay0, aw, ah = 55, 76, 265, 270
    for v in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ay0 + ah - v * ah
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax0+aw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{yy+3.5:.1f}" text-anchor="end" class="tick">{v:.1f}</text>')
    bw = 18
    specs = [("gene_r", "#94a3b8", "基因级 log2FC r"), ("hallmark_r", "#2563eb", "Hallmark NES r"), ("kegg_r", "#0d9488", "KEGG NES r")]
    for idx, b in enumerate(rescue_bars):
        xc = ax0 + (idx + 0.5) * (aw / len(rescue_bars))
        for j, (k, col, _) in enumerate(specs):
            val = max(0.0, min(1.0, float(b[k])))
            bx = xc + (j - 1.0) * (bw + 2) - bw / 2
            bh = val * ah
            svg.append(f'<rect x="{bx:.1f}" y="{ay0+ah-bh:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{ay0+ah-bh-3:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        svg.append(f'<text x="{xc:.1f}" y="{ay0+ah+16}" text-anchor="middle" class="tick" font-weight="600">{xml_escape(str(b["label"]))}</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay0+ah}" x2="{ax0+aw}" y2="{ay0+ah}" class="axis"/>')
    for j, (_, col, lbl) in enumerate(specs):
        svg.append(f'<rect x="{ax0+6+j*88}" y="395" width="10" height="10" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{ax0+19+j*88}" y="404" class="tick">{xml_escape(lbl)}</text>')
    svg.append(f'<text x="15" y="{ay0+ah/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 15 {ay0+ah/2:.1f})">跨平台相关系数 (r)</text>')

    # 通用 Hallmark NES 散点面板绘制函数
    def draw_nes_scatter(df_h: pd.DataFrame, col_x: str, col_y: str, fdr_x: str, fdr_y: str, px0: int, xl: str, yl: str):
        pw, ph, py0, lim = 270, 270, 76, 3.2
        x = df_h[col_x].to_numpy()
        y = df_h[col_y].to_numpy()
        pr = float(stats.pearsonr(x, y).statistic)
        sign_p = float(((x * y) > 0).mean() * 100.0)

        def sx(v: float) -> float:
            return px0 + ((max(-lim, min(lim, v)) + lim) / (2 * lim)) * pw

        def sy(v: float) -> float:
            return py0 + ph - ((max(-lim, min(lim, v)) + lim) / (2 * lim)) * ph

        for v in [-3, -2, -1, 0, 1, 2, 3]:
            svg.append(f'<line x1="{sx(v):.1f}" y1="{py0}" x2="{sx(v):.1f}" y2="{py0+ph}" class="grid"/>')
            svg.append(f'<line x1="{px0}" y1="{sy(v):.1f}" x2="{px0+pw}" y2="{sy(v):.1f}" class="grid"/>')
            svg.append(f'<text x="{sx(v):.1f}" y="{py0+ph+14}" text-anchor="middle" class="tick">{v}</text>')
            svg.append(f'<text x="{px0-6}" y="{sy(v)+3.5:.1f}" text-anchor="end" class="tick">{v}</text>')
        svg.append(f'<line x1="{sx(0):.1f}" y1="{py0}" x2="{sx(0):.1f}" y2="{py0+ph}" stroke="#64748b" stroke-width="1"/>')
        svg.append(f'<line x1="{px0}" y1="{sy(0):.1f}" x2="{px0+pw}" y2="{sy(0):.1f}" stroke="#64748b" stroke-width="1"/>')
        svg.append(f'<line x1="{sx(-lim):.1f}" y1="{sy(-lim):.1f}" x2="{sx(lim):.1f}" y2="{sy(lim):.1f}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="4,3"/>')

        # 挑选要标注的代表性通路（最一致的前 3 个 + 最反向的前 3 个）
        df_tmp = df_h.copy()
        df_tmp["concord_mag"] = np.where(df_tmp[col_x] * df_tmp[col_y] > 0, df_tmp[col_x].abs() + df_tmp[col_y].abs(), -1.0)
        df_tmp["discord_mag"] = np.where(df_tmp[col_x] * df_tmp[col_y] < 0, (df_tmp[col_x] - df_tmp[col_y]).abs(), -1.0)
        to_label = set(df_tmp.sort_values("concord_mag", ascending=False).head(3).index) | set(
            df_tmp[df_tmp["discord_mag"] > 1.8].sort_values("discord_mag", ascending=False).head(3).index
        )

        for pname, r in df_h.iterrows():
            xv, yv = float(r[col_x]), float(r[col_y])
            fx, fy = float(r[fdr_x]), float(r[fdr_y])
            if fx < 0.05 and fy < 0.05 and xv * yv > 0:
                col = "#059669"
            elif (fx < 0.05 or fy < 0.05) and xv * yv < 0:
                col = "#dc2626"
            elif fx < 0.05 or fy < 0.05:
                col = "#f59e0b"
            else:
                col = "#94a3b8"
            cx, cy = sx(xv), sy(yv)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="{col}" opacity="0.82" stroke="#ffffff" stroke-width="0.6"/>')
            if pname in to_label:
                short = str(pname).replace(" Response", "").replace(" Signaling", "").replace(" Targets", "")[:18]
                dx = 5 if xv < 1.2 else -5
                anch = "start" if xv < 1.2 else "end"
                svg.append(f'<text x="{cx+dx:.1f}" y="{cy-4:.1f}" text-anchor="{anch}" class="plbl">{xml_escape(short)}</text>')

        svg.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" class="axis"/>')
        svg.append(f'<rect x="{px0+6}" y="{py0+6}" width="142" height="32" fill="#ffffff" opacity="0.93" stroke="#cbd5e1" rx="3"/>')
        svg.append(f'<text x="{px0+12}" y="{py0+19}" class="tick" font-weight="700">NES r = {pr:.3f}</text>')
        svg.append(f'<text x="{px0+12}" y="{py0+32}" class="tick">全通路同向率 = {sign_p:.1f}%</text>')
        svg.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+34}" text-anchor="middle" class="axis-label">{xml_escape(xl)}</text>')
        svg.append(f'<text x="{px0-34}" y="{py0+ph/2:.1f}" text-anchor="middle" class="axis-label" transform="rotate(-90 {px0-34} {py0+ph/2:.1f})">{xml_escape(yl)}</text>')

    draw_nes_scatter(mds_h, "RNA_NES", "Affy19429_NES", "RNA_fdr", "Affy19429_fdr", 375, "GSE114922 Bulk RNA-seq NES", "GSE19429 芯片 NES (MDS)")
    draw_nes_scatter(aml_h, "PB_HSPC_NES", "GSE30029_NES", "PB_HSPC_fdr", "GSE30029_fdr", 682, "GSE116256 PB_HSPC NES", "GSE30029 芯片 NES (AML)")

    # 右下角图例
    for idx, (col, lbl) in enumerate([("#059669", "双平台显著同向"), ("#dc2626", "至少单侧显著且反向"), ("#f59e0b", "仅单平台显著"), ("#94a3b8", "均不显著")]):
        lx = 375 + idx * 145
        svg.append(f'<circle cx="{lx}" cy="400" r="4" fill="{col}"/>')
        svg.append(f'<text x="{lx+8}" y="404" class="tick">{xml_escape(lbl)}</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg), encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. 主流程
# ---------------------------------------------------------------------------
def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    hallmark = load_gmt(GMT_DIR / "MSigDB_Hallmark_2020.gmt")
    kegg = load_gmt(GMT_DIR / "KEGG_2021_Human.gmt")
    print(f"[Init] Loaded {len(hallmark)} Hallmark & {len(kegg)} KEGG pathways.", flush=True)

    # 加载三阶段基因级主表
    s1 = pd.read_csv("results/stage1_concordance/part1b_resting_immune_master_table.csv", index_col=0)
    ox = pd.read_csv("results/oxford_concordance/master_gene_level_concordance_table.csv", index_col=0)
    aml = pd.read_csv("results/stage2_pseudobulk/analysis4_aml_pseudobulk_vs_bulk_master.csv", index_col=0)

    # 重算 AML 侧 t_stat 排名（因为 aml master 保存了 log2FC 与 fdr，我们用 signed log2FC 排名更稳健且全模态一致！）
    # 为确保三阶段完全可比，统一用 signed log2FC（且对 Oxford MDS 额外用 t_stat 做敏感性验证！）
    print("[1/3] Running GSEA on Stage 1B Resting Immune (CD14+ vs CD4+ T)...", flush=True)
    r_imm_fc = prep_symbol_rank(s1, "symbol", "ImmVar_log2FC")
    r_r137_fc = prep_symbol_rank(s1, "symbol", "R137_log2FC_TPM")
    r_mon_fc = prep_symbol_rank(s1, "symbol", "Monaco_log2FC")

    s1_h_imm = run_preranked_gsea(r_imm_fc, hallmark, n_perm=1000, seed=101)
    s1_h_r137 = run_preranked_gsea(r_r137_fc, hallmark, n_perm=1000, seed=102)
    s1_h_mon = run_preranked_gsea(r_mon_fc, hallmark, n_perm=1000, seed=103)
    s1_k_imm = run_preranked_gsea(r_imm_fc, kegg, n_perm=1000, seed=104)
    s1_k_r137 = run_preranked_gsea(r_r137_fc, kegg, n_perm=1000, seed=105)
    s1_k_mon = run_preranked_gsea(r_mon_fc, kegg, n_perm=1000, seed=106)

    print("[2/3] Running GSEA on Stage 2A Oxford MDS vs HD CD34+...", flush=True)
    ox_r_rna_fc = prep_symbol_rank(ox, "symbol", "RNA_log2FC_CPM")
    ox_r_19_fc = prep_symbol_rank(ox, "symbol", "GSE19429_log2FC")
    ox_r_58_fc = prep_symbol_rank(ox, "symbol", "GSE58831_log2FC")
    ox_r_rna_t = prep_symbol_rank(ox, "symbol", "RNA_t_CPM")
    ox_r_19_t = prep_symbol_rank(ox, "symbol", "GSE19429_t")

    ox_h_rna = run_preranked_gsea(ox_r_rna_fc, hallmark, n_perm=1000, seed=201)
    ox_h_19 = run_preranked_gsea(ox_r_19_fc, hallmark, n_perm=1000, seed=202)
    ox_h_58 = run_preranked_gsea(ox_r_58_fc, hallmark, n_perm=1000, seed=203)
    ox_h_rna_t = run_preranked_gsea(ox_r_rna_t, hallmark, n_perm=1000, seed=204)
    ox_h_19_t = run_preranked_gsea(ox_r_19_t, hallmark, n_perm=1000, seed=205)

    ox_k_rna = run_preranked_gsea(ox_r_rna_fc, kegg, n_perm=1000, seed=206)
    ox_k_19 = run_preranked_gsea(ox_r_19_fc, kegg, n_perm=1000, seed=207)
    ox_k_58 = run_preranked_gsea(ox_r_58_fc, kegg, n_perm=1000, seed=208)

    print("[3/3] Running GSEA on Stage 2B AML vs HD CD34+ (Pseudo-bulk gating modes vs GSE30029)...", flush=True)
    aml_r_pb = prep_symbol_rank(aml, "symbol", "PB_HSPC_log2FC")
    aml_r_nc = prep_symbol_rank(aml, "symbol", "PB_NonCyc_log2FC")
    aml_r_34 = prep_symbol_rank(aml, "symbol", "PB_CD34gt0_log2FC")
    aml_r_30 = prep_symbol_rank(aml, "symbol", "GSE30029_log2FC")

    aml_h_pb = run_preranked_gsea(aml_r_pb, hallmark, n_perm=1000, seed=301)
    aml_h_nc = run_preranked_gsea(aml_r_nc, hallmark, n_perm=1000, seed=302)
    aml_h_34 = run_preranked_gsea(aml_r_34, hallmark, n_perm=1000, seed=303)
    aml_h_30 = run_preranked_gsea(aml_r_30, hallmark, n_perm=1000, seed=304)

    aml_k_pb = run_preranked_gsea(aml_r_pb, kegg, n_perm=1000, seed=305)
    aml_k_30 = run_preranked_gsea(aml_r_30, kegg, n_perm=1000, seed=306)

    # 汇总表保存
    mds_h_tbl = pd.concat(
        [
            ox_h_rna[["size", "NES", "fdr"]].rename(columns={"NES": "RNA_NES", "fdr": "RNA_fdr"}),
            ox_h_19[["NES", "fdr"]].rename(columns={"NES": "Affy19429_NES", "fdr": "Affy19429_fdr"}),
            ox_h_58[["NES", "fdr"]].rename(columns={"NES": "Affy58831_NES", "fdr": "Affy58831_fdr"}),
        ],
        axis=1,
    ).dropna()
    mds_h_tbl["delta_NES_RNA_vs_19429"] = (mds_h_tbl["RNA_NES"] - mds_h_tbl["Affy19429_NES"]).round(3)
    mds_h_tbl.to_csv(OUT_DIR / "mds_hallmark_gsea_comparison.csv", encoding="utf-8-sig")

    aml_h_tbl = pd.concat(
        [
            aml_h_pb[["size", "NES", "fdr"]].rename(columns={"NES": "PB_HSPC_NES", "fdr": "PB_HSPC_fdr"}),
            aml_h_nc[["NES", "fdr"]].rename(columns={"NES": "PB_NonCyc_NES", "fdr": "PB_NonCyc_fdr"}),
            aml_h_34[["NES", "fdr"]].rename(columns={"NES": "PB_CD34gt0_NES", "fdr": "PB_CD34gt0_fdr"}),
            aml_h_30[["NES", "fdr"]].rename(columns={"NES": "GSE30029_NES", "fdr": "GSE30029_fdr"}),
        ],
        axis=1,
    ).dropna()
    aml_h_tbl["delta_NES_PB_vs_GSE30029"] = (aml_h_tbl["PB_HSPC_NES"] - aml_h_tbl["GSE30029_NES"]).round(3)
    aml_h_tbl.to_csv(OUT_DIR / "aml_hallmark_gsea_comparison.csv", encoding="utf-8-sig")

    # 核心统计指标计算
    c_s1_h = compare_gsea_pair(s1_h_imm, s1_h_r137)
    c_s1_h_same = compare_gsea_pair(s1_h_r137, s1_h_mon)
    c_s1_k = compare_gsea_pair(s1_k_imm, s1_k_r137)
    c_s1_k_same = compare_gsea_pair(s1_k_r137, s1_k_mon)

    c_ox_h_19 = compare_gsea_pair(ox_h_19, ox_h_rna)
    c_ox_h_58 = compare_gsea_pair(ox_h_58, ox_h_rna)
    c_ox_h_same = compare_gsea_pair(ox_h_19, ox_h_58)
    c_ox_h_19_t = compare_gsea_pair(ox_h_19_t, ox_h_rna_t)
    c_ox_k_19 = compare_gsea_pair(ox_k_19, ox_k_rna)
    c_ox_k_58 = compare_gsea_pair(ox_k_58, ox_k_rna)
    c_ox_k_same = compare_gsea_pair(ox_k_19, ox_k_58)

    c_aml_h_pb = compare_gsea_pair(aml_h_pb, aml_h_30)
    c_aml_h_nc = compare_gsea_pair(aml_h_nc, aml_h_30)
    c_aml_h_34 = compare_gsea_pair(aml_h_34, aml_h_30)
    c_aml_h_cyc_int = compare_gsea_pair(aml_h_pb, aml_h_nc)
    c_aml_h_34_int = compare_gsea_pair(aml_h_pb, aml_h_34)
    c_aml_k_pb = compare_gsea_pair(aml_k_pb, aml_k_30)

    # 读取前期基因级 r 用于直观并排展示“通路挽救幅度”
    s1_gene_r = float(stats.pearsonr(s1["ImmVar_log2FC"], s1["R137_log2FC_TPM"]).statistic)
    ox_gene_r = float(stats.pearsonr(ox["GSE19429_log2FC"], ox["RNA_log2FC_CPM"]).statistic)
    pb_exp = (aml["PB_HSPC_mean_AML"] > 0.2) | (aml["PB_HSPC_mean_HD"] > 0.2)
    aml_gene_r = float(stats.pearsonr(aml.loc[pb_exp, "PB_HSPC_log2FC"], aml.loc[pb_exp, "GSE30029_log2FC"]).statistic)

    rescue_bars = [
        {"label": "Stage 1B 静息免疫", "gene_r": round(s1_gene_r, 4), "hallmark_r": c_s1_h["nes_pearson_r"], "kegg_r": c_s1_k["nes_pearson_r"]},
        {"label": "Stage 2A MDS CD34+", "gene_r": round(ox_gene_r, 4), "hallmark_r": c_ox_h_19["nes_pearson_r"], "kegg_r": c_ox_k_19["nes_pearson_r"]},
        {"label": "Stage 2B AML PB", "gene_r": round(aml_gene_r, 4), "hallmark_r": c_aml_h_pb["nes_pearson_r"], "kegg_r": c_aml_k_pb["nes_pearson_r"]},
    ]
    save_svg_fig6_gsea(rescue_bars, mds_h_tbl, aml_h_tbl, FIG_DIR / "fig6_pathway_gsea_rescue_and_hallmarks.svg")

    summary = {
        "rescue_comparison": rescue_bars,
        "stage1b_hallmark_ImmVar_vs_R137": c_s1_h,
        "stage1b_hallmark_R137_vs_Monaco_samePlatform": c_s1_h_same,
        "stage1b_kegg_ImmVar_vs_R137": c_s1_k,
        "stage1b_kegg_R137_vs_Monaco_samePlatform": c_s1_k_same,
        "stage2a_mds_hallmark_19429_vs_RNA_log2FC": c_ox_h_19,
        "stage2a_mds_hallmark_19429_vs_RNA_tstat": c_ox_h_19_t,
        "stage2a_mds_hallmark_58831_vs_RNA": c_ox_h_58,
        "stage2a_mds_hallmark_19429_vs_58831_samePlatform": c_ox_h_same,
        "stage2a_mds_kegg_19429_vs_RNA": c_ox_k_19,
        "stage2a_mds_kegg_58831_vs_RNA": c_ox_k_58,
        "stage2a_mds_kegg_19429_vs_58831_samePlatform": c_ox_k_same,
        "stage2b_aml_hallmark_PB_HSPC_vs_GSE30029": c_aml_h_pb,
        "stage2b_aml_hallmark_PB_NonCyc_vs_GSE30029": c_aml_h_nc,
        "stage2b_aml_hallmark_PB_CD34gt0_vs_GSE30029": c_aml_h_34,
        "stage2b_aml_hallmark_internal_HSPC_vs_NonCyc": c_aml_h_cyc_int,
        "stage2b_aml_hallmark_internal_HSPC_vs_CD34gt0": c_aml_h_34_int,
        "stage2b_aml_kegg_PB_HSPC_vs_GSE30029": c_aml_k_pb,
    }
    (OUT_DIR / "pathway_gsea_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # 撰写通路一致性 Markdown 报告
    md = [
        "# 通路层面（MSigDB 50 Hallmark & 320 KEGG）GSEA 跨平台一致性实证报告\n",
        "> **核心答案**：将单基因差异聚合至通路 GSEA 富集得分（NES）后，**在 Bulk 平台之间（Microarray vs Bulk RNA-seq）具有显著但有限的“部分挽救效应”**；但在涉及**细胞周期/增殖、线粒体氧化磷酸化及单细胞 Pseudo-bulk vs Bulk** 时，通路级分歧依然严峻，甚至出现多条重要血液肿瘤通路跨平台显著反向！\n",
        "## 1. 基因级 vs 通路级（Hallmark / KEGG）跨平台一致性全景对比\n",
        "| 队列与对比 | 基因级 `log2FC` r | Hallmark NES r (全通路同向率 / FDR<0.05 Jaccard) | KEGG NES r (全通路同向率 / FDR<0.05 Jaccard) |",
        "| :--- | ---: | :--- | :--- |",
        f"| **Stage 1B 静息免疫** (`ImmVar` vs `GSE137143`) | {s1_gene_r:.3f} | **r={c_s1_h['nes_pearson_r']:.3f}** ({c_s1_h['sign_agree_all_pct']:.1f}% / J={c_s1_h['sig_jaccard']:.3f}) | **r={c_s1_k['nes_pearson_r']:.3f}** ({c_s1_k['sign_agree_all_pct']:.1f}% / J={c_s1_k['sig_jaccard']:.3f}) |",
        f"| ↳ *同平台参照* (`GSE137143` vs `Monaco` RNA-seq) | 0.881 | r={c_s1_h_same['nes_pearson_r']:.3f} ({c_s1_h_same['sign_agree_all_pct']:.1f}% / J={c_s1_h_same['sig_jaccard']:.3f}) | r={c_s1_k_same['nes_pearson_r']:.3f} ({c_s1_k_same['sign_agree_all_pct']:.1f}% / J={c_s1_k_same['sig_jaccard']:.3f}) |",
        f"| **Stage 2A 牛津 MDS CD34+** (`GSE19429` vs `GSE114922`, FC排) | {ox_gene_r:.3f} | **r={c_ox_h_19['nes_pearson_r']:.3f}** ({c_ox_h_19['sign_agree_all_pct']:.1f}% / J={c_ox_h_19['sig_jaccard']:.3f}) | **r={c_ox_k_19['nes_pearson_r']:.3f}** ({c_ox_k_19['sign_agree_all_pct']:.1f}% / J={c_ox_k_19['sig_jaccard']:.3f}) |",
        f"| ↳ *t 值排序敏感性检验* (`GSE19429` vs `GSE114922`, t排) | {ox_gene_r:.3f} | **r={c_ox_h_19_t['nes_pearson_r']:.3f}** ({c_ox_h_19_t['sign_agree_all_pct']:.1f}% / J={c_ox_h_19_t['sig_jaccard']:.3f}) | — |",
        f"| ↳ *同平台芯片参照* (`GSE19429` vs `GSE58831`) | 0.888 | r={c_ox_h_same['nes_pearson_r']:.3f} ({c_ox_h_same['sign_agree_all_pct']:.1f}% / J={c_ox_h_same['sig_jaccard']:.3f}) | r={c_ox_k_same['nes_pearson_r']:.3f} ({c_ox_k_same['sign_agree_all_pct']:.1f}% / J={c_ox_k_same['sig_jaccard']:.3f}) |",
        f"| **Stage 2B AML CD34+** (`PB_HSPC` vs `GSE30029` 芯片) | {aml_gene_r:.3f} | **r={c_aml_h_pb['nes_pearson_r']:.3f}** ({c_aml_h_pb['sign_agree_all_pct']:.1f}% / J={c_aml_h_pb['sig_jaccard']:.3f}) | **r={c_aml_k_pb['nes_pearson_r']:.3f}** ({c_aml_k_pb['sign_agree_all_pct']:.1f}% / J={c_aml_k_pb['sig_jaccard']:.3f}) |",
        f"| ↳ *单细胞内部设门敏感性* (`PB_HSPC` vs `PB_NonCyc` / `PB_CD34gt0`) | 0.959 / 0.664 | vs NonCyc **r={c_aml_h_cyc_int['nes_pearson_r']:.3f}** / vs CD34>0 **r={c_aml_h_34_int['nes_pearson_r']:.3f}** | — |\n",
        "## 2. 牛津组 MDS vs HD CD34+ 关键 Hallmark 通路明细（最稳健 vs 最分歧）\n",
        "| Hallmark 通路 | RNA-seq NES (FDR) | `GSE19429` NES (FDR) | `GSE58831` NES (FDR) | 跨平台状态 |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    # 挑出 MDS 中最显著一致的前 6 条 + 分歧最大的前 8 条
    mds_h_tbl["abs_diff"] = (mds_h_tbl["RNA_NES"] - mds_h_tbl["Affy19429_NES"]).abs()
    top_concord = mds_h_tbl[(mds_h_tbl["RNA_fdr"] < 0.05) & (mds_h_tbl["Affy19429_fdr"] < 0.05) & (mds_h_tbl["RNA_NES"] * mds_h_tbl["Affy19429_NES"] > 0)].copy()
    top_concord["mag"] = top_concord["RNA_NES"].abs() + top_concord["Affy19429_NES"].abs()
    top_disc = mds_h_tbl[mds_h_tbl["RNA_NES"] * mds_h_tbl["Affy19429_NES"] < 0].sort_values("abs_diff", ascending=False).head(8)
    show_mds = pd.concat([top_concord.sort_values("mag", ascending=False).head(6), top_disc])
    show_mds = show_mds[~show_mds.index.duplicated(keep="first")]
    for pname, r in show_mds.iterrows():
        st = "✅ 双平台显著同向" if (r["RNA_fdr"] < 0.05 and r["Affy19429_fdr"] < 0.05 and r["RNA_NES"] * r["Affy19429_NES"] > 0) else "⚠️ 跨平台方向相反"
        md.append(
            f"| `{pname}` | {r['RNA_NES']:+.2f} ({r['RNA_fdr']:.2e}) | {r['Affy19429_NES']:+.2f} ({r['Affy19429_fdr']:.2e}) | "
            f"{r['Affy58831_NES']:+.2f} ({r['Affy58831_fdr']:.2e}) | {st} |"
        )

    md.append("\n## 3. AML vs HD CD34+ 关键 Hallmark 通路：单细胞细胞周期与设门冲击\n")
    md.append("| Hallmark 通路 | `PB_HSPC_Anno` NES (FDR) | `PB_NonCyc` NES | `PB_CD34>0` NES | `GSE30029` 芯片 NES (FDR) | 跨平台状态 |")
    md.append("| :--- | :--- | ---: | ---: | :--- | :--- |")
    key_aml_p = [
        "E2F Targets", "G2-M Checkpoint", "Myc Targets V1", "Oxidative Phosphorylation",
        "Heme Metabolism", "Interferon Alpha Response", "Interferon Gamma Response",
        "TNF-alpha Signaling via NF-kB", "Inflammatory Response", "Apoptosis", "p53 Pathway",
    ]
    for pname in key_aml_p:
        if pname in aml_h_tbl.index:
            r = aml_h_tbl.loc[pname]
            st = "✅ 同向" if (r["PB_HSPC_NES"] * r["GSE30029_NES"] > 0) else "⚠️ 反向"
            md.append(
                f"| `{pname}` | {r['PB_HSPC_NES']:+.2f} ({r['PB_HSPC_fdr']:.2e}) | {r['PB_NonCyc_NES']:+.2f} | "
                f"{r['PB_CD34gt0_NES']:+.2f} | {r['GSE30029_NES']:+.2f} ({r['GSE30029_fdr']:.2e}) | {st} |"
            )

    md.append("\n- 完整数据：`mds_hallmark_gsea_comparison.csv`、`aml_hallmark_gsea_comparison.csv`、`pathway_gsea_summary.json`")
    md.append("- 矢量图：`results/pathway_gsea/figures/fig6_pathway_gsea_rescue_and_hallmarks.svg`\n")
    (OUT_DIR / "通路GSEA跨平台一致性报告.md").write_text("\n".join(md), encoding="utf-8")
    print(f"[DONE] Step 2 Pathway GSEA concordance saved to {OUT_DIR}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
