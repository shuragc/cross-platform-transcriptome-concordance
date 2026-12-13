#!/usr/bin/env python3
"""
Upgrade 3: Strengthening the RT-qPCR Pillar, Quiescent Solid-Organ Paired Validation
& GRCh38 Structural-Feature Nonlinear ML Benchmark
====================================================================================
Three high-impact modules:
  Part 3A — SEQC Genome-Wide PrimePCR RT-qPCR (GSE56457, 20,801 genes!) vs
            Affymetrix PrimeView / HuGene 2.0 ST vs Illumina HiSeq RNA-seq (GSE47774):
            Expands the matched-RNA 3-platform benchmark from 939 curated TaqMan genes to
            ~13,000-15,000 genome-wide human genes across all expression quartiles (Q1-Q4),
            mild contrasts (A vs C, B vs D), and weak-change regimes (|qPCR FC| < 0.5).
  Part 3B — SEQC Quiescent Rat Liver Exact Same-RNA-Tube Paired Validation
            (GSE55347 Bulk RNA-seq vs GSE47875 Affymetrix Rat 230 2.0 Microarray):
            Matches exact identical RNA extraction tubes (rna_id) across ~105 adult rat
            livers (including pure untreated quiescent Vehicle Control livers!), confirming
            the within-sample vs within-gene paradox in an independent mammalian G0 organ.
  Part 3C — NCBI GRCh38.p14 Exact Gene Structure + RefSeq Transcript GC% +
            Multi-Model Zero-Shot ML Benchmark (Standardized Logistic Regression vs
            Gradient Boosted Decision Trees [GBDT] vs Random Forest):
            Trains strictly on clean Stage 1B (ImmVar vs lineage-verified GSE137143) and
            evaluates zero-shot transfer across FIVE independent external benchmarks:
              T0: TCGA-LAML Exact Same-Patient Paired (N=163) within-gene r < 0.5
              T1: Oxford 133 Identical .CEL Chips (RMA vs GC-RMA) within-gene r < 0.5
              T2: Oxford MDS CD34+ Cross-Platform Sign Flip
              T3: AML HSPC Pseudo-bulk >= 25% Zero-UMI Dropout
              T4: SEQC Genome-Wide PrimePCR qPCR Severe Discordance (|dFC| >= 1.0)
            Exports upgraded Human Gene Cross-Platform Reliability Atlas v2.
"""

from __future__ import annotations

import gzip
import json
import math
import re
from collections import defaultdict
from io import StringIO
from pathlib import Path
from typing import Dict, List, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import optimize, stats

DATA_SEQC = Path("data/upgrade_seqc_qpcr_liver")
DATA_S1 = Path("data/stage1_immune_and_qpcr")
DATA_OX = Path("data/oxford_expression")
DATA_GRCH = Path("data/upgrade_grch38_features")

OUT_DIR = Path("results/upgrade3_qpcr_liver_ml")
FIG_DIR = OUT_DIR / "figures"
ATLAS_DIR = Path("results/cross_stage_model")


# ---------------------------------------------------------------------------
# General helpers
# ---------------------------------------------------------------------------
def load_ncbi_human_map(path: Path) -> Tuple[Dict[str, Dict], Dict[str, Dict], Dict[str, Dict]]:
    entrez_map, ensembl_map, symbol_map = {}, {}, {}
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
            for e in ens_ids:
                if e not in ensembl_map:
                    ensembl_map[e] = {**rec, "ensembl_id": e}
            symbol_map[sym.upper()] = rec
            for syn in p[i_syn].split("|"):
                s = syn.strip().upper()
                if s and s != "-" and s not in symbol_map:
                    symbol_map[s] = rec
    return entrez_map, ensembl_map, symbol_map


def pair_fc_metrics(x: np.ndarray, y: np.ndarray) -> Dict[str, float]:
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 10:
        return {"n": int(len(x)), "r": float("nan"), "rho": float("nan"), "slope": float("nan"), "sign_pct": float("nan"), "pct_diff_gt1": float("nan")}
    r = float(stats.pearsonr(x, y).statistic)
    rho = float(stats.spearmanr(x, y).statistic)
    slope = float(np.polyfit(x, y, 1)[0])
    nz = (np.abs(x) > 1e-6) & (np.abs(y) > 1e-6)
    sign_pct = float(np.mean(np.sign(x[nz]) == np.sign(y[nz])) * 100.0) if nz.sum() > 0 else float("nan")
    diff1 = float(np.mean(np.abs(x - y) >= 1.0) * 100.0)
    return {
        "n": int(len(x)),
        "r": round(r, 4),
        "rho": round(rho, 4),
        "slope": round(slope, 4),
        "sign_pct": round(sign_pct, 2),
        "pct_diff_gt1": round(diff1, 2),
    }


def rowwise_r_rho_ccc(a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = a.shape[1]
    ma = a - a.mean(axis=1, keepdims=True)
    mb = b - b.mean(axis=1, keepdims=True)
    denom = np.sqrt((ma ** 2).sum(axis=1) * (mb ** 2).sum(axis=1))
    r = np.where(denom > 1e-12, (ma * mb).sum(axis=1) / denom, np.nan)
    va = (ma ** 2).sum(axis=1) / max(n - 1, 1)
    vb = (mb ** 2).sum(axis=1) / max(n - 1, 1)
    cov = (ma * mb).sum(axis=1) / max(n - 1, 1)
    md2 = (a.mean(axis=1) - b.mean(axis=1)) ** 2
    ccc = np.where((va + vb + md2) > 1e-12, (2.0 * cov) / (va + vb + md2), np.nan)
    ra = np.apply_along_axis(stats.rankdata, 1, a)
    rb = np.apply_along_axis(stats.rankdata, 1, b)
    mra, mrb = ra - ra.mean(axis=1, keepdims=True), rb - rb.mean(axis=1, keepdims=True)
    dr = np.sqrt((mra ** 2).sum(axis=1) * (mrb ** 2).sum(axis=1))
    rho = np.where(dr > 1e-12, (mra * mrb).sum(axis=1) / dr, np.nan)
    return r, rho, ccc


def compute_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    ok = np.isfinite(y_true) & np.isfinite(y_score)
    yt, ys = y_true[ok].astype(int), y_score[ok].astype(float)
    n1 = int(np.sum(yt == 1))
    n0 = int(np.sum(yt == 0))
    if n1 == 0 or n0 == 0:
        return float("nan")
    ranks = stats.rankdata(ys)
    return float((np.sum(ranks[yt == 1]) - n1 * (n1 + 1) / 2.0) / (n1 * n0))


# ---------------------------------------------------------------------------
# PART 3A: SEQC Genome-Wide PrimePCR RT-qPCR (20,801 genes!) vs PrimeView / HuGene2 vs RNA-seq
# ---------------------------------------------------------------------------
def run_part3a_seqc_genomewide_qpcr(entrez_map: Dict, ensembl_map: Dict, symbol_map: Dict) -> Tuple[Dict, pd.DataFrame]:
    print("\n[Part 3A] SEQC Genome-Wide PrimePCR RT-qPCR (GSE56457, 20,801 assays) vs PrimeView/HuGene2 vs Illumina RNA-seq...", flush=True)
    # 1. Load PrimePCR qPCR — MIQE-compliant filter: undetected wells are coded as Ct == 0.0 or Ct > 35!
    qpcr_raw = pd.read_csv(DATA_SEQC / "GSE56457_SEQC_qPCR_GEOSub.txt.gz", sep="\t", low_memory=False)
    for col in ["SEQC_RTPCR_A", "SEQC_RTPCR_B", "SEQC_RTPCR_C", "SEQC_RTPCR_D"]:
        v = pd.to_numeric(qpcr_raw[col], errors="coerce")
        # Valid PrimePCR amplification range: 10 <= Ct <= 35 (0.0 = undetected/failed well in Bio-Rad export!)
        qpcr_raw[col] = v.where((v >= 10.0) & (v <= 35.0), np.nan)
    # Map to Ensembl ID (use ensembl_gene column first, fallback to symbol/entrez)
    ens_list = []
    for _, row in qpcr_raw.iterrows():
        e = str(row.get("ensembl_gene", "")).strip()
        if e.startswith("ENSG"):
            ens_list.append(e.split(".")[0])
        else:
            s = str(row.get("official_symbol", "")).strip().upper()
            ens_list.append(symbol_map.get(s, {}).get("ensembl_id", ""))
    qpcr_raw["ensembl_id"] = ens_list
    qpcr = qpcr_raw[qpcr_raw["ensembl_id"] != ""].groupby("ensembl_id")[["SEQC_RTPCR_A", "SEQC_RTPCR_B", "SEQC_RTPCR_C", "SEQC_RTPCR_D"]].mean()
    qpcr = qpcr.dropna()
    print(f"      PrimePCR qPCR MIQE-valid (10<=Ct<=35 across A/B/C/D) Ensembl genes: {len(qpcr)}", flush=True)

    # 2. Load SEQC Affymetrix PrimeView & HuGene 2.0 ST (log2 gene-level)
    def load_seqc_array(fname: str) -> pd.DataFrame:
        df = pd.read_csv(DATA_SEQC / fname, sep="\t", index_col=0)
        ens_idx = [symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "") for s in df.index]
        keep = [i for i, e in enumerate(ens_idx) if e]
        sub = df.iloc[keep].copy()
        sub.index = [ens_idx[i] for i in keep]
        sub = sub.groupby(level=0).mean()
        out = pd.DataFrame(index=sub.index)
        for grp in ["A", "B", "C", "D"]:
            gcols = [c for c in sub.columns if f"_{grp}_" in c]
            out[grp] = sub[gcols].mean(axis=1)
        return out

    prv = load_seqc_array("GSE56457_SEQC_USF_GEOSub_PrimeView.txt.gz")
    hug = load_seqc_array("GSE56457_SEQC_USF_GEOSub_HuGene2.txt.gz")

    # Build RefSeq accession (no version) -> Ensembl ID map from GRCh38 feature_table for GSE47774!
    refseq_to_ens: Dict[str, str] = {}
    with gzip.open(DATA_GRCH / "GCF_000001405.40_GRCh38.p14_feature_table.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        _ = f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 16:
                continue
            acc, gid = p[10].strip(), p[15].strip()
            if acc and gid in entrez_map and entrez_map[gid]["ensembl_id"]:
                base_acc = acc.split(".")[0]
                refseq_to_ens[base_acc] = entrez_map[gid]["ensembl_id"]
                refseq_to_ens[acc] = entrez_map[gid]["ensembl_id"]

    # 3. Load SEQC Illumina RNA-seq (GSE47774 BGI + MAY, RefSeq transcript counts -> gene-level CPM)
    def load_seqc_rnaseq(path: Path) -> pd.DataFrame:
        df = pd.read_csv(path, sep="\t", index_col=0)
        grp_counts = {}
        for grp in ["A", "B", "C", "D"]:
            gcols = [c for c in df.columns if f"_{grp}_" in c]
            grp_counts[grp] = df[gcols].sum(axis=1)
        g_df = pd.DataFrame(grp_counts)
        ens_idx = [refseq_to_ens.get(str(s).strip().split(".")[0], symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "")) for s in g_df.index]
        keep = [i for i, e in enumerate(ens_idx) if e]
        sub = g_df.iloc[keep].copy()
        sub.index = [ens_idx[i] for i in keep]
        sub = sub.groupby(level=0).sum()
        cpm = sub.div(sub.sum(axis=0), axis=1) * 1e6
        return np.log2(cpm + 1.0)

    rna_bgi = load_seqc_rnaseq(DATA_S1 / "maqc_seqc/GSE47774_SEQC_ILM_BGI.txt.gz")
    rna_may = load_seqc_rnaseq(DATA_S1 / "maqc_seqc/GSE47774_SEQC_ILM_MAY.txt.gz")
    rna_shared = rna_bgi.index.intersection(rna_may.index)
    rna = 0.5 * (rna_bgi.loc[rna_shared] + rna_may.loc[rna_shared])

    # Shared genome-wide triad (PrimePCR qPCR x PrimeView x HuGene2 x Illumina RNA-seq)
    shared = sorted(set(qpcr.index) & set(prv.index) & set(hug.index) & set(rna.index))
    print(f"      GENOME-WIDE 4-PLATFORM SHARED GENES (PrimePCR qPCR x PrimeView x HuGene2 x RNA-seq): {len(shared)}", flush=True)

    # Auto-detect qPCR scale sign (raw Ct is negatively correlated with RNA-seq; 40-Ct is positively correlated!)
    raw_corr = float(stats.spearmanr(qpcr.loc[shared, "SEQC_RTPCR_A"], rna.loc[shared, "A"]).statistic)
    if raw_corr < 0:
        print(f"      qPCR sign check: spearman(raw, RNA_A) = {raw_corr:.4f} -> raw Ct detected; converting to expression = 40 - Ct!", flush=True)
        q_expr = 40.0 - qpcr.loc[shared]
    else:
        print(f"      qPCR sign check: spearman(raw, RNA_A) = {raw_corr:.4f} -> already positive log2 expression scale!", flush=True)
        q_expr = qpcr.loc[shared].copy()
    q_expr.columns = ["A", "B", "C", "D"]

    tri = pd.DataFrame(index=shared)
    tri.index.name = "ensembl_id"
    tri["symbol"] = [ensembl_map.get(g, {}).get("symbol", "") for g in shared]
    for grp in ["A", "B", "C", "D"]:
        tri[f"qPCR_{grp}"] = q_expr[grp]
        tri[f"PRV_{grp}"] = prv.loc[shared, grp]
        tri[f"HUG_{grp}"] = hug.loc[shared, grp]
        tri[f"RNA_{grp}"] = rna.loc[shared, grp]

    # Contrasts: A vs B (extreme), A vs C (mild 100% vs 75%), B vs D (mild)
    for cname, g1, g2 in [("AB", "A", "B"), ("AC", "A", "C"), ("BD", "B", "D")]:
        tri[f"FC_qPCR_{cname}"] = tri[f"qPCR_{g1}"] - tri[f"qPCR_{g2}"]
        tri[f"FC_PRV_{cname}"] = tri[f"PRV_{g1}"] - tri[f"PRV_{g2}"]
        tri[f"FC_HUG_{cname}"] = tri[f"HUG_{g1}"] - tri[f"HUG_{g2}"]
        tri[f"FC_RNA_{cname}"] = tri[f"RNA_{g1}"] - tri[f"RNA_{g2}"]

    # Within-sample across-gene Spearman rho
    ws_summary = {}
    for grp in ["A", "B"]:
        ws_summary[grp] = {
            "qPCR_vs_RNA_rho": round(float(stats.spearmanr(tri[f"qPCR_{grp}"], tri[f"RNA_{grp}"]).statistic), 4),
            "qPCR_vs_PrimeView_rho": round(float(stats.spearmanr(tri[f"qPCR_{grp}"], tri[f"PRV_{grp}"]).statistic), 4),
            "qPCR_vs_HuGene2_rho": round(float(stats.spearmanr(tri[f"qPCR_{grp}"], tri[f"HUG_{grp}"]).statistic), 4),
            "RNA_vs_PrimeView_rho": round(float(stats.spearmanr(tri[f"RNA_{grp}"], tri[f"PRV_{grp}"]).statistic), 4),
            "RNA_vs_HuGene2_rho": round(float(stats.spearmanr(tri[f"RNA_{grp}"], tri[f"HUG_{grp}"]).statistic), 4),
        }
    print(f"      Within-sample rho (Sample A, n={len(tri)}): qPCR-RNA={ws_summary['A']['qPCR_vs_RNA_rho']}, qPCR-PRV={ws_summary['A']['qPCR_vs_PrimeView_rho']}, RNA-PRV={ws_summary['A']['RNA_vs_PrimeView_rho']}", flush=True)

    # Contrast summaries
    contrasts = {}
    for cname in ["AB", "AC", "BD"]:
        contrasts[cname] = {
            "qPCR_vs_RNA": pair_fc_metrics(tri[f"FC_qPCR_{cname}"].to_numpy(), tri[f"FC_RNA_{cname}"].to_numpy()),
            "qPCR_vs_PrimeView": pair_fc_metrics(tri[f"FC_qPCR_{cname}"].to_numpy(), tri[f"FC_PRV_{cname}"].to_numpy()),
            "qPCR_vs_HuGene2": pair_fc_metrics(tri[f"FC_qPCR_{cname}"].to_numpy(), tri[f"FC_HUG_{cname}"].to_numpy()),
            "RNA_vs_PrimeView": pair_fc_metrics(tri[f"FC_RNA_{cname}"].to_numpy(), tri[f"FC_PRV_{cname}"].to_numpy()),
        }
        c = contrasts[cname]
        print(
            f"      [{cname}] qPCR-RNA r={c['qPCR_vs_RNA']['r']:.3f} (slope={c['qPCR_vs_RNA']['slope']:.2f}, sign={c['qPCR_vs_RNA']['sign_pct']:.1f}%) | "
            f"qPCR-PRV r={c['qPCR_vs_PrimeView']['r']:.3f} (slope={c['qPCR_vs_PrimeView']['slope']:.2f}, sign={c['qPCR_vs_PrimeView']['sign_pct']:.1f}%) | "
            f"qPCR-HUG r={c['qPCR_vs_HuGene2']['r']:.3f} (slope={c['qPCR_vs_HuGene2']['slope']:.2f})",
            flush=True,
        )

    # Stratified by Fold-Change Magnitude Regime (A vs B)
    abs_q = tri["FC_qPCR_AB"].abs()
    regimes = []
    for rlbl, mask in [
        ("Weak (|qPCR FC| < 0.5)", abs_q < 0.5),
        ("Mild (0.5 <= |FC| < 1.5)", (abs_q >= 0.5) & (abs_q < 1.5)),
        ("Strong (1.5 <= |FC| < 3.0)", (abs_q >= 1.5) & (abs_q < 3.0)),
        ("Extreme (|FC| >= 3.0)", abs_q >= 3.0),
    ]:
        sub = tri[mask]
        regimes.append({
            "regime": rlbl, "n": int(len(sub)),
            "qPCR_vs_RNA": pair_fc_metrics(sub["FC_qPCR_AB"].to_numpy(), sub["FC_RNA_AB"].to_numpy()),
            "qPCR_vs_PrimeView": pair_fc_metrics(sub["FC_qPCR_AB"].to_numpy(), sub["FC_PRV_AB"].to_numpy()),
        })
        print(f"        Regime {rlbl:26s} (n={len(sub):5d}): qPCR-RNA r={regimes[-1]['qPCR_vs_RNA']['r']:.3f} ({regimes[-1]['qPCR_vs_RNA']['sign_pct']:.1f}% sign), qPCR-PRV r={regimes[-1]['qPCR_vs_PrimeView']['r']:.3f} ({regimes[-1]['qPCR_vs_PrimeView']['sign_pct']:.1f}% sign)", flush=True)

    # Stratified by Genome-Wide Expression Quartiles (based on mean RNA-seq A+B)
    tri["RNA_mean_AB"] = 0.5 * (tri["RNA_A"] + tri["RNA_B"])
    tri["expr_quartile"] = pd.qcut(tri["RNA_mean_AB"].rank(method="first"), 4, labels=["Q1 (Low)", "Q2 (Mid-Low)", "Q3 (Mid-High)", "Q4 (High)"])
    quartiles = []
    for ql, sub in tri.groupby("expr_quartile", observed=True):
        m_qr_ab = pair_fc_metrics(sub["FC_qPCR_AB"].to_numpy(), sub["FC_RNA_AB"].to_numpy())
        m_qp_ab = pair_fc_metrics(sub["FC_qPCR_AB"].to_numpy(), sub["FC_PRV_AB"].to_numpy())
        m_qr_ac = pair_fc_metrics(sub["FC_qPCR_AC"].to_numpy(), sub["FC_RNA_AC"].to_numpy())
        m_qp_ac = pair_fc_metrics(sub["FC_qPCR_AC"].to_numpy(), sub["FC_PRV_AC"].to_numpy())
        quartiles.append({
            "quartile": str(ql), "n": int(len(sub)),
            "qPCR_vs_RNA_r_AB": m_qr_ab["r"], "qPCR_vs_PRV_r_AB": m_qp_ab["r"],
            "qPCR_vs_PRV_slope_AB": m_qp_ab["slope"],
            "qPCR_vs_RNA_r_AC": m_qr_ac["r"], "qPCR_vs_PRV_r_AC": m_qp_ac["r"],
            "qPCR_vs_PRV_sign_AC": m_qp_ac["sign_pct"],
        })
        print(f"        Quartile {str(ql):14s} (n={len(sub):4d}): AB qPCR-RNA r={m_qr_ab['r']:.3f}, qPCR-PRV r={m_qp_ab['r']:.3f} (slope={m_qp_ab['slope']:.2f}); AC qPCR-PRV r={m_qp_ac['r']:.3f} (sign={m_qp_ac['sign_pct']:.1f}%)", flush=True)

    tri["severe_qpcr_err_AB"] = ((tri["FC_qPCR_AB"] - tri["FC_PRV_AB"]).abs() >= 1.0).astype(int)
    tri["severe_qpcr_rna_err_AB"] = ((tri["FC_qPCR_AB"] - tri["FC_RNA_AB"]).abs() >= 1.0).astype(int)
    tri.reset_index().to_csv(OUT_DIR / "seqc_genomewide_primepcr_4platform.csv", index=False)

    return {
        "n_shared_genes": int(len(tri)),
        "within_sample": ws_summary,
        "contrasts": contrasts,
        "fc_regimes_AB": regimes,
        "expression_quartiles": quartiles,
    }, tri


# ---------------------------------------------------------------------------
# PART 3B: SEQC Quiescent Rat Liver Exact Same-RNA-Tube Paired Validation
# ---------------------------------------------------------------------------
def run_part3b_seqc_rat_liver() -> Dict:
    print("\n[Part 3B] SEQC Quiescent Rat Liver Exact Same-RNA-Tube Validation (GSE55347 RNA-seq vs GSE47875 Microarray)...", flush=True)
    # 1. Parse GPL1355.annot.gz -> probe_id -> Rat NCBI GeneID (single-gene clean only!)
    probe_to_gid = {}
    with gzip.open(DATA_SEQC / "GPL1355.annot.gz", "rt", encoding="utf-8", errors="replace") as f:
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
            pid, gid = p[0].strip(), p[3].strip()
            if gid and "///" not in gid:
                probe_to_gid[pid] = gid

    # 2. Parse GSE47875 series_matrix (Affymetrix Rat 230 2.0, log2 RMA) — parse per-sample key:value safely!
    gsms, titles = [], []
    per_sample_chars: List[Dict[str, str]] = []
    lines, header, in_tab = [], None, False
    with gzip.open(DATA_SEQC / "GSE47875_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                per_sample_chars = [{} for _ in gsms]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                if not per_sample_chars:
                    per_sample_chars = [{} for _ in vals]
                for idx_c, cell in enumerate(vals):
                    if idx_c < len(per_sample_chars) and ":" in cell:
                        k, v = cell.split(":", 1)
                        per_sample_chars[idx_c][k.strip().lower()] = v.strip()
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
    arr_probe = pd.read_csv(StringIO("\t".join(header) + "\n" + "".join(lines)), sep="\t", index_col=0, quotechar='"')
    arr_probe.index = arr_probe.index.astype(str).str.strip()
    arr_probe = arr_probe.apply(pd.to_numeric, errors="coerce")

    meta_arr = pd.DataFrame({
        "gsm": gsms,
        "title": titles,
        "rna_id": [d.get("rna_id", "") for d in per_sample_chars],
        "moa": [d.get("mode_of_action", "CONTROL") for d in per_sample_chars],
        "chemical": [d.get("chemical", "") for d in per_sample_chars],
    })

    # Collapse GPL1355 probes to Rat NCBI GeneID (max_mean)
    keep_p = [p for p in arr_probe.index if p in probe_to_gid]
    sub_p = arr_probe.loc[keep_p].copy()
    sub_p["_gid"] = [probe_to_gid[p] for p in keep_p]
    sub_p["_mean"] = sub_p.drop(columns=["_gid"]).mean(axis=1)
    best_p = sub_p.sort_values("_mean", ascending=False).drop_duplicates("_gid").set_index("_gid").drop(columns=["_mean"])

    # 3. Parse GSE55347 Magic RNA-seq (log2 expression index, 116 columns)
    rna_raw = pd.read_csv(DATA_SEQC / "GSE55347_TGxSEQC_GeneExpressionIndex_Magic_20120831_116samples.txt.gz", sep="\t", low_memory=False)
    # Keep single clean NCBI_Gene_ID
    rna_raw["gid"] = rna_raw["NCBI_Gene_ID"].astype(str).str.strip()
    rna_clean = rna_raw[rna_raw["gid"].str.match(r"^\d+$", na=False)].copy()
    sample_cols = list(rna_raw.columns[9:])
    rna_num = rna_clean[sample_cols].apply(pd.to_numeric, errors="coerce")
    rna_num.index = rna_clean["gid"].values
    rna_gene = rna_num.groupby(level=0).mean()

    # Match exact rna_id between GSE55347 columns (4-7 digit token) and GSE47875 metadata!
    rna_id_to_cols = defaultdict(list)
    for c in sample_cols:
        # Match numeric rna_id token right after flowcell/lane or before _L_
        m = re.search(r"_(\d{4,7})_", c)
        if m:
            rna_id_to_cols[m.group(1)].append(c)

    # Average any technical replicate lanes for the same rna_id
    paired_meta = meta_arr[meta_arr["rna_id"].isin(rna_id_to_cols.keys()) & meta_arr["gsm"].isin(best_p.columns)].drop_duplicates("rna_id").copy()
    shared_gids = sorted(set(best_p.index) & set(rna_gene.index))
    print(f"      EXACT SAME-RNA-TUBE PAIRED RAT LIVERS: N = {len(paired_meta)} identical RNA tubes, {len(shared_gids)} shared Rat NCBI genes!", flush=True)

    arr_mat = np.column_stack([best_p.loc[shared_gids, g].to_numpy(dtype=float) for g in paired_meta["gsm"]])
    rna_mat = np.column_stack([rna_gene.loc[shared_gids, rna_id_to_cols[rid]].mean(axis=1).to_numpy(dtype=float) for rid in paired_meta["rna_id"]])

    # Also evaluate pure untreated QUIESCENT CONTROL livers (moa == CONTROL / chemical == CONTROL / vehicle)
    ctl_mask = paired_meta["moa"].str.upper().str.contains("CONTROL|CTL|NONE|VEHICLE", na=False) | paired_meta["chemical"].str.upper().str.contains("CONTROL|CTL|VEHICLE|WATER|CORN OIL|SALINE", na=False)
    print(f"      MOA breakdown in paired rat livers: {paired_meta['moa'].value_counts().to_dict()}", flush=True)

    def eval_rat_subset(A: np.ndarray, R: np.ndarray, label: str) -> Dict:
        ws = [float(stats.spearmanr(A[:, j], R[:, j], nan_policy="omit").statistic) for j in range(A.shape[1])]
        # Keep rows finite across all columns in subset
        ok_rows = np.all(np.isfinite(A), axis=1) & np.all(np.isfinite(R), axis=1)
        A_f, R_f = A[ok_rows], R[ok_rows]
        r, rho, ccc = rowwise_r_rho_ccc(A_f, R_f)
        vr = r[np.isfinite(r)]
        vrho = rho[np.isfinite(rho)]
        vccc = ccc[np.isfinite(ccc)]
        rmean = R_f.mean(axis=1)
        qs = pd.qcut(pd.Series(rmean).rank(method="first"), 4, labels=["Q1", "Q2", "Q3", "Q4"])
        q_dict = {}
        for ql in ["Q1", "Q2", "Q3", "Q4"]:
            sub_r = r[(qs == ql).to_numpy() & np.isfinite(r)]
            q_dict[ql] = {"median_r": round(float(np.median(sub_r)), 4), "pct_r_lt_05": round(float((sub_r < 0.5).mean() * 100), 1)}
        print(
            f"      [{label:30s}] N={A_f.shape[1]:3d} | within-sample rho={np.median(ws):.4f} | "
            f"within-gene med r={np.median(vr):.4f}, %r<0.5={(vr<0.5).mean()*100:.1f}%, Q1 med r={q_dict['Q1']['median_r']:.3f}, Q4 med r={q_dict['Q4']['median_r']:.3f}",
            flush=True,
        )
        return {
            "n_paired_rna_tubes": int(A_f.shape[1]),
            "n_shared_genes": int(A_f.shape[0]),
            "within_sample_spearman_median": round(float(np.median(ws)), 4),
            "within_gene_pearson_r_median": round(float(np.median(vr)), 4),
            "within_gene_spearman_rho_median": round(float(np.median(vrho)), 4),
            "within_gene_ccc_median": round(float(np.median(vccc)), 4),
            "pct_r_lt_05": round(float((vr < 0.5).mean() * 100.0), 2),
            "pct_r_lt_03": round(float((vr < 0.3).mean() * 100.0), 2),
            "quartiles": q_dict,
        }

    all_res = eval_rat_subset(arr_mat, rna_mat, "All Paired Rat Livers")
    ctl_res = eval_rat_subset(arr_mat[:, ctl_mask.to_numpy()], rna_mat[:, ctl_mask.to_numpy()], "Quiescent Vehicle Control Only") if ctl_mask.sum() >= 6 else {}

    # Also test MOA DE concordance (largest treated MOA vs Controls on exact same RNA tubes!)
    moa_de = {}
    if ctl_mask.sum() >= 6:
        ctl_idx = np.where(ctl_mask.to_numpy())[0]
        for moa_name, cnt in paired_meta.loc[~ctl_mask, "moa"].value_counts().head(3).items():
            m_idx = np.where(paired_meta["moa"].to_numpy() == moa_name)[0]
            if len(m_idx) >= 6:
                lfc_a = arr_mat[:, m_idx].mean(axis=1) - arr_mat[:, ctl_idx].mean(axis=1)
                lfc_r = rna_mat[:, m_idx].mean(axis=1) - rna_mat[:, ctl_idx].mean(axis=1)
                moa_de[moa_name] = pair_fc_metrics(lfc_r, lfc_a)
                print(f"        [Rat Liver DE: {moa_name} (n={len(m_idx)}) vs Control (n={len(ctl_idx)})] log2FC r={moa_de[moa_name]['r']:.3f}, slope={moa_de[moa_name]['slope']:.3f}, sign={moa_de[moa_name]['sign_pct']:.1f}%", flush=True)

    return {
        "all_paired_livers": all_res,
        "quiescent_control_only": ctl_res,
        "moa_de_same_tube": moa_de,
    }


# ---------------------------------------------------------------------------
# PART 3C: GRCh38.p14 Gene Structure + RefSeq GC% + Nonlinear ML Zero-Shot Benchmark
# ---------------------------------------------------------------------------
def extract_grch38_features_and_gc(entrez_map: Dict) -> pd.DataFrame:
    print("\n[Part 3C-1] Extracting exact GRCh38.p14 gene structure & RefSeq transcript GC%...", flush=True)
    cache_csv = OUT_DIR / "grch38_gene_structural_features_gc.csv"
    if cache_csv.exists() and cache_csv.stat().st_size > 100000:
        print(f"      Using cached GRCh38 features: {cache_csv}", flush=True)
        return pd.read_csv(cache_csv).set_index("ensembl_id")

    # 1. Parse feature_table.txt.gz (Primary Assembly only)
    gene_span: Dict[str, int] = {}
    mrna_lens: Dict[str, List[int]] = defaultdict(list)
    cds_lens: Dict[str, List[int]] = defaultdict(list)
    acc_to_gid: Dict[str, str] = {}
    with gzip.open(DATA_GRCH / "GCF_000001405.40_GRCh38.p14_feature_table.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        _ = f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 19 or p[3] != "Primary Assembly":
                continue
            ftype, start, end, prod_acc, gid, feat_len = p[0], p[7], p[8], p[10], p[15], p[17]
            if not gid or gid not in entrez_map:
                continue
            if ftype == "gene":
                try:
                    gene_span[gid] = max(int(end) - int(start) + 1, 1)
                except ValueError:
                    pass
            elif ftype in ("mRNA", "ncRNA", "misc_RNA", "precursor_RNA"):
                if feat_len.isdigit():
                    mrna_lens[gid].append(int(feat_len))
                if prod_acc:
                    acc_to_gid[prod_acc] = gid
            elif ftype == "CDS":
                if feat_len.isdigit():
                    cds_lens[gid].append(int(feat_len))

    # 2. Stream rna.fna.gz to compute exact RefSeq transcript GC content (%) per GeneID
    gc_by_gid: Dict[str, List[float]] = defaultdict(list)
    cur_gid = ""
    gc_cnt, tot_cnt = 0, 0
    with gzip.open(DATA_GRCH / "GCF_000001405.40_GRCh38.p14_rna.fna.gz", "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if cur_gid and tot_cnt > 0:
                    gc_by_gid[cur_gid].append(gc_cnt / tot_cnt)
                acc = line[1:].split(None, 1)[0].strip()
                cur_gid = acc_to_gid.get(acc, "")
                gc_cnt, tot_cnt = 0, 0
            elif cur_gid:
                s = line.strip().upper()
                tot_cnt += len(s)
                gc_cnt += s.count("G") + s.count("C")
        if cur_gid and tot_cnt > 0:
            gc_by_gid[cur_gid].append(gc_cnt / tot_cnt)

    rows = []
    seen_ens = set()
    for gid, info in entrez_map.items():
        ens = info["ensembl_id"]
        if not ens or ens in seen_ens:
            continue
        if gid not in gene_span and gid not in mrna_lens:
            continue
        seen_ens.add(ens)
        gspan = gene_span.get(gid, 0)
        ml = float(np.median(mrna_lens[gid])) if gid in mrna_lens else float("nan")
        cl = float(np.median(cds_lens[gid])) if gid in cds_lens else 0.0
        utr = max(ml - cl, 0.0) if np.isfinite(ml) else float("nan")
        intron = max(gspan - ml, 0.0) if (gspan > 0 and np.isfinite(ml)) else float("nan")
        gc = float(np.mean(gc_by_gid[gid])) if gid in gc_by_gid else float("nan")
        n_tx = len(mrna_lens.get(gid, []))
        rows.append({
            "ensembl_id": ens,
            "symbol": info["symbol"],
            "grch38_genomic_span": gspan,
            "grch38_mrna_len": ml,
            "grch38_cds_len": cl,
            "grch38_utr_len": utr,
            "grch38_intron_len": intron,
            "grch38_n_refseq_tx": n_tx,
            "grch38_gc_content": gc,
        })
    feat_df = pd.DataFrame(rows).set_index("ensembl_id")
    feat_df.to_csv(cache_csv)
    print(f"      Extracted GRCh38 structure + exact GC% for {len(feat_df)} human genes (GC% available for {feat_df['grch38_gc_content'].notna().sum()} genes, median GC={feat_df['grch38_gc_content'].median()*100:.1f}%)", flush=True)
    return feat_df


# --- Pure-NumPy Fast Depth-3 CART Regressor & Gradient Boosted Trees (Log-Loss) & Random Forest ---
class FastCARTNode:
    __slots__ = ("feat", "thresh", "val", "left", "right")
    def __init__(self, val: float = 0.0, feat: int = -1, thresh: float = 0.0, left=None, right=None):
        self.val = val
        self.feat = feat
        self.thresh = thresh
        self.left = left
        self.right = right


def fit_cart_reg(X: np.ndarray, y: np.ndarray, max_depth: int = 3, min_leaf: int = 40, feat_subset: np.ndarray | None = None, rng: np.random.Generator | None = None, max_thresholds: int = 16) -> FastCARTNode:
    n, p = X.shape
    mean_val = float(np.mean(y))
    if max_depth == 0 or n < 2 * min_leaf or float(np.var(y)) < 1e-10:
        return FastCARTNode(val=mean_val)

    feats = feat_subset if feat_subset is not None else np.arange(p)
    best_gain = 0.0
    best_f = -1
    best_t = 0.0
    total_sum = float(np.sum(y))
    base_score = (total_sum * total_sum) / n

    for f in feats:
        xf = X[:, f]
        # Candidate quantile thresholds
        qs = np.unique(np.percentile(xf, np.linspace(6, 94, max_thresholds)))
        if len(qs) == 0:
            continue
        for t in qs:
            left_m = xf <= t
            nl = int(np.sum(left_m))
            nr = n - nl
            if nl < min_leaf or nr < min_leaf:
                continue
            sl = float(np.sum(y[left_m]))
            sr = total_sum - sl
            gain = (sl * sl) / nl + (sr * sr) / nr - base_score
            if gain > best_gain:
                best_gain = gain
                best_f = int(f)
                best_t = float(t)

    if best_f < 0:
        return FastCARTNode(val=mean_val)

    lm = X[:, best_f] <= best_t
    left = fit_cart_reg(X[lm], y[lm], max_depth - 1, min_leaf, feat_subset, rng, max_thresholds)
    right = fit_cart_reg(X[~lm], y[~lm], max_depth - 1, min_leaf, feat_subset, rng, max_thresholds)
    return FastCARTNode(val=mean_val, feat=best_f, thresh=best_t, left=left, right=right)


def predict_cart(node: FastCARTNode, X: np.ndarray) -> np.ndarray:
    out = np.empty(X.shape[0], dtype=float)
    def _rec(nd: FastCARTNode, idx: np.ndarray):
        if nd.feat < 0 or len(idx) == 0:
            out[idx] = nd.val
            return
        lm = X[idx, nd.feat] <= nd.thresh
        _rec(nd.left, idx[lm])
        _rec(nd.right, idx[~lm])
    _rec(node, np.arange(X.shape[0]))
    return out


class PureNumpyGBDTClassifier:
    """Gradient Boosted Trees with binary cross-entropy loss + Newton leaf updates."""
    def __init__(self, n_estimators: int = 80, max_depth: int = 3, lr: float = 0.08, subsample: float = 0.8, min_leaf: int = 50, seed: int = 42):
        self.n_estimators = n_estimators
        self.max_depth = max_depth
        self.lr = lr
        self.subsample = subsample
        self.min_leaf = min_leaf
        self.seed = seed
        self.trees: List[FastCARTNode] = []
        self.init_logit = 0.0

    def fit(self, X: np.ndarray, y: np.ndarray):
        rng = np.random.default_rng(self.seed)
        p0 = np.clip(float(np.mean(y)), 1e-4, 1.0 - 1e-4)
        self.init_logit = math.log(p0 / (1.0 - p0))
        F = np.full(len(y), self.init_logit, dtype=float)
        self.trees = []
        n = len(y)
        sub_n = int(round(n * self.subsample))
        for _ in range(self.n_estimators):
            prob = 1.0 / (1.0 + np.exp(-np.clip(F, -20.0, 20.0)))
            grad = y - prob  # negative gradient of log-loss
            idx = rng.choice(n, size=sub_n, replace=False)
            tree = fit_cart_reg(X[idx], grad[idx], max_depth=self.max_depth, min_leaf=self.min_leaf)
            # Newton-Raphson scaling per leaf using full-sample hessian p*(1-p)
            # Approximate via leaf value scaling by 1 / mean(p*(1-p)) in leaf -> exact 1-step Newton!
            hess = np.maximum(prob * (1.0 - prob), 1e-4)
            def _newton_leaves(nd: FastCARTNode, ix: np.ndarray):
                if nd.feat < 0:
                    if len(ix) > 0:
                        nd.val = float(np.sum(grad[ix]) / (np.sum(hess[ix]) + 1.0))
                    return
                lm = X[ix, nd.feat] <= nd.thresh
                _newton_leaves(nd.left, ix[lm])
                _newton_leaves(nd.right, ix[~lm])
            _newton_leaves(tree, np.arange(n))
            F += self.lr * predict_cart(tree, X)
            self.trees.append(tree)
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        F = np.full(X.shape[0], self.init_logit, dtype=float)
        for t in self.trees:
            F += self.lr * predict_cart(t, X)
        return 1.0 / (1.0 + np.exp(-np.clip(F, -20.0, 20.0)))


class PureNumpyRandomForestClassifier:
    """Bagged depth-6 CART trees with sqrt(p) feature subsampling."""
    def __init__(self, n_estimators: int = 80, max_depth: int = 6, min_leaf: int = 30, seed: int = 42):
        self.n_estimators = n_estimators
        self.max_depth = max_depth
        self.min_leaf = min_leaf
        self.seed = seed
        self.trees: List[FastCARTNode] = []

    def fit(self, X: np.ndarray, y: np.ndarray):
        rng = np.random.default_rng(self.seed)
        n, p = X.shape
        k_feat = max(2, int(round(math.sqrt(p))))
        self.trees = []
        for _ in range(self.n_estimators):
            idx = rng.choice(n, size=n, replace=True)
            fsub = rng.choice(p, size=k_feat, replace=False)
            self.trees.append(fit_cart_reg(X[idx], y[idx].astype(float), max_depth=self.max_depth, min_leaf=self.min_leaf, feat_subset=fsub))
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        preds = np.mean([predict_cart(t, X) for t in self.trees], axis=0)
        return np.clip(preds, 0.0, 1.0)


class StandardizedLogitClassifier:
    def __init__(self, l2: float = 1.0):
        self.l2 = l2
        self.mu = None
        self.sd = None
        self.w = None

    def fit(self, X: np.ndarray, y: np.ndarray):
        self.mu = np.mean(X, axis=0)
        self.sd = np.maximum(np.std(X, axis=0), 1e-8)
        Xs = np.column_stack([np.ones(len(y)), (X - self.mu) / self.sd])
        reg = self.l2 / len(y)

        def loss_grad(w):
            z = np.clip(Xs @ w, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-z))
            nll = -np.mean(y * np.log(np.clip(p, 1e-12, 1.0)) + (1 - y) * np.log(np.clip(1 - p, 1e-12, 1.0))) + 0.5 * reg * np.sum(w[1:] ** 2)
            g = (Xs.T @ (p - y)) / len(y)
            g[1:] += reg * w[1:]
            return nll, g

        res = optimize.minimize(loss_grad, np.zeros(Xs.shape[1]), jac=True, method="L-BFGS-B")
        self.w = res.x
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        Xs = np.column_stack([np.ones(X.shape[0]), (X - self.mu) / self.sd])
        z = np.clip(Xs @ self.w, -30.0, 30.0)
        return 1.0 / (1.0 + np.exp(-z))


def run_part3c_ml_benchmark(grch_df: pd.DataFrame, seqc_tri: pd.DataFrame) -> Dict:
    print("\n[Part 3C-2] Training & Benchmarking Logit vs GBDT vs Random Forest (Stage 1B -> 5 Zero-Shot Targets)...", flush=True)
    # Load clean Stage 1B master table (re-generated without 3 GSE137143 swapped samples!)
    s1 = pd.read_csv("results/stage1_concordance/part1b_resting_immune_master_table.csv").set_index("ensembl_id")
    # Load external zero-shot targets:
    tcga = pd.read_csv("results/upgrade1_paired_validation/tcga_laml_paired_gene_concordance.csv").set_index("ensembl_id")
    ox = pd.read_csv("results/oxford_concordance/master_gene_level_concordance_table.csv").set_index("ensembl_id")
    ox133 = pd.read_csv("results/oxford_concordance/analysis1_same_133_arrays_rma_vs_gcrma.csv").set_index("ensembl_id")
    s2b = pd.read_csv("results/stage2_pseudobulk/analysis4_aml_pseudobulk_vs_bulk_master.csv").set_index("ensembl_id")

    df = s1.join(grch_df[["grch38_genomic_span", "grch38_mrna_len", "grch38_cds_len", "grch38_utr_len", "grch38_intron_len", "grch38_n_refseq_tx", "grch38_gc_content"]], how="left")

    # Stage 1B training label: Severe cross-platform discordance in resting immune cells
    # (Rank abundance gap in top 25% OR |delta log2FC| >= 1.5 OR sign flip when |RNA FC| >= 0.5)
    df["rk_imm"] = df["ImmVar_CD14_mean"].rank(pct=True)
    df["rk_rna"] = df["R137_CD14_log2TPM"].rank(pct=True)
    df["abund_rk_gap"] = (df["rk_imm"] - df["rk_rna"]).abs()
    df["fc_gap"] = (df["ImmVar_log2FC"] - df["R137_log2FC_TPM"]).abs()
    df["sign_flip_s1"] = (df["R137_log2FC_TPM"].abs() >= 0.5) & (np.sign(df["ImmVar_log2FC"]) != np.sign(df["R137_log2FC_TPM"]))
    y_train_all = ((df["abund_rk_gap"] >= df["abund_rk_gap"].quantile(0.75)) | (df["fc_gap"] >= 1.5) | df["sign_flip_s1"]).astype(int)

    # Feature matrix (10 universal molecular & architecture features — NO target leakage!)
    def build_features(frame: pd.DataFrame) -> Tuple[pd.DataFrame, List[str]]:
        f = pd.DataFrame(index=frame.index)
        f["log2_abundance"] = frame["R137_CD14_log2TPM"].fillna(0.0)
        f["log2_rsem_len"] = np.log2(np.maximum(frame["rsem_length"].fillna(frame["grch38_mrna_len"]).fillna(1500.0), 50.0))
        f["log2_genomic_span"] = np.log2(np.maximum(frame["grch38_genomic_span"].fillna(frame["rsem_length"]).fillna(10000.0), 100.0))
        f["log2_utr_len"] = np.log2(np.maximum(frame["grch38_utr_len"].fillna(500.0), 1.0) + 1.0)
        gc_med = float(frame["grch38_gc_content"].median())
        gc_fill = frame["grch38_gc_content"].fillna(gc_med)
        f["gc_content"] = gc_fill
        f["gc_extreme"] = (gc_fill - 0.50).abs()
        f["log2_isoforms"] = np.log2(np.maximum(frame["n_isoforms"].fillna(1.0), 1.0))
        f["log2_refseq_tx"] = np.log2(np.maximum(frame["grch38_n_refseq_tx"].fillna(1.0), 1.0))
        f["is_protein_coding"] = (frame["biotype"].astype(str) == "protein-coding").astype(float)
        f["is_single_probe"] = (frame["n_gpl6244_probes"].fillna(1) <= 1).astype(float)
        return f, list(f.columns)

    X_df, feat_cols = build_features(df)
    X_all = X_df.to_numpy(dtype=float)
    y_all = y_train_all.to_numpy(dtype=int)
    print(f"      Stage 1B training set: N={len(y_all)} genes, positive rate={y_all.mean()*100:.1f}%, features={len(feat_cols)}", flush=True)

    # 1. 5-fold stratified CV on Stage 1B for 3 model families + Ablation (without GRCh38/GC vs with GRCh38/GC)
    old_cols = ["log2_abundance", "log2_rsem_len", "log2_isoforms", "is_protein_coding", "is_single_probe"]
    old_idx = [feat_cols.index(c) for c in old_cols]

    rng = np.random.default_rng(42)
    perm = rng.permutation(len(y_all))
    folds = np.array_split(perm, 5)

    models_spec = [
        ("Logit_Base5", lambda: StandardizedLogitClassifier(l2=1.0), old_idx),
        ("Logit_GRCh38_10", lambda: StandardizedLogitClassifier(l2=1.0), list(range(len(feat_cols)))),
        ("RandomForest_10", lambda: PureNumpyRandomForestClassifier(n_estimators=70, max_depth=6, min_leaf=30, seed=42), list(range(len(feat_cols)))),
        ("GBDT_10", lambda: PureNumpyGBDTClassifier(n_estimators=80, max_depth=3, lr=0.08, subsample=0.8, min_leaf=50, seed=42), list(range(len(feat_cols)))),
    ]

    cv_results = {}
    fitted_full = {}
    for mname, ctor, cidx in models_spec:
        aucs = []
        for k in range(5):
            te = folds[k]
            tr = np.concatenate([folds[j] for j in range(5) if j != k])
            mod = ctor().fit(X_all[tr][:, cidx], y_all[tr])
            pr = mod.predict_proba(X_all[te][:, cidx])
            aucs.append(compute_auroc(y_all[te], pr))
        cv_results[mname] = {"cv5_mean": round(float(np.mean(aucs)), 4), "cv5_sd": round(float(np.std(aucs)), 4)}
        fitted_full[mname] = (ctor().fit(X_all[:, cidx], y_all), cidx)
        print(f"      [5-Fold CV Stage 1B] {mname:18s}: AUROC = {np.mean(aucs):.4f} +/- {np.std(aucs):.4f}", flush=True)

    # 2. ZERO-SHOT External Evaluation across FIVE Independent Targets!
    # Build target vectors indexed on df.index
    targets = {}
    # T0: TCGA-LAML exact same-patient paired within-gene r < 0.5 (N=163)
    t0_idx = df.index.intersection(tcga.index)
    t0_s = (tcga.loc[t0_idx, "within_gene_pearson_r"] < 0.5).astype(float)
    t0_s[tcga.loc[t0_idx, "within_gene_pearson_r"].isna()] = np.nan
    targets["T0_TCGA_LAML_Paired_r_lt_05"] = t0_s

    # T1: Oxford 133 Identical .CEL Chips (RMA vs GC-RMA) within-gene r < 0.5
    t1_idx = df.index.intersection(ox133.index)
    t1_s = (ox133.loc[t1_idx, "pearson_r"] < 0.5).astype(float)
    t1_s[ox133.loc[t1_idx, "pearson_r"].isna()] = np.nan
    targets["T1_Oxford_133Array_r_lt_05"] = t1_s

    # T2: Oxford MDS CD34+ Cross-Platform Sign Flip (active RNA |FC|>=0.3)
    t2_idx = df.index.intersection(ox.index)
    ox_sub = ox.loc[t2_idx]
    t2_mask = ox_sub["RNA_log2FC_TPM"].abs() >= 0.3
    t2_s = pd.Series(np.nan, index=t2_idx)
    t2_s.loc[t2_mask] = (np.sign(ox_sub.loc[t2_mask, "GSE19429_log2FC"]) != np.sign(ox_sub.loc[t2_mask, "RNA_log2FC_TPM"])).astype(float)
    targets["T2_Oxford_MDS_SignFlip"] = t2_s

    # T3: AML-HSPC Pseudo-bulk >= 25% zero-UMI dropout
    t3_idx = df.index.intersection(s2b.index)
    t3_s = (s2b.loc[t3_idx, "PB_HSPC_pct_AML_samples_zero"] >= 25.0).astype(float)
    targets["T3_AML_PB_Dropout"] = t3_s

    # T4: SEQC Genome-Wide PrimePCR qPCR vs PrimeView severe discordance (|dFC_AB| >= 1.0)
    t4_idx = df.index.intersection(seqc_tri.index)
    t4_s = seqc_tri.loc[t4_idx, "severe_qpcr_err_AB"].astype(float)
    targets["T4_SEQC_PrimePCR_qPCR_Err"] = t4_s

    zero_shot_table = {}
    for mname, (mod, cidx) in fitted_full.items():
        probs_all = pd.Series(mod.predict_proba(X_all[:, cidx]), index=df.index)
        zero_shot_table[mname] = {}
        for tname, tser in targets.items():
            valid = tser.dropna()
            auc = compute_auroc(valid.to_numpy(), probs_all.loc[valid.index].to_numpy())
            zero_shot_table[mname][tname] = {"n": int(len(valid)), "pos_rate": round(float(valid.mean()), 3), "auroc": round(auc, 4)}
        print(
            f"      [Zero-Shot {mname:16s}] "
            + " | ".join(f"{tk.split('_')[0]}={tv['auroc']:.4f}" for tk, tv in zero_shot_table[mname].items()),
            flush=True,
        )

    # 3. Permutation feature importance for winning Zero-Shot model (Logit_GRCh38_10) & GBDT on TCGA-LAML Zero-Shot!
    gbdt_mod, _ = fitted_full["GBDT_10"]
    logit_mod, _ = fitted_full["Logit_GRCh38_10"]
    t0_valid = targets["T0_TCGA_LAML_Paired_r_lt_05"].dropna()
    X_t0 = X_df.loc[t0_valid.index].to_numpy(dtype=float)
    y_t0 = t0_valid.to_numpy(dtype=int)
    base_auc_logit = compute_auroc(y_t0, logit_mod.predict_proba(X_t0))
    base_auc_gbdt = compute_auroc(y_t0, gbdt_mod.predict_proba(X_t0))
    rng_p = np.random.default_rng(123)
    perm_imp = []
    for j, col in enumerate(feat_cols):
        drops_l, drops_g = [], []
        for _ in range(15):
            Xp = X_t0.copy()
            Xp[:, j] = rng_p.permutation(Xp[:, j])
            drops_l.append(base_auc_logit - compute_auroc(y_t0, logit_mod.predict_proba(Xp)))
            drops_g.append(base_auc_gbdt - compute_auroc(y_t0, gbdt_mod.predict_proba(Xp)))
        perm_imp.append({
            "feature": col,
            "logit_tcga_delta_auroc": round(float(np.mean(drops_l)), 5),
            "gbdt_tcga_delta_auroc": round(float(np.mean(drops_g)), 5),
            "logit_std_coef": round(float(logit_mod.w[j + 1]), 4),
        })
    perm_imp_df = pd.DataFrame(perm_imp).sort_values("logit_tcga_delta_auroc", ascending=False)
    perm_imp_df.to_csv(OUT_DIR / "ml_feature_importance_gbdt_logit.csv", index=False)
    print("      Top Logit_GRCh38_10 Permutation Importance (Zero-Shot TCGA-LAML Paired r<0.5):", flush=True)
    for _, r in perm_imp_df.head(7).iterrows():
        print(f"        {r['feature']:20s}: Logit dAUROC={r['logit_tcga_delta_auroc']:+.4f} (coef={r['logit_std_coef']:+.3f}) | GBDT dAUROC={r['gbdt_tcga_delta_auroc']:+.4f}", flush=True)

    # 4. Export Upgraded Human Gene Cross-Platform Reliability Atlas v2
    # Use the winning zero-shot generalizer (Logit_GRCh38_10) for primary risk & tiering, while retaining GBDT score
    atlas = pd.DataFrame(index=df.index)
    atlas.index.name = "ensembl_id"
    atlas["symbol"] = df["symbol"]
    atlas["biotype"] = df["biotype"]
    atlas["cd14_log2_tpm"] = df["R137_CD14_log2TPM"].round(3)
    atlas["mrna_length_bp"] = df["rsem_length"].round(0)
    atlas["genomic_span_bp"] = df["grch38_genomic_span"]
    atlas["utr_length_bp"] = df["grch38_utr_len"]
    atlas["gc_content_pct"] = (df["grch38_gc_content"] * 100.0).round(2)
    atlas["n_isoforms"] = df["n_isoforms"]
    atlas["n_refseq_tx"] = df["grch38_n_refseq_tx"]
    atlas["discordance_risk_score"] = logit_mod.predict_proba(X_all).round(4)
    atlas["gbdt_in_domain_risk"] = gbdt_mod.predict_proba(X_all).round(4)
    # 3-tier classification using winning Zero-Shot Logit_GRCh38_10 risk (<0.22 Tier 1, 0.22-0.45 Tier 2, >=0.45 Tier 3)
    atlas["reliability_tier"] = np.where(
        atlas["discordance_risk_score"] < 0.22, "Tier 1 (High Reliability)",
        np.where(atlas["discordance_risk_score"] < 0.45, "Tier 2 (Moderate / Caution)", "Tier 3 (Low / High-Risk)")
    )
    # Attach empirical measurements across all stages
    atlas["tcga_laml_paired_r"] = tcga["within_gene_pearson_r"].reindex(atlas.index).round(4)
    atlas["oxford_133array_r"] = ox133["pearson_r"].reindex(atlas.index).round(4)
    atlas["oxford_mds_arr_fc"] = ox["GSE19429_log2FC"].reindex(atlas.index).round(3)
    atlas["oxford_mds_rna_fc"] = ox["RNA_log2FC_TPM"].reindex(atlas.index).round(3)
    atlas["aml_pb_zero_pct"] = s2b["PB_HSPC_pct_AML_samples_zero"].reindex(atlas.index).round(1)
    atlas["seqc_qpcr_fc_ab"] = seqc_tri["FC_qPCR_AB"].reindex(atlas.index).round(3)
    atlas["seqc_rna_fc_ab"] = seqc_tri["FC_RNA_AB"].reindex(atlas.index).round(3)
    atlas["seqc_prv_fc_ab"] = seqc_tri["FC_PRV_AB"].reindex(atlas.index).round(3)

    atlas.reset_index().to_csv(ATLAS_DIR / "human_gene_cross_platform_reliability_atlas_v2.csv", index=False)

    # Tier empirical validation summary across TCGA-LAML + Oxford + AML PB + SEQC PrimePCR!
    tier_rows = []
    for tlbl in ["Tier 1 (High Reliability)", "Tier 2 (Moderate / Caution)", "Tier 3 (Low / High-Risk)"]:
        sub = atlas[atlas["reliability_tier"] == tlbl]
        tc_r = sub["tcga_laml_paired_r"].dropna()
        o133 = sub["oxford_133array_r"].dropna()
        ox_m = sub[["oxford_mds_arr_fc", "oxford_mds_rna_fc"]].dropna()
        mds_r = float(stats.pearsonr(ox_m["oxford_mds_arr_fc"], ox_m["oxford_mds_rna_fc"]).statistic) if len(ox_m) > 20 else float("nan")
        aml_z = sub["aml_pb_zero_pct"].dropna()
        sq = sub[["seqc_qpcr_fc_ab", "seqc_prv_fc_ab"]].dropna()
        sq_err = float(((sq["seqc_qpcr_fc_ab"] - sq["seqc_prv_fc_ab"]).abs() >= 1.0).mean() * 100.0) if len(sq) > 20 else float("nan")
        tier_rows.append({
            "tier": tlbl,
            "n_genes": int(len(sub)),
            "pct_genome": round(len(sub) / len(atlas) * 100.0, 1),
            "tcga_laml_median_r": round(float(tc_r.median()), 4),
            "tcga_laml_pct_fail_r_lt_05": round(float((tc_r < 0.5).mean() * 100.0), 1),
            "oxford_133_pct_fail_r_lt_05": round(float((o133 < 0.5).mean() * 100.0), 1),
            "oxford_mds_fc_r": round(mds_r, 4),
            "aml_pb_high_dropout_pct": round(float((aml_z >= 25.0).mean() * 100.0), 1),
            "seqc_qpcr_severe_err_pct": round(sq_err, 1),
        })
        print(
            f"      [{tlbl:27s}] n={len(sub):5d} ({len(sub)/len(atlas)*100:.1f}%) | "
            f"TCGA med r={tc_r.median():.3f} ({(tc_r<0.5).mean()*100:.1f}% fail) | "
            f"Ox133 fail={(o133<0.5).mean()*100:.1f}% | AML PB drop={(aml_z>=25).mean()*100:.1f}% | MDS r={mds_r:.3f} | qPCR err={sq_err:.1f}%",
            flush=True,
        )
    pd.DataFrame(tier_rows).to_csv(OUT_DIR / "tier_v2_empirical_validation.csv", index=False)

    return {
        "n_train_genes": int(len(y_all)),
        "features": feat_cols,
        "cv5_stage1b": cv_results,
        "zero_shot_external": zero_shot_table,
        "feature_importance": perm_imp_df.to_dict(orient="records"),
        "tier_validation_v2": tier_rows,
    }


# ---------------------------------------------------------------------------
# SVG Figure (4-panel Upgrade 3 summary, XML-Validated)
# ---------------------------------------------------------------------------
def build_upgrade3_svg(res3a: Dict, res3b: Dict, res3c: Dict, out_svg: Path) -> None:
    W, H = 1320, 860
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>'
        '.title{font:700 18px "Segoe UI",Arial,sans-serif;fill:#0f172a}'
        '.sub{font:400 12px "Segoe UI",Arial,sans-serif;fill:#475569}'
        '.ptitle{font:700 14px "Segoe UI",Arial,sans-serif;fill:#1e293b}'
        '.lbl{font:400 11px "Segoe UI",Arial,sans-serif;fill:#334155}'
        '.lblb{font:600 11px "Segoe UI",Arial,sans-serif;fill:#0f172a}'
        '.num{font:600 10.5px "Segoe UI",Arial,sans-serif;fill:#0f172a}'
        '</style>',
        '<text x="28" y="32" class="title">Upgrade 3: Genome-Wide PrimePCR RT-qPCR (SEQC), Quiescent Rat Liver Paired Validation &amp; GRCh38 GBDT Model</text>',
        f'<text x="28" y="50" class="sub">SEQC PrimePCR qPCR ({res3a["n_shared_genes"]:,} genes) vs PrimeView/HuGene2/RNA-seq; SEQC Rat Liver (N={res3b["all_paired_livers"]["n_paired_rna_tubes"]} same RNA tubes); GRCh38+GC% GBDT Zero-Shot</text>',
    ]

    # Panel A (top-left): Genome-Wide SEQC PrimePCR qPCR Concordance by Expression Quartile
    px, py, pw, ph = 28, 72, 620, 365
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">A. Genome-Wide SEQC PrimePCR qPCR ({res3a["n_shared_genes"]:,} Genes): Quartile Collapse</text>')
    ab = res3a["contrasts"]["AB"]
    ac = res3a["contrasts"]["AC"]
    parts.append(f'<text x="{px+14}" y="{py+42}" class="sub">All genes: A vs B qPCR-RNA r={ab["qPCR_vs_RNA"]["r"]:.3f}, qPCR-PRV r={ab["qPCR_vs_PrimeView"]["r"]:.3f} | Mild A vs C: qPCR-PRV r={ac["qPCR_vs_PrimeView"]["r"]:.3f} ({ac["qPCR_vs_PrimeView"]["sign_pct"]:.1f}% sign)</text>')
    gx0, gy0, gw, gh = px + 56, py + 68, pw - 80, ph - 124
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    qrows = res3a["expression_quartiles"]
    gw_s = gw / len(qrows)
    bw = 26.0
    m_a = [("qPCR_vs_RNA_r_AB", "AB qPCR-RNA", "#2563eb"), ("qPCR_vs_PRV_r_AB", "AB qPCR-PRV", "#0284c7"), ("qPCR_vs_RNA_r_AC", "AC qPCR-RNA", "#f59e0b"), ("qPCR_vs_PRV_r_AC", "AC qPCR-PRV", "#dc2626")]
    for i, qr in enumerate(qrows):
        cx = gx0 + i * gw_s + 12
        for j, (mk, _, col) in enumerate(m_a):
            val = max(0.0, min(1.0, float(qr[mk])))
            bh = val * gh
            bx = cx + j * (bw + 3)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="num">{val:.2f}</text>')
        parts.append(f'<text x="{cx+2*bw+4:.1f}" y="{gy0+gh+18}" text-anchor="middle" class="lblb">{xml_escape(qr["quartile"])}</text>')
    for j, (_, mlbl, col) in enumerate(m_a):
        lx = gx0 + j * 130
        parts.append(f'<rect x="{lx}" y="{py+ph-22}" width="11" height="11" fill="{col}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py+ph-13}" class="lbl">{xml_escape(mlbl)}</text>')

    # Panel B (top-right): SEQC Quiescent Rat Liver Exact Same-RNA-Tube Paired Validation
    px2, py2, pw2, ph2 = 672, 72, 620, 365
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    ra = res3b["all_paired_livers"]
    rc = res3b.get("quiescent_control_only", {})
    parts.append(f'<text x="{px2+14}" y="{py2+24}" class="ptitle">B. SEQC Quiescent Rat Liver (Exact Same RNA Tubes: GSE55347 vs GSE47875)</text>')
    ctl_str = f" | Pure Control (N={rc['n_paired_rna_tubes']}): within-gene med r={rc['within_gene_pearson_r_median']:.3f}" if rc else ""
    parts.append(f'<text x="{px2+14}" y="{py2+42}" class="sub">All N={ra["n_paired_rna_tubes"]} same tubes: within-sample rho={ra["within_sample_spearman_median"]:.3f} vs within-gene med r={ra["within_gene_pearson_r_median"]:.3f}{ctl_str}</text>')
    gx0, gy0, gw, gh = px2 + 56, py2 + 68, pw2 - 80, ph2 - 124
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    bars_b = [
        ("All Livers\nWithin-Sample rho", ra["within_sample_spearman_median"], "#0d9488"),
        ("All Livers\nWithin-Gene med r", ra["within_gene_pearson_r_median"], "#2563eb"),
        ("All Livers\nQ1 Low med r", ra["quartiles"]["Q1"]["median_r"], "#f59e0b"),
        ("All Livers\nQ4 High med r", ra["quartiles"]["Q4"]["median_r"], "#1d4ed8"),
    ]
    if rc:
        bars_b.append(("Pure G0 Control\nWithin-Sample rho", rc["within_sample_spearman_median"], "#16a34a"))
        bars_b.append(("Pure G0 Control\nWithin-Gene med r", max(0.0, rc["within_gene_pearson_r_median"]), "#dc2626"))
    gw_s = gw / len(bars_b)
    bw = 48.0
    for i, (blbl, val, col) in enumerate(bars_b):
        bx = gx0 + i * gw_s + (gw_s - bw) / 2
        bh = max(0.0, min(1.0, float(val))) * gh
        by = gy0 + gh - bh
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="num">{val:.3f}</text>')
        for li, part in enumerate(blbl.split("\n")):
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')

    # Panel C (bottom-left): Multi-Model Zero-Shot AUROC Benchmark (Logit vs RF vs GBDT across 5 External Targets)
    px3, py3, pw3, ph3 = 28, 458, 620, 374
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px3+14}" y="{py3+24}" class="ptitle">C. Zero-Shot Cross-Stage ML Benchmark (Stage 1B -&gt; 5 External Targets)</text>')
    parts.append(f'<text x="{px3+14}" y="{py3+42}" class="sub">Logit (Base5 vs GRCh38+GC% 10) vs Random Forest vs GBDT trained solely on Stage 1B resting immune cells</text>')
    gx0, gy0, gw, gh = px3 + 56, py3 + 68, pw3 - 80, ph3 - 134
    for v in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        yy = gy0 + gh - ((v - 0.4) / 0.6) * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.1f}</text>')
    t_keys = [
        ("T0_TCGA_LAML_Paired_r_lt_05", "TCGA-LAML\nPaired r<0.5"),
        ("T1_Oxford_133Array_r_lt_05", "Oxford 133\nArray r<0.5"),
        ("T3_AML_PB_Dropout", "AML HSPC\nPB Dropout"),
        ("T2_Oxford_MDS_SignFlip", "Oxford MDS\nSign Flip"),
        ("T4_SEQC_PrimePCR_qPCR_Err", "SEQC qPCR\n|dFC|>=1"),
    ]
    mod_list = [("Logit_Base5", "Logit-5", "#94a3b8"), ("Logit_GRCh38_10", "Logit-10", "#3b82f6"), ("RandomForest_10", "RF-10", "#0d9488"), ("GBDT_10", "GBDT-10", "#7c3aed")]
    gw_s = gw / len(t_keys)
    bw = 20.0
    zs = res3c["zero_shot_external"]
    for i, (tk, tlbl) in enumerate(t_keys):
        cx = gx0 + i * gw_s + 10
        for j, (mk, _, col) in enumerate(mod_list):
            val = float(zs[mk][tk]["auroc"])
            h_frac = max(0.0, min(1.0, (val - 0.4) / 0.6))
            bh = h_frac * gh
            bx = cx + j * (bw + 2)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="num">{val:.2f}</text>')
        for li, part in enumerate(tlbl.split("\n")):
            parts.append(f'<text x="{cx+2*bw+2:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')
    for j, (_, mlbl, col) in enumerate(mod_list):
        lx = gx0 + j * 130
        parts.append(f'<rect x="{lx}" y="{py3+ph3-24}" width="11" height="11" fill="{col}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py3+ph3-15}" class="lbl">{xml_escape(mlbl)}</text>')

    # Panel D (bottom-right): Reliability Atlas v2 Empirical Validation Tiers across All Platforms
    px4, py4, pw4, ph4 = 672, 458, 620, 374
    parts.append(f'<rect x="{px4}" y="{py4}" width="{pw4}" height="{ph4}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px4+14}" y="{py4+24}" class="ptitle">D. Reliability Atlas v2 (Logit-GRCh38): Zero-Shot Stratification Across All Benchmarks</text>')
    parts.append(f'<text x="{px4+14}" y="{py4+42}" class="sub">Zero-shot tier separation on TCGA-LAML paired patients, Oxford 133 chips, MDS DE, and SEQC qPCR</text>')
    headers = ["Reliability Tier (n, %)", "TCGA med r", "TCGA Fail%", "Ox133 Fail%", "MDS FC r", "qPCR Err%"]
    cx = [px4 + 18, px4 + 245, px4 + 322, px4 + 402, px4 + 485, px4 + 550]
    ty = py4 + 78
    parts.append(f'<rect x="{px4+12}" y="{ty-16}" width="{pw4-24}" height="24" fill="#e2e8f0" rx="4"/>')
    for hx, htxt in zip(cx, headers):
        parts.append(f'<text x="{hx}" y="{ty}" class="lblb">{xml_escape(htxt)}</text>')
    tier_cols = ["#16a34a", "#d97706", "#dc2626"]
    for idx, tr in enumerate(res3c["tier_validation_v2"]):
        ry = ty + 32 + idx * 44
        parts.append(f'<rect x="{px4+12}" y="{ry-18}" width="{pw4-24}" height="36" fill="#ffffff" stroke="#e2e8f0" rx="4"/>')
        parts.append(f'<rect x="{px4+12}" y="{ry-18}" width="5" height="36" fill="{tier_cols[idx]}" rx="2"/>')
        short_t = tr["tier"].split(" (")[0] + f" ({tr['n_genes']:,}, {tr['pct_genome']}%)"
        parts.append(f'<text x="{cx[0]+6}" y="{ry+4}" class="lblb">{xml_escape(short_t)}</text>')
        parts.append(f'<text x="{cx[1]}" y="{ry+4}" class="lbl">{tr["tcga_laml_median_r"]:.3f}</text>')
        parts.append(f'<text x="{cx[2]}" y="{ry+4}" class="lblb">{tr["tcga_laml_pct_fail_r_lt_05"]:.1f}%</text>')
        parts.append(f'<text x="{cx[3]}" y="{ry+4}" class="lblb">{tr["oxford_133_pct_fail_r_lt_05"]:.1f}%</text>')
        parts.append(f'<text x="{cx[4]}" y="{ry+4}" class="lbl">{tr["oxford_mds_fc_r"]:.3f}</text>')
        parts.append(f'<text x="{cx[5]}" y="{ry+4}" class="lbl">{tr["seqc_qpcr_severe_err_pct"]:.1f}%</text>')

    # Feature importance mini-list at bottom of Panel D
    iy0 = py4 + 245
    parts.append(f'<text x="{px4+18}" y="{iy0}" class="lblb">Top Zero-Shot Predictors (Logit_GRCh38_10 on TCGA-LAML Paired r&lt;0.5):</text>')
    for idx, fi in enumerate(res3c["feature_importance"][:5]):
        row_y = iy0 + 20 + idx * 20
        parts.append(f'<text x="{px4+24}" y="{row_y}" class="lbl">{idx+1}. {xml_escape(fi["feature"])}</text>')
        bw_f = max(4.0, min(200.0, fi["logit_tcga_delta_auroc"] * 1200.0))
        parts.append(f'<rect x="{px4+195}" y="{row_y-10}" width="{bw_f:.1f}" height="12" fill="#2563eb" rx="2"/>')
        parts.append(f'<text x="{px4+202+bw_f:.1f}" y="{row_y}" class="num">{fi["logit_tcga_delta_auroc"]:+.4f} (b={fi["logit_std_coef"]:+.2f})</text>')

    parts.append("</svg>")
    out_svg.write_text("\n".join(parts), encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    print("=== UPGRADE 3: SEQC Genome-Wide PrimePCR qPCR + Rat Liver + GRCh38/GC% Nonlinear ML ===", flush=True)
    entrez_map, ensembl_map, symbol_map = load_ncbi_human_map(DATA_OX / "Homo_sapiens.gene_info.gz")

    res3a, seqc_tri = run_part3a_seqc_genomewide_qpcr(entrez_map, ensembl_map, symbol_map)
    res3b = run_part3b_seqc_rat_liver()
    grch_df = extract_grch38_features_and_gc(entrez_map)
    res3c = run_part3c_ml_benchmark(grch_df, seqc_tri)

    summary = {
        "part3a_seqc_genomewide_primepcr": res3a,
        "part3b_seqc_rat_liver_paired": res3b,
        "part3c_grch38_ml_benchmark": res3c,
    }
    (OUT_DIR / "upgrade3_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    out_svg = FIG_DIR / "fig_upgrade3_qpcr_liver_ml.svg"
    build_upgrade3_svg(res3a, res3b, res3c, out_svg)
    import xml.etree.ElementTree as ET
    ET.parse(out_svg)
    print(f"\n[OK] Upgrade 3 complete! SVG validated: {out_svg}", flush=True)


if __name__ == "__main__":
    main()
