#!/usr/bin/env python3
"""
Upgrade 1: Eliminating Unpaired-Cohort & Gating Confounding
===========================================================
Three decisive validation modules:
  Part 1A — TCGA-LAML Exact Same-Patient Paired Microarray (GSE68833, GPL570)
            vs Bulk RNA-seq (HiSeqV2 RSEM) + Survival & LSC17 Clinical Reclassification:
            Eliminates unpaired-cohort confounding completely on ~160-170 identical AML patients;
            quantifies within-gene cross-patient Pearson r/CCC, exact same-patient DE concordance
            (Poor vs Favorable cytogenetics; FAB M4/M5 vs M1/M2), and patient-level LSC17 risk
            reclassification (Cohen's Kappa, % flipped, Cox HR, Kaplan-Meier Log-rank p, C-index).
  Part 1B — Human Bone Marrow CITE-seq (GSE128639, 33,454 cells, 25 surface ADTs incl. CD34 & CD38):
            Directly proves CD34 mRNA dropout inside surface-CD34-protein-positive (CD34 ADT+)
            and primitive CD34+CD38- HSC/MPP cells, quantifies CD34-ADT- contamination inside
            naive CD34 mRNA > 0 gating, and benchmarks surface-protein vs transcriptional vs
            naive mRNA pseudo-bulk against Oxford physically sorted HD CD34+ Bulk RNA-seq.
  Part 1C — GSE116256 AML-D0 Stratified by Molecular Immunophenotype:
            Splits AML-D0 into CD34+ (NPM1-WT, n=7) vs CD34- (NPM1-mut, n=5) AML and re-evaluates
            against physically sorted GSE30029 CD34+ AML (global log2FC & LSC17), proving that
            CD34 dropout and cross-platform discordance persist even inside true CD34+ AML.
"""

from __future__ import annotations

import gzip
import json
import math
import re
from io import StringIO
from pathlib import Path
from typing import Dict, List, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd
from scipy import special, stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

DATA_TCGA = Path("data/upgrade_tcga_laml")
DATA_CITE = Path("data/upgrade_citeseq_bm/raw")
DATA_OX = Path("data/oxford_expression")
DATA_S2 = Path("data/stage2_scrna_and_aml")
AUDIT_OX = Path("results/geo_audit")
AUDIT_EXT = Path("results/geo_audit_extended")

OUT_DIR = Path("results/upgrade1_paired_validation")
FIG_DIR = OUT_DIR / "figures"

# Official published Ng et al., Nature 2016 (540:433-437) LSC17 weights
LSC17_WEIGHTS = {
    "DNMT3B": 0.0874,
    "ZBTB46": -0.0347,
    "NYNRIN": 0.00865,
    "ARHGAP22": -0.0138,
    "LAPTM4B": 0.00582,
    "MMRN1": 0.0258,
    "DPYSL3": 0.0284,
    "FAM30A": 0.0196,    # KIAA0125
    "CDK6": -0.0704,
    "CPXM1": -0.0258,
    "SOCS2": 0.0271,
    "SMIM24": -0.0226,   # C19orf77
    "EMP1": 0.0146,
    "BEX3": 0.0465,      # NGFRAP1
    "CD34": 0.0338,
    "AKR1C3": -0.0402,
    "ADGRG1": 0.0501,    # GPR56
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def load_ncbi_gene_info(path: Path) -> Tuple[Dict[str, Dict], Dict[str, Dict], Dict[str, Dict]]:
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
    # Explicit HGNC LSC17 alias guards
    for alias, official in [("KIAA0125", "FAM30A"), ("C19ORF77", "SMIM24"), ("NGFRAP1", "BEX3"), ("GPR56", "ADGRG1")]:
        if official in symbol_map:
            symbol_map[alias] = symbol_map[official]
    return entrez_map, ensembl_map, symbol_map


def load_gpl_clean(path: Path, entrez_map: Dict[str, Dict]) -> pd.DataFrame:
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
            pid, gid = p[0].strip(), p[3].strip()
            if not gid or "///" in gid:
                continue
            info = entrez_map.get(gid)
            if not info or not info["ensembl_id"]:
                continue
            rows.append({
                "probe_id": pid,
                "ensembl_id": info["ensembl_id"],
                "symbol": info["symbol"],
                "biotype": info["biotype"],
            })
    return pd.DataFrame(rows)


def rowwise_pearson_spearman_ccc(a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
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
    # Vectorized rank Spearman
    ra = np.apply_along_axis(stats.rankdata, 1, a)
    rb = np.apply_along_axis(stats.rankdata, 1, b)
    mra = ra - ra.mean(axis=1, keepdims=True)
    mrb = rb - rb.mean(axis=1, keepdims=True)
    d_r = np.sqrt((mra ** 2).sum(axis=1) * (mrb ** 2).sum(axis=1))
    rho = np.where(d_r > 1e-12, (mra * mrb).sum(axis=1) / d_r, np.nan)
    return r, rho, ccc


def limma_ebayes_two_group(df: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str]) -> pd.DataFrame:
    from scipy import optimize
    x1 = df[list(grp_a)].to_numpy(dtype=float)
    x2 = df[list(grp_b)].to_numpy(dtype=float)
    n1, n2 = x1.shape[1], x2.shape[1]
    df_res = float(n1 + n2 - 2)
    m1, m2 = np.mean(x1, axis=1), np.mean(x2, axis=1)
    s2 = (np.sum((x1 - m1[:, None]) ** 2, axis=1) + np.sum((x2 - m2[:, None]) ** 2, axis=1)) / df_res
    ok = np.isfinite(s2) & (s2 > 1e-12)
    z = np.log(s2[ok])
    e = z - special.digamma(df_res / 2.0) + math.log(df_res / 2.0)
    target = float(np.var(e, ddof=1)) - float(special.polygamma(1, df_res / 2.0))
    if target <= 1e-8:
        d0, s02 = 1e6, float(math.exp(np.mean(e)))
        s2_post, df_tot = np.full_like(s2, s02), 1e6
    else:
        half_d0 = optimize.brentq(lambda x: float(special.polygamma(1, x)) - target, 1e-4, 1e5, xtol=1e-10)
        d0 = 2.0 * half_d0
        s02 = float(math.exp(float(np.mean(e)) + special.digamma(half_d0) - math.log(half_d0)))
        s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
        df_tot = d0 + df_res
    lfc = m1 - m2
    t_mod = lfc / np.sqrt(np.maximum(s2_post * (1.0 / n1 + 1.0 / n2), 1e-18))
    pvals = np.clip(2.0 * stats.t.sf(np.abs(t_mod), df_tot), 0.0, 1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")
    return pd.DataFrame({"log2FC": lfc, "t_stat": t_mod, "pval": pvals, "fdr": fdr}, index=df.index)


def logrank_test_two_groups(times: np.ndarray, events: np.ndarray, group: np.ndarray) -> Tuple[float, float]:
    """Exact Mantel-Haenszel two-group log-rank test (chi2, two-sided p)."""
    ok = np.isfinite(times) & np.isfinite(events) & (times >= 0)
    t, e, g = times[ok], events[ok].astype(int), group[ok].astype(int)
    event_times = np.unique(t[e == 1])
    O1, E1, V1 = 0.0, 0.0, 0.0
    for et in event_times:
        at_risk = t >= et
        n_total = int(np.sum(at_risk))
        n1 = int(np.sum(at_risk & (g == 1)))
        d_total = int(np.sum((t == et) & (e == 1)))
        d1 = int(np.sum((t == et) & (e == 1) & (g == 1)))
        if n_total <= 1:
            continue
        e1 = d_total * (n1 / n_total)
        v1 = (n1 * (n_total - n1) * d_total * (n_total - d_total)) / (n_total ** 2 * (n_total - 1))
        O1 += d1
        E1 += e1
        V1 += v1
    if V1 <= 1e-12:
        return 0.0, 1.0
    chi2 = ((O1 - E1) ** 2) / V1
    pval = float(stats.chi2.sf(chi2, df=1))
    return float(chi2), pval


def km_median_survival(times: np.ndarray, events: np.ndarray) -> float:
    ok = np.isfinite(times) & np.isfinite(events) & (times >= 0)
    t, e = times[ok], events[ok].astype(int)
    if len(t) == 0:
        return float("nan")
    s = 1.0
    for et in np.unique(t[e == 1]):
        n_risk = int(np.sum(t >= et))
        d = int(np.sum((t == et) & (e == 1)))
        s *= (1.0 - d / n_risk)
        if s <= 0.5:
            return float(et)
    return float("nan")


def harrell_c_index(times: np.ndarray, events: np.ndarray, risk_score: np.ndarray) -> float:
    ok = np.isfinite(times) & np.isfinite(events) & np.isfinite(risk_score) & (times >= 0)
    t, e, r = times[ok], events[ok].astype(int), risk_score[ok]
    conc, tied, perm = 0.0, 0.0, 0.0
    n = len(t)
    for i in range(n):
        if e[i] != 1:
            continue
        for j in range(n):
            if t[j] > t[i]:
                perm += 1.0
                if r[i] > r[j]:
                    conc += 1.0
                elif r[i] == r[j]:
                    tied += 1.0
    return float((conc + 0.5 * tied) / perm) if perm > 0 else float("nan")


def cohens_kappa_binary(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    n = len(a)
    po = float(np.mean(a == b))
    p1_a, p1_b = float(np.mean(a == 1)), float(np.mean(b == 1))
    pe = p1_a * p1_b + (1.0 - p1_a) * (1.0 - p1_b)
    kappa = (po - pe) / (1.0 - pe) if abs(1.0 - pe) > 1e-12 else 1.0
    se = math.sqrt(po * (1.0 - po) / max(n * (1.0 - pe) ** 2, 1e-12))
    return float(kappa), float(se)


# ---------------------------------------------------------------------------
# PART 1A: TCGA-LAML Exact Same-Patient Paired Analysis
# ---------------------------------------------------------------------------
def run_part1a_tcga_laml(entrez_map: Dict, ensembl_map: Dict, symbol_map: Dict) -> Tuple[Dict, pd.DataFrame, pd.DataFrame]:
    print("\n[Part 1A] TCGA-LAML Exact Same-Patient Paired Microarray (GSE68833) vs Bulk RNA-seq (HiSeqV2)...", flush=True)
    gpl570_map = load_gpl_clean(DATA_OX / "GPL570.annot.gz", entrez_map)

    # 1. Parse GSE68833 series matrix + patient barcodes
    titles, gsms, lines, header, in_tab = [], [], [], None, False
    with gzip.open(DATA_TCGA / "GSE68833_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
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
    arr_probe = pd.read_csv(StringIO("\t".join(header) + "\n" + "".join(lines)), sep="\t", index_col=0, quotechar='"')
    arr_probe.index = arr_probe.index.astype(str).str.strip()
    arr_probe = arr_probe.apply(pd.to_numeric, errors="coerce")

    # Map GSM -> TCGA patient barcode (TCGA-AB-XXXX)
    gsm_to_patient = {}
    for gsm, ttl in zip(gsms, titles):
        m = re.search(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", ttl)
        if m:
            gsm_to_patient[gsm] = m.group(1)
    # Deduplicate if any patient appears >1 time
    patient_to_gsm = {}
    for gsm in arr_probe.columns:
        pat = gsm_to_patient.get(gsm)
        if pat and pat not in patient_to_gsm:
            patient_to_gsm[pat] = gsm

    # Verify linear scale -> log2(max(x, 1.0))
    arr_med = float(np.nanmedian(arr_probe.to_numpy()))
    arr_max = float(np.nanmax(arr_probe.to_numpy()))
    print(f"      GSE68833 raw probe scale: median={arr_med:.2f}, max={arr_max:.2f} -> log2 transform applied", flush=True)
    arr_log2_probe = np.log2(np.maximum(arr_probe, 1.0))

    # Collapse probes to Ensembl (max_mean) and record n_probes
    sub_map = gpl570_map[gpl570_map["probe_id"].isin(arr_log2_probe.index)].copy()
    n_probes_ens = sub_map.groupby("ensembl_id")["probe_id"].nunique()
    sub_map["p_mean"] = arr_log2_probe.loc[sub_map["probe_id"]].mean(axis=1).values
    best = sub_map.sort_values("p_mean", ascending=False).drop_duplicates("ensembl_id")
    arr_gene = arr_log2_probe.loc[best["probe_id"]].copy()
    arr_gene.index = best["ensembl_id"].values
    # Rename columns to TCGA patient ID
    valid_pats_arr = [p for p in sorted(patient_to_gsm) if patient_to_gsm[p] in arr_gene.columns]
    arr_gene = arr_gene[[patient_to_gsm[p] for p in valid_pats_arr]]
    arr_gene.columns = valid_pats_arr

    # 2. Load TCGA_LAML_HiSeqV2.gz (already log2(RSEM + 1))
    rna_raw = pd.read_csv(DATA_TCGA / "TCGA_LAML_HiSeqV2.gz", sep="\t", index_col=0)
    # Map row symbols -> Ensembl ID via NCBI symbol_map
    ens_idx = [symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "") for s in rna_raw.index]
    keep = [i for i, e in enumerate(ens_idx) if e]
    rna_gene = rna_raw.iloc[keep].copy()
    rna_gene.index = [ens_idx[i] for i in keep]
    if rna_gene.index.duplicated().any():
        rna_gene = rna_gene.groupby(level=0).mean()
    # Map TCGA-AB-XXXX-03 -> TCGA-AB-XXXX
    rna_pat_cols = {}
    for c in rna_gene.columns:
        m = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", str(c))
        if m and m.group(1) not in rna_pat_cols:
            rna_pat_cols[m.group(1)] = c

    paired_patients = sorted(set(arr_gene.columns) & set(rna_pat_cols.keys()))
    shared_genes = sorted(set(arr_gene.index) & set(rna_gene.index))
    print(f"      EXACT SAME-PATIENT PAIRED TCGA-LAML: N = {len(paired_patients)} patients, {len(shared_genes)} shared clean Ensembl genes!", flush=True)

    A = arr_gene.loc[shared_genes, paired_patients].to_numpy(dtype=float)
    R = rna_gene.loc[shared_genes, [rna_pat_cols[p] for p in paired_patients]].to_numpy(dtype=float)

    # 3. Within-sample vs within-gene exact same-patient metrics
    ws_rhos = [float(stats.spearmanr(A[:, j], R[:, j]).statistic) for j in range(A.shape[1])]
    wg_r, wg_rho, wg_ccc = rowwise_pearson_spearman_ccc(A, R)
    rna_mean = R.mean(axis=1)
    arr_mean = A.mean(axis=1)
    rna_sd = R.std(axis=1, ddof=1)
    arr_sd = A.std(axis=1, ddof=1)

    gene_df = pd.DataFrame({
        "ensembl_id": shared_genes,
        "symbol": [ensembl_map.get(g, {}).get("symbol", "") for g in shared_genes],
        "biotype": [ensembl_map.get(g, {}).get("biotype", "") for g in shared_genes],
        "n_gpl570_probes": [int(n_probes_ens.get(g, 1)) for g in shared_genes],
        "rna_mean_log2": rna_mean,
        "arr_mean_log2": arr_mean,
        "rna_sd": rna_sd,
        "arr_sd": arr_sd,
        "within_gene_pearson_r": wg_r,
        "within_gene_spearman_rho": wg_rho,
        "within_gene_ccc": wg_ccc,
    })
    gene_df["rna_quartile"] = pd.qcut(gene_df["rna_mean_log2"].rank(method="first"), 4, labels=["Q1 (Low)", "Q2 (Mid-Low)", "Q3 (Mid-High)", "Q4 (High)"])
    gene_df.to_csv(OUT_DIR / "tcga_laml_paired_gene_concordance.csv", index=False)

    valid_r = gene_df["within_gene_pearson_r"].dropna()
    valid_rho = gene_df["within_gene_spearman_rho"].dropna()
    valid_ccc = gene_df["within_gene_ccc"].dropna()
    print(f"      Within-sample Spearman rho: median={np.median(ws_rhos):.4f} (IQR {np.percentile(ws_rhos,25):.4f}-{np.percentile(ws_rhos,75):.4f})", flush=True)
    print(f"      Within-gene (N={len(paired_patients)} identical patients): median r={valid_r.median():.4f}, median rho={valid_rho.median():.4f}, median CCC={valid_ccc.median():.4f}", flush=True)
    print(f"      % genes failing r < 0.5: {(valid_r < 0.5).mean()*100:.1f}%, r < 0.3: {(valid_r < 0.3).mean()*100:.1f}%, r < 0: {(valid_r < 0).mean()*100:.1f}%", flush=True)

    # Stratify by expression quartile & probe count & biotype
    quart_rows = []
    for q, grp in gene_df.groupby("rna_quartile", observed=True):
        vr = grp["within_gene_pearson_r"].dropna()
        quart_rows.append({
            "stratum": str(q),
            "n_genes": int(len(vr)),
            "median_r": round(float(vr.median()), 4),
            "median_rho": round(float(grp["within_gene_spearman_rho"].dropna().median()), 4),
            "pct_r_lt_05": round(float((vr < 0.5).mean() * 100), 2),
            "pct_r_lt_03": round(float((vr < 0.3).mean() * 100), 2),
        })
        print(f"        {str(q):14s} (n={len(vr):4d}): median r={vr.median():.4f}, %r<0.5={(vr<0.5).mean()*100:.1f}%", flush=True)

    # Also check active genes (mean log2(RSEM+1) >= 2.0)
    act_r = gene_df.loc[gene_df["rna_mean_log2"] >= 2.0, "within_gene_pearson_r"].dropna()
    print(f"        Active genes (mean log2(RSEM+1)>=2, n={len(act_r)}): median r={act_r.median():.4f}, %r<0.5={(act_r<0.5).mean()*100:.1f}%", flush=True)

    # 4. Exact Same-Patient Clinical DE (Poor vs Favorable Cytogenetic Risk & FAB M4/M5 vs M1/M2)
    clin = pd.read_csv(DATA_TCGA / "TCGA_LAML_clinicalMatrix.tsv", sep="\t")
    clin["patient"] = clin["_PATIENT"].astype(str).str.strip()
    clin_p = clin.drop_duplicates("patient").set_index("patient").reindex(paired_patients)

    arr_df_p = pd.DataFrame(A, index=shared_genes, columns=paired_patients)
    rna_df_p = pd.DataFrame(R, index=shared_genes, columns=paired_patients)

    same_pat_de = {}
    # Cytogenetic risk: Poor vs Favorable
    risk_col = "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
    if risk_col in clin_p.columns:
        poor_pats = clin_p.index[clin_p[risk_col].astype(str).str.lower() == "poor"].tolist()
        fav_pats = clin_p.index[clin_p[risk_col].astype(str).str.lower() == "favorable"].tolist()
        if len(poor_pats) >= 10 and len(fav_pats) >= 10:
            de_a = limma_ebayes_two_group(arr_df_p, poor_pats, fav_pats)
            de_r = limma_ebayes_two_group(rna_df_p, poor_pats, fav_pats)
            r_fc = float(stats.pearsonr(de_a["log2FC"], de_r["log2FC"]).statistic)
            slope = float(np.polyfit(de_r["log2FC"], de_a["log2FC"], 1)[0])
            sign = float(np.mean(np.sign(de_a["log2FC"]) == np.sign(de_r["log2FC"])))
            da = (de_a["fdr"] < 0.05) & (de_a["log2FC"].abs() >= 1.0)
            dr = (de_r["fdr"] < 0.05) & (de_r["log2FC"].abs() >= 1.0)
            jacc = float((da & dr).sum() / max((da | dr).sum(), 1))
            rk_a = de_a["t_stat"].abs().sort_values(ascending=False).index.tolist()
            rk_r = de_r["t_stat"].abs().sort_values(ascending=False).index.tolist()
            cat100 = len(set(rk_a[:100]) & set(rk_r[:100])) / 100.0
            same_pat_de["Poor_vs_Favorable_Cytogenetics"] = {
                "n_poor": len(poor_pats), "n_favorable": len(fav_pats),
                "log2FC_r": round(r_fc, 4), "ols_slope_arr_on_rna": round(slope, 4),
                "sign_agree": round(sign, 4), "deg_arr": int(da.sum()), "deg_rna": int(dr.sum()),
                "deg_jaccard": round(jacc, 4), "cat100_t": round(cat100, 4),
            }
            print(f"      [Same-Patient DE: Poor({len(poor_pats)}) vs Fav({len(fav_pats)})] log2FC r={r_fc:.3f}, slope={slope:.3f}, Jacc={jacc:.3f}, CAT100|t|={cat100*100:.1f}%", flush=True)

    # 5. LSC17 Patient-Level Clinical Reclassification & Survival!
    sym_to_ens = {}
    for g in shared_genes:
        s = ensembl_map.get(g, {}).get("symbol", "").upper()
        if s and s not in sym_to_ens:
            sym_to_ens[s] = g
    lsc_genes_found = [g for g in LSC17_WEIGHTS if g in sym_to_ens]
    print(f"      LSC17 genes matched across both platforms: {len(lsc_genes_found)}/17 -> {lsc_genes_found}", flush=True)

    lsc_gene_rows = []
    score_arr_raw = np.zeros(len(paired_patients))
    score_rna_raw = np.zeros(len(paired_patients))
    score_arr_z = np.zeros(len(paired_patients))
    score_rna_z = np.zeros(len(paired_patients))

    for gsym in lsc_genes_found:
        w = LSC17_WEIGHTS[gsym]
        ens = sym_to_ens[gsym]
        va = arr_df_p.loc[ens].to_numpy(dtype=float)
        vr = rna_df_p.loc[ens].to_numpy(dtype=float)
        r_g = float(stats.pearsonr(va, vr).statistic)
        rho_g = float(stats.spearmanr(va, vr).statistic)
        score_arr_raw += w * va
        score_rna_raw += w * vr
        score_arr_z += w * ((va - va.mean()) / max(va.std(ddof=1), 1e-8))
        score_rna_z += w * ((vr - vr.mean()) / max(vr.std(ddof=1), 1e-8))
        lsc_gene_rows.append({
            "symbol": gsym, "ensembl_id": ens, "ng2016_weight": w,
            "same_patient_r": round(r_g, 4), "same_patient_rho": round(rho_g, 4),
            "arr_mean": round(float(va.mean()), 3), "arr_sd": round(float(va.std(ddof=1)), 3),
            "rna_mean": round(float(vr.mean()), 3), "rna_sd": round(float(vr.std(ddof=1)), 3),
        })
    lsc_gene_df = pd.DataFrame(lsc_gene_rows).sort_values("same_patient_r")
    lsc_gene_df.to_csv(OUT_DIR / "tcga_laml_lsc17_per_gene_paired.csv", index=False)
    print("      Lowest-concordance LSC17 genes on IDENTICAL TCGA-LAML patients:", flush=True)
    for _, r in lsc_gene_df.head(6).iterrows():
        print(f"        {r['symbol']:10s} (w={r['ng2016_weight']:+.4f}): r={r['same_patient_r']:.3f}, rho={r['same_patient_rho']:.3f}", flush=True)

    # Merge survival
    surv = pd.read_csv(DATA_TCGA / "TCGA_LAML_survival.txt", sep="\t")
    surv["patient"] = surv["_PATIENT"].astype(str).str.strip()
    surv_p = surv.drop_duplicates("patient").set_index("patient").reindex(paired_patients)

    pat_df = pd.DataFrame({
        "patient": paired_patients,
        "LSC17_Array_raw": score_arr_raw,
        "LSC17_RNAseq_raw": score_rna_raw,
        "LSC17_Array_z": score_arr_z,
        "LSC17_RNAseq_z": score_rna_z,
        "OS_event": surv_p["OS"].to_numpy(dtype=float),
        "OS_days": surv_p["OS.time"].to_numpy(dtype=float),
    })

    def eval_lsc17_mode(col_a: str, col_r: str) -> Dict:
        sa, sr = pat_df[col_a].to_numpy(), pat_df[col_r].to_numpy()
        r_s = float(stats.pearsonr(sa, sr).statistic)
        rho_s = float(stats.spearmanr(sa, sr).statistic)
        hi_a = (sa >= np.median(sa)).astype(int)
        hi_r = (sr >= np.median(sr)).astype(int)
        reclass_pct = float(np.mean(hi_a != hi_r) * 100.0)
        n_reclass = int(np.sum(hi_a != hi_r))
        kappa, kappa_se = cohens_kappa_binary(hi_a, hi_r)

        # Survival validation
        ok_s = np.isfinite(pat_df["OS_days"]) & np.isfinite(pat_df["OS_event"]) & (pat_df["OS_days"] > 0)
        t = pat_df.loc[ok_s, "OS_days"].to_numpy() / 30.4375  # months
        ev = pat_df.loc[ok_s, "OS_event"].to_numpy().astype(int)
        ha, hr = hi_a[ok_s], hi_r[ok_s]
        sa_s, sr_s = sa[ok_s], sr[ok_s]

        chi2_a, p_a = logrank_test_two_groups(t, ev, ha)
        chi2_r, p_r = logrank_test_two_groups(t, ev, hr)
        # Univariate Cox PH for binary High vs Low and standardized continuous score
        cox_a_bin = PHReg(t, ha[:, None], status=ev).fit()
        cox_r_bin = PHReg(t, hr[:, None], status=ev).fit()
        cox_a_cont = PHReg(t, ((sa_s - sa_s.mean()) / sa_s.std())[:, None], status=ev).fit()
        cox_r_cont = PHReg(t, ((sr_s - sr_s.mean()) / sr_s.std())[:, None], status=ev).fit()

        # 4 concordance groups median OS (months)
        grp_os = {}
        for glbl, mask in [
            ("Both_Low", (ha == 0) & (hr == 0)),
            ("ArrayHigh_RNALow", (ha == 1) & (hr == 0)),
            ("ArrayLow_RNAHigh", (ha == 0) & (hr == 1)),
            ("Both_High", (ha == 1) & (hr == 1)),
        ]:
            med_m = km_median_survival(t[mask], ev[mask])
            grp_os[glbl] = {"n": int(mask.sum()), "events": int(ev[mask].sum()), "median_OS_months": None if math.isnan(med_m) else round(med_m, 1)}

        return {
            "n_patients": int(len(sa)),
            "n_with_survival": int(ok_s.sum()),
            "score_pearson_r": round(r_s, 4),
            "score_spearman_rho": round(rho_s, 4),
            "n_reclassified": n_reclass,
            "pct_reclassified": round(reclass_pct, 2),
            "cohens_kappa": round(kappa, 4),
            "cohens_kappa_95ci": [round(kappa - 1.96 * kappa_se, 4), round(kappa + 1.96 * kappa_se, 4)],
            "array_logrank_p": float(f"{p_a:.3e}"),
            "rnaseq_logrank_p": float(f"{p_r:.3e}"),
            "array_binary_HR": round(float(math.exp(cox_a_bin.params[0])), 3),
            "array_binary_HR_95ci": [round(float(math.exp(cox_a_bin.conf_int()[0, 0])), 3), round(float(math.exp(cox_a_bin.conf_int()[0, 1])), 3)],
            "rnaseq_binary_HR": round(float(math.exp(cox_r_bin.params[0])), 3),
            "rnaseq_binary_HR_95ci": [round(float(math.exp(cox_r_bin.conf_int()[0, 0])), 3), round(float(math.exp(cox_r_bin.conf_int()[0, 1])), 3)],
            "array_cont_HR_perSD": round(float(math.exp(cox_a_cont.params[0])), 3),
            "rnaseq_cont_HR_perSD": round(float(math.exp(cox_r_cont.params[0])), 3),
            "array_c_index": round(harrell_c_index(t, ev, sa_s), 4),
            "rnaseq_c_index": round(harrell_c_index(t, ev, sr_s), 4),
            "four_group_survival": grp_os,
        }

    lsc_raw_res = eval_lsc17_mode("LSC17_Array_raw", "LSC17_RNAseq_raw")
    lsc_z_res = eval_lsc17_mode("LSC17_Array_z", "LSC17_RNAseq_z")
    pat_df["Risk_Array_raw"] = np.where(pat_df["LSC17_Array_raw"] >= pat_df["LSC17_Array_raw"].median(), "High", "Low")
    pat_df["Risk_RNAseq_raw"] = np.where(pat_df["LSC17_RNAseq_raw"] >= pat_df["LSC17_RNAseq_raw"].median(), "High", "Low")
    pat_df.to_csv(OUT_DIR / "tcga_laml_patient_lsc17_survival.csv", index=False)

    print(f"      [LSC17 Raw log2] r={lsc_raw_res['score_pearson_r']:.3f}, Reclassified={lsc_raw_res['n_reclassified']}/{lsc_raw_res['n_patients']} ({lsc_raw_res['pct_reclassified']:.1f}%), Kappa={lsc_raw_res['cohens_kappa']:.3f}", flush=True)
    print(f"        Array HR={lsc_raw_res['array_binary_HR']} (p={lsc_raw_res['array_logrank_p']:.2e}, C={lsc_raw_res['array_c_index']}), RNAseq HR={lsc_raw_res['rnaseq_binary_HR']} (p={lsc_raw_res['rnaseq_logrank_p']:.2e}, C={lsc_raw_res['rnaseq_c_index']})", flush=True)
    print(f"        4-group OS (months): {lsc_raw_res['four_group_survival']}", flush=True)
    print(f"      [LSC17 Z-scored] r={lsc_z_res['score_pearson_r']:.3f}, Reclassified={lsc_z_res['n_reclassified']}/{lsc_z_res['n_patients']} ({lsc_z_res['pct_reclassified']:.1f}%), Kappa={lsc_z_res['cohens_kappa']:.3f}", flush=True)

    res1a = {
        "n_paired_patients": int(len(paired_patients)),
        "n_shared_genes": int(len(shared_genes)),
        "within_sample_spearman_median": round(float(np.median(ws_rhos)), 4),
        "within_sample_spearman_iqr": [round(float(np.percentile(ws_rhos, 25)), 4), round(float(np.percentile(ws_rhos, 75)), 4)],
        "within_gene_pearson_r_median": round(float(valid_r.median()), 4),
        "within_gene_spearman_rho_median": round(float(valid_rho.median()), 4),
        "within_gene_ccc_median": round(float(valid_ccc.median()), 4),
        "pct_genes_r_lt_05": round(float((valid_r < 0.5).mean() * 100), 2),
        "pct_genes_r_lt_03": round(float((valid_r < 0.3).mean() * 100), 2),
        "pct_genes_r_lt_00": round(float((valid_r < 0.0).mean() * 100), 2),
        "active_genes_n": int(len(act_r)),
        "active_genes_median_r": round(float(act_r.median()), 4),
        "active_genes_pct_r_lt_05": round(float((act_r < 0.5).mean() * 100), 2),
        "quartile_stratification": quart_rows,
        "same_patient_de": same_pat_de,
        "lsc17_n_genes": len(lsc_genes_found),
        "lsc17_raw_log2": lsc_raw_res,
        "lsc17_z_scored": lsc_z_res,
        "lsc17_per_gene": lsc_gene_rows,
    }
    return res1a, gene_df, pat_df


# ---------------------------------------------------------------------------
# PART 1B: Human Bone Marrow CITE-seq (GSE128639) CD34 Surface Protein vs mRNA
# ---------------------------------------------------------------------------
def run_part1b_citeseq_bm(symbol_map: Dict) -> Dict:
    print("\n[Part 1B] Human Bone Marrow CITE-seq (GSE128639, 33,454 cells): Surface CD34 Protein vs mRNA...", flush=True)
    # 1. Load 25-ADT matrix (25 x 33,454 — tiny!)
    adt_df = pd.read_csv(DATA_CITE / "GSM3681519_MNC_ADT_counts.tsv.gz", sep="\t", index_col=0)
    n_cells = adt_df.shape[1]
    adt_mat = adt_df.to_numpy(dtype=np.float64)
    # Seurat CLR normalization per cell: log1p(x) - mean(log1p(x)) across all 25 ADTs
    log_adt = np.log1p(adt_mat)
    clr_cell = log_adt - log_adt.mean(axis=0, keepdims=True)
    adt_names = list(adt_df.index)
    i_cd34 = adt_names.index("CD34")
    i_cd38 = adt_names.index("CD38")
    i_cd3 = adt_names.index("CD3")
    i_cd14 = adt_names.index("CD14")
    i_cd19 = adt_names.index("CD19")

    cd34_clr = clr_cell[i_cd34]
    cd38_clr = clr_cell[i_cd38]
    # Exact bimodal valley on per-cell CLR(CD34) between main negative peak (-1.15) and positive HSPC peak (+1.95)
    hist, edges = np.histogram(cd34_clr, bins=40, range=(-3.0, 3.5))
    centers = 0.5 * (edges[:-1] + edges[1:])
    search_mask = (centers >= 0.5) & (centers <= 1.7)
    valley_idx = np.where(search_mask)[0][int(np.argmin(hist[search_mask]))]
    cd34_clr_thresh = float(centers[valley_idx])

    # Lineage-negative guard using CLR(CD3/CD14/CD19) to exclude mature doublets/aggregates
    cd3_hi = clr_cell[i_cd3] > 1.2
    cd14_hi = clr_cell[i_cd14] > 1.2
    cd19_hi = clr_cell[i_cd19] > 1.2
    mask_cd34_prot_all = cd34_clr >= cd34_clr_thresh
    mask_cd34_prot_linneg = mask_cd34_prot_all & (~(cd3_hi | cd14_hi | cd19_hi))
    # Primitive HSC/MPP gate: Lin- CD34+ protein AND bottom quartile of CD38 CLR protein
    cd38_q25 = float(np.percentile(cd38_clr[mask_cd34_prot_linneg], 25))
    mask_hsc_cd34p_cd38n = mask_cd34_prot_linneg & (cd38_clr <= cd38_q25)

    print(f"      CITE-seq total cells: {n_cells}; CLR(CD34) bimodal valley threshold = {cd34_clr_thresh:+.2f}", flush=True)
    print(f"      Surface CD34+ ADT cells: {mask_cd34_prot_all.sum()} ({mask_cd34_prot_all.mean()*100:.2f}%); Lin- CD34+ ADT: {mask_cd34_prot_linneg.sum()} ({mask_cd34_prot_linneg.mean()*100:.2f}%); Primitive CD34+CD38-: {mask_hsc_cd34p_cd38n.sum()}", flush=True)

    # 2. Pass 1 over GSM3681518_MNC_RNA_counts.tsv.gz: extract key marker rows + total UMIs per cell
    marker_targets = {"CD34", "SPINK2", "AVP", "CRHBP", "PROM1", "HLF", "KIT", "MPO", "CD3D", "CD14", "MS4A1", "MKI67", "TOP2A"}
    marker_vecs: Dict[str, np.ndarray] = {}
    total_umi = np.zeros(n_cells, dtype=np.float64)
    n_rna_genes = 0
    with gzip.open(DATA_CITE / "GSM3681518_MNC_RNA_counts.tsv.gz", "rt", encoding="utf-8") as f:
        rna_hdr = f.readline().rstrip("\r\n").split("\t")
        # Verify exact cell barcode alignment with ADT
        assert len(rna_hdr) == n_cells, f"Cell count mismatch: RNA={len(rna_hdr)} vs ADT={n_cells}"
        assert rna_hdr[0] == adt_df.columns[0] and rna_hdr[-1] == adt_df.columns[-1], "Cell barcode order mismatch!"
        for line in f:
            tab_pos = line.find("\t")
            gname = line[:tab_pos].strip()
            vals = np.fromstring(line[tab_pos + 1 :], sep="\t", dtype=np.float64)
            total_umi += vals
            n_rna_genes += 1
            gu = gname.upper()
            if gu in marker_targets:
                marker_vecs[gu] = vals

    cd34_mrna = marker_vecs["CD34"]
    mask_cd34_mrna_gt0 = cd34_mrna > 0
    # Transcriptional HSPC gate (canonical stem/progenitor score without using ADT protein)
    hspc_genes = [g for g in ["SPINK2", "AVP", "CRHBP", "PROM1", "HLF", "KIT", "CD34"] if g in marker_vecs]
    hspc_umi = sum(marker_vecs[g] for g in hspc_genes)
    # Match cell count to CD34_prot_linneg (or >=2 HSPC marker UMIs & Lin- RNA)
    lin_rna = marker_vecs.get("CD3D", np.zeros(n_cells)) + marker_vecs.get("CD14", np.zeros(n_cells)) + marker_vecs.get("MS4A1", np.zeros(n_cells))
    mask_hspc_rna = (hspc_umi >= 2) & (lin_rna == 0)

    # CORE CITE-SEQ DIRECT PROOF METRICS
    dropout_in_cd34_prot_all = float(np.mean(cd34_mrna[mask_cd34_prot_all] == 0) * 100.0)
    dropout_in_cd34_prot_linneg = float(np.mean(cd34_mrna[mask_cd34_prot_linneg] == 0) * 100.0)
    dropout_in_hsc_cd38n = float(np.mean(cd34_mrna[mask_hsc_cd34p_cd38n] == 0) * 100.0)
    # Also check strict high-protein top 50% of CD34+ ADT cells (eliminating any borderline gating doubt!)
    cd34_hi50 = float(np.median(cd34_clr[mask_cd34_prot_linneg]))
    mask_cd34_bright = mask_cd34_prot_linneg & (cd34_clr >= cd34_hi50)
    dropout_in_cd34_bright = float(np.mean(cd34_mrna[mask_cd34_bright] == 0) * 100.0)

    # Reverse check: among naive CD34 mRNA > 0 cells, how many are surface CD34 PROTEIN NEGATIVE?
    fp_adt_neg_in_mrna_pos = float(np.mean(~mask_cd34_prot_all[mask_cd34_mrna_gt0]) * 100.0)
    sensitivity_mrna_gate = float(np.mean(mask_cd34_mrna_gt0[mask_cd34_prot_linneg]) * 100.0)
    precision_mrna_gate = float(np.mean(mask_cd34_prot_all[mask_cd34_mrna_gt0]) * 100.0)

    print(f"      [CITE-SEQ HEADLINE PROOF]", flush=True)
    print(f"        CD34 mRNA == 0 dropout inside ALL surface CD34+ ADT cells (n={mask_cd34_prot_all.sum()}): {dropout_in_cd34_prot_all:.1f}%", flush=True)
    print(f"        CD34 mRNA == 0 dropout inside Lin- surface CD34+ ADT cells (n={mask_cd34_prot_linneg.sum()}): {dropout_in_cd34_prot_linneg:.1f}%", flush=True)
    print(f"        CD34 mRNA == 0 dropout inside CD34-BRIGHT (top 50% ADT, n={mask_cd34_bright.sum()}): {dropout_in_cd34_bright:.1f}%", flush=True)
    print(f"        CD34 mRNA == 0 dropout inside Primitive CD34+CD38- HSCs (n={mask_hsc_cd34p_cd38n.sum()}): {dropout_in_hsc_cd38n:.1f}%", flush=True)
    print(f"        Naive CD34 mRNA > 0 gate (n={mask_cd34_mrna_gt0.sum()}): Sensitivity={sensitivity_mrna_gate:.1f}%, Precision={precision_mrna_gate:.1f}%, CD34-protein-NEG contamination={fp_adt_neg_in_mrna_pos:.1f}%", flush=True)
    print(f"        Median total UMI in CD34+ADT mRNA=0 vs mRNA>0: {np.median(total_umi[mask_cd34_prot_linneg & (cd34_mrna==0)]):.0f} vs {np.median(total_umi[mask_cd34_prot_linneg & (cd34_mrna>0)]):.0f}", flush=True)

    # 3. Pass 2 over GSM3681518_MNC_RNA_counts.tsv.gz: construct full-transcriptome pseudo-bulk under 6 gates!
    gates = {
        "PB_CD34_Protein": mask_cd34_prot_linneg,
        "PB_CD34_Prot_CD38neg": mask_hsc_cd34p_cd38n,
        "PB_CD34_Prot_mRNA0": mask_cd34_prot_linneg & (cd34_mrna == 0),
        "PB_CD34_Prot_mRNApos": mask_cd34_prot_linneg & (cd34_mrna > 0),
        "PB_Naive_CD34_mRNA": mask_cd34_mrna_gt0,
        "PB_HSPC_RNA_Score": mask_hspc_rna,
        "PB_WholeBM": np.ones(n_cells, dtype=bool),
    }
    pb_sums: Dict[str, List[float]] = {k: [] for k in gates}
    gene_names: List[str] = []
    with gzip.open(DATA_CITE / "GSM3681518_MNC_RNA_counts.tsv.gz", "rt", encoding="utf-8") as f:
        _ = f.readline()
        for line in f:
            tab_pos = line.find("\t")
            gname = line[:tab_pos].strip()
            vals = np.fromstring(line[tab_pos + 1 :], sep="\t", dtype=np.float64)
            gene_names.append(gname)
            for k, mask in gates.items():
                pb_sums[k].append(float(vals[mask].sum()))

    pb_raw = pd.DataFrame(pb_sums, index=gene_names)
    # Map symbols -> Ensembl ID (summing duplicates)
    ens_idx = [symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "") for s in pb_raw.index]
    keep = [i for i, e in enumerate(ens_idx) if e]
    pb_ens = pb_raw.iloc[keep].copy()
    pb_ens.index = [ens_idx[i] for i in keep]
    pb_ens = pb_ens.groupby(level=0).sum()
    pb_cpm = pb_ens.div(pb_ens.sum(axis=0), axis=1) * 1e6
    pb_log2 = np.log2(pb_cpm + 1.0)

    # Compare against Oxford physically sorted HD CD34+ Bulk RNA-seq (GSE114922 HD, n=8)
    meta114 = pd.read_csv(AUDIT_OX / "per_gse/GSE114922_samples.csv")
    hd114_cols = meta114.loc[(meta114["cell_population"] == "CD34+") & (meta114["disease_group"] == "HD"), "title"].tolist()
    cpm114 = pd.read_csv(DATA_OX / "GSE114922_CPM_table.txt.gz", sep="\t", index_col=0)
    cpm114.index = cpm114.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
    hd114_cols = [c for c in hd114_cols if c in cpm114.columns]
    ox_hd_bulk = np.log2(cpm114[hd114_cols].mean(axis=1) + 1.0)

    shared_c = sorted(set(pb_log2.index) & set(ox_hd_bulk.index))
    bulk_vec = ox_hd_bulk.loc[shared_c]

    gate_benchmarks = []
    for k in gates:
        v = pb_log2.loc[shared_c, k]
        rho = float(stats.spearmanr(v, bulk_vec).statistic)
        r = float(stats.pearsonr(v, bulk_vec).statistic)
        # Also Spearman against Gold-Standard PB_CD34_Protein
        rho_prot = float(stats.spearmanr(v, pb_log2.loc[shared_c, "PB_CD34_Protein"]).statistic)
        # Zero-UMI dropout among bulk-expressed genes (Bulk CPM >= 1)
        bulk_expr = cpm114.loc[shared_c, hd114_cols].mean(axis=1) >= 1.0
        drop_pct = float((pb_ens.loc[shared_c, k][bulk_expr] == 0).mean() * 100.0)
        # CD34 expression itself (log2 CPM)
        cd34_ens = symbol_map["CD34"]["ensembl_id"]
        cd34_val = float(pb_log2.loc[cd34_ens, k]) if cd34_ens in pb_log2.index else float("nan")
        gate_benchmarks.append({
            "gate": k,
            "n_cells": int(gates[k].sum()),
            "spearman_vs_Oxford_HD_CD34_Bulk": round(rho, 4),
            "pearson_vs_Oxford_HD_CD34_Bulk": round(r, 4),
            "spearman_vs_PB_CD34_Protein": round(rho_prot, 4),
            "bulk_expr_zero_umi_pct": round(drop_pct, 2),
            "CD34_log2CPM": round(cd34_val, 3),
        })
        print(f"        {k:22s} (n={int(gates[k].sum()):5d}): rho_vs_OxBulk={rho:.4f}, rho_vs_Prot={rho_prot:.4f}, CD34_log2CPM={cd34_val:.2f}", flush=True)

    # Quantify distortion of Naive CD34 mRNA > 0 vs True Surface CD34+ Protein gate
    diff_naive_vs_prot = pb_log2.loc[shared_c, "PB_Naive_CD34_mRNA"] - pb_log2.loc[shared_c, "PB_CD34_Protein"]
    n_distort_1 = int((diff_naive_vs_prot.abs() >= 1.0).sum())
    cd34_art_fc = float(diff_naive_vs_prot.loc[symbol_map["CD34"]["ensembl_id"]])
    print(f"      Naive CD34>0 vs Surface CD34+ Protein distortion: {n_distort_1} genes shifted |log2FC|>=1; CD34 itself artificially inflated by +{cd34_art_fc:.2f} log2FC!", flush=True)

    pd.DataFrame(gate_benchmarks).to_csv(OUT_DIR / "citeseq_bm_gating_benchmarks.csv", index=False)

    return {
        "n_total_cells": int(n_cells),
        "n_rna_genes": int(n_rna_genes),
        "cd34_adt_clr_valley": round(cd34_clr_thresh, 3),
        "n_cd34_prot_all": int(mask_cd34_prot_all.sum()),
        "n_cd34_prot_linneg": int(mask_cd34_prot_linneg.sum()),
        "n_cd34_bright_top50": int(mask_cd34_bright.sum()),
        "n_hsc_cd34p_cd38n": int(mask_hsc_cd34p_cd38n.sum()),
        "n_naive_cd34_mrna_gt0": int(mask_cd34_mrna_gt0.sum()),
        "cd34_mrna_dropout_in_all_cd34_prot_pct": round(dropout_in_cd34_prot_all, 2),
        "cd34_mrna_dropout_in_linneg_cd34_prot_pct": round(dropout_in_cd34_prot_linneg, 2),
        "cd34_mrna_dropout_in_cd34_bright_pct": round(dropout_in_cd34_bright, 2),
        "cd34_mrna_dropout_in_hsc_cd38n_pct": round(dropout_in_hsc_cd38n, 2),
        "naive_mrna_gate_sensitivity_pct": round(sensitivity_mrna_gate, 2),
        "naive_mrna_gate_precision_pct": round(precision_mrna_gate, 2),
        "naive_mrna_gate_adt_neg_contamination_pct": round(fp_adt_neg_in_mrna_pos, 2),
        "median_umi_prot_mrna0": round(float(np.median(total_umi[mask_cd34_prot_linneg & (cd34_mrna == 0)])), 1),
        "median_umi_prot_mrna_pos": round(float(np.median(total_umi[mask_cd34_prot_linneg & (cd34_mrna > 0)])), 1),
        "cd34_artificial_inflation_log2FC": round(cd34_art_fc, 3),
        "n_genes_shifted_gt1_naive_vs_prot": n_distort_1,
        "gate_benchmarks": gate_benchmarks,
    }


# ---------------------------------------------------------------------------
# PART 1C: GSE116256 AML-D0 Stratified by CD34+ (NPM1-WT) vs CD34- (NPM1-mut)
# ---------------------------------------------------------------------------
def run_part1c_aml_subgroups(entrez_map: Dict, ensembl_map: Dict, symbol_map: Dict) -> Dict:
    print("\n[Part 1C] GSE116256 AML-D0 Subgroup Stratification: CD34+ (NPM1-WT, n=7) vs CD34- (NPM1-mut, n=5)...", flush=True)
    sdir = DATA_S2 / "gse116256"
    manifest = pd.read_csv(AUDIT_EXT / "clean_gse116256_dem_manifest.csv")
    base = manifest[manifest["include_baseline_comparison"] == "YES"].copy()

    HSPC_TYPES = {"HSC", "HSC-like", "Prog", "Prog-like", "GMP", "GMP-like", "ProMono", "ProMono-like", "earlyEry"}
    pb_hspc: Dict[str, pd.Series] = {}
    patient_rows = []

    for _, row in base.iterrows():
        lbl = row["sample_label"]
        cat = row["sample_category"]
        dem_files = list(sdir.glob(f"{row['dem_gsm']}_*.dem.txt.gz"))
        if not dem_files:
            continue
        anno_gsm = row["anno_gsm"]
        if not isinstance(anno_gsm, str) or not anno_gsm:
            continue
        anno_files = list(sdir.glob(f"{anno_gsm}_*.anno.txt.gz"))
        if not anno_files:
            continue
        dem = pd.read_csv(dem_files[0], sep="\t", index_col=0)
        anno = pd.read_csv(anno_files[0], sep="\t").set_index("Cell")
        common_cells = [c for c in dem.columns if c in anno.index]
        anno_c = anno.loc[common_cells]

        hspc_cells = anno_c.index[anno_c["CellType"].isin(HSPC_TYPES)].tolist()
        if len(hspc_cells) < 20:
            continue

        # Check NPM1 mutation transcripts from .anno MutTranscripts
        mut_col = anno_c["MutTranscripts"].astype(str) if "MutTranscripts" in anno_c.columns else pd.Series([""] * len(anno_c))
        n_npm1 = int(mut_col.str.contains("NPM1", case=False, na=False).sum())
        is_aml = (cat == "AML_Diagnosis_D0")
        is_hd = (cat == "HD_WholeBM")
        if not (is_aml or is_hd):
            continue
        has_npm1 = is_aml and (n_npm1 >= 3)
        subgroup = "HD_WholeBM" if is_hd else ("AML_NPM1mut_CD34neg" if has_npm1 else "AML_NPM1wt_CD34pos")

        cd34_hspc = dem.loc["CD34", hspc_cells] if "CD34" in dem.index else pd.Series(0, index=hspc_cells)
        cd34_drop = float((cd34_hspc == 0).mean() * 100.0)
        pb_hspc[lbl] = dem[hspc_cells].sum(axis=1)
        patient_rows.append({
            "sample": lbl, "category": cat, "subgroup": subgroup,
            "n_hspc_cells": len(hspc_cells), "n_npm1_mut_cells": n_npm1,
            "cd34_dropout_in_hspc_pct": round(cd34_drop, 2),
        })

    pat_sub_df = pd.DataFrame(patient_rows)
    pat_sub_df.to_csv(OUT_DIR / "gse116256_aml_subgroup_cd34_qc.csv", index=False)

    # Map pb_hspc to Ensembl -> log2(CPM+1)
    pb_df = pd.DataFrame(pb_hspc).fillna(0.0)
    ens_idx = [symbol_map.get(str(s).strip().upper(), {}).get("ensembl_id", "") for s in pb_df.index]
    keep = [i for i, e in enumerate(ens_idx) if e]
    pb_ens = pb_df.iloc[keep].copy()
    pb_ens.index = [ens_idx[i] for i in keep]
    pb_ens = pb_ens.groupby(level=0).sum()
    pb_log2 = np.log2(pb_ens.div(pb_ens.sum(axis=0), axis=1) * 1e6 + 1.0)

    # Load GSE30029 physically sorted CD34+ AML (n=46) vs HD CD34+ (n=31) directly from stage2 master table!
    s2_master = pd.read_csv("results/stage2_pseudobulk/analysis4_aml_pseudobulk_vs_bulk_master.csv").set_index("ensembl_id")
    shared = sorted(set(pb_log2.index) & set(s2_master.index))
    bulk_lfc = s2_master.loc[shared, "GSE30029_log2FC"]

    hd_cols = pat_sub_df.loc[pat_sub_df["subgroup"] == "HD_WholeBM", "sample"].tolist()
    all_aml = pat_sub_df.loc[pat_sub_df["category"] == "AML_Diagnosis_D0", "sample"].tolist()
    cd34p_aml = pat_sub_df.loc[pat_sub_df["subgroup"] == "AML_NPM1wt_CD34pos", "sample"].tolist()
    cd34n_aml = pat_sub_df.loc[pat_sub_df["subgroup"] == "AML_NPM1mut_CD34neg", "sample"].tolist()

    sym_to_ens = {ensembl_map.get(g, {}).get("symbol", "").upper(): g for g in shared if ensembl_map.get(g, {}).get("symbol")}
    lsc_ens = [sym_to_ens[s] for s in LSC17_WEIGHTS if s in sym_to_ens]

    sub_results = {}
    for name, aml_cols in [
        ("All_AML_D0", all_aml),
        ("CD34pos_NPM1wt_AML", cd34p_aml),
        ("CD34neg_NPM1mut_AML", cd34n_aml),
    ]:
        pb_lfc = pb_log2.loc[shared, aml_cols].mean(axis=1) - pb_log2.loc[shared, hd_cols].mean(axis=1)
        r_all = float(stats.pearsonr(pb_lfc, bulk_lfc).statistic)
        rho_all = float(stats.spearmanr(pb_lfc, bulk_lfc).statistic)
        sign_all = float(np.mean(np.sign(pb_lfc) == np.sign(bulk_lfc)))
        # Active genes (Bulk |FC| >= 0.5)
        m_act = bulk_lfc.abs() >= 0.5
        sign_act = float(np.mean(np.sign(pb_lfc[m_act]) == np.sign(bulk_lfc[m_act])))
        # LSC17 genes
        r_lsc = float(stats.pearsonr(pb_lfc.loc[lsc_ens], bulk_lfc.loc[lsc_ens]).statistic)
        sign_lsc = float(np.mean(np.sign(pb_lfc.loc[lsc_ens]) == np.sign(bulk_lfc.loc[lsc_ens])))
        cd34_ens = sym_to_ens["CD34"]
        cd34_fc_pb = float(pb_lfc.loc[cd34_ens])
        cd34_fc_bulk = float(bulk_lfc.loc[cd34_ens])
        drops = pat_sub_df.loc[pat_sub_df["sample"].isin(aml_cols), "cd34_dropout_in_hspc_pct"]
        sub_results[name] = {
            "n_aml": len(aml_cols),
            "n_hd": len(hd_cols),
            "patients": aml_cols,
            "cd34_dropout_median_pct": round(float(drops.median()), 1),
            "cd34_dropout_range_pct": [round(float(drops.min()), 1), round(float(drops.max()), 1)],
            "log2FC_pearson_r_vs_GSE30029": round(r_all, 4),
            "log2FC_spearman_rho_vs_GSE30029": round(rho_all, 4),
            "sign_agree_all": round(sign_all, 4),
            "sign_agree_bulkFC_ge_05": round(sign_act, 4),
            "lsc17_n": len(lsc_ens),
            "lsc17_log2FC_r": round(r_lsc, 4),
            "lsc17_sign_agree": round(sign_lsc, 4),
            "CD34_gene_PB_log2FC": round(cd34_fc_pb, 3),
            "CD34_gene_GSE30029_log2FC": round(cd34_fc_bulk, 3),
        }
        print(
            f"      [{name:20s}] n={len(aml_cols):2d} | CD34 drop={drops.median():.1f}% ({drops.min():.1f}-{drops.max():.1f}%) | "
            f"r={r_all:.3f} | sign(FC>=0.5)={sign_act*100:.1f}% | LSC17 r={r_lsc:.3f} ({sign_lsc*100:.0f}% sign) | CD34 FC={cd34_fc_pb:+.2f} vs Bulk {cd34_fc_bulk:+.2f}",
            flush=True,
        )

    return {
        "hd_cd34_dropout_median_pct": round(float(pat_sub_df.loc[pat_sub_df["subgroup"] == "HD_WholeBM", "cd34_dropout_in_hspc_pct"].median()), 1),
        "subgroups": sub_results,
        "per_patient_table": patient_rows,
    }


# ---------------------------------------------------------------------------
# SVG Figure (4-panel Upgrade 1 summary, XML-Validated)
# ---------------------------------------------------------------------------
def build_upgrade1_svg(res1a: Dict, gene_df: pd.DataFrame, pat_df: pd.DataFrame, res1b: Dict, res1c: Dict, out_svg: Path) -> None:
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
        '<text x="28" y="32" class="title">Upgrade 1: Exact Same-Patient TCGA-LAML Paired Validation, BM CITE-seq Surface CD34 Proof &amp; AML Subgroups</text>',
        f'<text x="28" y="50" class="sub">TCGA-LAML N={res1a["n_paired_patients"]} identical patients (Affymetrix U133+2 vs HiSeqV2); Human BM CITE-seq (GSE128639, 33,454 cells); GSE116256 CD34+ vs CD34- AML</text>',
    ]

    # Panel A (top-left): TCGA-LAML Same-Patient Within-Gene r by Expression Quartile
    px, py, pw, ph = 28, 72, 620, 365
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">A. TCGA-LAML (N={res1a["n_paired_patients"]} Same Patients): Within-Gene r &amp; Failure Rate</text>')
    parts.append(f'<text x="{px+14}" y="{py+42}" class="sub">Within-sample rho = {res1a["within_sample_spearman_median"]:.3f} vs Within-gene median r = {res1a["within_gene_pearson_r_median"]:.3f} ({res1a["pct_genes_r_lt_05"]:.1f}% genes r &lt; 0.5)</text>')
    gx0, gy0, gw, gh = px + 56, py + 68, pw - 86, ph - 124
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    qrows = res1a["quartile_stratification"]
    grp_w = gw / len(qrows)
    bw = 38.0
    for i, qr in enumerate(qrows):
        cx = gx0 + i * grp_w + 20
        med_r = max(0.0, float(qr["median_r"]))
        fail_f = float(qr["pct_r_lt_05"]) / 100.0
        for j, (val, col) in enumerate([(med_r, "#2563eb"), (fail_f, "#dc2626")]):
            bh = val * gh
            bx = cx + j * (bw + 6)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
            txt = f"{val:.2f}" if j == 0 else f"{val*100:.0f}%"
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="num">{txt}</text>')
        parts.append(f'<text x="{cx+bw+3:.1f}" y="{gy0+gh+18}" text-anchor="middle" class="lblb">{xml_escape(qr["stratum"])}</text>')
        parts.append(f'<text x="{cx+bw+3:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">n={qr["n_genes"]}</text>')
    parts.append(f'<rect x="{gx0}" y="{py+ph-22}" width="12" height="12" fill="#2563eb" rx="2"/><text x="{gx0+16}" y="{py+ph-12}" class="lbl">Median within-gene Pearson r</text>')
    parts.append(f'<rect x="{gx0+210}" y="{py+ph-22}" width="12" height="12" fill="#dc2626" rx="2"/><text x="{gx0+226}" y="{py+ph-12}" class="lbl">Fraction of genes failing (r &lt; 0.5)</text>')

    # Panel B (top-right): TCGA-LAML Same-Patient LSC17 Score Scatter & Risk Reclassification
    px2, py2, pw2, ph2 = 672, 72, 620, 365
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    lr = res1a["lsc17_raw_log2"]
    parts.append(f'<text x="{px2+14}" y="{py2+24}" class="ptitle">B. TCGA-LAML LSC17 Patient-Level Reclassification (N={lr["n_patients"]})</text>')
    parts.append(f'<text x="{px2+14}" y="{py2+42}" class="sub">r={lr["score_pearson_r"]:.3f} | Reclassified={lr["n_reclassified"]}/{lr["n_patients"]} ({lr["pct_reclassified"]:.1f}%), Kappa={lr["cohens_kappa"]:.3f} | Array HR={lr["array_binary_HR"]} vs RNA HR={lr["rnaseq_binary_HR"]}</text>')
    sx0, sy0, sw, sh = px2 + 58, py2 + 62, 330, 260
    parts.append(f'<rect x="{sx0}" y="{sy0}" width="{sw}" height="{sh}" fill="#ffffff" stroke="#cbd5e1"/>')
    xv = pat_df["LSC17_RNAseq_raw"].to_numpy()
    yv = pat_df["LSC17_Array_raw"].to_numpy()
    xmin, xmax = float(xv.min()) - 0.1, float(xv.max()) + 0.1
    ymin, ymax = float(yv.min()) - 0.1, float(yv.max()) + 0.1
    xmed, ymed = float(np.median(xv)), float(np.median(yv))
    def sx(v): return sx0 + (v - xmin) / (xmax - xmin) * sw
    def sy(v): return sy0 + sh - (v - ymin) / (ymax - ymin) * sh
    # Median split quadrants
    parts.append(f'<line x1="{sx(xmed):.1f}" y1="{sy0}" x2="{sx(xmed):.1f}" y2="{sy0+sh}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    parts.append(f'<line x1="{sx0}" y1="{sy(ymed):.1f}" x2="{sx0+sw}" y2="{sy(ymed):.1f}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    for x, y in zip(xv, yv):
        hi_r, hi_a = x >= xmed, y >= ymed
        col = "#dc2626" if (hi_r != hi_a) else ("#1d4ed8" if hi_r else "#0d9488")
        parts.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="3.4" fill="{col}" fill-opacity="0.78"/>')
    parts.append(f'<text x="{sx0+sw/2:.1f}" y="{sy0+sh+22}" text-anchor="middle" class="lblb">Bulk RNA-seq LSC17 Score (HiSeqV2)</text>')
    parts.append(f'<text x="{sx0-40}" y="{sy0+sh/2:.1f}" text-anchor="middle" transform="rotate(-90 {sx0-40} {sy0+sh/2:.1f})" class="lblb">Microarray LSC17 (GPL570)</text>')
    # Side box: 4-group survival summary
    bx0, by0 = sx0 + sw + 16, sy0 + 4
    parts.append(f'<text x="{bx0}" y="{by0+14}" class="lblb">4-Group OS (Months):</text>')
    fg = lr["four_group_survival"]
    for idx, (gk, glbl, col) in enumerate([
        ("Both_Low", "Concordant Low", "#0d9488"),
        ("ArrayHigh_RNALow", "Array Hi / RNA Lo", "#dc2626"),
        ("ArrayLow_RNAHigh", "Array Lo / RNA Hi", "#ea580c"),
        ("Both_High", "Concordant High", "#1d4ed8"),
    ]):
        g = fg[gk]
        gy = by0 + 40 + idx * 46
        parts.append(f'<circle cx="{bx0+6}" cy="{gy-4}" r="4.5" fill="{col}"/>')
        parts.append(f'<text x="{bx0+16}" y="{gy}" class="lblb">{xml_escape(glbl)}</text>')
        os_str = "NR" if g["median_OS_months"] is None else f'{g["median_OS_months"]:.1f} mo'
        parts.append(f'<text x="{bx0+16}" y="{gy+15}" class="lbl">n={g["n"]} (ev={g["events"]}), Med OS: {os_str}</text>')
    parts.append(f'<text x="{bx0}" y="{by0+234}" class="lbl">Z-scored LSC17:</text>')
    parts.append(f'<text x="{bx0}" y="{by0+250}" class="lblb">Reclass={res1a["lsc17_z_scored"]["pct_reclassified"]:.1f}%, k={res1a["lsc17_z_scored"]["cohens_kappa"]:.3f}</text>')

    # Panel C (bottom-left): BM CITE-seq Direct Proof of CD34 mRNA Dropout inside CD34+ Surface Protein Cells
    px3, py3, pw3, ph3 = 28, 458, 620, 374
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px3+14}" y="{py3+24}" class="ptitle">C. Human BM CITE-seq (GSE128639): Surface CD34 Protein vs mRNA Dropout</text>')
    parts.append(f'<text x="{px3+14}" y="{py3+42}" class="sub">Direct single-cell protein+RNA proof: naive CD34 mRNA&gt;0 misses most CD34+ protein HSPCs &amp; adds {res1b["naive_mrna_gate_adt_neg_contamination_pct"]:.1f}% ADT- noise</text>')
    bars_c = [
        ("All CD34+ ADT\n(n={})".format(res1b["n_cd34_prot_all"]), res1b["cd34_mrna_dropout_in_all_cd34_prot_pct"], "#dc2626"),
        ("Lin- CD34+ ADT\n(n={})".format(res1b["n_cd34_prot_linneg"]), res1b["cd34_mrna_dropout_in_linneg_cd34_prot_pct"], "#ea580c"),
        ("CD34-Bright Top50%\n(n={})".format(res1b["n_cd34_bright_top50"]), res1b["cd34_mrna_dropout_in_cd34_bright_pct"], "#d97706"),
        ("CD34+CD38- HSC\n(n={})".format(res1b["n_hsc_cd34p_cd38n"]), res1b["cd34_mrna_dropout_in_hsc_cd38n_pct"], "#7c3aed"),
        ("CD34>0 ADT- Noise\n(n={})".format(res1b["n_naive_cd34_mrna_gt0"]), res1b["naive_mrna_gate_adt_neg_contamination_pct"], "#475569"),
    ]
    gx0, gy0, gw, gh = px3 + 56, py3 + 68, pw3 - 80, ph3 - 134
    for v in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (v / 100.0) * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v}%</text>')
    gw_step = gw / len(bars_c)
    bw = 54.0
    for i, (blbl, val, col) in enumerate(bars_c):
        bx = gx0 + i * gw_step + (gw_step - bw) / 2
        bh = (val / 100.0) * gh
        by = gy0 + gh - bh
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="num">{val:.1f}%</text>')
        for li, part in enumerate(blbl.split("\n")):
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')
    parts.append(f'<text x="{px3+14}" y="{py3+ph3-14}" class="sub">Naive CD34 mRNA&gt;0 artificially inflates CD34 by +{res1b["cd34_artificial_inflation_log2FC"]:.2f} log2FC &amp; shifts {res1b["n_genes_shifted_gt1_naive_vs_prot"]} genes |log2FC|&gt;=1 vs CD34+ Protein.</text>')

    # Panel D (bottom-right): GSE116256 CD34+ (NPM1-WT) vs CD34- (NPM1-mut) AML Subgroup Stratification
    px4, py4, pw4, ph4 = 672, 458, 620, 374
    parts.append(f'<rect x="{px4}" y="{py4}" width="{pw4}" height="{ph4}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px4+14}" y="{py4+24}" class="ptitle">D. GSE116256 AML-D0 Stratified: CD34+ (NPM1-WT) vs CD34- (NPM1-mut)</text>')
    parts.append(f'<text x="{px4+14}" y="{py4+42}" class="sub">Comparing AML-HSPC pseudo-bulk vs physically sorted GSE30029 CD34+ AML (n=46 vs 31 HD)</text>')
    sub_items = [
        ("All AML-D0\n(n={})".format(res1c["subgroups"]["All_AML_D0"]["n_aml"]), res1c["subgroups"]["All_AML_D0"]),
        ("CD34+ NPM1-WT\n(n={})".format(res1c["subgroups"]["CD34pos_NPM1wt_AML"]["n_aml"]), res1c["subgroups"]["CD34pos_NPM1wt_AML"]),
        ("CD34- NPM1-mut\n(n={})".format(res1c["subgroups"]["CD34neg_NPM1mut_AML"]["n_aml"]), res1c["subgroups"]["CD34neg_NPM1mut_AML"]),
    ]
    gx0, gy0, gw, gh = px4 + 56, py4 + 68, pw4 - 80, ph4 - 134
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    ms_d = [("cd34_dropout_median_pct", 0.01, "CD34 Drop%", "#dc2626"), ("log2FC_pearson_r_vs_GSE30029", 1.0, "Global r", "#2563eb"), ("sign_agree_bulkFC_ge_05", 1.0, "Sign(|FC|>=0.5)", "#0d9488"), ("lsc17_log2FC_r", 1.0, "LSC17 r", "#7c3aed")]
    gw_step = gw / len(sub_items)
    bw = 30.0
    for i, (slbl, d) in enumerate(sub_items):
        cx = gx0 + i * gw_step + 18
        for j, (mk, scale, _, col) in enumerate(ms_d):
            val = max(0.0, min(1.0, float(d[mk]) * scale))
            bh = val * gh
            bx = cx + j * (bw + 4)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            txt = f"{d[mk]:.0f}%" if scale < 1 else f"{d[mk]:.2f}"
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="num">{txt}</text>')
        for li, part in enumerate(slbl.split("\n")):
            parts.append(f'<text x="{cx+2*bw+6:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lblb">{xml_escape(part)}</text>')
    for j, (_, _, mlbl, col) in enumerate(ms_d):
        lx = gx0 + j * 130
        parts.append(f'<rect x="{lx}" y="{py4+ph4-24}" width="11" height="11" fill="{col}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py4+ph4-15}" class="lbl">{xml_escape(mlbl)}</text>')

    parts.append("</svg>")
    out_svg.write_text("\n".join(parts), encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    print("=== UPGRADE 1: Paired TCGA-LAML, Human BM CITE-seq & AML Subgroups ===", flush=True)
    entrez_map, ensembl_map, symbol_map = load_ncbi_gene_info(DATA_OX / "Homo_sapiens.gene_info.gz")

    res1a, gene_df, pat_df = run_part1a_tcga_laml(entrez_map, ensembl_map, symbol_map)
    res1b = run_part1b_citeseq_bm(symbol_map)
    res1c = run_part1c_aml_subgroups(entrez_map, ensembl_map, symbol_map)

    summary = {"part1a_tcga_laml_paired": res1a, "part1b_citeseq_bm": res1b, "part1c_aml_subgroups": res1c}
    (OUT_DIR / "upgrade1_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    out_svg = FIG_DIR / "fig_upgrade1_paired_and_citeseq.svg"
    build_upgrade1_svg(res1a, gene_df, pat_df, res1b, res1c, out_svg)
    import xml.etree.ElementTree as ET
    ET.parse(out_svg)
    print(f"\n[OK] Upgrade 1 complete! SVG validated: {out_svg}", flush=True)


if __name__ == "__main__":
    main()
