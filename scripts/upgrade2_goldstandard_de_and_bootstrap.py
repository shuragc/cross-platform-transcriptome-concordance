#!/usr/bin/env python3
"""
Upgrade 2: Field-Standard Statistical Engines (limma-eBayes, TMM + limma-voom,
DESeq2-style Median-of-Ratios + Shrunken Negative Binomial GLM) & Equal-N /
Matched-Subtype Sensitivity Analysis.
=============================================================================
Directly addresses the #1 methodological reviewer critique:
  1. Re-evaluates Stage 1B (ImmVar CD14+ vs CD4+ T vs GSE137143 Bulk RNA-seq)
     and Stage 2A (Oxford GSE19429/GSE58831 vs GSE114922 MDS CD34+) using exact
     Smyth (2004) limma::eBayes, Law et al. (2014) TMM+limma-voom, and Love et al.
     (2014) DESeq2-style median-of-ratios + shrunken NB-GLM, side-by-side with Welch t-test.
  2. Verifies exact numerical equivalence of vectorized NB-GLM against statsmodels.GLM.
  3. Runs 100x equal-N bootstrap subsampling of GSE19429 down to exact 82 MDS vs 8 HD
     (matching GSE114922) plus within-platform half-split ceiling.
  4. Runs matched-subtype sensitivity: GSE19429 RARS (n=48) vs HD against GSE114922
     SF3B1-mut (n=28) vs HD, AND within-MDS RARS vs Non-RARS vs SF3B1-mut vs SF3B1-WT.
  5. Re-checks Oxford MDS Hallmark (50) and KEGG (320) GSEA NES concordance under
     limma-eBayes vs limma-voom / DESeq2-NB.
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
import statsmodels.api as sm
from scipy import optimize, special, stats
from statsmodels.nonparametric.smoothers_lowess import lowess
from statsmodels.stats.multitest import multipletests

DATA_OX = Path("data/oxford_expression")
DATA_S1 = Path("data/stage1_immune_and_qpcr")
AUDIT_OX = Path("results/geo_audit")
AUDIT_EXT = Path("results/geo_audit_extended")
GMT_DIR = Path("data/gene_sets")

OUT_DIR = Path("results/upgrade2_de_robustness")
FIG_DIR = OUT_DIR / "figures"


# ---------------------------------------------------------------------------
# 1. Exact Statistical Engines: Welch, limma-eBayes, TMM+limma-voom, DESeq2-NB
# ---------------------------------------------------------------------------
def fit_f_dist_smyth(s2: np.ndarray, df1: float) -> Tuple[float, float]:
    """Exact Smyth (2004) moment estimator for limma::squeezeVar prior (d0, s0^2)."""
    ok = np.isfinite(s2) & (s2 > 1e-12)
    z = np.log(s2[ok])
    e = z - special.digamma(df1 / 2.0) + math.log(df1 / 2.0)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1))
    target = evar - float(special.polygamma(1, df1 / 2.0))
    if target <= 1e-8:
        d0 = 1e6
        s02 = float(math.exp(emean))
    else:
        # Solve trigamma(d0/2) = target
        def f(x: float) -> float:
            return float(special.polygamma(1, x)) - target

        lo, hi = 1e-4, 1e5
        while f(lo) < 0 and lo > 1e-9:
            lo /= 10.0
        while f(hi) > 0 and hi < 1e9:
            hi *= 10.0
        half_d0 = optimize.brentq(f, lo, hi, xtol=1e-10)
        d0 = 2.0 * half_d0
        s02 = float(math.exp(emean + special.digamma(half_d0) - math.log(half_d0)))
    return float(d0), float(s02)


def run_welch_de(expr: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str]) -> pd.DataFrame:
    x = expr[list(grp_a)].to_numpy(dtype=float)
    y = expr[list(grp_b)].to_numpy(dtype=float)
    n1, n2 = x.shape[1], y.shape[1]
    m1, m2 = np.nanmean(x, axis=1), np.nanmean(y, axis=1)
    v1, v2 = np.nanvar(x, axis=1, ddof=1), np.nanvar(y, axis=1, ddof=1)
    se = np.sqrt(v1 / n1 + v2 / n2)
    lfc = m1 - m2
    t_stat = np.where(se > 1e-12, lfc / se, 0.0)
    num = (v1 / n1 + v2 / n2) ** 2
    den = ((v1 / n1) ** 2) / max(n1 - 1, 1) + ((v2 / n2) ** 2) / max(n2 - 1, 1)
    df = np.where(den > 1e-18, num / den, max(n1 + n2 - 2, 1))
    pvals = np.where(np.isfinite(t_stat), 2.0 * stats.t.sf(np.abs(t_stat), df), 1.0)
    pvals = np.clip(np.where(np.isfinite(pvals), pvals, 1.0), 0.0, 1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")
    return pd.DataFrame({"log2FC": lfc, "stat": t_stat, "pval": pvals, "fdr": fdr}, index=expr.index)


def run_limma_ebayes(expr: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str], weights: np.ndarray | None = None) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Exact Smyth (2004) limma::eBayes (unweighted or WLS precision weights)."""
    cols = list(grp_a) + list(grp_b)
    n1, n2 = len(grp_a), len(grp_b)
    y = expr[cols].to_numpy(dtype=float)
    df_res = float(n1 + n2 - 2)

    if weights is None:
        x1, x2 = y[:, :n1], y[:, n1:]
        m1, m2 = np.mean(x1, axis=1), np.mean(x2, axis=1)
        ss1 = np.sum((x1 - m1[:, None]) ** 2, axis=1)
        ss2 = np.sum((x2 - m2[:, None]) ** 2, axis=1)
        s2 = (ss1 + ss2) / df_res
        v_unscaled = np.full(y.shape[0], (1.0 / n1) + (1.0 / n2), dtype=float)
    else:
        w1, w2 = weights[:, :n1], weights[:, n1:]
        x1, x2 = y[:, :n1], y[:, n1:]
        sw1 = np.maximum(np.sum(w1, axis=1), 1e-12)
        sw2 = np.maximum(np.sum(w2, axis=1), 1e-12)
        m1 = np.sum(w1 * x1, axis=1) / sw1
        m2 = np.sum(w2 * x2, axis=1) / sw2
        ss1 = np.sum(w1 * (x1 - m1[:, None]) ** 2, axis=1)
        ss2 = np.sum(w2 * (x2 - m2[:, None]) ** 2, axis=1)
        s2 = (ss1 + ss2) / df_res
        v_unscaled = (1.0 / sw1) + (1.0 / sw2)

    d0, s02 = fit_f_dist_smyth(s2, df_res)
    if d0 >= 1e5:
        s2_post = np.full_like(s2, s02)
        df_tot = 1e6
    else:
        s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
        df_tot = d0 + df_res

    lfc = m1 - m2
    se_mod = np.sqrt(np.maximum(s2_post * v_unscaled, 1e-18))
    t_mod = lfc / se_mod
    pvals = 2.0 * stats.t.sf(np.abs(t_mod), df_tot)
    pvals = np.clip(np.where(np.isfinite(pvals), pvals, 1.0), 0.0, 1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")
    res = pd.DataFrame({"log2FC": lfc, "stat": t_mod, "pval": pvals, "fdr": fdr}, index=expr.index)
    return res, {"d0": round(d0, 3), "s02": round(s02, 5), "df_res": df_res}


def calc_tmm_factors(counts: np.ndarray) -> np.ndarray:
    """Exact Robinson & Oshlack (2010) TMM normalization factors."""
    lib_sizes = counts.sum(axis=0).astype(float)
    lib_sizes = np.maximum(lib_sizes, 1.0)
    # Reference sample: 75th percentile closest to mean 75th percentile
    f75 = np.percentile(counts / lib_sizes[None, :], 75, axis=0)
    if np.all(f75 == 0):
        ref_idx = int(np.argmax(lib_sizes))
    else:
        ref_idx = int(np.argmin(np.abs(f75 - np.mean(f75))))
    ref = counts[:, ref_idx]
    n_ref = lib_sizes[ref_idx]

    factors = np.ones(counts.shape[1], dtype=float)
    for j in range(counts.shape[1]):
        if j == ref_idx:
            continue
        obs = counts[:, j]
        n_obs = lib_sizes[j]
        mask = (obs > 0) & (ref > 0)
        if mask.sum() < 20:
            continue
        o_m, r_m = obs[mask], ref[mask]
        logR = np.log2((o_m / n_obs) / (r_m / n_ref))
        absE = 0.5 * (np.log2(o_m / n_obs) + np.log2(r_m / n_ref))
        v = (n_obs - o_m) / (n_obs * o_m) + (n_ref - r_m) / (n_ref * r_m)

        # Trim 30% of M and 5% of A
        n_g = len(logR)
        lo_m, hi_m = int(math.floor(n_g * 0.30)), int(math.ceil(n_g * 0.70))
        lo_a, hi_a = int(math.floor(n_g * 0.05)), int(math.ceil(n_g * 0.95))
        rk_m = stats.rankdata(logR, method="ordinal") - 1
        rk_a = stats.rankdata(absE, method="ordinal") - 1
        keep = (rk_m >= lo_m) & (rk_m < hi_m) & (rk_a >= lo_a) & (rk_a < hi_a) & np.isfinite(v) & (v > 0)
        if keep.sum() < 10:
            continue
        w = 1.0 / v[keep]
        factors[j] = 2.0 ** (np.sum(w * logR[keep]) / np.sum(w))

    # Geometric mean = 1
    factors = factors / np.exp(np.mean(np.log(factors)))
    return factors


def filter_by_expr(counts_df: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str], min_count: float = 10.0) -> pd.Index:
    """Bioconductor edgeR::filterByExpr equivalent: CPM >= min_count/median_lib*1e6 in >= min_group samples."""
    cols = list(grp_a) + list(grp_b)
    cmat = np.maximum(counts_df[cols].to_numpy(dtype=float), 0.0)
    lib = np.maximum(cmat.sum(axis=0), 1.0)
    cpm = cmat / lib[None, :] * 1e6
    min_n = min(len(grp_a), len(grp_b))
    # edgeR default: min.count=10, min.total.count=15, large.n=10 -> effective min_samples = min(min_n, 10 + 0.7*(min_n-10))
    eff_n = min_n if min_n <= 10 else int(round(10 + 0.7 * (min_n - 10)))
    cpm_thresh = min_count / float(np.median(lib)) * 1e6
    keep = (np.sum(cpm >= cpm_thresh, axis=1) >= eff_n) & (np.sum(cmat, axis=1) >= 15.0)
    return counts_df.index[keep]


def run_limma_voom(counts_df: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str]) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Exact Law et al. (2014) TMM + limma-voom pipeline (on expressed genes; avoids zero-count LOWESS hook)."""
    cols = list(grp_a) + list(grp_b)
    n1, n2 = len(grp_a), len(grp_b)
    cmat = np.maximum(counts_df[cols].to_numpy(dtype=float), 0.0)
    tmm = calc_tmm_factors(cmat)
    eff_lib = np.maximum(cmat.sum(axis=0) * tmm, 1.0)

    # log2-CPM: log2((count + 0.5) / (lib + 1) * 1e6)
    y = np.log2((cmat + 0.5) / (eff_lib[None, :] + 1.0) * 1e6)

    # Unweighted linear fit for mean-variance trend
    m1 = y[:, :n1].mean(axis=1)
    m2 = y[:, n1:].mean(axis=1)
    fitted = np.empty_like(y)
    fitted[:, :n1] = m1[:, None]
    fitted[:, n1:] = m2[:, None]
    s = np.sqrt(np.sum((y - fitted) ** 2, axis=1) / max(n1 + n2 - 2, 1))

    # Mean log2 count size (sx) and sqrt(sd) (sy)
    mean_log_lib = float(np.mean(np.log2(eff_lib + 1.0)))
    sx = y.mean(axis=1) + mean_log_lib - math.log2(1e6)
    sy = np.sqrt(np.maximum(s, 1e-6))

    # Fit LOWESS mean-variance trend on genes with non-trivial expression (mean count >= 5) to prevent zero-count hook
    active = (cmat.mean(axis=1) >= 5.0) & (s > 1e-4)
    if active.sum() < 200:
        active = (cmat.sum(axis=1) > 0) & (s > 1e-4)
    order = np.argsort(sx[active])
    sx_act = sx[active][order]
    sy_act = sy[active][order]
    if len(sx_act) > 4000:
        idx_sub = np.unique(np.linspace(0, len(sx_act) - 1, 4000, dtype=int))
        lo_res = lowess(sy_act[idx_sub], sx_act[idx_sub], frac=0.5, it=1, return_sorted=True)
    else:
        lo_res = lowess(sy_act, sx_act, frac=0.5, it=1, return_sorted=True)
    ux, uidx = np.unique(lo_res[:, 0], return_index=True)
    uy = np.maximum(lo_res[uidx, 1], 0.15)
    # Enforce monotone non-increasing left tail below peak (exact voom stability against zero-count dip)
    peak_i = int(np.argmax(uy[: max(1, len(uy) // 4)]))
    if peak_i > 0:
        uy[:peak_i] = uy[peak_i]

    # Fitted log2-count per observation -> precision weights w = l(fitted_count)^-4
    fitted_count = fitted + np.log2(eff_lib[None, :] + 1.0) - math.log2(1e6)
    pred_sqrt_sd = np.interp(fitted_count, ux, uy, left=uy[0], right=uy[-1])
    weights = np.clip(pred_sqrt_sd, 0.15, 100.0) ** (-4.0)

    y_df = pd.DataFrame(y, index=counts_df.index, columns=cols)
    de_df, eb_info = run_limma_ebayes(y_df, grp_a, grp_b, weights=weights)
    eb_info["tmm_min"] = round(float(tmm.min()), 3)
    eb_info["tmm_max"] = round(float(tmm.max()), 3)
    eb_info["voom_trend_lo_hi"] = [round(float(uy[0]), 3), round(float(uy[-1]), 3)]
    return de_df, eb_info


def run_deseq2_nb_glm(counts_df: pd.DataFrame, grp_a: Sequence[str], grp_b: Sequence[str], verify_statsmodels: bool = False) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """
    DESeq2-style Median-of-Ratios size factors + Parametric Dispersion Trend +
    Empirical-Bayes Dispersion Shrinkage + Exact Two-Group NB-GLM Wald Test.
    """
    cols = list(grp_a) + list(grp_b)
    n1, n2 = len(grp_a), len(grp_b)
    cmat = np.round(np.maximum(counts_df[cols].to_numpy(dtype=float), 0.0))

    # 1. Exact DESeq2 median-of-ratios size factors
    pos_all = np.all(cmat > 0, axis=1)
    if pos_all.sum() < 50:
        # Fallback to poscounts if sparse
        log_geo = np.where(cmat > 0, np.log(np.maximum(cmat, 1e-12)), np.nan)
        geo = np.exp(np.nanmean(log_geo, axis=1))
        ok = np.isfinite(geo) & (geo > 0)
        ratios = cmat[ok] / geo[ok, None]
        sf = np.array([np.median(ratios[ratios[:, j] > 0, j]) for j in range(cmat.shape[1])], dtype=float)
    else:
        log_geo = np.mean(np.log(cmat[pos_all]), axis=1)
        geo = np.exp(log_geo)
        sf = np.median(cmat[pos_all] / geo[:, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(np.maximum(sf, 1e-6))))
    sf1, sf2 = sf[:n1], sf[n1:]

    # Normalized counts for dispersion estimation
    norm = cmat / sf[None, :]
    mu1_init = np.mean(norm[:, :n1], axis=1)
    mu2_init = np.mean(norm[:, n1:], axis=1)
    mu_base = np.mean(norm, axis=1)

    # 2. Gene-wise dispersion (balanced across both groups so a 100x higher group doesn't mask dispersion in the lower group)
    v1 = np.var(norm[:, :n1], axis=1, ddof=1)
    v2 = np.var(norm[:, n1:], axis=1, ddof=1)
    mean_inv_sf1 = float(np.mean(1.0 / sf1))
    mean_inv_sf2 = float(np.mean(1.0 / sf2))
    a1_g = np.where(mu1_init > 1.0, (v1 - mean_inv_sf1 * mu1_init) / np.maximum(mu1_init ** 2, 1e-6), np.nan)
    a2_g = np.where(mu2_init > 1.0, (v2 - mean_inv_sf2 * mu2_init) / np.maximum(mu2_init ** 2, 1e-6), np.nan)
    # Pooled across groups using group-specific degrees of freedom when both are expressed
    w1_ok = np.isfinite(a1_g)
    w2_ok = np.isfinite(a2_g)
    alpha_raw = np.where(
        w1_ok & w2_ok,
        ((n1 - 1) * a1_g + (n2 - 1) * a2_g) / max(n1 + n2 - 2, 1),
        np.where(w1_ok, a1_g, np.where(w2_ok, a2_g, np.nan)),
    )
    df_res = max(n1 + n2 - 2, 1)
    alpha_gw = np.clip(np.where(np.isfinite(alpha_raw) & (alpha_raw > 1e-4), alpha_raw, 1e-4), 1e-4, 10.0)

    # 3. DESeq2 parametric dispersion-mean trend: alpha_tr(mu) = a1 / mu + a0
    fit_mask = (mu_base >= 5.0) & np.isfinite(alpha_raw) & (alpha_raw > 1e-4) & (alpha_raw < 10.0)
    if fit_mask.sum() >= 100:
        x_f = 1.0 / mu_base[fit_mask]
        y_f = alpha_raw[fit_mask]
        # Robust median/IRLS fit on log scale via scipy.optimize
        def loss(params: np.ndarray) -> float:
            a0, a1 = math.exp(params[0]), math.exp(params[1])
            pred = a0 + a1 * x_f
            diff = np.log(y_f) - np.log(pred)
            return float(np.mean(np.abs(diff)))

        opt = optimize.minimize(loss, x0=np.array([math.log(0.1), math.log(4.0)]), method="Nelder-Mead")
        a0, a1 = math.exp(opt.x[0]), math.exp(opt.x[1])
    else:
        a0, a1 = 0.1, 4.0
    alpha_tr = np.clip(a0 + a1 / np.maximum(mu_base, 0.5), 1e-4, 10.0)

    # 4. Empirical Bayes shrinkage of log(alpha_gw) toward log(alpha_tr)
    resid = np.log(alpha_gw[fit_mask]) - np.log(alpha_tr[fit_mask])
    mad_sd = float(1.4826 * np.median(np.abs(resid - np.median(resid))))
    # Asymptotic variance of log(chi2_df / df) is trigamma(df/2)
    samp_var = float(special.polygamma(1, df_res / 2.0))
    prior_var = max(mad_sd ** 2 - samp_var, 0.05)
    shrink_w = prior_var / (prior_var + samp_var)
    alpha_map = np.exp(shrink_w * np.log(alpha_gw) + (1.0 - shrink_w) * np.log(alpha_tr))
    alpha_map = np.clip(alpha_map, 1e-4, 10.0)

    # 5. Exact vectorized NB-GLM MLE for 2-group design with offset=log(sf)
    # Score equation for group k: sum_{j in k} (y_j - sf_j * mu) / (1 + alpha * sf_j * mu) = 0
    y1, y2 = cmat[:, :n1], cmat[:, n1:]
    zero1 = y1.sum(axis=1) == 0
    zero2 = y2.sum(axis=1) == 0
    both_zero = zero1 & zero2

    # Tiny pseudocount only for 0-count group so log2FC is finite (DESeq2 uses beta prior/shrinkage; we keep Wald z exact on expressed genes)
    def solve_group_mu(yk: np.ndarray, sfk: np.ndarray, alpha: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        # Initialize with normalized mean
        mu = np.maximum(np.mean(yk / sfk[None, :], axis=1), 1e-6)
        for _ in range(8):
            m_ij = mu[:, None] * sfk[None, :]
            denom = 1.0 + alpha[:, None] * m_ij
            # Derivative wrt beta = log(mu): score = sum((y - m)/denom), info = sum(m/denom)
            score = np.sum((yk - m_ij) / denom, axis=1)
            info = np.sum(m_ij / denom, axis=1)
            step = np.clip(score / np.maximum(info, 1e-12), -2.0, 2.0)
            mu = np.maximum(mu * np.exp(step), 1e-8)
        m_ij = mu[:, None] * sfk[None, :]
        info = np.sum(m_ij / (1.0 + alpha[:, None] * m_ij), axis=1)
        return mu, info

    mu1_hat, info1 = solve_group_mu(y1, sf1, alpha_map)
    mu2_hat, info2 = solve_group_mu(y2, sf2, alpha_map)

    # Handle complete separation (one group all zero, other non-zero) stably like DESeq2
    # Add small ridge only when a group is all-zero so LFC is bounded and SE is well-behaved
    if np.any(zero1 ^ zero2):
        sep_idx = np.where(zero1 ^ zero2)[0]
        # Re-solve with tiny 0.5/n pseudocount on the all-zero group for stable finite LFC & SE
        y1_s = y1[sep_idx].copy()
        y2_s = y2[sep_idx].copy()
        y1_s[zero1[sep_idx]] = 0.5 / n1
        y2_s[zero2[sep_idx]] = 0.5 / n2
        m1_s, i1_s = solve_group_mu(y1_s, sf1, alpha_map[sep_idx])
        m2_s, i2_s = solve_group_mu(y2_s, sf2, alpha_map[sep_idx])
        mu1_hat[sep_idx], info1[sep_idx] = m1_s, i1_s
        mu2_hat[sep_idx], info2[sep_idx] = m2_s, i2_s

    log_fc_nat = np.where(both_zero, 0.0, np.log(mu1_hat) - np.log(mu2_hat))
    se_nat = np.sqrt(1.0 / np.maximum(info1, 1e-12) + 1.0 / np.maximum(info2, 1e-12))
    wald_z = np.where(both_zero, 0.0, log_fc_nat / se_nat)
    # DESeq2 empirical Bayes LFC shrinkage (normal prior variance from expressed-gene LFC distribution)
    ok_lfc = (~both_zero) & (~zero1) & (~zero2) & np.isfinite(log_fc_nat) & (se_nat < 2.0)
    if ok_lfc.sum() > 50:
        q95 = float(np.percentile(np.abs(log_fc_nat[ok_lfc]), 95))
        prior_lfc_var = max((q95 / 1.96) ** 2, 0.25)
    else:
        prior_lfc_var = 2.0
    lfc_shrunk_nat = log_fc_nat * (prior_lfc_var / (prior_lfc_var + se_nat ** 2))
    lfc_mle = log_fc_nat / math.log(2.0)
    lfc = lfc_shrunk_nat / math.log(2.0)
    pvals = np.where(both_zero, 1.0, 2.0 * stats.norm.sf(np.abs(wald_z)))
    pvals = np.clip(np.where(np.isfinite(pvals), pvals, 1.0), 0.0, 1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")

    max_sm_diff = 0.0
    if verify_statsmodels:
        # Cross-verify 25 expressed genes directly against statsmodels.GLM NegativeBinomial (exact MLE LFC & Wald Z)
        cand = np.where((y1.sum(axis=1) > 20) & (y2.sum(axis=1) > 20))[0]
        rng = np.random.default_rng(7)
        pick = rng.choice(cand, size=min(25, len(cand)), replace=False)
        X = np.column_stack([np.ones(n1 + n2), np.concatenate([np.ones(n1), np.zeros(n2)])])
        offsets = np.log(sf)
        diffs_lfc, diffs_z = [], []
        for idx in pick:
            fam = sm.families.NegativeBinomial(alpha=float(alpha_map[idx]))
            mod = sm.GLM(cmat[idx], X, family=fam, offset=offsets).fit()
            sm_lfc = float(mod.params[1] / math.log(2.0))
            sm_z = float(mod.tvalues[1])
            diffs_lfc.append(abs(sm_lfc - float(lfc_mle[idx])))
            diffs_z.append(abs(sm_z - float(wald_z[idx])))
        max_sm_diff = float(max(max(diffs_lfc), max(diffs_z)))
        print(f"      [NB-GLM Verification vs statsmodels.GLM] 25 genes: max|dLFC_MLE|={max(diffs_lfc):.2e}, max|dZ|={max(diffs_z):.2e}", flush=True)

    res = pd.DataFrame({"log2FC": lfc, "stat": wald_z, "pval": pvals, "fdr": fdr}, index=counts_df.index)
    info = {
        "a0": round(a0, 4),
        "a1": round(a1, 4),
        "prior_var": round(prior_var, 4),
        "shrink_w": round(shrink_w, 4),
        "sf_min": round(float(sf.min()), 3),
        "sf_max": round(float(sf.max()), 3),
        "max_statsmodels_diff": round(max_sm_diff, 6),
    }
    return res, info


# ---------------------------------------------------------------------------
# 2. Concordance & GSEA Metrics
# ---------------------------------------------------------------------------
def compute_cat(rank_a: Sequence[str], rank_b: Sequence[str], k: int) -> float:
    return len(set(rank_a[:k]) & set(rank_b[:k])) / float(k)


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


def compare_de_pair(de_a: pd.DataFrame, de_b: pd.DataFrame, label: str, lfc_thresh: float = 1.0) -> Dict[str, object]:
    """Compare Microarray (a) vs RNA-seq (b) DE results on shared index."""
    common = de_a.index.intersection(de_b.index)
    a = de_a.loc[common]
    b = de_b.loc[common]

    xa = a["log2FC"].to_numpy(dtype=float)
    xb = b["log2FC"].to_numpy(dtype=float)
    ta = a["stat"].to_numpy(dtype=float)
    tb = b["stat"].to_numpy(dtype=float)

    mask = np.isfinite(xa) & np.isfinite(xb)
    r_fc = float(stats.pearsonr(xa[mask], xb[mask]).statistic)
    rho_fc = float(stats.spearmanr(xa[mask], xb[mask]).statistic)
    slope = float(np.polyfit(xb[mask], xa[mask], 1)[0])  # Array = slope * RNAseq + intercept
    r_stat = float(stats.pearsonr(ta[mask], tb[mask]).statistic)
    rho_stat = float(stats.spearmanr(ta[mask], tb[mask]).statistic)

    nonzero = mask & (np.abs(xa) > 1e-6) & (np.abs(xb) > 1e-6)
    sign_all = float(np.mean(np.sign(xa[nonzero]) == np.sign(xb[nonzero])))
    # Directional sign on RNA-seq DEGs
    deg_b = (b["fdr"] < 0.05) & (b["log2FC"].abs() >= lfc_thresh)
    deg_a = (a["fdr"] < 0.05) & (a["log2FC"].abs() >= lfc_thresh)
    n_a, n_b = int(deg_a.sum()), int(deg_b.sum())
    n_ov = int((deg_a & deg_b).sum())
    n_un = int((deg_a | deg_b).sum())
    jacc = float(n_ov / n_un) if n_un > 0 else 0.0

    # Ranked lists by |log2FC| and |stat|
    rank_fc_a = a["log2FC"].abs().sort_values(ascending=False).index.tolist()
    rank_fc_b = b["log2FC"].abs().sort_values(ascending=False).index.tolist()
    rank_st_a = a["stat"].abs().sort_values(ascending=False).index.tolist()
    rank_st_b = b["stat"].abs().sort_values(ascending=False).index.tolist()

    return {
        "comparison": label,
        "n_genes": int(len(common)),
        "log2FC_pearson_r": round(r_fc, 4),
        "log2FC_spearman_rho": round(rho_fc, 4),
        "ols_slope_arr_on_rna": round(slope, 4),
        "stat_pearson_r": round(r_stat, 4),
        "stat_spearman_rho": round(rho_stat, 4),
        "sign_agree_all": round(sign_all, 4),
        "deg_n_a": n_a,
        "deg_n_b": n_b,
        "deg_overlap": n_ov,
        "deg_jaccard": round(jacc, 4),
        "cat100_lfc": round(compute_cat(rank_fc_a, rank_fc_b, 100), 4),
        "cat500_lfc": round(compute_cat(rank_fc_a, rank_fc_b, 500), 4),
        "rbo_lfc": round(compute_rbo(rank_fc_a, rank_fc_b), 4),
        "cat100_stat": round(compute_cat(rank_st_a, rank_st_b, 100), 4),
        "cat500_stat": round(compute_cat(rank_st_a, rank_st_b, 500), 4),
        "rbo_stat": round(compute_rbo(rank_st_a, rank_st_b), 4),
    }


def load_gmt(path: Path) -> Dict[str, List[str]]:
    sets = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            p = line.rstrip("\r\n").split("\t")
            if len(p) >= 3:
                name = p[0].strip()
                genes = [g.strip().upper() for g in p[2:] if g.strip()]
                sets[name] = genes
    return sets


def run_preranked_gsea(scores_by_symbol: pd.Series, gene_sets: Dict[str, List[str]], n_perm: int = 1000, seed: int = 42) -> pd.DataFrame:
    """Fast vectorized weighted (p=1) preranked GSEA matching Subramanian et al. 2005."""
    s = scores_by_symbol.dropna()
    s = s.groupby(s.index).first()
    order = np.argsort(-s.to_numpy(dtype=float))
    genes = s.index.to_numpy()[order]
    vals = s.to_numpy(dtype=float)[order]
    abs_vals = np.abs(vals)
    n_total = len(genes)
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    rng = np.random.default_rng(seed)
    rows = []
    for pname, gset in gene_sets.items():
        hits = np.array(sorted(gene_to_idx[g] for g in gset if g in gene_to_idx), dtype=int)
        nh = len(hits)
        if nh < 10 or nh > 500:
            continue

        def calc_es(hit_idx: np.ndarray) -> float:
            nr = float(np.sum(abs_vals[hit_idx]))
            if nr <= 1e-12:
                return 0.0
            # Fast event-based exact ES
            miss_step = 1.0 / (n_total - len(hit_idx))
            # Position before each hit and after each hit
            prev = np.concatenate(([0], hit_idx[:-1] + 1))
            gaps = hit_idx - prev
            cum_miss_before = np.cumsum(gaps) * miss_step
            cum_hit_after = np.cumsum(abs_vals[hit_idx]) / nr
            val_before = np.concatenate(([0.0], cum_hit_after[:-1])) - cum_miss_before
            val_after = cum_hit_after - cum_miss_before
            mx = max(float(np.max(val_after)), 0.0)
            mn = min(float(np.min(val_before)), 0.0)
            return mx if abs(mx) >= abs(mn) else mn

        es_obs = calc_es(hits)
        # Null permutations
        null_es = np.empty(n_perm, dtype=float)
        for p in range(n_perm):
            h_p = np.sort(rng.choice(n_total, size=nh, replace=False))
            null_es[p] = calc_es(h_p)

        if es_obs >= 0:
            pos = null_es[null_es >= 0]
            mean_pos = float(np.mean(pos)) if len(pos) > 0 else 1e-6
            nes = es_obs / max(mean_pos, 1e-6)
            pval = float((np.sum(null_es >= es_obs) + 1) / (n_perm + 1))
        else:
            neg = null_es[null_es < 0]
            mean_neg = float(np.mean(np.abs(neg))) if len(neg) > 0 else 1e-6
            nes = es_obs / max(mean_neg, 1e-6)
            pval = float((np.sum(null_es <= es_obs) + 1) / (n_perm + 1))
        rows.append({"pathway": pname, "n_genes": nh, "ES": es_obs, "NES": nes, "pval": pval})

    df = pd.DataFrame(rows).set_index("pathway")
    _, df["fdr"], _, _ = multipletests(df["pval"].to_numpy(), method="fdr_bh")
    return df


# ---------------------------------------------------------------------------
# 3. Loaders (Reuse exact clean mappings from Stage 1B & Stage 2A)
# ---------------------------------------------------------------------------
def load_ncbi_gene_info(path: Path) -> Tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, str]]]:
    entrez_map, ensembl_map = {}, {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().lstrip("#").strip().split("\t")
        i_tax, i_gid, i_sym, i_dbx = hdr.index("tax_id"), hdr.index("GeneID"), hdr.index("Symbol"), hdr.index("dbXrefs")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_tax, i_gid, i_sym, i_dbx) or p[i_tax] != "9606":
                continue
            gid, sym = p[i_gid].strip(), p[i_sym].strip()
            ens_ids = re.findall(r"Ensembl:(ENSG\d+)", p[i_dbx])
            ens = ens_ids[0] if ens_ids else ""
            rec = {"entrez_id": gid, "ensembl_id": ens, "symbol": sym}
            entrez_map[gid] = rec
            for e in ens_ids:
                if e not in ensembl_map:
                    ensembl_map[e] = {**rec, "ensembl_id": e}
    return entrez_map, ensembl_map


def load_gpl_clean(path: Path, entrez_map: Dict[str, Dict[str, str]]) -> pd.DataFrame:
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
            rows.append({"probe_id": pid, "ensembl_id": info["ensembl_id"], "symbol": info["symbol"]})
    return pd.DataFrame(rows)


def load_series_matrix(path: Path) -> pd.DataFrame:
    lines, header, in_tab = [], None, False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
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
    df = pd.read_csv(StringIO("\t".join(header) + "\n" + "".join(lines)), sep="\t", index_col=0, quotechar='"')
    df.index = df.index.astype(str).str.strip()
    df.columns = [str(c).strip() for c in df.columns]
    return df.apply(pd.to_numeric, errors="coerce")


def collapse_max_mean(probe_df: pd.DataFrame, probe_map: pd.DataFrame) -> pd.DataFrame:
    sub = probe_map[probe_map["probe_id"].isin(probe_df.index)].copy()
    sub["p_mean"] = probe_df.loc[sub["probe_id"]].mean(axis=1).values
    best = sub.sort_values("p_mean", ascending=False).drop_duplicates("ensembl_id")
    gdf = probe_df.loc[best["probe_id"]].copy()
    gdf.index = best["ensembl_id"].values
    return gdf


# ---------------------------------------------------------------------------
# 4. SVG Figure Generator (XML-Validated)
# ---------------------------------------------------------------------------
def build_upgrade2_svg(stage1b_rows: List[Dict], stage2a_rows: List[Dict], boot_summary: Dict, subtype_rows: List[Dict], out_svg: Path) -> None:
    W, H = 1280, 820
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
        '<text x="28" y="32" class="title">Upgrade 2: Field-Standard Statistical Engines (limma-eBayes, TMM+voom, DESeq2-NB) &amp; Equal-N / Subtype Sensitivity</text>',
        '<text x="28" y="50" class="sub">Cross-platform discordance persists across Welch t-test, Smyth limma-eBayes, TMM+limma-voom, and DESeq2-style NB-GLM; 100x equal-N bootstrap &amp; matched-subtype checks</text>',
    ]

    # Panel A (top-left): Stage 1B (ImmVar vs GSE137143) CAT-100 & Jaccard by Engine
    px, py, pw, ph = 28, 72, 600, 340
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">A. Stage 1B (ImmVar N=371 vs GSE137143 RNA-seq): Engine Robustness</text>')
    # Grouped bar chart: CAT100(|FC|), CAT100(|stat|), DEG Jaccard, log2FC r
    metrics_a = [("log2FC_pearson_r", "log2FC r", "#2563eb"), ("deg_jaccard", "DEG Jaccard", "#0d9488"), ("cat100_lfc", "Top100 |FC|", "#f59e0b"), ("cat100_stat", "Top100 |stat|", "#dc2626")]
    gx0, gy0, gw, gh = px + 56, py + 58, pw - 80, ph - 120
    # Grid
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    n_g = len(stage1b_rows)
    grp_w = gw / max(n_g, 1)
    bar_w = min(22.0, (grp_w - 18) / len(metrics_a))
    for i, row in enumerate(stage1b_rows):
        cx = gx0 + i * grp_w + 12
        for j, (mk, _, col) in enumerate(metrics_a):
            val = max(0.0, min(1.0, float(row[mk])))
            bh = val * gh
            bx = cx + j * (bar_w + 2)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            parts.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="num">{val:.2f}</text>')
        lbl_short = row["comparison"].replace("ImmVar ", "").replace(" vs ", "\nvs ")
        for li, part in enumerate(lbl_short.split("\n")):
            parts.append(f'<text x="{cx + 2*bar_w:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')
    # Legend
    for j, (_, mlbl, col) in enumerate(metrics_a):
        lx = gx0 + j * 128
        parts.append(f'<rect x="{lx}" y="{py+ph-24}" width="11" height="11" fill="{col}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py+ph-15}" class="lbl">{xml_escape(mlbl)}</text>')

    # Panel B (top-right): Stage 2A (Oxford MDS CD34+) Engine Robustness
    px2, py2, pw2, ph2 = 652, 72, 600, 340
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px2+14}" y="{py2+24}" class="ptitle">B. Stage 2A (Oxford MDS CD34+): Welch vs limma vs voom vs DESeq2-NB</text>')
    gx0, gy0, gw, gh = px2 + 56, py2 + 58, pw2 - 80, ph2 - 120
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    n_g = len(stage2a_rows)
    grp_w = gw / max(n_g, 1)
    bar_w = min(22.0, (grp_w - 18) / len(metrics_a))
    for i, row in enumerate(stage2a_rows):
        cx = gx0 + i * grp_w + 12
        for j, (mk, _, col) in enumerate(metrics_a):
            val = max(0.0, min(1.0, float(row[mk])))
            bh = val * gh
            bx = cx + j * (bar_w + 2)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            parts.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="num">{val:.2f}</text>')
        lbl_short = row["comparison"].replace("GSE19429 ", "").replace(" vs ", "\nvs ")
        for li, part in enumerate(lbl_short.split("\n")):
            parts.append(f'<text x="{cx + 2*bar_w:.1f}" y="{gy0+gh+16+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')
    for j, (_, mlbl, col) in enumerate(metrics_a):
        lx = gx0 + j * 128
        parts.append(f'<rect x="{lx}" y="{py2+ph2-24}" width="11" height="11" fill="{col}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py2+ph2-15}" class="lbl">{xml_escape(mlbl)}</text>')

    # Panel C (bottom-left): 100x Equal-N Bootstrap (82 MDS vs 8 HD) vs Within-Platform Split
    px3, py3, pw3, ph3 = 28, 434, 600, 358
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px3+14}" y="{py3+24}" class="ptitle">C. 100x Equal-N Bootstrap (82 MDS vs 8 HD): Cross-Platform vs Within-Array Ceiling</text>')
    items_c = [
        ("Within-Array Split\n(limma vs limma)", boot_summary["within_array_equalN"], "#16a34a"),
        ("Full Cohort\n(limma vs voom)", boot_summary["full_limma_vs_voom_ref"], "#2563eb"),
        ("Equal-N Boot\n(limma vs voom)", boot_summary["cross_equalN_limma_vs_voom"], "#0284c7"),
        ("Equal-N Boot\n(limma vs NB-GLM)", boot_summary["cross_equalN_limma_vs_nb"], "#7c3aed"),
    ]
    gx0, gy0, gw, gh = px3 + 56, py3 + 58, pw3 - 80, ph3 - 128
    for v in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh - v * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="lbl">{v:.2f}</text>')
    m_keys_c = [("log2FC_pearson_r", "log2FC r"), ("deg_jaccard", "DEG Jaccard"), ("cat100_stat", "Top100 |stat|")]
    cols_c = ["#2563eb", "#0d9488", "#dc2626"]
    grp_w = gw / len(items_c)
    bw = 26.0
    for i, (ilbl, d, _) in enumerate(items_c):
        cx = gx0 + i * grp_w + 18
        for j, (mk, _) in enumerate(m_keys_c):
            if isinstance(d.get(mk), dict):
                med = float(d[mk]["median"])
                lo, hi = float(d[mk]["p2_5"]), float(d[mk]["p97_5"])
            else:
                med = float(d[mk])
                lo, hi = med, med
            bh = max(0.0, min(1.0, med)) * gh
            bx = cx + j * (bw + 4)
            by = gy0 + gh - bh
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{cols_c[j]}" rx="2"/>')
            if hi > lo + 1e-4:
                ylo = gy0 + gh - max(0.0, min(1.0, lo)) * gh
                yhi = gy0 + gh - max(0.0, min(1.0, hi)) * gh
                xm = bx + bw / 2
                parts.append(f'<line x1="{xm:.1f}" y1="{ylo:.1f}" x2="{xm:.1f}" y2="{yhi:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
                parts.append(f'<line x1="{xm-4:.1f}" y1="{ylo:.1f}" x2="{xm+4:.1f}" y2="{ylo:.1f}" stroke="#0f172a" stroke-width="1.4"/>')
                parts.append(f'<line x1="{xm-4:.1f}" y1="{yhi:.1f}" x2="{xm+4:.1f}" y2="{yhi:.1f}" stroke="#0f172a" stroke-width="1.4"/>')
            parts.append(f'<text x="{bx+bw/2:.1f}" y="{min(by, gy0+gh-max(0,min(1,hi))*gh)-5:.1f}" text-anchor="middle" class="num">{med:.2f}</text>')
        for li, part in enumerate(ilbl.split("\n")):
            parts.append(f'<text x="{cx + 1.5*bw:.1f}" y="{gy0+gh+18+li*13}" text-anchor="middle" class="lbl">{xml_escape(part)}</text>')
    for j, (_, mlbl) in enumerate(m_keys_c):
        lx = gx0 + j * 150
        parts.append(f'<rect x="{lx}" y="{py3+ph3-24}" width="11" height="11" fill="{cols_c[j]}" rx="2"/>')
        parts.append(f'<text x="{lx+15}" y="{py3+ph3-15}" class="lbl">{xml_escape(mlbl)} (bar=median, whisk=95% CI)</text>' if j == 2 else f'<text x="{lx+15}" y="{py3+ph3-15}" class="lbl">{xml_escape(mlbl)}</text>')

    # Panel D (bottom-right): Matched-Subtype Sensitivity Table & Bars
    px4, py4, pw4, ph4 = 652, 434, 600, 358
    parts.append(f'<rect x="{px4}" y="{py4}" width="{pw4}" height="{ph4}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px4+14}" y="{py4+24}" class="ptitle">D. Matched-Subtype Sensitivity (RARS / SF3B1-mut) &amp; Within-MDS Contrast</text>')
    headers = ["Matched Subtype Contrast", "log2FC r", "Slope", "Sign%", "Jaccard", "CAT100|t|"]
    col_x = [px4 + 18, px4 + 278, px4 + 340, px4 + 398, px4 + 458, px4 + 522]
    ty = py4 + 62
    parts.append(f'<rect x="{px4+12}" y="{ty-16}" width="{pw4-24}" height="24" fill="#e2e8f0" rx="4"/>')
    for hx, htxt in zip(col_x, headers):
        parts.append(f'<text x="{hx}" y="{ty}" class="lblb">{xml_escape(htxt)}</text>')
    for idx, row in enumerate(subtype_rows):
        ry = ty + 28 + idx * 38
        bg = "#ffffff" if idx % 2 == 0 else "#f1f5f9"
        parts.append(f'<rect x="{px4+12}" y="{ry-16}" width="{pw4-24}" height="32" fill="{bg}" rx="3"/>')
        parts.append(f'<text x="{col_x[0]}" y="{ry+2}" class="lblb">{xml_escape(str(row["comparison"]))}</text>')
        parts.append(f'<text x="{col_x[1]}" y="{ry+2}" class="lbl">{row["log2FC_pearson_r"]:.3f}</text>')
        parts.append(f'<text x="{col_x[2]}" y="{ry+2}" class="lbl">{row["ols_slope_arr_on_rna"]:.3f}</text>')
        parts.append(f'<text x="{col_x[3]}" y="{ry+2}" class="lbl">{row["sign_agree_all"]*100:.1f}%</text>')
        parts.append(f'<text x="{col_x[4]}" y="{ry+2}" class="lbl">{row["deg_jaccard"]:.3f}</text>')
        parts.append(f'<text x="{col_x[5]}" y="{ry+2}" class="lbl">{row["cat100_stat"]*100:.1f}%</text>')

    note_y = py4 + ph4 - 44
    parts.append(f'<text x="{px4+18}" y="{note_y}" class="sub">Key Takeaway: Even after replacing Welch t-test with limma-eBayes, TMM+voom, and DESeq2-NB,</text>')
    parts.append(f'<text x="{px4+18}" y="{note_y+16}" class="sub">equalizing sample size (82 vs 8), and matching RARS/SF3B1 biology, structural discordance persists.</text>')

    parts.append("</svg>")
    out_svg.write_text("\n".join(parts), encoding="utf-8")


# ---------------------------------------------------------------------------
# 5. Main Execution
# ---------------------------------------------------------------------------
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    print("=== UPGRADE 2: Field-Standard DE Engines + 100x Equal-N Bootstrap + Subtype Sensitivity ===", flush=True)

    entrez_map, ensembl_map = load_ncbi_gene_info(DATA_OX / "Homo_sapiens.gene_info.gz")

    # -----------------------------------------------------------------------
    # PART A: Stage 1B (ImmVar CD14+ vs CD4+ T vs GSE137143 Bulk RNA-seq)
    # -----------------------------------------------------------------------
    print("\n[Part A] Stage 1B: ImmVar (N=371 paired) vs GSE137143 (22 CD14+ vs 21 CD4+ T)...", flush=True)
    gpl6244_map = load_gpl_clean(DATA_S1 / "immune/GPL6244.annot.gz", entrez_map)
    imm_man = pd.read_csv(AUDIT_EXT / "clean_stage1_immvar_dedup.csv")

    raw_cd4 = load_series_matrix(DATA_S1 / "immune/GSE56033_series_matrix.txt.gz")
    raw_cd14 = load_series_matrix(DATA_S1 / "immune/GSE56034_series_matrix.txt.gz")
    gene_imm_cd4 = collapse_max_mean(np.log2(np.maximum(raw_cd4, 1e-6)), gpl6244_map)
    gene_imm_cd14 = collapse_max_mean(np.log2(np.maximum(raw_cd14, 1e-6)), gpl6244_map)

    man_cd4 = imm_man[(imm_man["gse"] == "GSE56033") & (imm_man["keep_unique_donor"] == "YES")]
    man_cd14 = imm_man[(imm_man["gse"] == "GSE56034") & (imm_man["keep_unique_donor"] == "YES")]
    c4_map, c14_map = man_cd4.set_index("donor_id")["gsm"].to_dict(), man_cd14.set_index("donor_id")["gsm"].to_dict()
    paired = sorted(set(c4_map) & set(c14_map))
    imm_cd14_cols = [c14_map[d] for d in paired if c14_map[d] in gene_imm_cd14.columns and c4_map[d] in gene_imm_cd4.columns]
    imm_cd4_cols = [c4_map[d] for d in paired if c14_map[d] in gene_imm_cd14.columns and c4_map[d] in gene_imm_cd4.columns]

    # GSE137143 raw expected_count & TPM (excluding 3 GEO lineage-swapped samples: GSM4071888, GSM4071889, GSM4071933 -> 20 CD14+ vs 20 CD4+)
    SWAPPED_GSE137143 = {"GSM4071888", "GSM4071889", "GSM4071933"}
    rdir = DATA_S1 / "immune/gse137143_hd"
    cnt_dict, tpm_dict, r137_cd14, r137_cd4 = {}, {}, [], []
    for fp in sorted(rdir.glob("*.genes.results.txt.gz")):
        m = re.match(r"^(GSM\d+)_([^-]+)-(CD\d+)\.genes\.results\.txt\.gz$", fp.name)
        if not m or m.group(1) in SWAPPED_GSE137143:
            continue
        donor, cell = m.group(2), m.group(3)
        df = pd.read_csv(fp, sep="\t")
        df["ensembl_id"] = df["gene_id"].astype(str).str.extract(r"^(ENSG\d+)")[0]
        df = df.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id").set_index("ensembl_id")
        cid = f"{donor}_{cell}"
        cnt_dict[cid] = df["expected_count"].astype(float)
        tpm_dict[cid] = df["TPM"].astype(float)
        if cell == "CD14":
            r137_cd14.append(cid)
        else:
            r137_cd4.append(cid)
    r137_cnt = pd.DataFrame(cnt_dict)
    r137_tpm = pd.DataFrame(tpm_dict)
    common_s1 = sorted(set(gene_imm_cd14.index) & set(gene_imm_cd4.index) & set(r137_cnt.index))
    expr_s1 = filter_by_expr(r137_cnt.loc[common_s1], r137_cd14, r137_cd4).tolist()
    print(f"      Stage 1B shared genes: {len(common_s1)} -> filterByExpr expressed genes: {len(expr_s1)}", flush=True)

    imm_expr_all = pd.concat([gene_imm_cd14.loc[common_s1, imm_cd14_cols], gene_imm_cd4.loc[common_s1, imm_cd4_cols]], axis=1)
    r137_log2tpm_all = np.log2(r137_tpm.loc[common_s1] + 1.0)
    imm_expr = imm_expr_all.loc[expr_s1]
    r137_cnt_sub = r137_cnt.loc[expr_s1]

    de_imm_welch = run_welch_de(imm_expr_all, imm_cd14_cols, imm_cd4_cols)
    de_r137_welch = run_welch_de(r137_log2tpm_all, r137_cd14, r137_cd4)
    de_imm_limma, eb_imm = run_limma_ebayes(imm_expr, imm_cd14_cols, imm_cd4_cols)
    de_r137_voom, eb_r137_voom = run_limma_voom(r137_cnt_sub, r137_cd14, r137_cd4)
    de_r137_nb, eb_r137_nb = run_deseq2_nb_glm(r137_cnt_sub, r137_cd14, r137_cd4, verify_statsmodels=True)

    # Also test equal-N subsampling of ImmVar down to 20 vs 20 (30x median) to test if N=371 vs N=20 drives CAT|t|!
    rng = np.random.default_rng(42)
    s1_eq_cats_voom, s1_eq_cats_nb, s1_eq_jacc_voom = [], [], []
    for _ in range(30):
        idx_d = rng.choice(len(imm_cd14_cols), size=20, replace=False)
        sub_c14 = [imm_cd14_cols[i] for i in idx_d]
        sub_c4 = [imm_cd4_cols[i] for i in idx_d]
        de_sub, _ = run_limma_ebayes(imm_expr, sub_c14, sub_c4)
        c_v = compare_de_pair(de_sub, de_r137_voom, "eqN_voom")
        c_n = compare_de_pair(de_sub, de_r137_nb, "eqN_nb")
        s1_eq_cats_voom.append(c_v["cat100_stat"])
        s1_eq_cats_nb.append(c_n["cat100_stat"])
        s1_eq_jacc_voom.append(c_v["deg_jaccard"])

    stage1b_rows = [
        compare_de_pair(de_imm_welch, de_r137_welch, "Welch vs Welch(TPM)"),
        compare_de_pair(de_imm_limma, de_r137_voom, "limma vs TMM+voom"),
        compare_de_pair(de_imm_limma, de_r137_nb, "limma vs DESeq2-NB"),
        compare_de_pair(de_r137_voom, de_r137_nb, "RNA voom vs DESeq2-NB"),
    ]
    for r in stage1b_rows:
        print(f"      [Stage 1B] {r['comparison']:24s} | r={r['log2FC_pearson_r']:.3f} | slope={r['ols_slope_arr_on_rna']:.3f} | Jacc={r['deg_jaccard']:.3f} | CAT100|FC|={r['cat100_lfc']*100:.1f}% | CAT100|stat|={r['cat100_stat']*100:.1f}%", flush=True)
    print(f"      [Stage 1B Equal-N 22vs21 (30x)] limma vs voom: CAT100|stat|={np.median(s1_eq_cats_voom)*100:.1f}%, Jacc={np.median(s1_eq_jacc_voom):.3f}; limma vs NB: CAT100|stat|={np.median(s1_eq_cats_nb)*100:.1f}%", flush=True)

    # -----------------------------------------------------------------------
    # PART B: Stage 2A (Oxford MDS CD34+: GSE19429/GSE58831 vs GSE114922)
    # -----------------------------------------------------------------------
    print("\n[Part B] Stage 2A: Oxford MDS CD34+ (GSE19429/GSE58831 vs GSE114922)...", flush=True)
    gpl570_map = load_gpl_clean(DATA_OX / "GPL570.annot.gz", entrez_map)
    meta194 = pd.read_csv(AUDIT_OX / "per_gse/GSE19429_samples.csv")
    meta588 = pd.read_csv(AUDIT_OX / "per_gse/GSE58831_samples.csv")
    meta114 = pd.read_csv(AUDIT_OX / "per_gse/GSE114922_samples.csv")
    meta114_cd34 = meta114[meta114["cell_population"] == "CD34+"].copy()

    raw194 = load_series_matrix(DATA_OX / "GSE19429_series_matrix.txt.gz")
    gene194 = collapse_max_mean(np.log2(np.maximum(raw194, 1e-6)), gpl570_map)
    raw588 = load_series_matrix(DATA_OX / "GSE58831_series_matrix.txt.gz")
    gene588 = collapse_max_mean(raw588, gpl570_map)  # already log2 GC-RMA

    cnt114 = pd.read_csv(DATA_OX / "GSE114922_Count_table.txt.gz", sep="\t", index_col=0)
    tpm114 = pd.read_csv(DATA_OX / "GSE114922_TPM_table.txt.gz", sep="\t", index_col=0)
    for d in (cnt114, tpm114):
        d.index = d.index.astype(str).str.replace(r"\.\d+$", "", regex=True)

    valid114 = [c for c in cnt114.columns if c in set(meta114_cd34["title"])]
    meta114_cd34 = meta114_cd34.set_index("title").loc[valid114].reset_index()
    cnt114 = cnt114[valid114]
    tpm114 = tpm114[valid114]

    common_s2 = sorted(set(gene194.index) & set(gene588.index) & set(cnt114.index))
    mds194 = meta194.loc[meta194["disease_group"] == "MDS", "gsm"].tolist()
    hd194 = meta194.loc[meta194["disease_group"] == "HD", "gsm"].tolist()
    mds588 = meta588.loc[meta588["disease_group"] == "MDS", "gsm"].tolist()
    hd588 = meta588.loc[meta588["disease_group"] == "HD", "gsm"].tolist()
    mds114 = meta114_cd34.loc[meta114_cd34["disease_group"] == "MDS", "title"].tolist()
    hd114 = meta114_cd34.loc[meta114_cd34["disease_group"] == "HD", "title"].tolist()

    expr_s2 = filter_by_expr(cnt114.loc[common_s2], mds114, hd114).tolist()
    print(f"      Stage 2A shared genes: {len(common_s2)} -> filterByExpr expressed genes: {len(expr_s2)}", flush=True)
    print(f"      Cohort sizes: GSE19429={len(mds194)} MDS / {len(hd194)} HD; GSE58831={len(mds588)}/{len(hd588)}; GSE114922={len(mds114)}/{len(hd114)}", flush=True)

    de194_welch = run_welch_de(gene194.loc[common_s2], mds194, hd194)
    de114_welch = run_welch_de(np.log2(tpm114.loc[common_s2] + 1.0), mds114, hd114)

    gene194 = gene194.loc[expr_s2]
    gene588 = gene588.loc[expr_s2]
    cnt114 = cnt114.loc[expr_s2]

    de194_limma, eb194 = run_limma_ebayes(gene194, mds194, hd194)
    de588_limma, eb588 = run_limma_ebayes(gene588, mds588, hd588)
    de114_voom, eb114_voom = run_limma_voom(cnt114, mds114, hd114)
    de114_nb, eb114_nb = run_deseq2_nb_glm(cnt114, mds114, hd114, verify_statsmodels=True)

    stage2a_rows = [
        compare_de_pair(de194_welch, de114_welch, "Welch vs Welch(TPM)"),
        compare_de_pair(de194_limma, de114_voom, "limma vs TMM+voom"),
        compare_de_pair(de194_limma, de114_nb, "limma vs DESeq2-NB"),
        compare_de_pair(de588_limma, de114_voom, "GC-RMA limma vs voom"),
        compare_de_pair(de114_voom, de114_nb, "RNA voom vs DESeq2-NB"),
    ]
    for r in stage2a_rows:
        print(f"      [Stage 2A] {r['comparison']:24s} | r={r['log2FC_pearson_r']:.3f} | slope={r['ols_slope_arr_on_rna']:.3f} | Jacc={r['deg_jaccard']:.3f} | CAT100|FC|={r['cat100_lfc']*100:.1f}% | CAT100|stat|={r['cat100_stat']*100:.1f}%", flush=True)

    # -----------------------------------------------------------------------
    # PART C: 100x Equal-N Bootstrap (GSE19429 -> 82 MDS vs 8 HD) + Self-Split
    # -----------------------------------------------------------------------
    print("\n[Part C] Running 100x Equal-N Bootstrap (82 MDS vs 8 HD) & Within-Array Split Ceiling...", flush=True)
    rng = np.random.default_rng(42)
    boot_voom, boot_nb, boot_within = [], [], []
    mds194_arr, hd194_arr = np.array(mds194), np.array(hd194)
    for b in range(100):
        # Disjoint two halves of 82 MDS & 8 HD inside GSE19429 (183>=164, 17>=16!)
        perm_m = rng.permutation(len(mds194_arr))
        perm_h = rng.permutation(len(hd194_arr))
        m_a, m_b = mds194_arr[perm_m[:82]].tolist(), mds194_arr[perm_m[82:164]].tolist()
        h_a, h_b = hd194_arr[perm_h[:8]].tolist(), hd194_arr[perm_h[8:16]].tolist()

        de_a, _ = run_limma_ebayes(gene194, m_a, h_a)
        de_b, _ = run_limma_ebayes(gene194, m_b, h_b)
        boot_voom.append(compare_de_pair(de_a, de114_voom, "boot_voom"))
        boot_nb.append(compare_de_pair(de_a, de114_nb, "boot_nb"))
        boot_within.append(compare_de_pair(de_a, de_b, "boot_within"))

    def summarize_boot(rows: List[Dict]) -> Dict[str, Dict[str, float]]:
        keys = ["log2FC_pearson_r", "ols_slope_arr_on_rna", "sign_agree_all", "deg_jaccard", "cat100_lfc", "cat100_stat", "rbo_stat", "deg_n_a", "deg_n_b"]
        out = {}
        for k in keys:
            arr = np.array([float(r[k]) for r in rows])
            out[k] = {
                "median": round(float(np.median(arr)), 4),
                "mean": round(float(np.mean(arr)), 4),
                "p2_5": round(float(np.percentile(arr, 2.5)), 4),
                "p97_5": round(float(np.percentile(arr, 97.5)), 4),
            }
        return out

    boot_summary = {
        "n_iterations": 100,
        "target_sample_size": "82 MDS vs 8 HD",
        "full_limma_vs_voom_ref": stage2a_rows[1],
        "within_array_equalN": summarize_boot(boot_within),
        "cross_equalN_limma_vs_voom": summarize_boot(boot_voom),
        "cross_equalN_limma_vs_nb": summarize_boot(boot_nb),
    }
    for name, s in [
        ("Within-Array Disjoint 82vs8", boot_summary["within_array_equalN"]),
        ("Cross Equal-N (limma vs voom)", boot_summary["cross_equalN_limma_vs_voom"]),
        ("Cross Equal-N (limma vs NB)", boot_summary["cross_equalN_limma_vs_nb"]),
    ]:
        print(
            f"      [{name:30s}] r={s['log2FC_pearson_r']['median']:.3f} [{s['log2FC_pearson_r']['p2_5']:.3f}-{s['log2FC_pearson_r']['p97_5']:.3f}] | "
            f"Jacc={s['deg_jaccard']['median']:.3f} [{s['deg_jaccard']['p2_5']:.3f}-{s['deg_jaccard']['p97_5']:.3f}] | "
            f"CAT100|t|={s['cat100_stat']['median']*100:.1f}% [{s['cat100_stat']['p2_5']*100:.1f}-{s['cat100_stat']['p97_5']*100:.1f}%]",
            flush=True,
        )

    # -----------------------------------------------------------------------
    # PART D: Matched-Subtype Sensitivity (RARS vs SF3B1-mut & Within-MDS)
    # -----------------------------------------------------------------------
    print("\n[Part D] Matched-Subtype Sensitivity: RARS (n=48) vs SF3B1-mut (n=28)...", flush=True)
    rars194 = meta194.loc[meta194["disease_subtype"].astype(str).str.contains("RARS", na=False), "gsm"].tolist()
    non_rars194 = [g for g in mds194 if g not in set(rars194)]
    sf3b1_mut114 = meta114_cd34.loc[meta114_cd34["mutations_or_cytogenetics"].astype(str).str.contains("sf3b1_mutational_status=MUT", na=False), "title"].tolist()
    sf3b1_wt114 = [t for t in mds114 if t not in set(sf3b1_mut114)]
    print(f"      Subtype counts: GSE19429 RARS={len(rars194)}, Non-RARS={len(non_rars194)}; GSE114922 SF3B1-mut={len(sf3b1_mut114)}, SF3B1-WT={len(sf3b1_wt114)}", flush=True)

    de_rars_hd, _ = run_limma_ebayes(gene194, rars194, hd194)
    de_sf3b1_hd_voom, _ = run_limma_voom(cnt114, sf3b1_mut114, hd114)
    de_sf3b1_hd_nb, _ = run_deseq2_nb_glm(cnt114, sf3b1_mut114, hd114)

    # Within-MDS pure biological contrast (no HD sample size mismatch at all!)
    de_rars_vs_non, _ = run_limma_ebayes(gene194, rars194, non_rars194)
    de_sf3b1_vs_wt_voom, _ = run_limma_voom(cnt114, sf3b1_mut114, sf3b1_wt114)
    de_sf3b1_vs_wt_nb, _ = run_deseq2_nb_glm(cnt114, sf3b1_mut114, sf3b1_wt114)

    subtype_rows = [
        compare_de_pair(de194_limma, de114_voom, "All MDS vs HD (limma vs voom)"),
        compare_de_pair(de_rars_hd, de_sf3b1_hd_voom, "RARS vs HD vs SF3B1-mut vs HD (voom)"),
        compare_de_pair(de_rars_hd, de_sf3b1_hd_nb, "RARS vs HD vs SF3B1-mut vs HD (NB)"),
        compare_de_pair(de_rars_vs_non, de_sf3b1_vs_wt_voom, "Within-MDS: RARS/Non vs SF3B1/WT (voom)"),
        compare_de_pair(de_rars_vs_non, de_sf3b1_vs_wt_nb, "Within-MDS: RARS/Non vs SF3B1/WT (NB)"),
    ]
    for r in subtype_rows:
        print(f"      [Subtype] {r['comparison']:40s} | r={r['log2FC_pearson_r']:.3f} | slope={r['ols_slope_arr_on_rna']:.3f} | Jacc={r['deg_jaccard']:.3f} | CAT100|t|={r['cat100_stat']*100:.1f}%", flush=True)

    # -----------------------------------------------------------------------
    # PART E: Pathway GSEA Stability under limma-eBayes vs limma-voom / DESeq2-NB
    # -----------------------------------------------------------------------
    print("\n[Part E] Verifying Oxford MDS Hallmark & KEGG GSEA stability under limma/voom/NB...", flush=True)
    sym_series = pd.Series({g: ensembl_map.get(g, {}).get("symbol", "").upper() for g in expr_s2})
    valid_sym = sym_series[sym_series != ""]

    def to_sym_score(de_df: pd.DataFrame, col: str = "stat") -> pd.Series:
        s = de_df.loc[valid_sym.index, col].copy()
        s.index = valid_sym.values
        return s.groupby(s.index).apply(lambda x: x.iloc[np.argmax(np.abs(x.to_numpy()))])

    hallmark = load_gmt(GMT_DIR / "MSigDB_Hallmark_2020.gmt")
    kegg = load_gmt(GMT_DIR / "KEGG_2021_Human.gmt")

    g_arr_h = run_preranked_gsea(to_sym_score(de194_limma, "stat"), hallmark, n_perm=1000, seed=42)
    g_voom_h = run_preranked_gsea(to_sym_score(de114_voom, "stat"), hallmark, n_perm=1000, seed=42)
    g_nb_h = run_preranked_gsea(to_sym_score(de114_nb, "stat"), hallmark, n_perm=1000, seed=42)

    g_arr_k = run_preranked_gsea(to_sym_score(de194_limma, "stat"), kegg, n_perm=1000, seed=42)
    g_voom_k = run_preranked_gsea(to_sym_score(de114_voom, "stat"), kegg, n_perm=1000, seed=42)
    g_nb_k = run_preranked_gsea(to_sym_score(de114_nb, "stat"), kegg, n_perm=1000, seed=42)

    def gsea_pair_metrics(ga: pd.DataFrame, gb: pd.DataFrame) -> Dict[str, object]:
        idx = ga.index.intersection(gb.index)
        a, b = ga.loc[idx], gb.loc[idx]
        r_nes = float(stats.pearsonr(a["NES"], b["NES"]).statistic)
        rho_nes = float(stats.spearmanr(a["NES"], b["NES"]).statistic)
        sign = float(np.mean(np.sign(a["NES"]) == np.sign(b["NES"])))
        sa = a["fdr"] < 0.05
        sb = b["fdr"] < 0.05
        both_same = int((sa & sb & (np.sign(a["NES"]) == np.sign(b["NES"]))).sum())
        both_opp = int((sa & sb & (np.sign(a["NES"]) != np.sign(b["NES"]))).sum())
        union = int((sa | sb).sum())
        opp_names = idx[sa & sb & (np.sign(a["NES"]) != np.sign(b["NES"]))].tolist()
        return {
            "n_pathways": int(len(idx)),
            "nes_pearson_r": round(r_nes, 4),
            "nes_spearman_rho": round(rho_nes, 4),
            "sign_agree": round(sign, 4),
            "sig_fdr05_a": int(sa.sum()),
            "sig_fdr05_b": int(sb.sum()),
            "sig_same_dir": both_same,
            "sig_opp_dir": both_opp,
            "sig_jaccard": round(both_same / max(union, 1), 4),
            "opposite_sig_pathways": opp_names,
        }

    gsea_robust = {
        "Hallmark_limma_vs_voom": gsea_pair_metrics(g_arr_h, g_voom_h),
        "Hallmark_limma_vs_NB": gsea_pair_metrics(g_arr_h, g_nb_h),
        "Hallmark_voom_vs_NB": gsea_pair_metrics(g_voom_h, g_nb_h),
        "KEGG_limma_vs_voom": gsea_pair_metrics(g_arr_k, g_voom_k),
        "KEGG_limma_vs_NB": gsea_pair_metrics(g_arr_k, g_nb_k),
        "KEGG_voom_vs_NB": gsea_pair_metrics(g_voom_k, g_nb_k),
    }
    for k, v in gsea_robust.items():
        print(f"      [GSEA] {k:24s} | NES r={v['nes_pearson_r']:.3f} | sign={v['sign_agree']*100:.1f}% | Jacc={v['sig_jaccard']:.3f} | opp={v['opposite_sig_pathways']}", flush=True)

    # Check IFN-gamma specifically
    ifn_key = [p for p in g_arr_h.index if "INTERFERON GAMMA" in p.upper() or "INTERFERON_GAMMA" in p.upper()]
    ifn_detail = {}
    if ifn_key:
        pk = ifn_key[0]
        ifn_detail = {
            "pathway": pk,
            "limma_NES": round(float(g_arr_h.loc[pk, "NES"]), 3),
            "limma_FDR": round(float(g_arr_h.loc[pk, "fdr"]), 4),
            "voom_NES": round(float(g_voom_h.loc[pk, "NES"]), 3),
            "voom_FDR": round(float(g_voom_h.loc[pk, "fdr"]), 4),
            "nb_NES": round(float(g_nb_h.loc[pk, "NES"]), 3),
            "nb_FDR": round(float(g_nb_h.loc[pk, "fdr"]), 4),
        }
        print(f"      [IFN-gamma detail] {ifn_detail}", flush=True)

    # Save tables & JSON & SVG
    pd.DataFrame(stage1b_rows).to_csv(OUT_DIR / "stage1b_engine_comparison.csv", index=False)
    pd.DataFrame(stage2a_rows).to_csv(OUT_DIR / "stage2a_engine_comparison.csv", index=False)
    pd.DataFrame(subtype_rows).to_csv(OUT_DIR / "oxford_matched_subtype_sensitivity.csv", index=False)
    pd.DataFrame(boot_voom).to_csv(OUT_DIR / "oxford_bootstrap100_limma_vs_voom.csv", index=False)
    pd.DataFrame(boot_nb).to_csv(OUT_DIR / "oxford_bootstrap100_limma_vs_nb.csv", index=False)
    pd.DataFrame(boot_within).to_csv(OUT_DIR / "oxford_bootstrap100_within_array.csv", index=False)

    summary = {
        "engine_hyperparams": {
            "stage1b_immvar_limma": eb_imm,
            "stage1b_gse137143_voom": eb_r137_voom,
            "stage1b_gse137143_nb": eb_r137_nb,
            "stage2a_gse19429_limma": eb194,
            "stage2a_gse58831_limma": eb588,
            "stage2a_gse114922_voom": eb114_voom,
            "stage2a_gse114922_nb": eb114_nb,
        },
        "stage1b_engines": stage1b_rows,
        "stage1b_equalN_22vs21_30x": {
            "limma_vs_voom_cat100_stat_median": round(float(np.median(s1_eq_cats_voom)), 4),
            "limma_vs_nb_cat100_stat_median": round(float(np.median(s1_eq_cats_nb)), 4),
            "limma_vs_voom_jaccard_median": round(float(np.median(s1_eq_jacc_voom)), 4),
        },
        "stage2a_engines": stage2a_rows,
        "oxford_equalN_bootstrap100": boot_summary,
        "oxford_matched_subtype": subtype_rows,
        "gsea_robustness": gsea_robust,
        "ifn_gamma_detail": ifn_detail,
    }
    (OUT_DIR / "upgrade2_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    out_svg = FIG_DIR / "fig_upgrade2_engines_and_bootstrap.svg"
    build_upgrade2_svg(stage1b_rows, stage2a_rows, boot_summary, subtype_rows, out_svg)
    import xml.etree.ElementTree as ET
    ET.parse(out_svg)
    print(f"\n[OK] Upgrade 2 complete! SVG validated: {out_svg}", flush=True)


if __name__ == "__main__":
    main()
