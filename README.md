# Cross-Platform Transcriptome Concordance Atlas & Diagnostic Framework

<!-- ZENODO-DOI-BADGE:START -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25155998.svg)](https://doi.org/10.5281/zenodo.25155998)
<!-- ZENODO-DOI-BADGE:END -->

A pure-bioinformatics, two-stage empirical audit challenging the assumption that **RT-qPCR**, **Microarray**, **Bulk RNA-seq**, and **scRNA-seq Pseudo-bulk** are mutually interchangeable across quiescent reference cells, mammalian solid tissue, and clinical myeloid malignancies (AML/MDS), accompanied by the **18,135-Gene Human Cross-Platform Reliability Atlas v2** and an offline interactive **Atlas Explorer**.

---

## Core Findings at a Glance

| Benchmark Pillar | Cohorts / Sample Size | Headline Empirical Finding |
|---|---|---|
| **Forensic GEO Audit** | Oxford MDS + ImmVar + GSE137143 + GSE116256 | Uncovered **133 re-analyzed identical `.CEL` chips** (`GSE58831 → GSE19429`), **41 non-CD34+ mature precursors** (`GSE114922`), and **3 GEO lineage-swapped files** (`GSE137143`: `GSM4071888`, `GSM4071889`, `GSM4071933`). |
| **Genome-Wide 3-Platform Matched RNA** | SEQC `GSE56457` (**15,492** MIQE-valid PrimePCR RT-qPCR genes × PrimeView × HuGene 2.0 × `GSE47774` RNA-seq) + MAQC `GSE5350` (939 TaqMan genes) | Extreme `A vs B` masks failure: subtle changes (`|qPCR FC| < 0.5`, n=3,084) collapse to **`r = 0.298–0.415`** (`60.2–71.1%` sign agreement); low-expression Q1 on mild `A vs C` collapses to **`r = 0.486`** (`61.6%` sign, `0.17×` compression slope). |
| **Quiescent Solid Organ (Same RNA Tubes)** | SEQC Rat Liver (`GSE55347` RNA-seq vs `GSE47875` Affymetrix, **N = 62** identical `rna_id` tubes; **18** pure G0 controls) | Pure untreated G0 adult rat livers show within-sample `ρ = 0.866`, yet within-gene median **`r = 0.483`** with **52.3% of genes failing `r < 0.5`** (Q1 median `r = 0.310`). |
| **Purified Quiescent Immune Cells & DE Engines** | ImmVar (`N = 371` paired CD14+/CD4+) vs clean `GSE137143` (`20 vs 20`) & `GSE107011` + Oxford MDS (`GSE19429`/`GSE58831` vs `GSE114922`) | Within RNA-seq, `limma-voom` vs `DESeq2-NB` agrees at **`r = 0.997, slope = 0.997, Jaccard = 0.979, CAT100|stat| = 78.0%`**; across platforms (`limma` vs `voom`/`NB`), Stage 1B drops to **`CAT100|stat| = 4–6%`** (`slope = 0.36`), and Oxford 100× equal-N bootstrap (`82 vs 8`) drops **6.5×** below within-array split ceiling (`Jaccard = 0.039–0.060` vs `0.388`). |
| **Exact Same-Patient Clinical Validation (`TCGA-LAML`)** | `GSE68833` (Affymetrix U133+2) vs `HiSeqV2` (**N = 163** identical AML patients, **17,253** genes + OS survival) | Within-sample `ρ = 0.849` hides within-gene median **`r = 0.453`** (**54.9% fail `r < 0.5`**). Official Ng et al. (2016) **LSC17** reclassifies **12.3% (raw) – 15.9% (z-scored)** of patients (`κ = 0.681–0.755`); **`Array-Low / RNA-High`** patients have median OS = **8.0 months** vs **28.1 months** (`Both-Low`) and **19.0 months** (`Array-High / RNA-Low`). |
| **Single-Cell CITE-seq Surface CD34 Proof** | Human BM CITE-seq (`GSE128639`, **33,454** cells, 25 ADTs) + `GSE116256` AML-D0 (`CD34+ NPM1-WT` vs `CD34− NPM1-mut`) + `GSE137429` | **60.5–62.7%** of true surface `CD34+` ADT cells (**52.7%** of CD34-bright; **51.6%** of primitive `CD34+CD38−` HSCs) have `CD34 mRNA == 0`! Naive `CD34 > 0` gating yields `37.3%` sensitivity, `18.2%` ADT− contamination, `+1.44 log2FC` self-inflation, and **inverts 8/10 core cancer hallmarks** (`sign agreement = 26%` vs `88%` for `PB_HSPC_Anno`). |
| **Zero-Shot Reliability Atlas v2** | Trained solely on Stage 1B resting immune cells (GRCh38 structure + RefSeq GC%) → zero-shot across **5 external targets** | Regularized `Logit-GRCh38` outperforms `GBDT`/`RF` on **every out-of-domain target** (`TCGA-LAML 0.714`, `Ox133 0.810`, `AML PB 0.894`, `SEQC PrimePCR qPCR 0.695`). Stratifies **18,135 human genes** into Tier 1 (35.6%), Tier 2 (47.3%), and Tier 3 (17.2%) with a **2.3×–13.6× monotonic risk gradient**. |

---

## Quick Start: Audit Your Own Gene List

### 1. Offline Interactive Web Explorer (Zero Installation)
Open [`tools/Reliability_Atlas_Explorer.html`](tools/Reliability_Atlas_Explorer.html) directly in Chrome, Edge, Firefox, or Safari:
- Instant search across **18,135 human genes** (Symbol or Ensembl ID)
- One-click clinical presets (**LSC17**, **20 Housekeeping**, **MDS/AML Drivers**, **IFN/Inflammatory**)
- **Batch Gene-List Auditor**: paste your DEG list or biomarker panel to compute Tier 1/2/3 composition, median `TCGA-LAML` cross-platform `r`, and export a CSV audit report

### 2. Zero-Dependency Command-Line Auditor
```bash
# Audit built-in LSC17 signature
python scripts/query_gene_reliability.py --preset lsc17 --out lsc17_audit.csv

# Audit custom genes
python scripts/query_gene_reliability.py --genes CD34 DNMT3B CDK6 S100A9 B2M HPRT1

# Audit a newline- or comma-separated gene list file
python scripts/query_gene_reliability.py --file my_signature.txt --out my_audit.csv
```

---

## Reproducible Pipeline Structure

Requirements: `Python 3.10+`, `numpy`, `scipy`, `pandas`, `statsmodels` (zero R, matplotlib, or scikit-learn dependencies).

```text
scripts/
├── geo_metadata_audit.py                        # Stage 0: Forensic GEO SOFT audit & deduplication
├── fetch_stage1_data.py                         # Fetch MAQC/SEQC + ImmVar + GSE137143 + Monaco
├── stage1_resting_immune_and_qpcr.py            # Stage 1A (TaqMan triad) + Stage 1B (quiescent immune, 3 swaps excluded)
├── fetch_oxford_matrices.py                     # Fetch Oxford MDS CD34+ (GSE19429/GSE58831/GSE114922)
├── oxford_cross_platform_concordance.py         # Stage 2A: 133 identical .CELs + MDS vs HD DE + biomarkers
├── fetch_stage2_scrna_data.py                   # Fetch GSE116256 + GSE137429 + GSE30029
├── stage2_scrna_pseudobulk_vs_bulk.py           # Stage 2B: 4 gating modes, downsampling, 3'-UMI length scaling
├── step2_pathway_gsea_concordance.py            # MSigDB Hallmark (50) & KEGG (320) GSEA concordance
├── fetch_upgrade_datasets.py                    # Fetch TCGA-LAML (GSE68833/HiSeqV2), CITE-seq (GSE128639), SEQC (GSE56457/55347/47875), GRCh38
├── upgrade1_paired_tcga_citeseq_aml_subgroups.py # Upgrade 1: TCGA-LAML N=163 paired + LSC17 OS, BM CITE-seq, AML subgroups
├── upgrade2_goldstandard_de_and_bootstrap.py    # Upgrade 2: Smyth limma-eBayes, TMM+voom, DESeq2-NB, 100x equal-N bootstrap, RARS/SF3B1
├── upgrade3_seqc_liver_qpcr_and_ml_benchmark.py # Upgrade 3: 15,492-gene PrimePCR qPCR, Rat Liver (N=62), GRCh38+GC% Logit vs RF vs GBDT
├── build_upgrade4_tools_and_master_figures.py   # Upgrade 4: Interactive HTML Explorer + 6 Publication Master SVGs
└── query_gene_reliability.py                    # Standalone CLI auditor for Reliability Atlas v2

manuscript/
├── Manuscript_CrossPlatform_Transcriptome_Concordance_EN.md   # Flagship English SCI manuscript
├── 论文初稿_跨平台转录组定量一致性系统评估_CN.md              # Flagship Chinese manuscript
└── figures/Figure1.svg ... Figure6.svg                        # Six multi-panel XML-validated vector master figures

tools/
└── Reliability_Atlas_Explorer.html              # Offline interactive 18,135-gene Atlas Explorer
```

---

## Citation & Data Provenance

All analyses rely exclusively on publicly available, peer-reviewed GEO / UCSC Xena / NCBI RefSeq datasets: `GSE5350`, `GSE47774`, `GSE56457`, `GSE55347`, `GSE47875`, `GSE56033`, `GSE56034`, `GSE137143`, `GSE107011`, `GSE19429`, `GSE58831`, `GSE114922`, `GSE68833` + `TCGA-LAML HiSeqV2`, `GSE128639`, `GSE116256`, `GSE137429`, `GSE30029`, and NCBI `GRCh38.p14`.
