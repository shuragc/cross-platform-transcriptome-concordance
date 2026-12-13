**Date:** December 13, 2026

**To:**  
The Editors  
*Genome Biology*  
BMC / Springer Nature  

**Article Type:** Research  
**Manuscript Title:** *Structural Cross-Platform Discordance Across RT-qPCR, Microarray, Bulk RNA-seq, and Single-Cell Pseudo-Bulk Quantifications Causes Clinical Risk Reclassification in Myeloid Malignancies*  
**Running Title:** Cross-Platform Transcriptome Discordance & Reliability Atlas  
**Authors:** Chao Guo\*, Ya-yue Gao, Qian-qian Ju, Min Wang, Zi-xian Liu, Yuan Huang, Li-ling Huang, Yu Qiu, Jing-ya Wang, Yang Li, Chun-xia Zhang, Ming Gong, and Zhen-ling Li  
**Affiliation:** Department of Hematology, China-Japan Friendship Hospital, Beijing, China  
**Corresponding Author:** Chao Guo (`guochao@zryhyy.org.cn`, ORCID: `0000-0003-3729-4594`)  

---

Dear Editors,

We are pleased to submit our Research manuscript entitled **"Structural Cross-Platform Discordance Across RT-qPCR, Microarray, Bulk RNA-seq, and Single-Cell Pseudo-Bulk Quantifications Causes Clinical Risk Reclassification in Myeloid Malignancies"** for consideration for publication in *Genome Biology*.

For nearly two decades, translational genomics has operated under the widespread assumption that RT-qPCR, oligonucleotide microarrays, bulk RNA sequencing (RNA-seq), and single-cell RNA-seq (scRNA-seq) pseudo-bulk aggregations are mutually interchangeable for biomarker discovery, orthogonal validation, and clinical risk scoring. This assumption rests largely on high global within-sample correlations (`ρ > 0.85`) reported in early consortium benchmarks using extreme tissue contrasts and curated high-abundance gene panels. In this study, we demonstrate through a rigorous, confounder-controlled, two-stage audit spanning **17 public cohorts** that high within-sample rank correlation is a **statistical mirage** concealing severe gene-level, pathway-level, and clinical discordance—and we deliver an open-source, genome-wide reliability resource to prevent cross-platform translation failures.

Specifically, our study provides **five conceptual and translational advances** of broad significance to the genomics community:

1. **Four Exact Matched-Sample Ground Truths Eliminate Biological & Unpaired-Cohort Confounding.** By auditing **15,492 MIQE-valid genome-wide SEQC PrimePCR RT-qPCR genes** (`GSE56457` × Affymetrix PrimeView / HuGene 2.0 ST × Illumina RNA-seq `GSE47774`), **62 exact same-RNA-tube adult rat livers** (`GSE55347` vs `GSE47875`, including 18 untreated quiescent G0 vehicle controls), **133 identical physical `.CEL` chips** (`GSE19429` vs `GSE58831`), and **163 exact same-patient `TCGA-LAML` pairs** (`GSE68833` vs `HiSeqV2`), we prove that cross-platform discordance persists even on identical RNA tubes and quiescent non-proliferating cells. On identical RNA, subtle fold changes (`|qPCR log2FC| < 0.5`, n = 3,084) collapse to `r = 0.298–0.415` (`60.2–71.1%` sign agreement) and low-expression Q1 genes under mild `A vs C` contrast drop to `r = 0.486` (`0.17×` compression slope). In untreated G0 rat livers (N = 18) and identical `TCGA-LAML` patients (N = 163), reassuring within-sample correlations (`ρ = 0.866` and `0.849`) coexist with **52.3%** and **54.9%** of genes failing within-gene `r < 0.5` (`36.5%` failure even in the highest-expressed Q4 quartile).

2. **Direct Clinical Harm: Patient-Level LSC17 Survival Reclassification on Identical AML Patients.** Computing the clinically established Ng et al. (*Nature* 2016) 17-gene stemness score (LSC17) across our **163 identical `TCGA-LAML` patients** reclassifies **12.3% (20/163, raw `log2`, `κ = 0.755`)** to **15.9% (26/163, z-scored, `κ = 0.681`)** into the opposite risk tier solely by switching between microarray and bulk RNA-seq. Crucially, four-group Kaplan–Meier survival analysis (`N = 140` with OS) reveals asymmetric clinical risk: patients classified as **`Array-Low / RNA-seq-High`** suffered a median overall survival of **8.0 months** (worse than `Concordant-High` at 11.0 months), compared with **19.0 months** (`Array-High / RNA-seq-Low`) and **28.1 months** (`Concordant-Low`).

3. **Direct Single-Cell CITE-seq Proof of `CD34` mRNA Dropout, Hallmark Inversion & Engineering Guardrails.** Using human bone marrow CITE-seq (`GSE128639`, **33,454 cells**, 25 surface protein ADTs), we directly prove that **60.5–62.7%** of surface `CD34+` protein-positive HSPCs (**52.7%** of CD34-bright cells and **51.6%** of primitive `CD34+CD38−` HSC/MPPs) exhibit `CD34 mRNA == 0` technical dropout. Naive `CD34 mRNA > 0` gating achieves only `37.3%` sensitivity, introduces `18.2%` surface `CD34−` contamination, enriches high-UMI proliferating cells (`9,974` vs `7,002` median UMI), artificially inflates `CD34` by `+1.44 log2FC`, and **inverts 8 of 10 core cancer hallmarks** in AML pseudo-bulk (`26.0%` sign agreement vs `88.0%` under lineage-annotated gating). Stratifying `GSE116256` into `CD34+` (*NPM1*-WT) vs `CD34−` (*NPM1*-mut) AML and running cell-number downsampling further establishes a practical **≥500 target cells/sample** convergence rule and demonstrates TPM (not CPM) length-scaling correction.

4. **Field-Standard Statistical Robustness & Forensic Public-Data Auditing.** Re-evaluating differential expression and GSEA across exact Bioconductor-standard **Smyth `limma-eBayes`**, **TMM + `limma-voom`**, and **`DESeq2`-style shrunken `NB-GLM`** shows near-perfect within-RNA-seq agreement (`r = 0.997`, slope `0.997`, DEG Jaccard `0.979`, Top-100 `|stat|` CAT `78.0%`), proving that cross-platform collapse (`CAT100 = 4.0–5.0%` in purified quiescent immune cells; 100× equal-N Oxford MDS bootstrap Jaccard `0.039–0.060` vs within-array ceiling `0.388`; matched `RARS`/`SF3B1` subtype Jaccard `0.069–0.104`; KEGG GSEA collapse to `r = 0.177–0.260`) is driven by platform physics rather than statistical methodology. Alongside this, our forensic metadata and lineage-marker audit uncovered three hidden public-data hazards: `133` re-analyzed `.CEL` chips (`GSE58831 → GSE19429`), `41` non-CD34+ precursors (`GSE114922`), and **`3` GEO sample-label swaps in `GSE137143`** (`GSM4071888`, `GSM4071889`, `GSM4071933`).

5. **Domain-Generalization Discovery & Open-Source 18,135-Gene Reliability Atlas v2.** Incorporating exact NCBI `GRCh38.p14` gene structure and RefSeq transcript GC content (`28,961` genes), we benchmarked regularized logistic regression (`Logit-GRCh38`) against nonlinear tree ensembles (`Random Forest` and `GBDT`) trained solely on resting human immune cells. Whereas `GBDT` dominated in-domain 5-fold CV (`AUROC = 0.785` vs `0.702`), parsimonious **`Logit-GRCh38` outperformed both tree ensembles on every single zero-shot external target** (`TCGA-LAML` paired `r < 0.5`: `0.714`; Oxford 133 chips: `0.810`; AML pseudo-bulk dropout: `0.894`; 15,492-gene PrimePCR qPCR error: `0.695`), governed by monotone biophysical laws (abundance, RefSeq GC%, transcript length, and extreme `|GC − 50%|` deviation). We release the resulting **18,135-gene Human Cross-Platform Reliability Atlas v2** (yielding a monotonic **2.3×–13.6×** risk gradient across all unseen cohorts), together with a zero-dependency offline interactive HTML5 **Atlas Explorer** and CLI gene-list auditor.

**Suitability for *Genome Biology*:** *Genome Biology* has long been the premier home for landmark transcriptomic methodology and benchmarking standards—including `limma-voom`, `DESeq2`, and foundational cross-platform evaluation studies. Our work directly extends this tradition across all four major expression modalities currently coexisting in biomedical research and clinical trials, delivering both a rigorous mechanistic explanation of why cross-platform validation fails and immediately usable diagnostic software for researchers designing biomarker translation or single-cell-to-bulk integration studies.

**Editorial Compliance & Declarations:**
- **Originality & Exclusivity:** This manuscript describes original work, has not been published previously, has not been posted as a preprint, and is not currently under consideration for publication elsewhere.
- **Authorship & Approval:** All 13 authors (Chao Guo, Ya-yue Gao, Qian-qian Ju, Min Wang, Zi-xian Liu, Yuan Huang, Li-ling Huang, Yu Qiu, Jing-ya Wang, Yang Li, Chun-xia Zhang, Ming Gong, and Zhen-ling Li) have contributed substantially to the study, have read and approved the final version of the manuscript, and agree with its submission to *Genome Biology*.
- **Funding:** Not applicable (no specific grant or external funding was received for this study).
- **Competing Interests:** The authors declare that they have no competing financial or non-financial interests.
- **Ethics Statement:** All analyses were performed exclusively on publicly available, de-identified datasets deposited in NCBI GEO, UCSC Xena/TCGA, and NCBI RefSeq; no new human or animal experiments were conducted, and institutional review board approval was not required.
- **Prior Correspondence & Related Manuscripts:** There has been no prior correspondence with *Genome Biology* editors regarding this manuscript, and no closely related manuscripts by the authors are under consideration or in press elsewhere.
- **Open Science, Data & Code Availability:** All analysis scripts, processed reproducibility manifests, the 18,135-gene Reliability Atlas v2, the CLI auditor, and the interactive HTML5 Atlas Explorer are openly available under the MIT License at **[PENDING_GITHUB_URL]** (archived permanently at Zenodo under DOI: **[PENDING_ZENODO_DOI]**), with a live interactive browser interface at **[PENDING_GITHUB_PAGES_URL]**.

**Suggested Independent Reviewers (No Conflicts of Interest):**
We respectfully suggest the following independent experts spanning transcriptomic statistical benchmarking, single-cell/CITE-seq methodology, and myeloid clinical genomics:
1. **Dr. Michael I. Love**, University of North Carolina at Chapel Hill (`milove@email.unc.edu`) — expertise in RNA-seq statistical modeling (`DESeq2`), transcript quantification, and cross-platform benchmarking.
2. **Dr. Mark D. Robinson**, University of Zurich (`mark.robinson@mls.uzh.ch`) — expertise in differential expression benchmarking, TMM normalization, and single-cell pseudo-bulk methodology.
3. **Dr. Rahul Satija**, New York Genome Center / New York University (`rsatija@nygenome.org`) — expertise in multimodal CITE-seq integration and single-cell reference mapping.
4. **Dr. Jean C. Y. Wang**, Princess Margaret Cancer Centre / University Health Network (`Jean.Wang@uhn.ca`) — expertise in AML stemness signatures (LSC17) and clinical biomarker translation across platforms.

*(We have no opposed reviewers to request.)*

Thank you very much for your time and consideration. We look forward to your editorial assessment and to the opportunity to have our work peer-reviewed by *Genome Biology*.

Sincerely,

**Chao Guo**  
Department of Hematology  
China-Japan Friendship Hospital  
Beijing, China  
Email: guochao@zryhyy.org.cn  
ORCID: 0000-0003-3729-4594  

*(On behalf of all co-authors: Ya-yue Gao, Qian-qian Ju, Min Wang, Zi-xian Liu, Yuan Huang, Li-ling Huang, Yu Qiu, Jing-ya Wang, Yang Li, Chun-xia Zhang, Ming Gong, and Zhen-ling Li)*
