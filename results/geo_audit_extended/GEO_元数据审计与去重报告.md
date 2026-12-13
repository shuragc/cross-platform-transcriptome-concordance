# GEO 扩展队列元数据审计与样本清单报告

## 1. 审计系列总览

| GSE | 角色 | 校验模态 | 平台 | 声明样本数 | PubMed ID | 标题 |
| :--- | :--- | :--- | :--- | ---: | :--- | :--- |
| `GSE136816` | SuperSeries (含 GSE136812, GSE136815, GSE178840) | 见子系列 | `GPL20301` | 72 | 35241842 | Next-generation sequencing analysis to compare expression pattern of relapse and baseline MDS samples |
| `GSE137429` | 独立 Series | scRNA-seq | `GPL18573` | 10 | 35241842 | Single Cell sequencing analysis of Bone Marrow samples |
| `GSE284647` | 独立 Series | scRNA-seq | `GPL24676` | 1 | 40596075 | The genotype-integrated gene expression profile at the single-cell level of bone marrow CD34-positive hematopoietic stem and progenitor cells (HSPCs) from a patient with myelodysplastic neoplasms (MDS) harboring germline and somatic DDX41 variants. |
| `GSE116256` | 独立 Series | scRNA-seq | `GPL18573, GPL24106` | 83 | 30827681 | Single-cell RNA-seq reveals AML hierarchies relevant to disease progression and immunity |
| `GSE56035` | SuperSeries (含 GSE56033, GSE56034) | 见子系列 | `GPL6244` | 984 | 24786080; 31541153 | Immune Variation Project (ImmVar) |
| `GSE137143` | 独立 Series | Bulk RNA-seq | `GPL24676` | 427 | 33374005 | Cell-Type-Specific Transcriptome of CD4+, CD8+ T cells and CD14+ monocytes in multiple sclerosis |
| `GSE107011` | SubSeries (属 GSE107019) | Bulk RNA-seq | `GPL11154` | 127 | 30528453; 30726743 | RNA-Seq profiling of 29 immune cell types and peripheral blood mononuclear cells |
| `GSE136812` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 12 | 35241842 | Next-generation sequencing analysis to compare expression pattern of relapse and baseline "GMP pattern" MDS samples |
| `GSE136815` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 9 | 35241842 | Next-generation sequencing analysis to compare expression pattern of relapse and baseline "CMP pattern" MDS samples |
| `GSE178840` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 51 | 35241842 | Next Generation Sequencing analysis to compare expression patterns of myeloid progenitors in healthy donors and MDS patients |
| `GSE56033` | SubSeries (属 GSE56035) | Microarray | `GPL6244` | 499 | 24786080; 31541153 | Immune Variation Project (ImmVar) [CD4] |
| `GSE56034` | SubSeries (属 GSE56035) | Microarray | `GPL6244` | 485 | 24786080; 31541153 | Immune Variation Project (ImmVar) [CD14] |

## 2. 去重与跨系列关系检测汇总

- **叶系列原始 GSM 总数**：1704
- **跨叶系列精确 GSM 重复（Level 1）**：0
- **官方 `Reanalysis of` 隐性重上传重复（Level 2）**：0
- **去重后唯一可用 GSM 总数**：**1704**
- **供体级多样本/配对关系分布（Level 3）**：`SAME_PLATFORM_MULTI_COMPARTMENT_PAIR`: **25**；`SAME_PLATFORM_LONGITUDINAL_OR_REPLICATE`: **5**

## 3. 各叶系列样本精细分层表（GSE × 模态 × 疾病 × 细胞亚群）

| GSE | 模态 | 疾病分组 | 细胞亚群 | 去重后唯一样本数 | GEO 直接提供数据文件数 |
| :--- | :--- | :--- | :--- | ---: | ---: |
| `GSE107011` | Bulk RNA-seq | HD | B_cell | 16 | 16 |
| `GSE107011` | Bulk RNA-seq | HD | CD14+_Classical_Monocyte | 8 | 8 |
| `GSE107011` | Bulk RNA-seq | HD | CD4+_T | 22 | 22 |
| `GSE107011` | Bulk RNA-seq | HD | CD8+_T | 12 | 12 |
| `GSE107011` | Bulk RNA-seq | HD | Dendritic_cell | 8 | 8 |
| `GSE107011` | Bulk RNA-seq | HD | Granulocyte/Neutrophil | 8 | 8 |
| `GSE107011` | Bulk RNA-seq | HD | Intermediate_Monocyte | 4 | 4 |
| `GSE107011` | Bulk RNA-seq | HD | NK_cell | 4 | 4 |
| `GSE107011` | Bulk RNA-seq | HD | Naive_B_cell | 4 | 4 |
| `GSE107011` | Bulk RNA-seq | HD | Naive_CD4+_T | 4 | 4 |
| `GSE107011` | Bulk RNA-seq | HD | Naive_CD8+_T | 4 | 4 |
| `GSE107011` | Bulk RNA-seq | HD | Other/Check | 16 | 16 |
| `GSE107011` | Bulk RNA-seq | HD | PBMC | 13 | 13 |
| `GSE107011` | Bulk RNA-seq | HD | Treg | 4 | 4 |
| `GSE116256` | scRNA-seq | AML | BMMNC/Whole_BM | 73 | 73 |
| `GSE116256` | scRNA-seq | AML | Other/Check | 2 | 2 |
| `GSE116256` | scRNA-seq | HD | BMMNC/Whole_BM | 8 | 8 |
| `GSE136812` | Bulk RNA-seq | MDS | LMPP | 12 | 12 |
| `GSE136815` | Bulk RNA-seq | MDS | LT-HSC | 9 | 9 |
| `GSE137143` | Bulk RNA-seq | HD | CD14+_Monocyte | 22 | 22 |
| `GSE137143` | Bulk RNA-seq | HD | CD4+_T | 21 | 21 |
| `GSE137143` | Bulk RNA-seq | HD | CD8+_T | 21 | 21 |
| `GSE137143` | Bulk RNA-seq | MS | CD14+_Monocyte | 122 | 122 |
| `GSE137143` | Bulk RNA-seq | MS | CD4+_T | 120 | 120 |
| `GSE137143` | Bulk RNA-seq | MS | CD8+_T | 121 | 121 |
| `GSE137429` | scRNA-seq | HD | CD34+ | 2 | 2 |
| `GSE137429` | scRNA-seq | MDS | CD34+ | 2 | 2 |
| `GSE137429` | scRNA-seq | sAML/MDS-AML | BMMNC/Whole_BM | 6 | 6 |
| `GSE178840` | Bulk RNA-seq | HD | CMP | 8 | 8 |
| `GSE178840` | Bulk RNA-seq | HD | GMP | 8 | 8 |
| `GSE178840` | Bulk RNA-seq | MDS | CMP | 18 | 18 |
| `GSE178840` | Bulk RNA-seq | MDS | GMP | 17 | 17 |
| `GSE284647` | scRNA-seq | MDS | CD34+ | 1 | 1 |
| `GSE56033` | Microarray | HD | CD4+_T | 499 | 499 |
| `GSE56034` | Microarray | HD | CD14+_Monocyte | 485 | 485 |

## 4. 各叶系列补充数据文件与样本标题示例

### `GSE137429`（10 例）
- **Series 级补充文件**：`GSE137429_RAW.tar`
- **Sample 级补充文件示例**：`GSM4079127_hu-CD34.txt.gz`；`GSM4079128_MDS.txt.gz`；`GSM4079129_47-CD34.txt.gz`
- **样本示例**：`GSM4079127`(CMP pattern MDS | MDS | CD34+)；`GSM4079128`(GMP pattern MDS | MDS | CD34+)；`GSM4079129`(Healthy donor 1 | HD | CD34+)；`GSM4079130`(Healthy donor 2 | HD | CD34+)；`GSM4079131`(AML 881 PDX run 1 | sAML/MDS-AML | BMMNC/Whole_BM)

### `GSE284647`（1 例）
- **Series 级补充文件**：`GSE284647_RAW.tar`
- **Sample 级补充文件示例**：`GSM8689833_matrix_inflection_MatsuiWTA1.txt.gz`
- **样本示例**：`GSM8689833`(MatsuiWTA1 | MDS | CD34+)

### `GSE116256`（83 例）
- **Series 级补充文件**：`GSE116256_RAW.tar`
- **Sample 级补充文件示例**：`GSM3587923_AML1012-D0.dem.txt.gz`；`GSM3587924_AML1012-D0.anno.txt.gz`；`GSM3587925_AML210A-D0.dem.txt.gz`
- **样本示例**：`GSM3587923`(AML1012-D0 | AML | BMMNC/Whole_BM)；`GSM3587924`(AML1012-D0-anno | AML | BMMNC/Whole_BM)；`GSM3587925`(AML210A-D0 | AML | BMMNC/Whole_BM)；`GSM3587926`(AML210A-D0-anno | AML | BMMNC/Whole_BM)；`GSM3587927`(AML314-D0 | AML | BMMNC/Whole_BM)

### `GSE137143`（427 例）
- **Series 级补充文件**：`GSE137143_RAW.tar`
- **Sample 级补充文件示例**：`GSM4071521_13311d-CD14.genes.results.txt.gz`；`GSM4071522_13311d-CD4.genes.results.txt.gz`；`GSM4071523_13311d-CD8.genes.results.txt.gz`
- **样本示例**：`GSM4071521`(Healthy controls, 13311d-CD14 | HD | CD14+_Monocyte)；`GSM4071522`(Healthy controls, 13311d-CD4 | HD | CD4+_T)；`GSM4071523`(Healthy controls, 13311d-CD8 | HD | CD8+_T)；`GSM4071524`(Healthy controls, 22012b-CD14 | HD | CD14+_Monocyte)；`GSM4071525`(Treatment naïve MS patients, 43213b-CD14 | MS | CD14+_Monocyte)

### `GSE107011`（127 例）
- **Series 级补充文件**：`GSE107011_Processed_data_TPM.txt.gz`
- **样本示例**：`GSM2859411`(DZQV_CD8_naive_rep4 | HD | Naive_CD8+_T)；`GSM2859412`(DZQV_CD8_CM_rep4 | HD | CD8+_T)；`GSM2859413`(DZQV_CD8_EM_rep4 | HD | CD8+_T)；`GSM2859414`(DZQV_CD8_TE_rep4 | HD | CD8+_T)；`GSM2859415`(DZQV_MAIT_rep4 | HD | Other/Check)

### `GSE136812`（12 例）
- **Series 级补充文件**：`GSE136812_RAW.tar`
- **Sample 级补充文件示例**：`GSM4058464_MLP86.txt.gz`；`GSM4058465_MLP87.txt.gz`；`GSM4058466_MLP120.txt.gz`
- **样本示例**：`GSM4058464`(BG1 | MDS | LMPP)；`GSM4058465`(BG2 | MDS | LMPP)；`GSM4058466`(BG3 | MDS | LMPP)；`GSM4058467`(BG4 | MDS | LMPP)；`GSM4058468`(BG5 | MDS | LMPP)

### `GSE136815`（9 例）
- **Series 级补充文件**：`GSE136815_RAW.tar`
- **Sample 级补充文件示例**：`GSM4058603_Sample_12.txt.gz`；`GSM4058604_Sample_32.txt.gz`；`GSM4058605_Sample_48.txt.gz`
- **样本示例**：`GSM4058603`(BC1 | MDS | LT-HSC)；`GSM4058604`(BC2 | MDS | LT-HSC)；`GSM4058605`(BC3 | MDS | LT-HSC)；`GSM4058606`(BC4 | MDS | LT-HSC)；`GSM4058607`(BC5 | MDS | LT-HSC)

### `GSE178840`（51 例）
- **Series 级补充文件**：`GSE178840_RAW.tar`
- **Sample 级补充文件示例**：`GSM5398969_Sample_CMP104.txt.gz`；`GSM5398970_Sample_CMP12-1.txt.gz`；`GSM5398971_Sample_CMP32.txt.gz`
- **样本示例**：`GSM5398969`(Sample_CMP104 | MDS | CMP)；`GSM5398970`(Sample_CMP12-1 | MDS | CMP)；`GSM5398971`(Sample_CMP32 | MDS | CMP)；`GSM5398972`(Sample_CMP39 | MDS | CMP)；`GSM5398973`(Sample_CMP48 | MDS | CMP)

### `GSE56033`（499 例）
- **Series 级补充文件**：`GSE56033_GSM.ImmVarCD4.AA.PC12.txt.gz`；`GSE56033_GSM.ImmVarCD4.EA.PC12.txt.gz`；`GSE56033_GSM.ImmVarCD4.EU.PC20.txt.gz`；`GSE56033_RAW.tar`
- **Sample 级补充文件示例**：`GSM1350856_EA10047_113571_HUGENE-1_0-ST-V1_IGTB10.4.CEL.gz`；`GSM1350857_EA10047_113667_HUGENE-1_0-ST-V1_IGTB10.4BR1.CEL.gz`；`GSM1350858_EA10047_113541_HUGENE-1_0-ST-V1_IGTB100.4.CEL.gz`
- **样本示例**：`GSM1350856`(IGTB10.4 [CD4] | HD | CD4+_T)；`GSM1350857`(IGTB10.4BR1 [CD4] | HD | CD4+_T)；`GSM1350858`(IGTB100.4 [CD4] | HD | CD4+_T)；`GSM1350859`(IGTB1004.4 [CD4] | HD | CD4+_T)；`GSM1350860`(IGTB1007.4 [CD4] | HD | CD4+_T)

### `GSE56034`（485 例）
- **Series 级补充文件**：`GSE56034_GSM.ImmVarCD14.AA.PC14.txt.gz`；`GSE56034_GSM.ImmVarCD14.EA.PC10.txt.gz`；`GSE56034_GSM.ImmVarCD14.EU.PC20.txt.gz`；`GSE56034_RAW.tar`
- **Sample 级补充文件示例**：`GSM1351309_EA10047_113610_HUGENE-1_0-ST-V1_IGTB3.14.CEL.gz`；`GSM1351310_EA10047_234100_HUGENE-1_0-ST-V1_IGTB4.F14TR1.CEL.gz`；`GSM1351311_EA10047_234101_HUGENE-1_0-ST-V1_IGTB4.F14TR2.CEL.gz`
- **样本示例**：`GSM1351309`(IGTB3.14 | HD | CD14+_Monocyte)；`GSM1351310`(IGTB4.F14TR1 | HD | CD14+_Monocyte)；`GSM1351311`(IGTB4.F14TR2 | HD | CD14+_Monocyte)；`GSM1351312`(IGTB4.14 | HD | CD14+_Monocyte)；`GSM1351313`(IGTB8.14 | HD | CD14+_Monocyte)
