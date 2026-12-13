# GEO 元数据深度审计、去重与同供体配对报告

> 本报告基于 NCBI GEO 官方 SOFT 元数据离线解析自动生成，全部样本数、重复关系与配对清单均具备 100% GSM 级溯源记录。

## 1. 审计系列总览

| GSE | 角色 | 模态（校验后） | 平台 | 声明样本数 | PubMed ID | 原始数据/表达矩阵可及性 |
| :--- | :--- | :--- | :--- | ---: | :--- | :--- |
| `GSE19429` | 独立 Series | Microarray | `GPL570` | 200 | 20220779; 34638998 | GEO 直接提供原始 Affymetrix `.CEL.gz`（支持 Brainarray CDF 重注释） |
| `GSE58831` | 独立 Series | Microarray | `GPL570` | 176 | 25574665 | GEO 直接提供原始 Affymetrix `.CEL.gz`（支持 Brainarray CDF 重注释） |
| `GSE114922` | 独立 Series | Bulk RNA-seq | `GPL20301` | 131 | 29930011; 36040792 | GEO 直接提供 `Count/TPM/CPM_table.txt.gz` + SRA (`SRP149374`) |
| `GSE63569` | 独立 Series | Bulk RNA-seq | `GPL11154` | 17 | 25428262 | GEO 直接提供 `GeneCounts/ExonCounts.txt.gz` + SRA (`SRP050146`) |
| `GSE136816` | SuperSeries (含 GSE136812, GSE136815, GSE178840) | 见子系列 | `GPL20301` | 72 | 35241842 | GEO 直接提供计数/TPM/CEL |
| `GSE136812` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 12 | 35241842 | GEO 提供单样本计数 `.txt.gz`（原始 FASTQ 在 dbGaP） |
| `GSE136815` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 9 | 35241842 | GEO 提供单样本计数 `.txt.gz`（原始 FASTQ 在 dbGaP） |
| `GSE178840` | SubSeries (属 GSE136816) | Bulk RNA-seq | `GPL20301` | 51 | 35241842 | GEO 提供单样本计数 `.txt.gz`（原始 FASTQ 在 dbGaP） |

## 2. 四项关键审计发现（避坑核心）

1. **重大隐性重复拦截（牛津组 Microarray `GSE58831` vs `GSE19429`）**：
   - 虽然两者**没有任何相同的 GSM 编号**（精确 GSM 重叠 = **0**），但通过解析 NCBI 官方 `!Sample_relation = Reanalysis of: GSM...` 字段发现：**`GSE58831` 的 176 例样本中，有高达 133 例是对 `GSE19429` 原始芯片的重新分析与重新赋号**（包含 **116 例 MDS + 全部 17 例健康对照 HD**）！
   - `GSE58831` 真正新增的样本仅 **43 例**（`MDS184`–`MDS226`），`GSE19429` 独有 **67 例**（全为 MDS）。
   - **结论**：若直接合并 `GSE19429`（200）+ `GSE58831`（176）= 376 例，会把全部 17 例健康对照与 116 例 MDS 严重双计数！**真实去重后的牛津组 CD34+ 芯片总规模为精确 243 例唯一供体（226 例 MDS + 17 例 HD）**。

2. **牛津组 Bulk RNA-seq `GSE114922` 的非 CD34+ 亚群剔除与跨细胞类型关联**：
   - `GSE114922` 共 131 例样本，其中 **90 例为骨髓 CD34+ 细胞（82 例 MDS + 8 例 HD）**，另外 **41 例为成熟髓系/红系/单核前体细胞**（13 例红系、16 例单核、12 例粒系前体），**必须从 CD34+ 跨平台对比中剔除**。
   - 在剔除的 41 例前体细胞中，共检出 **11 例 MDS 患者**（`OXF_MDS142, OXF_MDS152, OXF_MDS155, OXF_MDS163, OXF_MDS166, OXF_MDS168, OXF_MDS177, OXF_MDS178, OXF_MDS189, OXF_MDS191, OXF_MDS218`）与 `GSE19429`/`GSE58831` 芯片患者编号一致——它们属于**同一患者的不同细胞类型**（芯片为 CD34+，RNA-seq 为成熟前体），不可误当作同细胞类型配对样本。
   - `GSE114922` 的 90 例 CD34+ 样本使用测序文库号（`A112` 等），元数据未给出与 `MDS###` 的对应表；若需确认这 90 例中是否存在与 `GSE19429`/`GSE58831` 重叠的个体，需核对原论文附表或基于 SRA 原始测序位点做基因型比对。

3. **`GSE63569` 匿名顺序号防误配**：
   - `GSE63569`（12 例 MDS [8 例 *SF3B1*-mut + 4 例 *SF3B1*-WT] + 5 例 HD，均为骨髓 CD34+ Bulk RNA-seq）采用匿名顺序命名（`Healthy control sample 1..5`），脚本已自动将其标记为 `ANONYMOUS_SEQUENTIAL`，防止与 `GSE19429` 的 `Healthy control 1..5` 发生虚假配对。

4. **重大发现：`GSE136816` 并非 scRNA-seq，而是分选 HSPC 精细亚群 Bulk RNA-seq（含丰富同供体多亚群配对）**：
   - 实际拉取证实，`GSE136816` 展开后的全部 3 个子系列（`GSE136812` 12 例 LMPP、`GSE136815` 9 例 LT-HSC、`GSE178840` 51 例 CMP/GMP，共 72 例）**均为 FACS 分选极低起始量 Bulk RNA-seq（NuGEN Ovation 建库），不含单细胞 scRNA-seq**！（同一篇 *Nature Medicine* 2022 论文 `PMID 35241842` 的单细胞 scRNA-seq 独立存放于 `GSE137429`，未在 GEO 中挂靠为 `GSE136816` 的 SubSeries）。
   - 但在 `GSE136816` 内部，我们通过解析隐藏在 `!Sample_description` 中的真实实验号（`MLP86`、`Sample_12` 等），成功识别出 **40 位唯一供体**，其中 **25 位供体拥有 ≥2 个 HSPC 亚群的同人配对 Bulk RNA-seq**（含 **8 位健康对照的 CMP+GMP 全配对**、**6 位 MDS 患者的 3 亚群配对** [LT-HSC/LMPP + CMP + GMP] 及 1 例基线-复发纵向 LMPP 配对 `MDA_MDS_141`）。
   - **元数据冲突预警**：在 `GSE178840` 中发现 **4 位患者**（`MDA_MDS_66, MDA_MDS_75, MDA_MDS_90, MDA_MDS_92`）的 CMP 与 GMP 样本分别被提交者标成了相反的 `BC`（CMP-pattern）与 `BG`（GMP-pattern）标签（但年龄和性别完全一致），且性别被误填在 `genotype` 字段，建模分析前需以论文附表核准其架构分型。

## 3. 牛津组去重后可用于跨平台对比的精确 CD34+ 样本清单汇总

对应文件：`results/geo_audit/clean_oxford_cd34_comparison_manifest.csv`

| 平台模态 | 代表 GSE | 去重来源状态 | 疾病分组 | 唯一 CD34+ 样本数 |
| :--- | :--- | :--- | :--- | ---: |
| Bulk RNA-seq | `GSE114922` | `UNIQUE_IN_GSE114922` | HD | 8 |
| Bulk RNA-seq | `GSE114922` | `UNIQUE_IN_GSE114922` | MDS | 82 |
| Bulk RNA-seq | `GSE63569` | `UNIQUE_IN_GSE63569` | HD | 5 |
| Bulk RNA-seq | `GSE63569` | `UNIQUE_IN_GSE63569` | MDS | 12 |
| Microarray | `GSE19429` | `UNIQUE_TO_GSE19429` | MDS | 67 |
| Microarray | `GSE58831` | `MERGED_GSE58831_AND_GSE19429` | HD | 17 |
| Microarray | `GSE58831` | `MERGED_GSE58831_AND_GSE19429` | MDS | 116 |
| Microarray | `GSE58831` | `UNIQUE_TO_GSE58831` | MDS | 43 |

- **Bulk Microarray（GPL570 去重合并）**：**243 例**（**226 例 MDS + 17 例 HD**）
- **Bulk RNA-seq（`GSE114922` CD34+ + `GSE63569`）**：**107 例**（**94 例 MDS + 13 例 HD**；其中 `GSE114922` 主队列 82 MDS + 8 HD，`GSE63569` 独立队列 12 MDS + 5 HD）
- **`GSE114922` CD34+（90 例）剪接因子突变精确分层**：MDS (Splicing-WT): **40**；MDS (SF3B1-mut): **28**；HD (Healthy): **8**；MDS (SRSF2-mut): **8**；MDS (U2AF1-mut): **6**

## 4. `GSE136816` 同供体多亚群配对清单（≥2 个亚群或纵向复发配对供体）

完整 40 位唯一供体矩阵见：`results/geo_audit/clean_gse136816_donor_compartment_matrix.csv`

| 供体 ID | 疾病 | 亚型/标签冲突 | 年龄/性别 | LT-HSC (`GSE136815`) | LMPP (`GSE136812`) | CMP (`GSE178840`) | GMP (`GSE178840`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `MDA_HD_110` | HD | Healthy_Donor | 19/Female | - | - | GSM5398987(GSE178840:Healthy_Donor) | GSM5399018(GSE178840:Healthy_Donor) |
| `MDA_HD_111` | HD | Healthy_Donor | 54/Female | - | - | GSM5398988(GSE178840:Healthy_Donor) | GSM5399019(GSE178840:Healthy_Donor) |
| `MDA_HD_17` | HD | Healthy_Donor | 37/Male | - | - | GSM5398989(GSE178840:Healthy_Donor) | GSM5399012(GSE178840:Healthy_Donor) |
| `MDA_HD_18` | HD | Healthy_Donor | 61/Male | - | - | GSM5398990(GSE178840:Healthy_Donor) | GSM5399013(GSE178840:Healthy_Donor) |
| `MDA_HD_19` | HD | Healthy_Donor | 31/Female | - | - | GSM5398991(GSE178840:Healthy_Donor) | GSM5399014(GSE178840:Healthy_Donor) |
| `MDA_HD_20` | HD | Healthy_Donor | 25/Male | - | - | GSM5398992(GSE178840:Healthy_Donor) | GSM5399015(GSE178840:Healthy_Donor) |
| `MDA_HD_21` | HD | Healthy_Donor | 27/Female | - | - | GSM5398993(GSE178840:Healthy_Donor) | GSM5399016(GSE178840:Healthy_Donor) |
| `MDA_HD_23` | HD | Healthy_Donor | 30/Male | - | - | GSM5398994(GSE178840:Healthy_Donor) | GSM5399017(GSE178840:Healthy_Donor) |
| `MDA_MDS_104` | MDS | Baseline_CMP_pattern | 70/Male | - | - | GSM5398969(GSE178840:Baseline_CMP_pattern) | GSM5399001(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_12` | MDS | Baseline_CMP_pattern | 68;69/Male | GSM4058603(GSE136815:Baseline_CMP_pattern) | - | GSM5398970(GSE178840:Baseline_CMP_pattern) | GSM5398995(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_120` | MDS | Baseline_GMP_pattern | 61/Male | - | GSM4058466(GSE136812:Baseline_GMP_pattern) | GSM5398981(GSE178840:Baseline_GMP_pattern) | GSM5399008(GSE178840:Baseline_GMP_pattern) |
| `MDA_MDS_127` | MDS | Baseline_GMP_pattern | 70;71/Female | - | GSM4058467(GSE136812:Baseline_GMP_pattern) | - | GSM5399009(GSE178840:Baseline_GMP_pattern) |
| `MDA_MDS_141` | MDS | Baseline_GMP_pattern; Relapsed_GMP_pattern | 76;77/Male | - | GSM4058468(GSE136812:Baseline_GMP_pattern); GSM4058473(GSE136812:Relapsed_GMP_pattern) | - | - |
| `MDA_MDS_32` | MDS | Baseline_CMP_pattern | 59;60/Female | GSM4058604(GSE136815:Baseline_CMP_pattern) | - | GSM5398971(GSE178840:Baseline_CMP_pattern) | GSM5398996(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_39` | MDS | Baseline_CMP_pattern | 71/Male | - | - | GSM5398972(GSE178840:Baseline_CMP_pattern) | GSM5398999(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_48` | MDS | Baseline_CMP_pattern | 73;74/Male | GSM4058605(GSE136815:Baseline_CMP_pattern) | - | GSM5398973(GSE178840:Baseline_CMP_pattern) | GSM5398997(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_64` | MDS | Baseline_CMP_pattern | 61/Male | - | - | GSM5398975(GSE178840:Baseline_CMP_pattern) | GSM5398998(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_66` | MDS | ⚠️ 冲突 | 59/Female | - | - | GSM5398976(GSE178840:Baseline_CMP_pattern) | GSM5399006(GSE178840:Baseline_GMP_pattern) |
| `MDA_MDS_71` | MDS | Baseline_CMP_pattern | 54/Male | GSM4058606(GSE136815:Baseline_CMP_pattern) | - | - | GSM5399000(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_72` | MDS | Baseline_CMP_pattern | 74/Male | GSM4058607(GSE136815:Baseline_CMP_pattern) | - | GSM5398978(GSE178840:Baseline_CMP_pattern) | GSM5399002(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_75` | MDS | ⚠️ 冲突 | 85;87/Male | - | GSM4058471(GSE136812:Relapsed_GMP_pattern) | GSM5398979(GSE178840:Baseline_CMP_pattern) | GSM5399010(GSE178840:Baseline_GMP_pattern) |
| `MDA_MDS_86` | MDS | Baseline_GMP_pattern | 50/Female | - | GSM4058464(GSE136812:Baseline_GMP_pattern) | GSM5398983(GSE178840:Baseline_GMP_pattern) | - |
| `MDA_MDS_87` | MDS | Baseline_GMP_pattern | 67;68/Male | - | GSM4058465(GSE136812:Baseline_GMP_pattern) | - | GSM5399007(GSE178840:Baseline_GMP_pattern) |
| `MDA_MDS_90` | MDS | ⚠️ 冲突 | 80/Male | - | - | GSM5398984(GSE178840:Baseline_GMP_pattern) | GSM5399003(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_92` | MDS | ⚠️ 冲突 | 76/Male | - | - | GSM5398985(GSE178840:Baseline_GMP_pattern) | GSM5399004(GSE178840:Baseline_CMP_pattern) |
| `MDA_MDS_95` | MDS | Baseline_GMP_pattern | 77/Male | - | - | GSM5398986(GSE178840:Baseline_GMP_pattern) | GSM5399011(GSE178840:Baseline_GMP_pattern) |

## 5. 输出文件索引

- `results/geo_audit/clean_oxford_cd34_comparison_manifest.csv`：牛津组去重后精确 **350 例 CD34+ 跨平台对比主清单**（243 例芯片 + 107 例 Bulk RNA-seq）
- `results/geo_audit/excluded_oxford_non_cd34_precursors.csv`：从 `GSE114922` 严格剥离的 **41 例非 CD34+ 成熟前体样本**
- `results/geo_audit/overlap_level2_reanalysis_links.csv`：`GSE58831` 对 `GSE19429` 的 **133 例官方 `Reanalysis of` 重复样本逐一对照表**
- `results/geo_audit/overlap_level3_patient_relationships.csv`：全部跨系列供体关系明细表（含 11 例跨平台不同细胞类型 MDS 患者明细）
- `results/geo_audit/clean_gse136816_donor_compartment_matrix.csv`：`GSE136816` 全部 40 位供体 × 4 类分选 HSPC 亚群（LT-HSC / LMPP / CMP / GMP）配对矩阵
- `results/geo_audit/per_gse/*.csv`：每个系列原始全字段解析明细表
