#!/usr/bin/env python3
"""
GEO 元数据审计、跨系列去重与跨平台/跨亚群配对识别脚本 (v3)
============================================================
支持第一阶段（纯化静息外周血免疫细胞队列）与第二阶段（AML/MDS CD34+ Bulk & scRNA-seq 队列）的统一审计。

核心功能：
  1. 拉取指定 GSE（自动展开 SuperSeries 的全部叶 SubSeries，并跳过 SuperSeries 本身的冗余 GSM 重复下载）并本地缓存。
  2. 完整解析平台、测序/芯片/单细胞模态、疾病分组、细胞亚群（外周血 CD14+ 单核/Naive T/CD4+ T/CD8+ T/B/NK/PBMC，
     以及骨髓 CD34+/Lin-CD34+/LT-HSC/LMPP/CMP/GMP/BMMNC/前体细胞）、突变状态、BioSample/SRA、`Reanalysis of` 与全部补充文件。
  3. 多级去重与配对审计：
     - Level 1：跨叶系列精确 GSM 复用（Exact GSM Overlap）
     - Level 2：NCBI 官方 `Reanalysis of: GSM...` 重分析指针（如 GSE58831 -> GSE19429）
     - Level 3：供体/患者级跨系列匹配（拦截匿名顺序号误配，精准区分同细胞类型跨平台配对、不同细胞类型同患者、同平台多亚群配对）
     - Level 4：自动按纳入队列输出专用清洗清单（牛津组 CD34+ 清单、GSE136816/GSE137429 配对矩阵、通用全队列清洗清单）。

依赖：仅使用 Python 3 标准库。

用法示例：
  # 阶段二扩展审计（单细胞 + 第一阶段免疫队列，自动联网缓存）
  python scripts/geo_metadata_audit.py --gses GSE137429 GSE284647 GSE116256 GSE56035 GSE137143 GSE107011 --fetch-only

  # 离线审计并输出到指定目录（可联合已缓存的 GSE136816 交叉核对 GSE137429 配对供体）
  python scripts/geo_metadata_audit.py --gses GSE136816 GSE137429 GSE284647 GSE116256 GSE56035 GSE137143 GSE107011 --analyze-only --out-dir results/geo_audit_extended
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

GEO_ACC_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
USER_AGENT = "GEO-Metadata-Auditor/3.0 (Academic Research; Python urllib)"

DEFAULT_GSES = ["GSE19429", "GSE58831", "GSE114922", "GSE63569", "GSE136816"]


# ---------------------------------------------------------------------------
# 1. 网络拉取与本地缓存
# ---------------------------------------------------------------------------
def fetch_text(url: str, retries: int = 3, timeout: int = 120) -> str:
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed to fetch {url} after {retries} attempts: {last_err}")


def fetch_soft_file(acc: str, targ: str, view: str, out_path: Path, force: bool = False) -> Path:
    if out_path.exists() and out_path.stat().st_size > 100 and not force:
        return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    params = urllib.parse.urlencode({"acc": acc, "targ": targ, "form": "text", "view": view})
    url = f"{GEO_ACC_URL}?{params}"
    text = fetch_text(url)
    if "^SERIES" not in text and "^SAMPLE" not in text:
        raise RuntimeError(f"Unexpected GEO response for {acc} ({targ}/{view}): {text[:250]!r}")
    out_path.write_text(text, encoding="utf-8")
    time.sleep(0.45)
    return out_path


def parse_soft_blocks(text: str) -> List[Tuple[str, str, Dict[str, List[str]]]]:
    blocks: List[Tuple[str, str, Dict[str, List[str]]]] = []
    cur_type: Optional[str] = None
    cur_id: Optional[str] = None
    cur_fields: Dict[str, List[str]] = defaultdict(list)

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("^"):
            if cur_type is not None and cur_id is not None:
                blocks.append((cur_type, cur_id, dict(cur_fields)))
            m = re.match(r"^\^([A-Z_]+)\s*=\s*(.+)$", line)
            if m:
                cur_type, cur_id = m.group(1).strip(), m.group(2).strip()
                cur_fields = defaultdict(list)
            else:
                cur_type, cur_id = None, None
                cur_fields = defaultdict(list)
        elif line.startswith("!") and cur_type is not None and "=" in line:
            k, v = line[1:].split("=", 1)
            cur_fields[k.strip()].append(v.strip())
    if cur_type is not None and cur_id is not None:
        blocks.append((cur_type, cur_id, dict(cur_fields)))
    return blocks


def extract_series_info(gse: str, s_fields: Dict[str, List[str]]) -> Dict[str, object]:
    relations = s_fields.get("Series_relation", [])
    subseries: List[str] = []
    superseries: List[str] = []
    for rel in relations:
        m_sub = re.search(r"SuperSeries of:\s*(GSE\d+)", rel, re.IGNORECASE)
        if m_sub:
            subseries.append(m_sub.group(1).upper())
        m_sup = re.search(r"SubSeries of:\s*(GSE\d+)", rel, re.IGNORECASE)
        if m_sup:
            superseries.append(m_sup.group(1).upper())
    return {
        "gse": gse,
        "title": " | ".join(s_fields.get("Series_title", [])),
        "type": " | ".join(s_fields.get("Series_type", [])),
        "pubmed_id": "; ".join(s_fields.get("Series_pubmed_id", [])),
        "submission_date": " | ".join(s_fields.get("Series_submission_date", [])),
        "last_update_date": " | ".join(s_fields.get("Series_last_update_date", [])),
        "platform_ids": s_fields.get("Series_platform_id", []),
        "sample_count_declared": len(s_fields.get("Series_sample_id", [])),
        "subseries": subseries,
        "superseries": superseries,
        "series_supplementary_files": s_fields.get("Series_supplementary_file", []),
        "summary": " ".join(s_fields.get("Series_summary", [])),
        "overall_design": " ".join(s_fields.get("Series_overall_design", [])),
    }


def discover_and_fetch_gses(
    seed_gses: Sequence[str],
    cache_dir: Path,
    force: bool = False,
) -> Dict[str, Dict[str, object]]:
    queue = [g.strip().upper() for g in seed_gses]
    visited: Set[str] = set()
    series_meta: Dict[str, Dict[str, object]] = {}

    while queue:
        gse = queue.pop(0)
        if gse in visited:
            continue
        visited.add(gse)

        self_path = cache_dir / f"{gse}_self.soft.txt"
        print(f"[FETCH] Series metadata: {gse} -> {self_path.name}", flush=True)
        fetch_soft_file(gse, targ="self", view="full", out_path=self_path, force=force)

        blocks = parse_soft_blocks(self_path.read_text(encoding="utf-8"))
        s_fields = blocks[0][2] if blocks else {}
        info = extract_series_info(gse, s_fields)
        subseries = info["subseries"]  # type: ignore[assignment]
        if subseries:
            print(f"  [SUPER] {gse} expands to SubSeries: {', '.join(subseries)} (skipping redundant parent GSM fetch)", flush=True)
            for sub in subseries:
                if sub not in visited:
                    queue.append(sub)
        else:
            gsm_path = cache_dir / f"{gse}_gsm.soft.txt"
            print(f"[FETCH] Sample metadata: {gse} (declared={info['sample_count_declared']}) -> {gsm_path.name}", flush=True)
            fetch_soft_file(gse, targ="gsm", view="quick", out_path=gsm_path, force=force)
        series_meta[gse] = info

    return series_meta


def load_cached_series(seed_gses: Sequence[str], cache_dir: Path) -> Dict[str, Dict[str, object]]:
    queue = [g.strip().upper() for g in seed_gses]
    visited: Set[str] = set()
    series_meta: Dict[str, Dict[str, object]] = {}

    while queue:
        gse = queue.pop(0)
        if gse in visited:
            continue
        self_path = cache_dir / f"{gse}_self.soft.txt"
        if not self_path.exists():
            raise FileNotFoundError(
                f"Cached file not found: {self_path}. Please run with --fetch-only first."
            )
        visited.add(gse)
        blocks = parse_soft_blocks(self_path.read_text(encoding="utf-8"))
        s_fields = blocks[0][2] if blocks else {}
        info = extract_series_info(gse, s_fields)
        for sub in info["subseries"]:  # type: ignore[union-attr]
            if sub not in visited and (cache_dir / f"{sub}_self.soft.txt").exists():
                queue.append(sub)
        series_meta[gse] = info

    return series_meta


# ---------------------------------------------------------------------------
# 2. 样本元数据语义解析与标准化
# ---------------------------------------------------------------------------
def parse_characteristics(char_list: Sequence[str]) -> Dict[str, str]:
    parsed: Dict[str, str] = {}
    unnamed_idx = 1
    for item in char_list:
        if ":" in item:
            k, v = item.split(":", 1)
            key = re.sub(r"\s+", "_", k.strip().lower())
            val = v.strip()
            if key in parsed and val not in parsed[key]:
                parsed[key] = f"{parsed[key]}; {val}"
            else:
                parsed[key] = val
        else:
            parsed[f"note_{unnamed_idx}"] = item.strip()
            unnamed_idx += 1
    return parsed


def collect_all_supplementary_files(fields: Dict[str, List[str]]) -> List[str]:
    files: List[str] = []
    for k, vals in sorted(fields.items()):
        if k == "Sample_supplementary_file" or k.startswith("Sample_supplementary_file_"):
            for v in vals:
                if v and v.upper() != "NONE":
                    files.append(v)
    return files


def extract_relations(rels: Sequence[str]) -> Tuple[str, str, str]:
    biosamples: List[str] = []
    sras: List[str] = []
    reanalysis_of: List[str] = []
    for r in rels:
        m_bs = re.search(r"(SAMN\d+|SAMEA\d+|SAMD\d+)", r)
        if m_bs:
            biosamples.append(m_bs.group(1))
        m_sra = re.search(r"(SRX\d+|ERX\d+|DRX\d+)", r)
        if m_sra:
            sras.append(m_sra.group(1))
        m_re = re.search(r"Reanalysis of:\s*(GSM\d+)", r, re.IGNORECASE)
        if m_re:
            reanalysis_of.append(m_re.group(1).upper())
    return (
        ";".join(sorted(set(biosamples))),
        ";".join(sorted(set(sras))),
        ";".join(sorted(set(reanalysis_of))),
    )


def classify_modality(series_type: str, sample_type: str, lib_strategy: str, combined_text: str) -> str:
    txt = f"{series_type} {sample_type} {lib_strategy} {combined_text}".lower()
    # 排除 NuGEN Ovation Single Cell 低起始量 Bulk 建库试剂盒干扰词
    txt_clean = txt.replace("ovation single cell rna-seq", "ovation low-input rna-seq")
    if any(
        k in txt_clean
        for k in [
            "10x genomics",
            "10x chromium",
            "chromium single cell",
            "chromium next gem",
            "scrna-seq",
            "scrna",
            "seq-well",
            "smart-seq2",
            "drop-seq",
            "barcodes.tsv",
            "filtered_feature_bc_matrix",
            "cell ranger",
            "cellranger",
            "single-cell rna",
            "single cell rna-seq",
            "single-cell transcriptome",
            "single cell gene expression",
            ".dem.txt",
            "cite-seq",
            "got-seq",
        ]
    ):
        if "atac" in txt_clean and "rna" not in txt_clean:
            return "scATAC-seq"
        return "scRNA-seq"
    if "atac-seq" in txt_clean or "atac" in lib_strategy.lower():
        return "ATAC-seq"
    if "wes" in lib_strategy.lower() or "wxs" in lib_strategy.lower() or "whole exome" in txt_clean:
        return "WES/DNA-seq"
    if "chip-seq" in txt_clean or "chip" in lib_strategy.lower():
        return "ChIP-seq"
    if "bisulfite" in txt_clean or "methylation" in txt_clean:
        return "Methylation"
    if "expression profiling by array" in series_type.lower() or (
        sample_type.lower() == "rna" and not lib_strategy and "high throughput sequencing" not in series_type.lower()
    ):
        return "Microarray"
    if "rna-seq" in lib_strategy.lower() or "high throughput sequencing" in series_type.lower():
        return "Bulk RNA-seq"
    return "Other"


def classify_disease(
    gse: str,
    chars: Dict[str, str],
    title: str,
    source: str,
    desc: str,
    series_summary: str,
) -> Tuple[str, str]:
    diag_fields = [
        chars.get(k, "")
        for k in chars
        if any(w in k for w in ["disease", "diagnosis", "status", "condition", "group", "who", "fab", "subtype", "phenotype", "health", "clinical"])
    ]
    diag_text = " | ".join(diag_fields).strip()
    local_text = f"{diag_text} | {title} | {source} | {desc}".lower()

    # 明确健康对照（先排除含明确疾病词的诊断字段）
    has_disease_in_diag = bool(
        re.search(r"\b(mds|aml|raeb|rcmd|rars|cmml|del\(5q\)|multiple sclerosis|rrms|spms|ppms|cis|sle|ra|ibd|covid|leukemia)\b", diag_text.lower())
    )
    if not has_disease_in_diag and (
        any(
            k in local_text
            for k in [
                "healthy",
                "normal control",
                "normal donor",
                "control donor",
                "healthy control",
                "healthy donor",
                "normal bone marrow",
                "healthy volunteer",
                "healthy subject",
            ]
        )
        or re.search(r"\b(hd|hc|nbm|hbm|bm\d+)\b", f"{diag_text} {title} {source}".lower())
    ):
        # 防止把 GSE116256 中的 "BM1..BM5"（正常骨髓）误漏，但也要防 AML 样本里含 "BM"
        if not re.search(r"\b(aml|mds|cmml|rrms|ms\d+)\b", f"{diag_text} {title} {source}".lower()):
            return "HD", "Healthy_Donor"

    # GSE136816 体系专用状态解析
    if gse in {"GSE136812", "GSE136815", "GSE178840"}:
        src_u = source.upper()
        tit_u = title.upper()
        if "HD" in src_u:
            return "HD", "Healthy_Donor"
        if re.search(r"\bBC\b", src_u) or re.match(r"^BC\d+", tit_u):
            return "MDS", "Baseline_CMP_pattern"
        if re.search(r"\bBG\b", src_u) or re.match(r"^BG\d+", tit_u):
            return "MDS", "Baseline_GMP_pattern"
        if re.match(r"^RC\d+", tit_u) or ("relapsed" in local_text and gse == "GSE136815"):
            return "MDS", "Relapsed_CMP_pattern"
        if re.match(r"^RG\d+", tit_u) or ("relapsed" in local_text and gse == "GSE136812"):
            return "MDS", "Relapsed_GMP_pattern"

    # 多发性硬化（GSE137143 等免疫队列）
    if any(k in local_text for k in ["multiple sclerosis", "relapsing-remitting", "rrms", "spms", "ppms", "clinically isolated syndrome"]) or re.search(r"\bms\b", diag_text.lower()):
        return "MS", diag_text or "Multiple_Sclerosis"

    if any(k in local_text for k in ["secondary aml", "saml", "mds/aml", "aml-mrc"]):
        return "sAML/MDS-AML", chars.get("disease_subtype", chars.get("mds_subtype", ""))
    if re.search(r"\baml\b|acute myeloid leukemia", local_text) or re.search(r"\baml\d+", title.lower()):
        return "AML", chars.get("disease_subtype", chars.get("mutation", ""))
    if re.search(r"\b(mds|raeb|rcmd|rars|rcud|mds-eb|mds-ml|mds-rs|mds-sld|5q-|del\(5q\)|myelodysplastic)\b", local_text):
        sub = chars.get("disease_subtype", chars.get("mds_subtype", chars.get("group", "")))
        return "MDS", sub
    if re.search(r"\b(cmml|mpn|mds/mpn)\b", local_text):
        return "CMML/MDS-MPN", ""
    if any(k in local_text for k in ["cell line", "mutz", "oci-aml", "molm", "thp-1", "hl-60", "kasumi", "mv4-11"]):
        return "CellLine", ""

    # 兜底：若整个系列都是健康供体免疫图谱（如 ImmVar GSE56035 / Monaco GSE107011）
    sum_l = series_summary.lower()
    if any(k in sum_l for k in ["healthy individuals", "healthy subjects", "healthy donors", "healthy volunteers"]) and not any(
        k in sum_l for k in ["patients with", "leukemia", "myelodysplastic", "multiple sclerosis"]
    ):
        return "HD", "Healthy_Cohort"
    if "myelodysplastic" in sum_l and "aml" not in sum_l:
        return "MDS", "Inferred_from_Series"
    return "Unknown", ""


def classify_cell_type(chars: Dict[str, str], title: str, source: str, desc: str) -> str:
    cell_fields = [
        chars.get(k, "")
        for k in chars
        if any(w in k for w in ["cell", "population", "fraction", "subset", "sorted", "lineage", "tissue"])
    ]
    cell_txt = " | ".join(cell_fields).lower()
    full_txt = f"{cell_txt} | {title} | {source} | {desc}".lower()

    # 1) 骨髓造血干祖细分亚群
    if re.search(r"\blt-?hscs?\b", cell_txt) or "long-term hsc" in cell_txt:
        return "LT-HSC"
    if re.search(r"\blmpps?\b", cell_txt):
        return "LMPP"
    if re.search(r"\bcmps?\b|common myeloid progenitor", cell_txt):
        return "CMP"
    if re.search(r"\bgmps?\b|granulocyte[- ]macrophage progenitor", cell_txt):
        return "GMP"
    if re.search(r"\bmeps?\b|megakaryocyte[- ]erythroid progenitor", cell_txt):
        return "MEP"
    if re.search(r"\bmpps?\b|multipotent progenitor", cell_txt):
        return "MPP"
    if "lin-cd34+" in full_txt or "lin- cd34+" in full_txt or "lineage-negative cd34+" in full_txt or "lin−cd34+" in full_txt:
        return "Lin-CD34+"
    if "cd34+" in full_txt or "cd34 +" in full_txt or "cd34 positive" in full_txt or "cd34-positive" in full_txt or "cd34 enriched" in full_txt or "cd34-enriched" in full_txt:
        return "CD34+"
    if "cd34-" in full_txt or "cd34 negative" in full_txt:
        return "CD34-"

    # 2) 外周血精细纯化免疫细胞亚群（第一阶段重点）
    if any(k in full_txt for k in ["classical monocyte", "cd14++cd16-", "c_mono"]):
        return "CD14+_Classical_Monocyte"
    if any(k in full_txt for k in ["intermediate monocyte", "cd14++cd16+", "i_mono"]):
        return "Intermediate_Monocyte"
    if any(k in full_txt for k in ["non-classical monocyte", "non classical monocyte", "nc_mono", "cd14+cd16++"]):
        return "NonClassical_Monocyte"
    if any(k in full_txt for k in ["cd14+ monocyte", "cd14+cd16- monocyte", "cd14 monocyte", "monocytes", "monocyte", "monocytic"]) or re.search(r"\bcd14\+?\b", cell_txt):
        if "bone marrow" in full_txt:
            return "Monocytic_Precursor/CD14+"
        return "CD14+_Monocyte"
    if any(k in full_txt for k in ["naive cd4", "naïve cd4", "cd4 naive", "cd4_naive", "naive t-helper", "t_cd4_naive"]):
        return "Naive_CD4+_T"
    if any(k in full_txt for k in ["naive cd8", "naïve cd8", "cd8 naive", "cd8_naive", "t_cd8_naive"]):
        return "Naive_CD8+_T"
    if any(k in full_txt for k in ["treg", "regulatory t", "t_reg"]):
        return "Treg"
    if any(k in full_txt for k in ["cd4+ t", "cd4 t", "cd4+cd62l+", "t helper", "th1", "th2", "th17", "tfh"]) or re.search(r"\bcd4\+?\b", cell_txt):
        return "CD4+_T"
    if any(k in full_txt for k in ["cd8+ t", "cd8 t", "cytotoxic t"]) or re.search(r"\bcd8\+?\b", cell_txt):
        return "CD8+_T"
    if any(k in full_txt for k in ["naive b", "naïve b", "b_naive"]):
        return "Naive_B_cell"
    if any(k in full_txt for k in ["b cell", "b-cell", "cd19+", "plasmablast", "memory b"]):
        return "B_cell"
    if any(k in full_txt for k in ["nk cell", "natural killer", "cd56+"]):
        return "NK_cell"
    if any(k in full_txt for k in ["dendritic", "pdc", "mdc"]):
        return "Dendritic_cell"
    if any(k in full_txt for k in ["neutrophil", "basophil", "eosinophil", "granulocyt"]):
        return "Granulocyte/Neutrophil"
    if any(k in full_txt for k in ["erythroid", "erythroblast", "glycophorin", "cd71+", "cd235"]):
        return "Erythroid_Precursor"
    if any(k in full_txt for k in ["pbmc", "peripheral blood mononuclear"]):
        return "PBMC"
    if any(k in full_txt for k in ["bmmnc", "bone marrow mononuclear", "bone marrow aspirate", "whole bone marrow", "bone marrow"]):
        return "BMMNC/Whole_BM"
    return "Other/Check"


def extract_mutations(chars: Dict[str, str], title: str, desc: str) -> str:
    muts: List[str] = []
    for k, v in chars.items():
        if k == "genotype" and v.lower() in {"male", "female"}:
            continue
        if any(
            w in k
            for w in ["mut", "geno", "splic", "karyo", "cyto", "genome", "sf3b1", "srsf2", "u2af1", "zrsr2", "tp53", "tet2", "asxl1", "npm1", "flt3", "dnmt3a"]
        ):
            if v and v.lower() not in {"na", "n/a", "unknown"}:
                muts.append(f"{k}={v}")
    if muts:
        return "; ".join(muts)
    txt = f"{title} {desc}"
    found = [
        gene
        for gene in ["SF3B1", "SRSF2", "U2AF1", "ZRSR2", "TET2", "ASXL1", "DNMT3A", "TP53", "RUNX1", "IDH1", "IDH2", "NPM1", "FLT3", "del(5q)", "5q-"]
        if re.search(re.escape(gene), txt, re.IGNORECASE)
    ]
    return "; ".join(found)


def extract_age_sex(chars: Dict[str, str]) -> Tuple[str, str]:
    age = chars.get("age", "")
    sex = chars.get("gender", chars.get("sex", ""))
    if not sex and chars.get("genotype", "").lower() in {"male", "female"}:
        sex = chars["genotype"]
    return age, sex


def extract_patient_id_smart(
    gse: str,
    title: str,
    source: str,
    chars: Dict[str, str],
    desc_list: Sequence[str],
    disease_group: str,
) -> Tuple[str, str, str]:
    desc_first = desc_list[0].strip() if desc_list else ""

    if gse == "GSE19429":
        m_mds = re.match(r"^MDS patient\s+(\d+)$", title.strip(), re.IGNORECASE)
        if m_mds:
            return title.strip(), f"OXF_MDS{int(m_mds.group(1)):03d}", "EXPLICIT_STUDY_ID"
        m_hc = re.match(r"^Healthy control\s+(\d+)$", title.strip(), re.IGNORECASE)
        if m_hc:
            return title.strip(), f"OXF_HD{int(m_hc.group(1)):02d}", "EXPLICIT_STUDY_ID"

    if gse == "GSE58831":
        m_mds = re.match(r"^MDS0*(\d+)$", title.strip(), re.IGNORECASE)
        if m_mds:
            return title.strip(), f"OXF_MDS{int(m_mds.group(1)):03d}", "EXPLICIT_STUDY_ID"
        m_nbm = re.match(r"^NBM0*(\d+)$", title.strip(), re.IGNORECASE)
        if m_nbm:
            return title.strip(), f"OXF_HD{int(m_nbm.group(1)):02d}", "EXPLICIT_STUDY_ID"

    if gse == "GSE114922":
        pid = chars.get("patient_id", "").strip()
        if pid:
            m_mds = re.match(r"^MDS0*(\d+)$", pid, re.IGNORECASE)
            if m_mds:
                return pid, f"OXF_MDS{int(m_mds.group(1)):03d}", "EXPLICIT_STUDY_ID"
            m_hbm = re.match(r"^HBM0*(\d+)$", pid, re.IGNORECASE)
            if m_hbm:
                return pid, f"OXF_HBM{int(m_hbm.group(1)):03d}", "EXPLICIT_STUDY_ID"
            return pid, f"OXF_SEQ_{pid.upper()}", "EXPLICIT_STUDY_ID"

    if gse == "GSE63569":
        return title.strip(), f"GSE63569_{re.sub(r'[^A-Za-z0-9]+', '_', title.strip()).upper()}", "ANONYMOUS_SEQUENTIAL"

    if gse in {"GSE136812", "GSE136815", "GSE178840"}:
        if gse == "GSE136812":
            m = re.match(r"^MLP(\d+)(?:-(\d+))?$", desc_first, re.IGNORECASE)
            if m:
                return desc_first, f"MDA_MDS_{m.group(1)}", "EXPLICIT_STUDY_ID"
        elif gse == "GSE136815":
            m = re.match(r"^Sample_(\d+)(?:--?(\d+))?$", desc_first, re.IGNORECASE)
            if m:
                return desc_first, f"MDA_MDS_{m.group(1)}", "EXPLICIT_STUDY_ID"
        elif gse == "GSE178840":
            m = re.match(r"^Sample_(?:CMP|GMP)(\d+)(?:-(\d+))?$", title.strip(), re.IGNORECASE)
            if m:
                prefix = "MDA_HD" if disease_group == "HD" else "MDA_MDS"
                return title.strip(), f"{prefix}_{m.group(1)}", "EXPLICIT_STUDY_ID"

    # MD Anderson GSE137429 scRNA-seq：检查是否带相同数字供体编号以便与 GSE136816 交叉匹配
    if gse == "GSE137429":
        for text_src in [title, desc_first, chars.get("patient", ""), chars.get("donor", "")]:
            m_hd = re.search(r"\b(?:HD|Healthy)[-_ ]?0*(\d+)\b", text_src, re.IGNORECASE)
            if m_hd and disease_group == "HD":
                return text_src.strip(), f"MDA_HD_{int(m_hd.group(1))}", "EXPLICIT_STUDY_ID"
            m_mds = re.search(r"\b(?:MDS|PT|Sample|P|BC|BG|CMP|GMP)[-_ ]?0*(\d+)\b", text_src, re.IGNORECASE)
            if m_mds and disease_group != "HD":
                return text_src.strip(), f"MDA_MDS_{int(m_mds.group(1))}", "EXPLICIT_STUDY_ID"

    # 通用明确供体字段
    for k, v in chars.items():
        if any(w in k for w in ["patient", "donor", "subject", "individual", "case", "sample_id", "mds_id", "pt_id"]):
            if v and v.lower() not in {"na", "n/a", "unknown", "none"}:
                norm = re.sub(r"[^A-Z0-9]+", "_", v.strip().upper()).strip("_")
                return v.strip(), f"{gse}__{norm}", "EXPLICIT_STUDY_ID"

    if re.match(r"^(healthy|normal|control|sample|patient|case)\s*(control|donor|sample|patient)?\s*\d+$", title.strip(), re.IGNORECASE):
        safe = f"{gse}_{re.sub(r'[^A-Za-z0-9]+', '_', title.strip()).upper()}"
        return title.strip(), safe, "ANONYMOUS_SEQUENTIAL"

    norm = re.sub(r"[^A-Z0-9]+", "_", title.strip().upper()).strip("_")
    return title.strip(), f"{gse}__{norm}", "INFERRED_LAB_ID"


def parse_gse_samples(
    gse: str,
    s_info: Dict[str, object],
    cache_dir: Path,
) -> List[Dict[str, str]]:
    gsm_path = cache_dir / f"{gse}_gsm.soft.txt"
    if not gsm_path.exists():
        return []
    blocks = parse_soft_blocks(gsm_path.read_text(encoding="utf-8"))
    rows: List[Dict[str, str]] = []

    series_type = str(s_info.get("type", ""))
    series_summary = str(s_info.get("summary", ""))
    series_design = str(s_info.get("overall_design", ""))
    superseries = ";".join(s_info.get("superseries", []))  # type: ignore[arg-type]

    for ent_type, ent_id, fields in blocks:
        if ent_type != "SAMPLE":
            continue
        gsm = (fields.get("Sample_geo_accession", [ent_id]) or [ent_id])[0]
        title = " | ".join(fields.get("Sample_title", []))
        source = " | ".join(fields.get("Sample_source_name_ch1", []))
        sample_type = " | ".join(fields.get("Sample_type", []))
        platform_id = " | ".join(fields.get("Sample_platform_id", []))
        lib_strategy = " | ".join(fields.get("Sample_library_strategy", []))
        instrument = " | ".join(fields.get("Sample_instrument_model", []))
        desc_list = fields.get("Sample_description", [])
        desc = " | ".join(desc_list)
        chars = parse_characteristics(fields.get("Sample_characteristics_ch1", []))
        supp_files = collect_all_supplementary_files(fields)
        rels = fields.get("Sample_relation", [])
        biosample, sra, reanalysis_of = extract_relations(rels)

        supp_basenames = "; ".join(u.rstrip("/").split("/")[-1] for u in supp_files)
        combined_for_mod = (
            f"{title} {source} {desc} {supp_basenames} "
            f"{' '.join(fields.get('Sample_extract_protocol_ch1', []))} "
            f"{' '.join(fields.get('Sample_data_processing', []))} "
            f"{series_summary[:400]} {series_design[:400]}"
        )
        modality = classify_modality(series_type, sample_type, lib_strategy, combined_for_mod)
        disease, disease_subtype = classify_disease(gse, chars, title, source, desc, series_summary)
        cell_type = classify_cell_type(chars, title, source, desc)
        mutations = extract_mutations(chars, title, desc)
        age, sex = extract_age_sex(chars)
        raw_pid, canonical_pid, pid_reliability = extract_patient_id_smart(
            gse, title, source, chars, desc_list, disease
        )

        cel_core = ""
        for u in supp_files:
            fn = u.rstrip("/").split("/")[-1]
            if ".cel" in fn.lower():
                stripped = re.sub(r"^GSM\d+[_-]?", "", fn, flags=re.IGNORECASE)
                stripped = re.sub(r"\.gz$", "", stripped, flags=re.IGNORECASE)
                if stripped.lower() != ".cel" and len(stripped) > 4:
                    cel_core = stripped
                break

        has_processed_matrix = "YES" if (
            bool(supp_files) or bool(s_info.get("series_supplementary_files"))
        ) else "NO"

        rows.append(
            {
                "gse": gse,
                "superseries": superseries,
                "gsm": gsm,
                "platform_id": platform_id,
                "modality": modality,
                "library_strategy": lib_strategy,
                "instrument_model": instrument,
                "disease_group": disease,
                "disease_subtype": disease_subtype,
                "cell_population": cell_type,
                "age": age,
                "sex": sex,
                "mutations_or_cytogenetics": mutations,
                "raw_patient_id": raw_pid,
                "canonical_patient_id": canonical_pid,
                "id_reliability": pid_reliability,
                "reanalysis_of_gsm": reanalysis_of,
                "biosample": biosample,
                "sra": sra,
                "cel_core_filename": cel_core,
                "has_geo_data_file": has_processed_matrix,
                "title": title,
                "source_name": source,
                "description": desc,
                "supplementary_files": supp_basenames,
                "characteristics_json": json.dumps(chars, ensure_ascii=False),
            }
        )
    return rows


# ---------------------------------------------------------------------------
# 3. 通用审计、去重与专题清单输出
# ---------------------------------------------------------------------------
def write_csv(path: Path, rows: Sequence[Dict[str, object]], fieldnames: Optional[Sequence[str]] = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if fieldnames:
            with path.open("w", newline="", encoding="utf-8-sig") as f:
                csv.DictWriter(f, fieldnames=fieldnames).writeheader()
        return
    cols = list(fieldnames) if fieldnames else list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def run_audit(
    series_meta: Dict[str, Dict[str, object]],
    cache_dir: Path,
    out_dir: Path,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    per_gse_dir = out_dir / "per_gse"
    per_gse_dir.mkdir(parents=True, exist_ok=True)

    superseries_set = {g for g, info in series_meta.items() if info.get("subseries")}
    leaf_rows: List[Dict[str, str]] = []

    for gse, info in series_meta.items():
        if gse in superseries_set:
            continue
        rows = parse_gse_samples(gse, info, cache_dir)
        write_csv(per_gse_dir / f"{gse}_samples.csv", rows)
        leaf_rows.extend(rows)

    write_csv(out_dir / "all_leaf_series_samples.csv", leaf_rows)
    gsm_lookup: Dict[str, Dict[str, str]] = {r["gsm"]: r for r in leaf_rows}

    # Level 1: 跨叶系列精确 GSM 复用
    gsm_to_rows: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for r in leaf_rows:
        gsm_to_rows[r["gsm"]].append(r)

    exact_gsm_dups: List[Dict[str, str]] = []
    for gsm, rlist in sorted(gsm_to_rows.items()):
        gses = sorted({r["gse"] for r in rlist})
        if len(gses) > 1:
            exact_gsm_dups.append(
                {
                    "gsm": gsm,
                    "gses": ";".join(gses),
                    "modalities": ";".join(sorted({r["modality"] for r in rlist})),
                    "disease_group": rlist[0]["disease_group"],
                    "cell_population": rlist[0]["cell_population"],
                    "canonical_patient_id": rlist[0]["canonical_patient_id"],
                }
            )
    write_csv(
        out_dir / "overlap_level1_exact_gsm.csv",
        exact_gsm_dups,
        fieldnames=["gsm", "gses", "modalities", "disease_group", "cell_population", "canonical_patient_id"],
    )

    # Level 2: 官方 Reanalysis-of 重复链接
    reanalysis_links: List[Dict[str, str]] = []
    superseded_gsms: Dict[str, Dict[str, str]] = {}
    reanalysis_child_to_orig: Dict[str, str] = {}

    for r in leaf_rows:
        if r["reanalysis_of_gsm"]:
            for orig_gsm in r["reanalysis_of_gsm"].split(";"):
                orig = gsm_lookup.get(orig_gsm)
                reanalysis_child_to_orig[r["gsm"]] = orig_gsm
                if orig:
                    superseded_gsms[orig_gsm] = r
                reanalysis_links.append(
                    {
                        "reanalysis_gse": r["gse"],
                        "reanalysis_gsm": r["gsm"],
                        "reanalysis_title": r["title"],
                        "original_gse": orig["gse"] if orig else "EXTERNAL_GSE",
                        "original_gsm": orig_gsm,
                        "original_title": orig["title"] if orig else "",
                        "canonical_patient_id": r["canonical_patient_id"],
                        "disease_group": r["disease_group"],
                        "cell_population": r["cell_population"],
                        "platform_match": "YES" if (orig and orig["platform_id"] == r["platform_id"]) else "CHECK",
                    }
                )
    write_csv(
        out_dir / "overlap_level2_reanalysis_links.csv",
        reanalysis_links,
        fieldnames=[
            "reanalysis_gse",
            "reanalysis_gsm",
            "reanalysis_title",
            "original_gse",
            "original_gsm",
            "original_title",
            "canonical_patient_id",
            "disease_group",
            "cell_population",
            "platform_match",
        ],
    )

    # Level 3: 供体/患者级跨系列或同系列多样本匹配
    pid_to_rows: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for r in leaf_rows:
        if r["id_reliability"] != "ANONYMOUS_SEQUENTIAL":
            pid_to_rows[r["canonical_patient_id"]].append(r)

    patient_links: List[Dict[str, str]] = []
    for pid, rlist in sorted(pid_to_rows.items()):
        if len(rlist) <= 1:
            continue
        gses = sorted({r["gse"] for r in rlist})
        mods = sorted({r["modality"] for r in rlist})
        cells = sorted({r["cell_population"] for r in rlist})
        gsms = [r["gsm"] for r in rlist]

        is_only_reanalysis = (
            len(mods) == 1
            and len(cells) == 1
            and len(rlist) == 2
            and (
                reanalysis_child_to_orig.get(rlist[0]["gsm"]) == rlist[1]["gsm"]
                or reanalysis_child_to_orig.get(rlist[1]["gsm"]) == rlist[0]["gsm"]
            )
        )
        if is_only_reanalysis:
            rel_type = "DUPLICATE_REANALYSIS_SAME_ARRAY"
        elif len(mods) > 1 and len(cells) == 1:
            rel_type = "CROSS_PLATFORM_SAME_CELLTYPE_PAIR"
        elif len(mods) > 1 and len(cells) > 1:
            rel_type = "CROSS_PLATFORM_DIFF_CELLTYPE_SAME_PATIENT"
        elif len(mods) == 1 and len(cells) > 1:
            rel_type = "SAME_PLATFORM_MULTI_COMPARTMENT_PAIR"
        else:
            rel_type = "SAME_PLATFORM_LONGITUDINAL_OR_REPLICATE"

        patient_links.append(
            {
                "canonical_patient_id": pid,
                "relationship_type": rel_type,
                "n_records": str(len(rlist)),
                "gses": ";".join(gses),
                "modalities": ";".join(mods),
                "cell_populations": ";".join(cells),
                "disease_groups": ";".join(sorted({r["disease_group"] for r in rlist})),
                "disease_subtypes": ";".join(sorted({r["disease_subtype"] for r in rlist if r["disease_subtype"]})),
                "ages": ";".join(sorted({r["age"] for r in rlist if r["age"]})),
                "sexes": ";".join(sorted({r["sex"] for r in rlist if r["sex"]})),
                "gsms": ";".join(gsms),
                "details": " || ".join(f"{r['gse']}|{r['gsm']}|{r['cell_population']}|{r['title']}" for r in rlist),
            }
        )
    write_csv(
        out_dir / "overlap_level3_patient_relationships.csv",
        patient_links,
        fieldnames=[
            "canonical_patient_id",
            "relationship_type",
            "n_records",
            "gses",
            "modalities",
            "cell_populations",
            "disease_groups",
            "disease_subtypes",
            "ages",
            "sexes",
            "gsms",
            "details",
        ],
    )

    # 通用去重汇总表（去除精确重复 GSM 与已被 Reanalysis-of 替代的原 GSM）
    seen_gsm: Set[str] = set()
    clean_all_rows: List[Dict[str, str]] = []
    for r in leaf_rows:
        if r["gsm"] in seen_gsm:
            continue
        if r["gsm"] in superseded_gsms:
            continue
        seen_gsm.add(r["gsm"])
        clean_all_rows.append(r)

    write_csv(out_dir / "clean_all_deduplicated_samples.csv", clean_all_rows)

    # 若包含牛津组数据，输出专门的牛津组 CD34+ 清单
    present_gses = set(series_meta.keys())
    if present_gses & {"GSE19429", "GSE58831", "GSE114922", "GSE63569"}:
        oxford_cd34_clean: List[Dict[str, str]] = []
        oxford_excluded_non_cd34: List[Dict[str, str]] = []
        for r in leaf_rows:
            if r["gse"] not in {"GSE19429", "GSE58831", "GSE114922", "GSE63569"}:
                continue
            if r["cell_population"] != "CD34+":
                oxford_excluded_non_cd34.append(r)
                continue
            if r["gse"] == "GSE19429" and r["gsm"] in superseded_gsms:
                continue
            item = dict(r)
            if r["gse"] == "GSE58831" and r["reanalysis_of_gsm"] in gsm_lookup:
                orig = gsm_lookup[r["reanalysis_of_gsm"]]
                item["dedup_source_status"] = "MERGED_GSE58831_AND_GSE19429"
                item["paired_original_gsm"] = orig["gsm"]
                if not item["disease_subtype"] and orig["disease_subtype"]:
                    item["disease_subtype"] = orig["disease_subtype"]
                merged_mut = "; ".join(x for x in [item["mutations_or_cytogenetics"], orig["mutations_or_cytogenetics"]] if x)
                item["mutations_or_cytogenetics"] = merged_mut
            elif r["gse"] == "GSE58831":
                item["dedup_source_status"] = "UNIQUE_TO_GSE58831"
                item["paired_original_gsm"] = ""
            elif r["gse"] == "GSE19429":
                item["dedup_source_status"] = "UNIQUE_TO_GSE19429"
                item["paired_original_gsm"] = ""
            else:
                item["dedup_source_status"] = f"UNIQUE_IN_{r['gse']}"
                item["paired_original_gsm"] = ""
            oxford_cd34_clean.append(item)

        ox_cols = [
            "canonical_patient_id", "gse", "gsm", "paired_original_gsm", "dedup_source_status",
            "modality", "platform_id", "disease_group", "disease_subtype", "cell_population",
            "mutations_or_cytogenetics", "sex", "title", "biosample", "sra", "supplementary_files",
        ]
        write_csv(out_dir / "clean_oxford_cd34_comparison_manifest.csv", oxford_cd34_clean, fieldnames=ox_cols)
        write_csv(out_dir / "excluded_oxford_non_cd34_precursors.csv", oxford_excluded_non_cd34, fieldnames=ox_cols)

    # 若包含 MD Anderson 队列（GSE136816 或 GSE137429），输出供体多模态/多亚群配对矩阵
    if present_gses & {"GSE136812", "GSE136815", "GSE178840", "GSE137429"}:
        mda_rows = [r for r in leaf_rows if r["gse"] in {"GSE136812", "GSE136815", "GSE178840", "GSE137429"}]
        mda_by_donor: Dict[str, List[Dict[str, str]]] = defaultdict(list)
        for r in mda_rows:
            mda_by_donor[r["canonical_patient_id"]].append(r)
        mda_matrix_rows: List[Dict[str, str]] = []
        for pid, rlist in sorted(mda_by_donor.items()):
            comp_map: Dict[str, List[str]] = defaultdict(list)
            subtypes: Set[str] = set()
            ages: Set[str] = set()
            sexes: Set[str] = set()
            dis = rlist[0]["disease_group"]
            for r in rlist:
                tag = f"{r['gsm']}({r['gse']}:{r['disease_subtype'] or r['title']})"
                key = "scRNA_GSE137429" if r["gse"] == "GSE137429" else r["cell_population"]
                comp_map[key].append(tag)
                if r["disease_subtype"]:
                    subtypes.add(r["disease_subtype"])
                if r["age"]:
                    ages.add(r["age"])
                if r["sex"]:
                    sexes.add(r["sex"])
            subtype_conflict = "YES" if (
                any("CMP_pattern" in s for s in subtypes) and any("GMP_pattern" in s for s in subtypes)
            ) else "NO"
            mda_matrix_rows.append(
                {
                    "canonical_patient_id": pid,
                    "disease_group": dis,
                    "disease_subtypes_observed": "; ".join(sorted(subtypes)),
                    "pattern_label_conflict_flag": subtype_conflict,
                    "age": ";".join(sorted(ages)),
                    "sex": ";".join(sorted(sexes)),
                    "n_compartments_or_modalities": str(len(comp_map)),
                    "n_total_samples": str(len(rlist)),
                    "scRNA_GSE137429": "; ".join(comp_map.get("scRNA_GSE137429", [])),
                    "LT_HSC_GSE136815": "; ".join(comp_map.get("LT-HSC", [])),
                    "LMPP_GSE136812": "; ".join(comp_map.get("LMPP", [])),
                    "CMP_GSE178840": "; ".join(comp_map.get("CMP", [])),
                    "GMP_GSE178840": "; ".join(comp_map.get("GMP", [])),
                }
            )
        write_csv(out_dir / "clean_mda_donor_pairing_matrix.csv", mda_matrix_rows)

    write_general_markdown_report(
        out_dir / "GEO_元数据审计与去重报告.md",
        series_meta,
        superseries_set,
        leaf_rows,
        clean_all_rows,
        exact_gsm_dups,
        reanalysis_links,
        patient_links,
    )
    print(f"[DONE] v3 audit completed ({len(leaf_rows)} leaf GSMs -> {len(clean_all_rows)} deduplicated). Output: {out_dir}")


def write_general_markdown_report(
    report_path: Path,
    series_meta: Dict[str, Dict[str, object]],
    superseries_set: Set[str],
    leaf_rows: List[Dict[str, str]],
    clean_all_rows: List[Dict[str, str]],
    exact_gsm_dups: List[Dict[str, str]],
    reanalysis_links: List[Dict[str, str]],
    patient_links: List[Dict[str, str]],
) -> None:
    by_gse = defaultdict(list)
    for r in leaf_rows:
        by_gse[r["gse"]].append(r)

    lines: List[str] = []
    lines.append("# GEO 扩展队列元数据审计与样本清单报告\n")
    lines.append("## 1. 审计系列总览\n")
    lines.append("| GSE | 角色 | 校验模态 | 平台 | 声明样本数 | PubMed ID | 标题 |")
    lines.append("| :--- | :--- | :--- | :--- | ---: | :--- | :--- |")
    for gse, info in series_meta.items():
        role = f"SuperSeries (含 {', '.join(info['subseries'])})" if gse in superseries_set else (
            f"SubSeries (属 {', '.join(info['superseries'])})" if info.get("superseries") else "独立 Series"
        )
        plats = ", ".join(info.get("platform_ids", []))  # type: ignore[arg-type]
        mods = sorted({r["modality"] for r in by_gse.get(gse, [])})
        mod_str = ", ".join(mods) if mods else "见子系列"
        title = str(info.get("title", "")).replace("|", "/")
        lines.append(f"| `{gse}` | {role} | {mod_str} | `{plats}` | {info.get('sample_count_declared', 0)} | {info.get('pubmed_id', '')} | {title} |")
    lines.append("")

    lines.append("## 2. 去重与跨系列关系检测汇总\n")
    lines.append(f"- **叶系列原始 GSM 总数**：{len(leaf_rows)}")
    lines.append(f"- **跨叶系列精确 GSM 重复（Level 1）**：{len(exact_gsm_dups)}")
    lines.append(f"- **官方 `Reanalysis of` 隐性重上传重复（Level 2）**：{len(reanalysis_links)}")
    lines.append(f"- **去重后唯一可用 GSM 总数**：**{len(clean_all_rows)}**")
    rel_cnt = Counter(p["relationship_type"] for p in patient_links)
    if rel_cnt:
        lines.append("- **供体级多样本/配对关系分布（Level 3）**：" + "；".join(f"`{k}`: **{v}**" for k, v in rel_cnt.most_common()))
    lines.append("")

    lines.append("## 3. 各叶系列样本精细分层表（GSE × 模态 × 疾病 × 细胞亚群）\n")
    lines.append("| GSE | 模态 | 疾病分组 | 细胞亚群 | 去重后唯一样本数 | GEO 直接提供数据文件数 |")
    lines.append("| :--- | :--- | :--- | :--- | ---: | ---: |")
    grid = Counter((r["gse"], r["modality"], r["disease_group"], r["cell_population"]) for r in clean_all_rows)
    has_file_grid = Counter(
        (r["gse"], r["modality"], r["disease_group"], r["cell_population"])
        for r in clean_all_rows
        if r["has_geo_data_file"] == "YES"
    )
    for key, cnt in sorted(grid.items()):
        gse, mod, dis, cell = key
        lines.append(f"| `{gse}` | {mod} | {dis} | {cell} | {cnt} | {has_file_grid.get(key, 0)} |")
    lines.append("")

    lines.append("## 4. 各叶系列补充数据文件与样本标题示例\n")
    for gse, info in series_meta.items():
        if gse in superseries_set:
            continue
        rows = by_gse.get(gse, [])
        lines.append(f"### `{gse}`（{len(rows)} 例）")
        ser_supp = info.get("series_supplementary_files", [])
        if ser_supp:
            lines.append("- **Series 级补充文件**：" + "；".join(f"`{str(u).rstrip('/').split('/')[-1]}`" for u in ser_supp[:8]))  # type: ignore[index]
        sample_supp_ex = [r["supplementary_files"] for r in rows if r["supplementary_files"]][:3]
        if sample_supp_ex:
            lines.append("- **Sample 级补充文件示例**：" + "；".join(f"`{s[:90]}`" for s in sample_supp_ex))
        ex = [f"`{r['gsm']}`({r['title']} | {r['disease_group']} | {r['cell_population']})" for r in rows[:5]]
        lines.append("- **样本示例**：" + "；".join(ex))
        lines.append("")

    report_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="GEO 元数据审计、跨系列去重与跨平台/跨亚群配对分析工具 (v3)")
    parser.add_argument("--gses", nargs="+", default=DEFAULT_GSES, help="需要审计的 GEO Series 列表")
    parser.add_argument("--cache-dir", type=Path, default=Path("data/geo_metadata/raw_soft"), help="SOFT 元数据本地缓存目录")
    parser.add_argument("--out-dir", type=Path, default=Path("results/geo_audit"), help="审计结果输出目录")
    parser.add_argument("--fetch-only", action="store_true", help="仅下载并缓存 SOFT 元数据")
    parser.add_argument("--analyze-only", action="store_true", help="仅从本地缓存离线解析并生成报告")
    parser.add_argument("--force", action="store_true", help="强制重新下载覆盖已有缓存")
    args = parser.parse_args()

    if args.fetch_only and args.analyze_only:
        parser.error("--fetch-only 与 --analyze-only 不可同时使用")

    if args.analyze_only:
        series_meta = load_cached_series(args.gses, args.cache_dir)
    else:
        series_meta = discover_and_fetch_gses(args.gses, args.cache_dir, force=args.force)

    if not args.fetch_only:
        run_audit(series_meta, args.cache_dir, args.out_dir)

    return 0


if __name__ == "__main__":
    sys.exit(main())
