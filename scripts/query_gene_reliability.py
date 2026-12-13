#!/usr/bin/env python3
"""
Human Gene Cross-Platform Reliability Atlas v2 — CLI Auditor
============================================================
Zero-external-dependency CLI (pure Python stdlib + CSV) to audit any single gene
or custom gene list / clinical signature against the 18,135-gene Cross-Platform
Reliability Atlas v2 (Logit-GRCh38 zero-shot risk + empirical TCGA-LAML paired r,
Oxford 133-chip RMA/GC-RMA r, AML pseudo-bulk zero-UMI %, SEQC PrimePCR qPCR error).

Usage:
  python scripts/query_gene_reliability.py --genes CD34 DNMT3B CDK6 S100A9 B2M
  python scripts/query_gene_reliability.py --preset lsc17 --out lsc17_audit.csv
  python scripts/query_gene_reliability.py --file my_signature.txt --out my_audit.csv
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

ATLAS_PATH = Path(__file__).resolve().parent.parent / "results/cross_stage_model/human_gene_cross_platform_reliability_atlas_v2.csv"

PRESETS = {
    "lsc17": [
        "DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3",
        "FAM30A", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "BEX3", "CD34",
        "AKR1C3", "ADGRG1",
    ],
    "housekeeping": [
        "ACTB", "GAPDH", "B2M", "HPRT1", "RPL13A", "RPLP0", "RPS18", "TBP",
        "YWHAZ", "PPIA", "PGK1", "UBC", "GUSB", "SDHA", "HMBS", "POLR2A",
        "EEF1A1", "EIF4A2", "TFRC", "OAZ1",
    ],
    "mds_aml": [
        "CD34", "PROM1", "KIT", "HLF", "MEIS1", "HOXA9", "ABCB7", "ALAS2",
        "SLC25A37", "GATA1", "MPO", "RUNX1", "TP53", "SF3B1", "SRSF2", "U2AF1",
        "IFI44L", "ISG15", "IFIT1", "MX1", "S100A8", "S100A9",
    ],
}

ALIASES = {
    "KIAA0125": "FAM30A",
    "C19ORF77": "SMIM24",
    "NGFRAP1": "BEX3",
    "GPR56": "ADGRG1",
}


def load_atlas(path: Path):
    by_sym, by_ens = {}, {}
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            sym = row["symbol"].strip().upper()
            ens = row["ensembl_id"].strip().upper()
            if sym and sym not in by_sym:
                by_sym[sym] = row
            if ens:
                by_ens[ens] = row
    return by_sym, by_ens


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit human genes against the Cross-Platform Reliability Atlas v2.")
    parser.add_argument("--genes", nargs="+", help="Space-separated gene symbols or Ensembl IDs.")
    parser.add_argument("--file", type=Path, help="Text file containing one gene symbol/Ensembl ID per line (or comma/tab separated).")
    parser.add_argument("--preset", choices=sorted(PRESETS.keys()), help="Built-in clinical/benchmark gene panel.")
    parser.add_argument("--atlas", type=Path, default=ATLAS_PATH, help="Path to Reliability Atlas v2 CSV.")
    parser.add_argument("--out", type=Path, help="Optional CSV path to save annotated audit results.")
    args = parser.parse_args()

    queries = []
    if args.preset:
        queries.extend(PRESETS[args.preset])
    if args.genes:
        queries.extend(args.genes)
    if args.file:
        txt = args.file.read_text(encoding="utf-8", errors="replace")
        for tok in txt.replace(",", " ").replace("\t", " ").split():
            if tok.strip():
                queries.append(tok.strip())
    if not queries:
        parser.print_help()
        sys.exit(0)

    by_sym, by_ens = load_atlas(args.atlas)
    matched, missing = [], []
    seen = set()
    for q in queries:
        qu = ALIASES.get(q.strip().upper(), q.strip().upper())
        if qu in seen:
            continue
        seen.add(qu)
        row = by_sym.get(qu) or by_ens.get(qu)
        if row:
            matched.append(row)
        else:
            missing.append(q)

    print(f"\n=== Cross-Platform Reliability Atlas v2 Audit ({len(matched)}/{len(seen)} matched) ===")
    if missing:
        print(f"Unmatched tokens ({len(missing)}): {', '.join(missing[:15])}")

    tier_cnt = Counter(r["reliability_tier"] for r in matched)
    for t in ["Tier 1 (High Reliability)", "Tier 2 (Moderate / Caution)", "Tier 3 (Low / High-Risk)"]:
        c = tier_cnt.get(t, 0)
        pct = (c / len(matched) * 100.0) if matched else 0.0
        print(f"  {t:28s}: {c:4d} ({pct:5.1f}%)")

    hdr = f"{'Symbol':10s} {'Tier':8s} {'Risk':6s} {'TCGA_r':7s} {'Ox133_r':8s} {'PB_0%':6s} {'GC%':6s} {'Len_bp':7s} {'Biotype':14s}"
    print("\n" + hdr)
    print("-" * len(hdr))
    for r in sorted(matched, key=lambda x: float(x["discordance_risk_score"]), reverse=True):
        tshort = r["reliability_tier"].split(" (")[0]
        print(
            f"{r['symbol']:10s} {tshort:8s} {r['discordance_risk_score']:6s} "
            f"{(r['tcga_laml_paired_r'] or 'NA'):7s} {(r['oxford_133array_r'] or 'NA'):8s} "
            f"{(r['aml_pb_zero_pct'] or 'NA'):6s} {(r['gc_content_pct'] or 'NA'):6s} "
            f"{(r['mrna_length_bp'] or 'NA'):7s} {r['biotype'][:14]:14s}"
        )

    if args.out and matched:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(matched[0].keys()))
            w.writeheader()
            w.writerows(matched)
        print(f"\n[SAVED] {args.out}")


if __name__ == "__main__":
    main()
