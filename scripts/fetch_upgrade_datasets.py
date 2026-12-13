import os
import sys
import urllib.request
import tarfile
import time

BASE = r"d:\onedrive\01-研究\2026-26 qPCR microarray RNAseq\data"

DOWNLOADS = [
    # 1. TCGA-LAML exact same-patient paired Microarray + RNA-seq + Survival + Mutations
    ("upgrade_tcga_laml", "GSE68833_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68833/matrix/GSE68833_series_matrix.txt.gz"),
    ("upgrade_tcga_laml", "TCGA_LAML_HiSeqV2.gz",
     "https://tcga.xenahubs.net/download/TCGA.LAML.sampleMap/HiSeqV2.gz"),
    ("upgrade_tcga_laml", "TCGA_LAML_clinicalMatrix.tsv",
     "https://tcga.xenahubs.net/download/TCGA.LAML.sampleMap/LAML_clinicalMatrix"),
    ("upgrade_tcga_laml", "TCGA_LAML_survival.txt",
     "https://tcga.xenahubs.net/download/survival/LAML_survival.txt"),
    ("upgrade_tcga_laml", "TCGA_LAML_mutation_wustl_gene.tsv",
     "https://tcga.xenahubs.net/download/TCGA.LAML.sampleMap/mutation_wustl_gene"),

    # 2. Human Bone Marrow CITE-seq (GSE128639: scRNA + CD34 ADT + HTO + matched Bulk RNA)
    ("upgrade_citeseq_bm", "GSE128639_RAW.tar",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE128nnn/GSE128639/suppl/GSE128639_RAW.tar"),
    ("upgrade_citeseq_bm", "GSE128639_MNC_ADT_Barcodes.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE128nnn/GSE128639/suppl/GSE128639_MNC_ADT_Barcodes.csv.gz"),
    ("upgrade_citeseq_bm", "GSE128639_MNC_BULK_RNA_SampleIndices.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE128nnn/GSE128639/suppl/GSE128639_MNC_BULK_RNA_SampleIndices.csv.gz"),

    # 3. SEQC Genome-wide PrimePCR RT-qPCR + PrimeView/HuGene2/ILM (GSE56457)
    ("upgrade_seqc_qpcr_liver", "GSE56457_SEQC_qPCR_GEOSub.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56457/suppl/GSE56457_SEQC_qPCR_GEOSub.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GSE56457_SEQC_USF_GEOSub_PrimeView.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56457/suppl/GSE56457_SEQC_USF_GEOSub_PrimeView.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GSE56457_SEQC_USF_GEOSub_HuGene2.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56457/suppl/GSE56457_SEQC_USF_GEOSub_HuGene2.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GSE56457_SEQC_ILM_GEOSub.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56457/suppl/GSE56457_SEQC_ILM_GEOSub.txt.gz"),

    # 4. SEQC Quiescent Rat Liver (GSE55347 RNA-seq 116 samples + GSE47875 Microarray 105 samples + GPL1355)
    ("upgrade_seqc_qpcr_liver", "GSE55347_TGxSEQC_GeneExpressionIndex_Magic_20120831_116samples.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE55nnn/GSE55347/suppl/GSE55347_TGxSEQC_GeneExpressionIndex_Magic_20120831_116samples.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GSE55347_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE55nnn/GSE55347/matrix/GSE55347_series_matrix.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GSE47875_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47875/matrix/GSE47875_series_matrix.txt.gz"),
    ("upgrade_seqc_qpcr_liver", "GPL1355.annot.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL1nnn/GPL1355/annot/GPL1355.annot.gz"),

    # 5. NCBI GRCh38.p14 feature_table (exact exons, genomic span, CDS/mRNA length) & rna.fna.gz (exact GC%)
    ("upgrade_grch38_features", "GCF_000001405.40_GRCh38.p14_feature_table.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz"),
    ("upgrade_grch38_features", "GCF_000001405.40_GRCh38.p14_rna.fna.gz",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_rna.fna.gz"),
]

HEADERS = {"User-Agent": "Mozilla/5.0 (Antigravity Research Bot)"}

def download_file(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        print(f"[SKIP] {os.path.basename(dest)} already exists ({os.path.getsize(dest):,} bytes)")
        return True
    tmp = dest + ".part"
    t0 = time.time()
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as resp, open(tmp, "wb") as out:
                total = resp.headers.get("Content-Length")
                total_int = int(total) if total else None
                downloaded = 0
                while True:
                    chunk = resp.read(262144)
                    if not chunk:
                        break
                    out.write(chunk)
                    downloaded += len(chunk)
            os.replace(tmp, dest)
            dt = time.time() - t0
            print(f"[DONE] {os.path.basename(dest)}: {downloaded:,} bytes in {dt:.1f}s")
            return True
        except Exception as e:
            print(f"[WARN] Attempt {attempt+1} failed for {os.path.basename(dest)}: {e}")
            if os.path.exists(tmp):
                os.remove(tmp)
            time.sleep(2)
    print(f"[FAIL] Could not download {url}")
    return False

def main():
    ok_all = True
    for sub, fname, url in DOWNLOADS:
        dest = os.path.join(BASE, sub, fname)
        ok = download_file(url, dest)
        if not ok:
            ok_all = False

    # Extract GSE128639_RAW.tar cleanly
    tar_path = os.path.join(BASE, "upgrade_citeseq_bm", "GSE128639_RAW.tar")
    extract_dir = os.path.join(BASE, "upgrade_citeseq_bm", "raw")
    if os.path.exists(tar_path):
        os.makedirs(extract_dir, exist_ok=True)
        with tarfile.open(tar_path, "r") as tf:
            names = tf.getnames()
            print(f"[TAR] GSE128639_RAW.tar contains: {names}")
            for m in tf.getmembers():
                out_f = os.path.join(extract_dir, os.path.basename(m.name))
                if not os.path.exists(out_f):
                    tf.extract(m, extract_dir)
                    print(f"  extracted {m.name}")

    print("\nALL DOWNLOADS COMPLETE. Status:", "OK" if ok_all else "PARTIAL")

if __name__ == "__main__":
    main()
