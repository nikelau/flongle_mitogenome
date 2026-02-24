#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<USAGE
Usage:
  $(basename "$0") \
    -b sample.bam \
    -r rCRS.fasta \
    -m mitomap_variants.tsv.gz \
    -o results_dir \
    [-t 8] [--sample SAMPLE_ID]

Description:
  Low-frequency (>=2%) mitochondrial variant pipeline for ONT amplicon BAM.
  Produces per-caller VCFs (LoFreq + FreeBayes), intersected high-confidence calls,
  and MITOMAP-annotated outputs.

Required tools:
  samtools, bcftools, lofreq, freebayes, bedtools, bgzip, tabix, python3

Inputs:
  - BAM must be coordinate-sorted and indexed.
  - FASTA should contain MT contig (e.g., chrM or MT).
  - MITOMAP table should be bgzipped/tabix indexed TSV with columns:
      CHROM POS REF ALT MITOMAP_STATUS MITOMAP_DISEASE MITOMAP_HET_LEVEL
USAGE
}

THREADS=8
SAMPLE_ID=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -b|--bam) BAM="$2"; shift 2;;
    -r|--ref) REF="$2"; shift 2;;
    -m|--mitomap) MITOMAP="$2"; shift 2;;
    -o|--outdir) OUTDIR="$2"; shift 2;;
    -t|--threads) THREADS="$2"; shift 2;;
    --sample) SAMPLE_ID="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown argument: $1" >&2; usage; exit 1;;
  esac
done

: "${BAM:?Missing -b/--bam}"
: "${REF:?Missing -r/--ref}"
: "${MITOMAP:?Missing -m/--mitomap}"
: "${OUTDIR:?Missing -o/--outdir}"

mkdir -p "$OUTDIR" "$OUTDIR/tmp"

if [[ -z "$SAMPLE_ID" ]]; then
  SAMPLE_ID=$(basename "$BAM" .bam)
fi

command -v samtools >/dev/null
command -v bcftools >/dev/null
command -v lofreq >/dev/null
command -v freebayes >/dev/null
command -v bedtools >/dev/null
command -v bgzip >/dev/null
command -v tabix >/dev/null
command -v python3 >/dev/null

[[ -f "$BAM" ]] || { echo "BAM not found: $BAM" >&2; exit 1; }
[[ -f "$REF" ]] || { echo "Reference not found: $REF" >&2; exit 1; }
[[ -f "$MITOMAP" ]] || { echo "MITOMAP file not found: $MITOMAP" >&2; exit 1; }
[[ -f "${MITOMAP}.tbi" || -f "${MITOMAP}.csi" ]] || {
  echo "MITOMAP index missing (.tbi/.csi): $MITOMAP" >&2
  exit 1
}

if [[ ! -f "${BAM}.bai" ]]; then
  samtools index -@ "$THREADS" "$BAM"
fi
if [[ ! -f "${REF}.fai" ]]; then
  samtools faidx "$REF"
fi

MT_CONTIG=$(samtools idxstats "$BAM" | awk '$1 != "*" {print $1, $3}' | sort -k2,2nr | awk 'NR==1{print $1}')
if [[ -z "$MT_CONTIG" ]]; then
  echo "Could not determine mitochondrial contig from BAM" >&2
  exit 1
fi

echo "Using MT contig: $MT_CONTIG"

samtools view -@ "$THREADS" -b "$BAM" "$MT_CONTIG" > "$OUTDIR/${SAMPLE_ID}.mt.bam"
samtools index -@ "$THREADS" "$OUTDIR/${SAMPLE_ID}.mt.bam"

samtools depth -aa "$OUTDIR/${SAMPLE_ID}.mt.bam" > "$OUTDIR/${SAMPLE_ID}.depth.tsv"

# LoFreq caller tuned for low-frequency detection
lofreq indelqual --dindel -f "$REF" -o "$OUTDIR/${SAMPLE_ID}.mt.indelq.bam" "$OUTDIR/${SAMPLE_ID}.mt.bam"
samtools index -@ "$THREADS" "$OUTDIR/${SAMPLE_ID}.mt.indelq.bam"

lofreq call-parallel --pp-threads "$THREADS" -f "$REF" \
  --call-indels -C 20 -q 20 -a 0.02 -b 20 \
  -o "$OUTDIR/${SAMPLE_ID}.lofreq.vcf.gz" \
  "$OUTDIR/${SAMPLE_ID}.mt.indelq.bam"
tabix -f -p vcf "$OUTDIR/${SAMPLE_ID}.lofreq.vcf.gz"

# FreeBayes caller as orthogonal support
freebayes -f "$REF" \
  --ploidy 1 --pooled-continuous \
  --min-base-quality 20 --min-mapping-quality 20 \
  --min-alternate-fraction 0.02 --min-alternate-count 10 \
  -r "$MT_CONTIG" "$OUTDIR/${SAMPLE_ID}.mt.bam" \
  | bgzip -c > "$OUTDIR/${SAMPLE_ID}.freebayes.vcf.gz"
tabix -f -p vcf "$OUTDIR/${SAMPLE_ID}.freebayes.vcf.gz"

# Normalize and create intersected (higher-confidence) callset
bcftools norm -f "$REF" -m-any "$OUTDIR/${SAMPLE_ID}.lofreq.vcf.gz" -Oz -o "$OUTDIR/${SAMPLE_ID}.lofreq.norm.vcf.gz"
bcftools norm -f "$REF" -m-any "$OUTDIR/${SAMPLE_ID}.freebayes.vcf.gz" -Oz -o "$OUTDIR/${SAMPLE_ID}.freebayes.norm.vcf.gz"
tabix -f -p vcf "$OUTDIR/${SAMPLE_ID}.lofreq.norm.vcf.gz"
tabix -f -p vcf "$OUTDIR/${SAMPLE_ID}.freebayes.norm.vcf.gz"

bcftools isec -n=2 -w1 -Oz \
  -o "$OUTDIR/${SAMPLE_ID}.intersect.vcf.gz" \
  "$OUTDIR/${SAMPLE_ID}.lofreq.norm.vcf.gz" \
  "$OUTDIR/${SAMPLE_ID}.freebayes.norm.vcf.gz"
tabix -f -p vcf "$OUTDIR/${SAMPLE_ID}.intersect.vcf.gz"

python3 annotate_mitomap.py \
  --input-vcf "$OUTDIR/${SAMPLE_ID}.lofreq.norm.vcf.gz" \
  --mitomap "$MITOMAP" \
  --output-vcf "$OUTDIR/${SAMPLE_ID}.lofreq.mitomap.vcf.gz"

python3 annotate_mitomap.py \
  --input-vcf "$OUTDIR/${SAMPLE_ID}.intersect.vcf.gz" \
  --mitomap "$MITOMAP" \
  --output-vcf "$OUTDIR/${SAMPLE_ID}.intersect.mitomap.vcf.gz"

bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/AF\t%INFO/MITOMAP_STATUS\t%INFO/MITOMAP_DISEASE\n' \
  "$OUTDIR/${SAMPLE_ID}.intersect.mitomap.vcf.gz" \
  > "$OUTDIR/${SAMPLE_ID}.intersect.mitomap.tsv"

echo "Done. Outputs in: $OUTDIR"
