# flongle_mitogenome

Pipeline for **Nanopore long-read mitochondrial amplicon BAM** analysis with support for
low-frequency variant calling (target down to ~2% VAF) and annotation with MITOMAP.

> Important: ONT raw error rates can approach or exceed 2% depending on chemistry/basecalling.
> Treat 2% calls as *screening-level* until validated with orthogonal evidence or replicate runs.

## What this repo provides

- `pipeline_mt_ont.sh`: end-to-end BAM → VCF workflow for mtDNA.
- `annotate_mitomap.py`: adds MITOMAP annotations to VCF INFO fields.

The pipeline runs two callers (LoFreq + FreeBayes), then creates:

1. A sensitive callset (`*.lofreq.norm.vcf.gz`) for discovery.
2. An intersected callset (`*.intersect.vcf.gz`) enriched for higher-confidence calls.
3. MITOMAP-annotated VCF/TSV summaries.

## Inputs

- Coordinate-sorted BAM + BAI from your amplicon sequencing.
- Mitochondrial reference FASTA (e.g., rCRS).
- MITOMAP variant table as tab-separated `.tsv.gz` with columns:
  - `CHROM`
  - `POS`
  - `REF`
  - `ALT`
  - `MITOMAP_STATUS` (optional but recommended)
  - `MITOMAP_DISEASE` (optional)
  - `MITOMAP_HET_LEVEL` (optional)

## Dependencies

Install these in your environment:

- `samtools`
- `bcftools`
- `lofreq`
- `freebayes`
- `bedtools`
- `bgzip` + `tabix`
- `python3`

## MITOMAP preprocessing (example)

Prepare a MITOMAP-derived table that matches your contig naming (`MT` vs `chrM`) and
bgzip/tabix-index it.

```bash
# Example if you have an uncompressed TSV already in the required schema
bgzip -c mitomap_variants.tsv > mitomap_variants.tsv.gz
tabix -s 1 -b 2 -e 2 mitomap_variants.tsv.gz
```

## Run

```bash
chmod +x pipeline_mt_ont.sh annotate_mitomap.py

./pipeline_mt_ont.sh \
  -b sample.bam \
  -r rCRS.fa \
  -m mitomap_variants.tsv.gz \
  -o results \
  -t 8 \
  --sample SAMPLE01
```

## Main outputs

- `results/SAMPLE01.lofreq.norm.vcf.gz`: low-frequency sensitive calls.
- `results/SAMPLE01.freebayes.norm.vcf.gz`: orthogonal caller calls.
- `results/SAMPLE01.intersect.vcf.gz`: overlap of both callers.
- `results/SAMPLE01.lofreq.mitomap.vcf.gz`: MITOMAP-annotated sensitive callset.
- `results/SAMPLE01.intersect.mitomap.vcf.gz`: MITOMAP-annotated intersected calls.
- `results/SAMPLE01.intersect.mitomap.tsv`: tabular final summary.
- `results/SAMPLE01.depth.tsv`: per-base depth over mtDNA.

## Practical filtering guidance for ~2% calls

After calling, prioritize variants with:

- Depth `>=1000x` at site for confident 2% detection.
- Alternate observations on both strands.
- No obvious homopolymer/low-complexity context artifacts.
- Consistency across replicate libraries or independent sequencing runs.

You can additionally filter by allele fraction from `INFO/AF`.

## Notes

- The script automatically detects the most-covered BAM contig as mtDNA target.
- If your BAM includes NUMT-heavy alignments, ensure mapper settings and reference design
  minimize off-target nuclear-mitochondrial mappings before variant calling.
