#!/usr/bin/env bash
# 21_inversion_frequencies.sh
# Estimate cosmopolitan-inversion frequencies from per-population BAMs using the
# Kapun et al. (2014) diagnostic marker SNPs. Counts are read from the BAMs at
# the 473 marker positions, so sites monomorphic in these populations are
# included (the SNP table holds variant sites only).
#
# The marker file gives the inversion-specific nucleotide per site, so no
# reference FASTA or REF/ALT orientation is needed: inversion frequency at a site
# = (reads matching the inversion allele) / (total A/C/G/T reads). Duplicates are
# excluded automatically (samtools mpileup default --ff UNMAP,SECONDARY,QCFAIL,DUP).
#
# Requires samtools and python3. The BAMs are the reads from NCBI SRA
# (PRJNA1392952) mapped to the dm6 reference, one sorted and indexed BAM per
# population.
#
# Usage:
#   scripts/genomics/21_inversion_frequencies.sh <bam_dir> <out_dir>
# Defaults: bams/ and results/inversions/
set -euo pipefail

BAM_DIR="${1:-bams}"
OUT_DIR="${2:-results/inversions}"
MARKERS="data/external/kapun_et_al_2014/inversion_markers_v6.txt"
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# Marker BED (0-based single base) + map (chrom:pos -> inversion, allele)
awk 'NR>1 && $1!~/^#/ && $1!="inversion" {printf "%s\t%d\t%d\n", $2, $3-1, $3}' "$MARKERS" > "$WORK/markers.bed"
awk 'NR>1 && $1!~/^#/ && $1!="inversion" {print $2":"$3"\t"$1"\t"$4}'           "$MARKERS" > "$WORK/markers.map"
n_markers=$(wc -l < "$WORK/markers.bed")
echo "[pileup] $n_markers markers"

mkdir -p "$OUT_DIR"
for BAM in "$BAM_DIR"/*.bam; do
  s=$(basename "$BAM" .bam); s=${s%_haplotype_this}
  echo "[pileup] $s"
  # index-seek each marker (fast); duplicates excluded by mpileup default flags
  while read -r chrom st e; do
    samtools mpileup -r "$chrom:$e-$e" -B -q 20 -Q 20 -d 100000 "$BAM" 2>/dev/null
  done < "$WORK/markers.bed" > "$WORK/pileup_$s.txt"
done

python3 "$HERE/21_inversion_frequencies_parse.py" "$WORK/markers.map" "$WORK" "$OUT_DIR"
echo "[pileup] wrote frequency + per-marker tables to $OUT_DIR/"
