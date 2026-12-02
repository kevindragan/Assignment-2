#!/usr/bin/env bash
# Call small variants in short-read DNA samples. See README.md for examples.
set -Eeuo pipefail
usage() {
  echo "Usage: bash pipeline.sh --ref genome.fa --r1 reads.fq.gz (--sample ID | --manifest barcodes.txt) --out NEW_DIR"
  echo "       [--r2 mates.fq.gz] [--ploidy 1|2] [--threads N] [--dedup]"
  echo "       [--adapter1 DNA] [--adapter2 DNA] [--gff genes.gff3]"
}
die() { echo "ERROR: $*" >&2; exit 1; }
ref='' r1='' r2='' sample='' out='' gff='' manifest='' adapter1='' adapter2=''
threads=2 ploidy=2 dedup=0
args=("$@")
while (($#)); do
  case "$1" in
    --help|-h) usage; exit 0 ;;
    --dedup) dedup=1; shift ;;
    --ref|--r1|--r2|--sample|--out|--gff|--manifest|--adapter1|--adapter2|--threads|--ploidy)
      (($# >= 2)) || die "Missing value for $1"
      printf -v "${1#--}" '%s' "$2"; shift 2 ;;
    *) usage >&2; die "Unknown option $1" ;;
  esac
done
[[ -s "$ref" && -s "$r1" && -n "$out" ]] || { usage >&2; exit 1; }
if [[ -n "$manifest" ]]; then
  [[ -s "$manifest" && -z "$sample" ]] || die "Supply either --sample or a nonempty --manifest."
else
  [[ "$sample" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ ]] || die "Supply a simple sample ID."
fi
[[ "$threads" =~ ^[1-9][0-9]*$ && "$ploidy" =~ ^[12]$ ]] || die "Check threads and ploidy."
[[ -z "$r2" || ( -s "$r2" && ! "$r1" -ef "$r2" ) ]] || die "R2 must be a separate readable mate file."
[[ -z "$gff" || -s "$gff" ]] || die "Missing GFF3."
[[ -z "$adapter2" || -n "$r2" ]] || die "--adapter2 requires paired reads."
for tool in minimap2 samtools fastp bcftools; do command -v "$tool" >/dev/null || die "Install $tool."; done
if [[ -n "$manifest" ]]; then command -v cutadapt >/dev/null || die "Install cutadapt for barcode selection."; fi

# A fresh run directory keeps earlier results intact. Only a successful run gets COMPLETE.
mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out" || die "Choose a new output directory."
exec > >(tee "$out/run.log") 2>&1
trap 'echo "ERROR at line $LINENO while running $BASH_COMMAND" >&2' ERR
printf 'Command: bash pipeline.sh'; printf ' %q' "${args[@]}"; echo
fastp --version
minimap2 --version
samtools --version | sed -n '1p'; bcftools --version | sed -n '1p'
work="$out/work"; mkdir "$work"
# Copy the FASTA before indexing so parallel runs never write to the same reference.
cp -- "$ref" "$work/ref.fa"
samtools faidx "$work/ref.fa"
minimap2 -x sr -I 8G -t "$threads" -d "$work/ref.mmi" "$work/ref.fa"

# Record raw QC before any barcode selection, including overrepresented sequences.
# fastp's report distinguishes the original reads from the reads after processing.
mates=(); if [[ -n "$r2" ]]; then mates=(-I "$r2"); fi
fastp -i "$r1" "${mates[@]}" --disable_adapter_trimming --disable_quality_filtering \
  --disable_length_filtering --disable_trim_poly_g --dont_eval_duplication --overrepresentation_analysis \
  --thread "$threads" -h "$out/raw_qc.html" -j "$out/raw_qc.json"

# Read the course-style barcode/output-name table. Use named adapters so
# Cutadapt splits the lane once and retains the identity of every sample.
samples=()
if [[ -n "$manifest" ]]; then
  cutadapt --version
  mkdir "$work/demux"
  declare -A seen_id seen_bar
  while read -r sequence label extra || [[ -n "$sequence" ]]; do
    [[ -n "$sequence" ]] || continue
    label=${label%$'\r'}; label=${label%.gz}; label=${label%.fastq}; label=${label%.fq}
    [[ "$sequence" =~ ^[ACGT]+$ && "$label" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ && -z "$extra" && "$label" != unknown ]] || die "Invalid manifest row: $sequence $label"
    [[ -z "${seen_id[$label]:-}" ]] || die "Duplicate sample ID $label"
    for prior in "${!seen_bar[@]}"; do
      [[ "$prior" != "$sequence"* && "$sequence" != "$prior"* ]] || die "Ambiguous barcode prefixes: $prior and $sequence"
    done
    seen_bar[$sequence]=1; seen_id[$label]=1; samples+=("$label")
    printf '>%s\n^%s\n' "$label" "$sequence" >> "$work/barcodes.fa"
  done < "$manifest"
  ((${#samples[@]})) || die "Empty barcode table"
  mates=(); input=("$r1")
  if [[ -n "$r2" ]]; then mates=(-p "$work/demux/{name}.R2.fq.gz"); input+=("$r2"); fi
  cutadapt -g "file:$work/barcodes.fa" -e 0 --no-indels -o "$work/demux/{name}.R1.fq.gz" \
    "${mates[@]}" "${input[@]}"
else
  samples=("$sample")
fi
lane_r2="$r2"
for sample in "${samples[@]}"; do
  echo "Processing sample $sample"
  if [[ -n "$manifest" ]]; then
    r1="$work/demux/$sample.R1.fq.gz"
    if [[ -n "$lane_r2" ]]; then r2="$work/demux/$sample.R2.fq.gz"; fi
  fi
  dir="$out/samples/$sample"; mkdir -p "$dir"
  # Trim adapters and poor-quality tails. Preserve read order for paired-end alignment.
  reads=("$dir/R1.fq.gz"); mates=(); adapters=()
  if [[ -n "$r2" ]]; then
    reads+=("$dir/R2.fq.gz"); mates=(-I "$r2" -O "${reads[1]}")
    adapters+=(--detect_adapter_for_pe)
  fi
  if [[ -n "$adapter1" ]]; then adapters+=(--adapter_sequence "$adapter1"); fi
  if [[ -n "$adapter2" ]]; then adapters+=(--adapter_sequence_r2 "$adapter2"); fi
  fastp -i "$r1" -o "${reads[0]}" "${mates[@]}" "${adapters[@]}" \
    --cut_tail --cut_window_size 4 --cut_mean_quality 20 --qualified_quality_phred 20 \
    --unqualified_percent_limit 40 --length_required 50 --n_base_limit 5 \
    --dont_eval_duplication --thread "$threads" -h "$dir/trim_qc.html" -j "$dir/trim_qc.json"

  # Map reads to the reference. The read group carries the sample name into the VCF.
  bam="$dir/aligned.bam"
  map_reads() { minimap2 -ax sr -t "$threads" -R "@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA" "$work/ref.mmi" "${reads[@]}"; }
  if ((dedup)); then
    # markdup needs mate information before coordinate sorting.
    map_reads | samtools sort -n -T "$work/name" -O BAM | samtools fixmate -m - - | \
      samtools sort -T "$work/coord" -O BAM | samtools markdup -r -s - "$bam"
  else
    map_reads | samtools sort -T "$work/coord" -o "$bam"
  fi
  samtools quickcheck "$bam"
  samtools index "$bam"
  samtools flagstat "$bam" > "$dir/alignment_stats.txt"
  printf '%s\n' "$bam" >> "$work/bams.txt"
done

# Pile up bases, call genotypes, then left-align indels against the same reference.
bcftools mpileup -Ou -f "$work/ref.fa" -q 20 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD -b "$work/bams.txt" | \
  bcftools call -mv --ploidy "$ploidy" -Ou | \
  bcftools norm -f "$work/ref.fa" -Ov -o "$out/variants.vcf"

# Optional functional interpretation using coding features from the same genome build.
# The local mode predicts each site separately, so unphased genotypes can be used.
if [[ -n "$gff" ]]; then
  bcftools csq --local-csq --ncsq 64 -f "$work/ref.fa" -g "$gff" -Ov -o "$out/annotated.vcf" "$out/variants.vcf"
fi
echo "Variant records: $(bcftools view -H "$out/variants.vcf" | wc -l)"
touch "$out/COMPLETE"
echo "Completed successfully."
