# Assignment-2
Genomic Pipeline Assignment

The purpose of this pipeline is to generate a VCF file and associated annotations from an initial collection of short-read DNA sequences. 

Where to Start

`course/RESULTS.md` -> Observations from the W-11 run and their biological interpretation

`course/verified/variants.vcf` -> Joint variant calls from the assignment FASTQ

`course/verified/annotated.vcf` -> The same calls with predicted local consequences in soybean transcripts

`course/sample_summary.tsv` -> Assigned reads, reads retained, and mapping counts for each barcode

`course/verified/run.log` -> Commands, tool versions, read counts, and diagnostics from the course run

`pipeline.sh` -> Commented Bash script for the full workflow

`WIKI.md` -> Step-by-step explanations and troubleshooting

`example/` -> Small paired-end practice dataset, a matching reference, and verified example outputs


Tool Installation

Open an Ubuntu terminal. On Windows, open the Ubuntu application installed through Windows Subsystem for Linux (WSL). If Ubuntu is not installed yet, follow the Microsoft WSL installation instructions first. Enter the commands below in Ubuntu.
Refresh Ubuntu's package list once, then install each sequencing tool. If prompted, enter your Ubuntu password and confirm the installation.
```bash
sudo apt update
sudo apt install fastp
sudo apt install cutadapt
sudo apt install minimap2
sudo apt install samtools
sudo apt install bcftools
```
fastp checks read quality and trims reads. Cutadapt separates the pooled W-11 reads by sample barcode. Minimap2 aligns the reads, SAMtools sorts and indexes the alignments, and BCFtools calls and annotates variants.
Install the utilities used to unpack the assignment, download the soybean reference and verify its checksum.
```bash
sudo apt install unzip curl gzip coreutils
```
If Ubuntu reports “Unable to locate package” for a sequencing tool, enable the Ubuntu Universe repository, refresh the package list, and retry that tool’s install command.
```bash
sudo apt install software-properties-common
sudo add-apt-repository universe
sudo apt update
```
Check that all five programs print a version before starting the example.
```bash
fastp --version
cutadapt --version
minimap2 --version
samtools --version
bcftools --version
```
Ubuntu installs the versions available for your release. The archived course run used fastp 0.24.0, Cutadapt 5.2, Minimap2 2.27, SAMtools 1.21 and BCFtools 1.21. Each new run records its own versions in run.log. Allow about 10 GB of free disk space and 8 GB of RAM for the soybean run.
If you already extracted the assignment, open a terminal in the folder containing pipeline.sh. Otherwise, from the directory containing the downloaded ZIP, run:
```bash
unzip BVG7003_Assignment2.zip
cd BVG7003_Assignment2
```


Test Sample

```bash
bash pipeline.sh --ref example/input/reference.fa \
  --r1 example/input/R1.fastq --r2 example/input/R2.fastq \
  --sample teaching_example --ploidy 1 --gff example/input/genes.gff3 \
  --out runs/practice
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' runs/practice/variants.vcf
```
The artificial sample has 540 read pairs and one copy of the chromosome. The expected calls on `toy_chr` are T to A at position 600 and C to CGTA at position 1100. In the second call, C anchors the insertion of GTA immediately after position 1100. The example annotation predicts a synonymous change and an in-frame insertion, respectively.

Reproduce the W-11 analysis

The Phred+33 copy of the W-11 FASTQ and the original barcode table are included under `course/input/`. W-11's mapping exercise names the Williams 82 version 2 soybean assembly. The public FASTA below uses Legume Information System chromosome names, such as `glyma.Wm82.gnm2.Gm01`. Use the same FASTA and annotation when comparing coordinates. Run the following once to obtain the reference.
```bash
mkdir -p reference_data
curl -fL --retry 2 -o reference_data/soybean.fa.gz \
  https://data.legumeinfo.org/Glycine/max/genomes/Wm82.gnm2.DTC4/glyma.Wm82.gnm2.DTC4.genome_main.fna.gz
echo '26b919fc6d8fc96c770a62b1fa91b1c70881015a2fd64cde25b4f8dd173147d8  reference_data/soybean.fa.gz' | sha256sum -c -
gzip -dc reference_data/soybean.fa.gz > reference_data/soybean.fa
```
One command handles raw QC, barcode assignment, trimming, alignment, sorting, indexing, joint calling, and optional annotation.
```bash
bash pipeline.sh --ref reference_data/soybean.fa \
  --r1 course/input/FC20150701_1.phred33.fq.gz \
  --manifest course/input/FC20150701_1.txt \
  --adapter1 AGATCGGAA --threads 4 --ploidy 2 \
  --gff course/annotation/soybean.csq.gff3.gz --out runs/soybean
```
The course trimming script supplies the adapter sequence. The original FASTQ quality characters range from ASCII 68 to 99, consistent with an older Phred+64 export (scores 4–35). Phred+64 is an inference from the file. The packaged FASTQ has already been converted to Phred+33. Use this copy directly. All 250,000 records were checked against the original for identical identifiers, sequences and numerical quality scores. The archived run log records the earlier invocation, which performed this same conversion before QC. We retained reads with shared start coordinates because restriction digestion can generate independent fragments with identical starts in GBS.

Use another dataset

Supply an uncompressed reference FASTA, one Phred+33 FASTQ (plain or gzip), and either a sample ID or a barcode table. Add `--r2` for a matching mate file in the same read order. For pooled reads, use a two-column whitespace-delimited table without a header. Column one is the exact 5′ inline barcode on read 1. Column two is the output sample name, optionally followed by .fq or .fastq. Give each sample a unique ID and use barcodes that are distinguishable at their 5′ ends. Separate Illumina index reads require upstream demultiplexing.

Option/When to Use It

`--ploidy 1` or `--ploidy 2` -> Choose the number of chromosome copies assumed at each locus. The default is two.

`--adapter1`, `--adapter2` -> Supply known adapter sequences for read 1 or read 2. Otherwise fastp attempts detection.

`--dedup` -> Remove coordinate duplicates when appropriate for the library preparation.

`--threads N` -> Set computational threads for indexing, alignment and fastp. Default is 2.

`--gff` -> Add functional predictions using a matching BCFtools csq-compatible GFF3, optionally gzip-compressed.

`--out` -> Supply a new output directory. Each successful run creates a COMPLETE marker.


Inspect the results

Open `raw_qc.html` for read quality and GC content. In `samples/<sample>/`, open `trim_qc.html` for the filtering report and `alignment_stats.txt` for mapping counts. A fresh run also writes a sorted BAM and index per sample. The download includes representative BAM and QC outputs for the compact practice example, plus the course run's per-sample summary and combined log. Large soybean intermediates are regenerated by the script.
In the VCF, POS is a one-based reference coordinate. REF is the reference sequence and ALT is the alternate sequence. A diploid genotype (GT) of 0/0, 0/1, or 1/1 indicates zero, one, or two copies of the first alternate allele. A dot represents missing information. FORMAT/DP is the sample's calling depth, and AD reports the number of reads supporting each allele, reference first. FILTER=. indicates no downstream site filter was applied. Inspect genotype depth before interpreting a difference between plants.

```bash
bcftools query -l course/verified/variants.vcf
bcftools stats course/verified/variants.vcf | head -40
```


