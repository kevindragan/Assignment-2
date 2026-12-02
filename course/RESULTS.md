# Results from the W-11 soybean dataset

The joint VCF contains **5,334 variant sites across 48 barcoded samples**. These calls describe differences from the Williams 82 version 2 reference at positions sampled by GBS. No phenotype or treatment labels accompanied the reads.

| Step | Result |
| --- | ---: |
| Raw single-end reads | 250,000 |
| Exact match to one of the 48 W-11 barcodes | 108,328 (43.3%) |
| Unassigned reads | 141,672 (56.7%) |
| Reads retained after adapter and quality trimming | 94,206 (87.0% of assigned) |
| Primary reads mapped to the reference | 90,284 (95.8% of retained) |
| Sites with a predicted transcript consequence | 2,933 |
| Sample genotypes called across all variant sites | 12,009 of 256,032 (4.7%) |

Raw read lengths ranged from 8 to 199 bases. With the inferred Phred+64 encoding, 80.6% of raw bases scored Q20 or higher and 3.0% scored Q30 or higher. GC content was 47.7%. The barcode table accounted for fewer than half of the lane's reads. The FASTQ alone cannot establish why each remaining read lacked an exact match. Unassigned reads were excluded from joint calling.

## What variants were found?

| BCFtools record type | Sites |
| --- | ---: |
| SNP | 4,364 |
| INDEL | 970 |

A SNP changes one base. An indel adds or removes bases relative to the reference. The counts above assign each record to exactly one row.

The following examples come from the course VCF. Depth and allele counts refer to the named sample only. REF and ALT use the positive strand of the reference genome.

| Reference sequence | Position | REF | ALT | Sample | Genotype | Depth | REF, ALT read counts |
| --- | ---: | --- | --- | --- | --- | ---: | --- |
| glyma.Wm82.gnm2.Gm01 | 4141843 | A | G | FC20150701_1_BC09 | 1/1 | 14 | 0,14 |
| glyma.Wm82.gnm2.Gm06 | 31244549 | G | GA | FC20150701_1_BC32 | 0/1 | 5 | 4,1 |

## Biological interpretation

Restriction digestion samples particular fragments of the genome. A position can therefore have good support in one plant and little or no coverage in another. Here, 95.3% of sample-by-site genotype entries were missing. Missing genotypes should remain unknown when comparing plants. These are discovery calls before downstream filters for genotype depth, site quality, or missingness.

The annotation step compared the variants with the Wm82.a2.v1 gene models. The three most frequent predicted consequence labels were intron (920 sites), missense (722 sites), synonymous (484 sites). A site can have several labels when transcripts overlap or have different coding boundaries. Consequences predict effects on annotated transcripts. They do not establish an effect on plant growth or yield.

The annotation log flags one site on chromosome 12 (position 16,497,587) where BCFtools could not verify a start/stop consequence. Treat that specific functional prediction as uncertain.

## Checks performed

All 48 VCF sample names matched the barcode table in order. Counts from an independent exact-prefix scan matched the pipeline assignments for every sample. The number of primary BAM records equalled the number of reads retained in each sample, and all BAMs passed SAMtools quickcheck. Adding annotations preserved all VCF sites, alleles and genotypes. Separately, the paired-end practice example recovered its two known variants.
