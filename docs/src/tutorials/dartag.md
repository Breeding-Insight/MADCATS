# DArTag from Design Files

This tutorial walks through a complete DArTag project using the vendor's primer and probe-design
files. The numbers quoted come from the 80-sample hexaploid sweetpotato project MADCATS was first
developed on (3,120 markers, 81-bp tags, 154.6M reads).

## Inputs

```
project/
├── fastqs/                                   # one FASTQ(.gz) per sample
│   ├── 4404001.fastq.gz
│   ├── 4404002.fastq.gz
│   └── ...
├── SweetPotato_DArTag_primer_sequence.csv    # primer CSV
└── Sweetpotato_3K_SNPs_DArTag-probe-design.txt
```

## 1. Reconstruct the Panel

```bash
madcats design \
  --primers SweetPotato_DArTag_primer_sequence.csv \
  --probe-design Sweetpotato_3K_SNPs_DArTag-probe-design.txt \
  --output sweetpotato_reference_tags.csv
```

For each marker, `design` locates the left primer in the target sequence (either orientation) and
extracts the primer-started tag that carries the bracketed variant. It then checks the variant
position and builds the Alt tag. If the design files disagree with each other, the run stops with an error.

Open the CSV and check that it has one row per marker, with `RefSequence` and `AltSequence` of
the tag length. This file is now the panel. You can hand it to collaborators or use it on later
orders without the vendor files.

## 2. Generate the MADC

```bash
madcats generate \
  --fastq-dir fastqs/ \
  --reference-tags sweetpotato_reference_tags.csv \
  --cache-dir work/cache \
  --jobs 8 \
  --output results/sweetpotato_MADC.csv
```

What happens, in order:

1. MADCATS assigns each read to a marker by its left-primer prefix (one mismatch allowed by
   default).
2. It keeps the fixed-length tag and accepts it if it is within 80% identity of the marker's Ref
   or Alt tag. Reads that fail get one more try with a gapped alignment, so the counts still
   include undesigned indels.
3. Reads shorter than the tag add to the count of a full-length allele whose start they match
   exactly. They cannot create a new allele.
4. MADCATS always writes the canonical Ref and Alt rows, and reports any other sequence only if it
   passes one of the [evidence routes](../reference/evidence-model.md).
5. A rare sequence one base away from a much more common one in the same sample is a sequencing
   error. MADCATS merges it into the common one (abundance-skew denoising).

## 3. Read the QC

`results/sweetpotato_MADC.csv.qc.json` accounts for every read. Look first at the per-sample totals.
Samples with very few assignable tags (on the sweetpotato project, twelve samples had fewer than
100,000 and the lowest had 23) usually contain mostly short or primer-less reads. Check them for
missing data before using them downstream.

## 4. Optional: Compare with the Vendor MADC

```bash
madcats validate \
  --generated results/sweetpotato_MADC.csv \
  --expected Report-DSp25-10607/DSp25-10607_MADC.csv \
  --report results/validation.json
```

The report gives row precision and recall by allele category plus cell-level count agreement. On
this project every shared row had identical classification, and shared-cell count correlation was
0.9997.

Do not expect 100% row recall against a vendor table. On this project 27.3% of the vendor's
positive-count rows had fewer than 10 reads in fewer than 2 samples of the vendor's *own* counts,
below any within-project evidence threshold.

## Tuning

The defaults are the recommendation for diploid and polyploid DArTag projects alike.

| Goal | Change |
|------|--------|
| Stricter, higher-precision discovery on a high-depth project | `--reproducible-min-reads 20` |
| Very high depth (above ~500x per sample per marker) | `--min-supporting-freq 0.10` |
| Count only full-length reads | `--partial-read-mode off` |
| Exact vendor header, no annotation columns | `--annotations off` |
| HapApp input | `--dart-preamble` (and `--sample-lookup` to rename columns) |

## Raw DArT Deliveries

Older DArT orders deliver reads with an inline barcode and the common library sequence
`GATGGATCCAGTGC` preceding the amplicon, so the reads do not begin directly at the left primer.
Before running the read pass, MADCATS inspects a sample of up to 24 FASTQ files. If almost no reads
start with a panel tag but most contain one after a constant prefix, the run stops and reports that
prefix. Rerun with `--leading-anchor auto` or pass the sequence explicitly:

```bash
madcats generate ... --leading-anchor auto
# or explicitly
madcats generate ... --leading-anchor GATGGATCCAGTGC
```

When running on only one or two FASTQ files, the prefix detected by `auto` may include sample
barcode bases. It will work for those files, and MADCATS warns you not to reuse that prefix across
other samples.

By default, `--leading-anchor-mismatches 0` requires an exact anchor match. Setting
`--leading-anchor-mismatches 1` allows MADCATS to also cut reads whose anchor contains a single
substitution, provided there is only one such placement. The QC JSON tracks these reads under
`reads_leading_anchor_mismatch` and counts reads lacking the anchor as `reads_no_leading_anchor`.
