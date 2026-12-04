# Filtering Paralogs with a Reference Genome

Some panels co-amplify paralogous copies of their target loci. When a paralogous read carries the
target base, it is assigned to the marker's RefMatch or AltMatch rows. Downstream tools that sum all
rows at the target SNP (such as `BIGr::madc2vcf_all`) then count those paralog reads as alleles of
the target locus, causing homozygous samples to appear heterozygous. This tutorial shows how to
filter an affected MADC with [`madcats filter-paralogs`](../commands/filter-paralogs.md), which
aligns haplotypes to a reference genome to identify where each sequence originates.

> **Experimental in 0.14.0.** `filter-paralogs` is optional and currently marked experimental, so
> its options, defaults, and output formats may change in future releases. Use it on panels that
> show evidence of co-amplified paralogs.

## Is My Panel Affected?

Signs of co-amplified paralogs:

- Inbred or doubled-haploid lines that should be homozygous show many heterozygous calls.
- Many markers have RefMatch/AltMatch rows that carry a large share of the marker's reads.
- Heterozygosity drops sharply when you raise `generate --min-identity` from 0.80 to 0.95 or 0.97.
  Stricter identity rejects the more diverged copies at read assignment.

The filter's QC JSON measures it in `rows.by_label.paralog.reads`, the number of
reads in rows the genome places elsewhere. In the lettuce 3K DArTag panel that was 63% of the reads
in the vendor MADC and 16% of a MADCATS MADC generated at `--min-identity 0.95`.

## 1. Install the Aligner

```bash
pip install 'madcats[genome]'
```

This adds `mappy`, minimap2's Python binding. No other command needs it.

## 2. Index the Genome Once

Use the design assembly of the panel, or one close to it. To compare against another
assembly, see [Using Another Assembly](../commands/filter-paralogs.md#using-another-assembly). The
first run with both `--genome` and `--genome-index` builds the index and saves it. Later runs load
it in seconds:

```bash
madcats filter-paralogs \
  --madc project_MADC.csv \
  --genome ref/genome.fa \
  --genome-index ref/genome.sr.mmi \
  --output project_MADC_filtered.csv
```

On the 2.4 Gb lettuce genome indexing took 50 s and 10.6 GB of memory. Run it on a machine with
enough memory, then reuse the `.mmi` anywhere.

## 3a. A MADCATS MADC

Generate as usual. On a paralog-heavy panel, a stricter identity gate removes the most diverged
copies before the genome filter sees them:

```bash
madcats generate --fastq-dir fastqs/ --reference-tags tags.csv \
  --min-identity 0.95 --jobs 8 --output project_MADC.csv

madcats filter-paralogs \
  --madc project_MADC.csv \
  --genome-index ref/genome.sr.mmi \
  --output project_MADC_filtered.csv \
  --jobs 8
```

On lettuce this pair (identity 0.95, then the genome filter dropping paralog and ambiguous rows)
matched the published realignment-based genotypes for PCA, kinship and linkage mapping. That
measurement used the bwa-mem prototype of this filter, and this command keeps the same rows for
99.7% of the reads.

## 3b. A Vendor MADC

The filter reads vendor DArT MADCs as delivered, with or without the starred preamble, and keeps
the preamble, the statistics columns and the column order:

```bash
madcats filter-paralogs \
  --madc DLet22-7611_MADC.csv \
  --genome-index ref/genome.sr.mmi \
  --output DLet22-7611_MADC_filtered.csv \
  --jobs 8
```

The lettuce vendor MADC (732,534 rows, 376 samples) took 2 min 15 s and 9.4 GB of memory. The filter
kept 113,667 rows, with 36% of the reads. Genotype agreement with the published realignment VCF
rose from 89.9% to 98.5%. That figure comes from the bwa-mem prototype of this filter, and this
command keeps the same rows for 99.4% of the reads.

## 4. Read the QC

`OUTPUT.qc.json` summarizes the filtering run. On the lettuce MADCATS MADC (17,847 rows):

| Label | Rows | Reads |
|-------|-----:|------:|
| `on_target` | 12,687 | 59.8 M (82.4%) |
| `paralog` | 4,135 | 11.6 M (16.0%) |
| `ambiguous` | 1,025 | 1.1 M (1.6%) |

Key metrics to inspect:

- In `markers.placement` and `markers.clone_id_check`, the Ref tag should place nearly every
  marker, and CloneID positions should generally agree. Widespread disagreements usually indicate
  that the reference genome does not match the panel's design assembly, and MADCATS warns when more
  than 10% of markers disagree.
- `markers.multicopy_ref_tags` lists markers whose Ref tag aligns equally well to multiple genome
  sites. Although canonical rows are retained, their counts likely mix paralogous copies, so
  consider excluding these markers downstream.
- `rows.by_outcome.protected` counts canonical Ref and Alt rows whose genome alignment would
  otherwise have dropped them. MADCATS always retains canonical rows so downstream dosage callers
  still receive both designed alleles.
- `rows.by_category` shows which allele categories lost reads. Paralogous reads typically
  concentrate in RefMatch and AltMatch rows.

## 5. Review Before Dropping (Optional)

To inspect genome labels without removing any rows, use flag mode instead of drop mode:

```bash
madcats filter-paralogs --madc project_MADC.csv --genome-index ref/genome.sr.mmi \
  --paralogs flag --ambiguous flag --output project_MADC_flagged.csv
```

In flag mode, each row records its label in the `GenomeLabel` column (replacing the `PICRef`
position). The `OUTPUT.genome_labels.csv` sidecar reports each row's alignment score at its marker
site alongside its best score elsewhere in the genome. A perfect 81 bp match scores 162. When a row
aligns over its full length without gaps or ambiguous bases, each mismatch subtracts 10 points. For
example, a row with `TargetScore` 132 and `OffTargetScore` 162 differs from the target site by
three mismatches while matching an off-target locus exactly.

Passing `--ambiguous keep` retains ambiguous rows without adding a label column. By default,
ambiguous rows are dropped because keeping them increased false heterozygous calls in inbred lettuce
lines (see [Options](../commands/filter-paralogs.md#options)).

## 6. Continue Downstream

The filtered MADC preserves the input file's layout. A filtered raw MADC proceeds through the
standard downstream workflow: HapApp or HapApp_utils for fixed allele IDs, followed by
`BIGr::madc2vcf_all()` and dosage calling (see
[Output Formats](../reference/output-formats.md#downstream-processing)).

`filter-paralogs` also accepts HapApp's fixed-allele-ID output, so you can run it after HapApp
instead:

```bash
madcats filter-paralogs \
  --madc project_MADC_rename_v1.csv \
  --genome-index ref/genome.sr.mmi \
  --output project_MADC_rename_v1_filtered.csv
```

The command preserves fixed allele IDs and column layout, so the filtered file remains directly
compatible with downstream tools. On the lettuce MADCATS MADC rewritten in HapApp's layout, every
row received the exact same genome label as in the raw MADC.

## How the Labels Are Decided

`filter-paralogs` first locates each marker on the reference genome using its Ref tag and CloneID
position, then aligns every distinct haplotype both genome-wide and locally at the marker site. It
compares the two best alignment scores: a higher score at the marker site yields `on_target`, a
higher score elsewhere yields `paralog`, and an equal score yields `ambiguous`. See the
[command page](../commands/filter-paralogs.md#description) for algorithm details and
[Validation & Accuracy](../reference/validation.md#genome-paralog-filter-filter-paralogs) for
comparisons against bwa-mem and blastn.
