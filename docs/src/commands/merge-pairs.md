# madcats merge-pairs

Stitch overlapping paired-end reads into single fragment reads.

## Synopsis

```bash
madcats merge-pairs --fastq-dir <DIR> --out-dir <DIR> [OPTIONS]
```

## Description

For assays whose target fragments are shorter than the combined length of R1 and R2, `merge-pairs`
merges overlapping paired-end reads into single consensus fragments before running
`normalize-reads` or `generate`:

- Reverse-complements R2 and evaluates candidate overlaps from longest to shortest.
- Constructs the merged read from R1's leading bases, the overlap region, and R2's trailing bases.
  In extended geometry, this reconstructs the complete insert. In read-through (engulfed) geometry,
  adapter bases extending past the amplicon fall outside the overlap and are trimmed automatically,
  eliminating the need for separate adapter trimming. When R1 and R2 differ in length, the merged
  read retains R2 bases extending past the end of R1.
- Resolves any base-call disagreements within the overlap by selecting the base with the higher
  Phred quality score.
- Verifies that mate pairs share matching read IDs and stops with an error if read names or counts
  do not match.

Samples are processed independently in parallel using `--jobs`. Each sample is written to
`OUT_DIR/<sample>.fastq.gz`, where `<sample>` is the filename stem with the mate suffix stripped.

> **When to use.** Use `merge-pairs` when mates overlap (or pass `--unmerged pool` for mixed
> libraries where some pairs overlap and others do not). For strictly non-overlapping dual-anchored
> capture pairs whose mates cover opposite halves of a fragment, concatenate both mates per sample
> directly before `normalize-reads` (see [Paired-End Reads and Tiling](../tutorials/paired-end.md)).
> MADCATS does not auto-detect paired-end geometry.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--fastq-dir <DIR>` | Folder holding paired FASTQ(.gz) files |
| `--out-dir <DIR>` | Folder for merged per-sample FASTQs |

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--r1-suffix <STR>` | `_R1.fastq.gz` | Filename suffix of the R1 mate |
| `--r2-suffix <STR>` | `_R2.fastq.gz` | Filename suffix of the R2 mate |
| `--min-overlap <INT>` | 15 | Shortest overlap, in bases, that lets a pair merge |
| `--max-mismatch-rate <FLOAT>` | 0.1 | Mismatch fraction tolerated inside the overlap |
| `--unmerged <MODE>` | `r1` | For unmergeable pairs, `r1` keeps the R1, `pool` keeps both mates, and `drop` discards the pair |
| `--gzip-level <INT>` | 6 | gzip compression level of the merged FASTQs, from 1 (fastest) to 9 (smallest files). The level changes the run time and the file size, not the merged reads |
| `--jobs <INT>` | up to 4 | Samples processed in parallel |

## Examples

### Standard Illumina naming

```bash
madcats merge-pairs \
  --fastq-dir raw/ \
  --out-dir merged/ \
  --jobs 8
```

### Custom mate suffixes

```bash
madcats merge-pairs \
  --fastq-dir raw/ \
  --r1-suffix _1.fq.gz \
  --r2-suffix _2.fq.gz \
  --out-dir merged/
```

## Accuracy

- On a synthetic truth set with modeled adapter read-through, 100% of 513,715 pairs merged, with
  98.6% molecular count recovery and zero length errors.
- Compared with FLASH 1.2.11, vsearch and fastp on a four-regime exact-truth set, it matched the best
  (vsearch) in every regime, with zero false merges.

## See Also

- [madcats normalize-reads](normalize-reads.md), the usual next step
- [Paired-End Reads and Tiling](../tutorials/paired-end.md)
