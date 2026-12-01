# Choosing a Workflow

Every `generate` run requires a panel definition: a reference-tag CSV listing each marker's
fixed-length Ref and Alt tag sequences along with its assignment anchor. Which preprocessing
commands you run before `generate` depends on two questions: how you build the panel definition, and
whether your reads begin directly at a fixed primer boundary.

## Step 1: Define the Panel

| You have | Use | Notes |
|----------|-----|-------|
| Vendor primer CSV + probe-design file | [`madcats design`](../commands/design.md) | Deterministic and requires no reads. Serves as the reference when validating other panel routes. |
| A vendor-delivered MADC from the same panel | `scripts/madc_to_reference_tags.py` | Reproduces the vendor's canonical tags verbatim, including IUPAC curation. |
| Probe-design file only | [`madcats infer-design`](../commands/infer-design.md) | Infers each tag window from read evidence. Freeze the resulting CSV and reuse it across projects. |
| A curated Ref/Alt tag table from any source | Use it directly | `generate` accepts any reference-tag CSV following the documented schema (see [Input Formats](input-formats.md)). |
| Reads that do not start at a primer | [`madcats normalize-reads`](../commands/normalize-reads.md) | Generates both the panel definition and normalized, pipeline-ready FASTQ files. |

## Step 2: Match the Read Geometry

| Read geometry | Platforms | Route |
|---------------|-----------|-------|
| Single-end, every read starts with the primer | DArTag, GT-seq R1 | Run `generate` directly |
| Raw DArT delivery (barcode + common sequence before the amplicon) | Older DArTag orders | Run `generate --leading-anchor auto` |
| Bidirectional reads with variable start positions | AgriSeq (Ion Torrent) | Run `normalize-reads`, then `generate` |
| Paired-end reads with overlapping mates | GT-seq PE, rhAmpSeq | Run `merge-pairs`, then `normalize-reads` or `generate` |
| Paired-end reads with non-overlapping mates | Flex-Seq (dual-anchored capture) | Concatenate both mates per sample (or use `merge-pairs --unmerged pool` for mixed libraries), then run `normalize-reads` |

MADCATS does not auto-detect paired-end layouts, so verify your assay's read geometry and choose the
matching route. None of these routes requires adapter trimming.

## Common Pipelines

### DArTag with design files

```bash
madcats design --primers primers.csv --probe-design probes.txt --output tags.csv
madcats generate --fastq-dir fastqs/ --reference-tags tags.csv --output MADC.csv
```

See [DArTag from Design Files](../tutorials/dartag.md).

### DArTag without the primer file

```bash
madcats infer-design --probe-design probes.txt --fastq-dir fastqs/ --output tags.csv
madcats generate --fastq-dir fastqs/ --reference-tags tags.csv --output MADC.csv
```

See [Panels Without a Primer File](../tutorials/primer-free.md).

### AgriSeq / Ion Torrent

```bash
madcats normalize-reads --probe-design markers.tsv --fastq-dir raw/ --out-dir norm/
madcats generate --fastq-dir norm/ --fastq-glob "*.fastq" \
  --reference-tags norm/window_reference_tags.csv --tag-length 41 \
  --min-supporting-freq 0.10 --output MADC.csv
```

See [AgriSeq and Other Non-Primer-Started Reads](../tutorials/agriseq.md).

### Overlapping paired-end reads

```bash
madcats merge-pairs --fastq-dir raw/ --out-dir merged/
madcats normalize-reads --probe-design markers.tsv --fastq-dir merged/ --out-dir norm/ \
  --group-routing covered
madcats generate --fastq-dir norm/ --fastq-glob "*.fastq" \
  --reference-tags norm/window_reference_tags.csv --output MADC.csv
```

See [Paired-End Reads and Tiling](../tutorials/paired-end.md).

## Optional: Filter Paralogs With a Reference Genome (Experimental)

If co-amplified paralogous copies inflate heterozygosity in your panel, you can filter the finished
MADC (from `generate`, a vendor delivery, or HapApp) against a reference genome using the
experimental `filter-paralogs` command:

```bash
madcats filter-paralogs --madc MADC.csv --genome genome.fa --genome-index genome.sr.mmi --output MADC_filtered.csv
```

See [Filtering Paralogs with a Reference Genome](../tutorials/paralog-filter.md).

## Freeze Windows Across Runs

Primer-anchored chemistries fix each tag boundary physically, whereas `normalize-reads` learns
window placement from observed read coverage. Re-learning windows on a new batch can shift window
coordinates slightly and make identical alleles look like novel haplotypes. After your baseline run
for a panel, pass its `window_reference_tags.csv` to every subsequent run with `--reuse-tags`. On
two honeybee chips, freezing windows increased cross-chip haplotype sharing from 42% to 88%.
