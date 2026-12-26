# madcats infer-design

Infer a reference-tag panel from the probe design plus FASTQ evidence, when the primer file is
unavailable.

## Synopsis

```bash
madcats infer-design --probe-design <FILE> --fastq-dir <DIR> --output <FILE> [OPTIONS]
```

## Description

Because a valid tag must be a tag-length window of the bracket-expanded target containing the
variant, `infer-design` selects from that finite set of candidate windows across both strands rather
than assembling sequences de novo. Reads vote for candidate windows in two tiers:

1. **Exact tier:** Counts reads whose prefix exactly matches a candidate window. Whenever a locus
   receives exact votes, they determine the winner.
2. **Fuzzy tier:** Runs only for loci with no exact votes. It accepts reads passing the
   `--min-identity` threshold, allowing already-resolved tags from other loci to compete for those
   reads so one locus cannot capture another locus's reads.

A locus is resolved when its top window has at least `--dominance-ratio` times as many votes as the
runner-up. The `LeftPrimerSequence` column records the shortest tag prefix that uniquely identifies
the locus across the panel (between `--anchor-min-length` and `--anchor-max-length`, always ending
before the variant). Unresolved loci are excluded from the output CSV and logged with their reasons
in the QC JSON report.

See [Panels Without a Primer File](../tutorials/primer-free.md) for a tutorial and accuracy
figures.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--probe-design <FILE>` | Probe/marker design TSV or CSV |
| `--fastq-dir <DIR>` | Folder containing one FASTQ(.gz) per sample |
| `--output <FILE>` | Reference-tag CSV to write |

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--fastq-glob <GLOB>` | `*` | FASTQ filename glob within `--fastq-dir` |
| `--leading-anchor <SEQ\|auto>` | none | Constant sequence before the amplicon in raw deliveries, or `auto` to detect it. Reads without an exact copy do not vote. Any value other than a sequence of A, C, G and T or `auto` stops with an error |
| `--tag-length <INT>` | 81 | Tag length of the panel (e.g. 54, 81, 109) |
| `--min-identity <FLOAT>` | 0.80 | Minimum identity for fuzzy-tier votes, as in `generate` |
| `--dominance-ratio <FLOAT>` | 10 | A winning window needs at least this many times the runner-up's votes |
| `--fuzzy-min-reads <INT>` | 30 | Fuzzy-tier votes needed to resolve a locus with no exact votes. `0` disables the fuzzy tier |
| `--fuzzy-min-samples <INT>` | 2 | Distinct samples that must contribute fuzzy votes |
| `--anchor-min-length <INT>` | 15 | Shortest pseudo-primer anchor to try |
| `--anchor-max-length <INT>` | 30 | Longest pseudo-primer anchor, also capped below each variant |
| `--jobs <INT>` | up to 4 | Samples processed in parallel |
| `--report <FILE>` | `OUTPUT.qc.json` | Inference QC JSON |

## Examples

### Basic usage

```bash
madcats infer-design \
  --probe-design probe-design.txt \
  --fastq-dir fastqs/ \
  --jobs 8 \
  --output inferred_reference_tags.csv
```

### 109-bp raw DArT delivery

```bash
madcats infer-design \
  --probe-design probe-design.txt \
  --fastq-dir raw_fastqs/ \
  --leading-anchor auto \
  --tag-length 109 \
  --output inferred_reference_tags.csv
```

### Exact evidence only

```bash
madcats infer-design \
  --probe-design probe-design.txt \
  --fastq-dir fastqs/ \
  --fuzzy-min-reads 0 \
  --output inferred_exact_only.csv
```

## Output

- `OUTPUT` is the reference-tag CSV, with one row per resolved locus.
- `OUTPUT.qc.json` (for example `inferred_reference_tags.csv.qc.json`) records each locus's route
  (exact or fuzzy), support, margin, anchor length and flags. It also lists every excluded marker
  and the reason: no bracketed variant, flanks too short for the tag length, no reads within
  identity, support below threshold, or ambiguous windows. Markers sharing a sequence-identical
  candidate window carry a paralog review flag.

## Tips

1. Check fuzzy-tier loci against a delivered MADC or a public panel resource when one is available.
2. Infer once, then reuse the CSV for every later order of the panel.
3. If you have a vendor MADC, use `scripts/madc_to_reference_tags.py` instead. It reconstructs the
   panel exactly.

## See Also

- [madcats design](design.md) instead, when you have the primer file
- [Panels Without a Primer File](../tutorials/primer-free.md)
