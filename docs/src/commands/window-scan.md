# madcats window-scan

Sweep candidate tag lengths on a sample subset and recommend one from the project's own reads.

## Synopsis

```bash
madcats window-scan --probe-design <FILE> --fastq-dir <DIR> --lengths <LIST> --out-dir <DIR> [OPTIONS]
```

## Description

Selecting a window length for `normalize-reads` involves a trade-off between sequence information
content and read coverage. Longer windows capture more linked variants, but fewer reads span them
completely and more reads accumulate sequencing errors. `window-scan` evaluates candidate window
lengths on a representative sample subset by running the full `normalize-reads` and `generate`
pipeline and measuring four metrics without requiring external truth:

| Metric | Definition |
|--------|------------|
| Retention | Fraction of located reads fully covering the selected window (also predicted across a dense grid of lengths from a single coverage pass) |
| Assignment rate | Fraction of normalized reads assigned to a locus |
| Clean rate | Fraction of assigned reads passing evidence and denoising filters |
| Novel information rate | Number of evidence-passing novel microhaplotype rows discovered per 100 markers |

### How the length is chosen

Overall window performance is defined by a combined survival metric:
`survival = retention × assignment rate × clean rate`. All candidate lengths within `--info-band`
(default 10%) of the maximum observed survival score are eligible. Among eligible candidates,
`window-scan` selects the length that maximizes the novel information rate and resolves ties in
favor of the shorter window.

Relying on novel information alone can mislead selection because systematic errors (such as Ion
Torrent homopolymer indels recurring across samples) pass the reproducibility route and inflate
apparent allele counts. Using the survival band, `window-scan` selected the same length favored by
independent validation across every tested dataset: 41 bp on Ion Torrent oyster, 81 bp on GT-seq,
and 61 bp on Flex-Seq capture.

### Seed sensitivity

Because recommendations can vary depending on which samples are selected, `--scan-draws N` repeats
the sweep across N independent seeded sample subsets, reports each draw's recommendation, and
selects the consensus length. If recommendations vary across draws, increase `--scan-samples` or
verify the length against external reference data.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--probe-design <FILE>` | Probe/marker design TSV or CSV |
| `--fastq-dir <DIR>` | Folder containing one FASTQ(.gz) per sample |
| `--lengths <LIST>` | Comma-separated candidate lengths to run in full, e.g. `41,61,81,110` |
| `--out-dir <DIR>` | Folder for per-length runs and the scan report |

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--fastq-glob <GLOB>` | `*` | FASTQ filename glob within `--fastq-dir` |
| `--scan-samples <INT>` | 6 | Samples per candidate run, taken as the first in sorted order or as a seeded draw |
| `--scan-seed <INT>` | none | Draw the subset at random with this seed |
| `--scan-draws <INT>` | 1 | Independent draws to sweep (seeds `--scan-seed`, +1, +2, ...) |
| `--grid-step <INT>` | 10 | Step for the dense predicted-retention grid |
| `--info-band <FLOAT>` | 0.10 | Survival tolerance for the information tiebreak |
| `--generate-args <STR>` | none | Extra `generate` flags for every candidate run, quoted as one string |
| `--group-routing <MODE>` | `nearest` | Passed to candidate `normalize-reads` runs (`covered` for merged tiled input) |
| `--anchor-length`, `--kmer-size`, `--str-penalty` | as `normalize-reads` | Passed to candidate `normalize-reads` runs |
| `--jobs <INT>` | up to 4 | Samples processed in parallel |

## Examples

### Basic scan

```bash
madcats window-scan \
  --probe-design markers.tsv \
  --fastq-dir raw/ \
  --lengths 31,41,61,81 \
  --out-dir scan/ \
  --jobs 8
```

### Check stability across three random subsets

```bash
madcats window-scan \
  --probe-design markers.tsv \
  --fastq-dir raw/ \
  --lengths 41,61,81,110 \
  --scan-seed 1 --scan-draws 3 \
  --generate-args "--min-supporting-freq 0.10" \
  --out-dir scan/
```

## Output

| File | Contents |
|------|----------|
| `OUT_DIR/window_scan.tsv` | One row per length with predicted and measured retention, assignment, cleanliness, information, survival and eligibility, followed by the dense retention grid |
| `OUT_DIR/window_scan.qc.json` | Parameters, per-length results and `recommended_tag_length`. With several draws, also `recommendation_votes` and `recommendation_stability` |
| `OUT_DIR/len_<length>/` | Per-candidate run directories (under `OUT_DIR/draw_N/` when `--scan-draws` > 1) |

If tiles cannot get distinct windows at some length, the scan reports that length as failed and
continues.

## Tips

1. Treat the result as a starting point. If you want more haplotype information and can check the
   result against external data or family structure, widen `--info-band`.
2. Pass your production evidence options with `--generate-args` so the scan measures the
   configuration you will run.

## See Also

- [madcats normalize-reads](normalize-reads.md)
