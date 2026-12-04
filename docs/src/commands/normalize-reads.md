# madcats normalize-reads

Normalize bidirectional, variable-start amplicon reads into pipeline-ready pseudo-tag FASTQs plus a
window panel.

## Synopsis

```bash
madcats normalize-reads --probe-design <FILE> --fastq-dir <DIR> --out-dir <DIR> [OPTIONS]
```

## Description

Because `generate` expects every read to start at a fixed anchor, platforms such as AgriSeq (Ion
Torrent) and Flex-Seq require normalization before counting. `normalize-reads` converts
bidirectional or variable-start reads into fixed-length windows:

1. Builds a k-mer lookup table (`--kmer-size`) from the probe-design targets, locates each read to
   its candidate locus, and re-orients it to the forward strand.
2. Excises a fixed-length window (`--tag-length`) surrounding the target variant.
3. Writes one normalized FASTQ per sample to `--out-dir` along with a matching window
   reference-tags CSV and QC report.

Once normalized, reads conform to the standard geometry expected by `generate`.

Because `normalize-reads` learns window boundaries from read coverage, running it fresh on a new
batch can shift window placement across runs. For every subsequent run of the same panel, pass the
baseline panel CSV via `--reuse-tags` so microhaplotype sequences remain directly comparable across
batches (see [AgriSeq and Other Non-Primer-Started Reads](../tutorials/agriseq.md)).

Markers that share a `LocusGroup` in the probe design represent tiles of the same physical locus.
`normalize-reads` locates reads to the group as a whole and uses `--group-routing` to assign each
read to one or more member windows, ensuring distinct window sequences during fresh placement.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--probe-design <FILE>` | Probe/marker design TSV or CSV with bracketed variants |
| `--fastq-dir <DIR>` | Folder containing one raw FASTQ(.gz) per sample |
| `--out-dir <DIR>` | Folder for the normalized per-sample FASTQs |

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--fastq-glob <GLOB>` | `*` | FASTQ filename glob within `--fastq-dir` |
| `--tag-length <INT>` | 41 | Excised window length. Shorter windows lose fewer reads to indels on indel-prone chemistries |
| `--window-placement <MODE>` | `auto` | `auto` learns each marker's window from observed read coverage (an extra pass), while `center` needs no read data. With `--reuse-tags`, `auto` scores the frozen windows instead and `center` skips that |
| `--anchor-length <INT>` | 12 | Minimum assignment-anchor prefix length. Anchors grow per locus only where window prefixes collide, and the anchor never includes the variant |
| `--reuse-tags <FILE>` | none | Window reference-tags CSV from a previous run to reuse verbatim, freezing placement |
| `--group-routing <MODE>` | `nearest` | For reads covering several tiles of one `LocusGroup`, `nearest` feeds one tile and `covered` feeds every tile the read fully covers |
| `--str-penalty <FLOAT>` | 0.002 | Auto-placement coverage penalty per tandem-repeat bp (unit sizes 1–3) beyond 4 in a window. `0` disables |
| `--kmer-size <INT>` | 21 | k-mer length for locating reads against the design targets |
| `--jobs <INT>` | up to 4 | Samples processed in parallel |
| `--output-tags <FILE>` | `OUT_DIR/window_reference_tags.csv` | Window reference-tags CSV |
| `--report <FILE>` | `OUT_DIR/normalize_reads.qc.json` | QC/provenance JSON |

## Examples

### First run of a panel

```bash
madcats normalize-reads \
  --probe-design markers.tsv \
  --fastq-dir raw_fastqs/ \
  --out-dir normalized/ \
  --jobs 8
```

### Later runs: freeze windows

```bash
madcats normalize-reads \
  --probe-design markers.tsv \
  --fastq-dir raw_fastqs_run2/ \
  --out-dir normalized_run2/ \
  --reuse-tags normalized/window_reference_tags.csv \
  --jobs 8
```

### Merged paired-end fragments with tiles

```bash
madcats normalize-reads \
  --probe-design markers_with_tiles.tsv \
  --fastq-dir merged/ \
  --out-dir normalized/ \
  --tag-length 110 \
  --group-routing covered
```

## Output

| File | Contents |
|------|----------|
| `OUT_DIR/<sample>.fastq` | Excised, forward-oriented windows per sample |
| `OUT_DIR/window_reference_tags.csv` | Window panel for `generate --reference-tags` |
| `OUT_DIR/normalize_reads.qc.json` | Read fates, per-marker windows, `locus_groups`, and `freeze_health` when reusing tags |

## Tips

1. Pass the same `--tag-length` to `generate`. It must match the excised window length.
2. Use `--fastq-glob "*.fastq"` in `generate` so it reads only the normalized files.
3. With `--reuse-tags`, the command checks every row of the frozen panel against the design. It
   rejects rows that only partly match, and panels that contain two identical windows.
4. With `--reuse-tags`, the QC (`freeze_health`) compares each frozen window's coverage on this run
   with the window fresh placement would pick, and lists markers that lose more than ten points.

## See Also

- [madcats window-scan](window-scan.md) to choose `--tag-length`
- [madcats merge-pairs](merge-pairs.md) for paired-end intake
- [AgriSeq tutorial](../tutorials/agriseq.md)
