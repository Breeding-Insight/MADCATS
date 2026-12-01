# Paired-End Reads and Tiling

MADCATS does not detect paired-end layouts automatically. Check how reads are arranged for your
assay and select the corresponding intake workflow.

## Overlapping Pairs: Merge

When the target fragment is shorter than R1 + R2 (for example, GT-seq PE100 across 130–200 bp
amplicons, or rhAmpSeq), merge the read pairs first:

```bash
madcats merge-pairs \
  --fastq-dir raw/ \
  --out-dir merged/ \
  --jobs 8
```

`merge-pairs` reverse-complements R2 and evaluates candidate overlaps from longest to shortest. The
merged fragment consists of R1's leading bases, the overlap consensus, and R2's trailing bases. When
reads extend past the amplicon into adapter sequence (read-through), the adapter tail falls outside
the overlap and is automatically removed, so no separate adapter trimming is needed. Any base
disagreements within the overlap are resolved by selecting the base with the higher Phred quality
score.

`--unmerged` controls how pairs without a valid overlap are handled:

| Value | Behavior |
|-------|----------|
| `r1` (default) | Keep the R1 read |
| `pool` | Keep both mates as separate single-end reads |
| `drop` | Discard the pair |

`merge-pairs` verifies that paired reads share matching read IDs and stops with an error if mate
names or read counts disagree.

On a synthetic paired-end truth set with modeled adapter read-through, 100% of 513,715 pairs merged
with 98.6% molecular count recovery.

## Non-Overlapping Pairs: Pool

Dual-anchored capture designs (such as Flex-Seq, where R1 anchors the left probe and R2 anchors the
right probe) generate mates covering opposite ends of a larger fragment. Because the mates do not
overlap, they cannot merge, and pooling them as separate single-end reads cannot double-count a
window. Concatenate both mates into one FASTQ per sample (as used in the cranberry Flex-Seq
benchmark) and process the combined file with `normalize-reads`. If a library contains a mix of
overlapping and non-overlapping pairs, `merge-pairs --unmerged pool` merges overlapping pairs while
retaining unmerged mates as separate single-end reads.

## Multi-Window Tiling

When a target fragment spans more than one window length, multiple markers can tile the same
physical locus. Add a `LocusGroup` column to the probe-design file to declare these markers as a
tile group:

```
MarkerName	TargetSequence	LocusGroup
amp17_snp1	ACGT...[C/T]...ACGTACGT...	amp17
amp17_snp2	ACGT...C...ACG[A/G]TACGT...	amp17
```

All tiles in a `LocusGroup` must share the same Ref expansion sequence (validated when the panel is
loaded). `normalize-reads` locates each read to the locus group and uses `--group-routing` to assign
it to member windows:

| Mode | Behavior | Use when |
|------|----------|----------|
| `nearest` (default) | Assigns each read to the single fully covered tile whose window center is closest to the read's center | Reads are short relative to tile spacing |
| `covered` | Excises a window for every member tile that the read fully covers | Reads span multiple tiles (e.g., merged fragments) |

Use `--group-routing covered` with merged full-span fragments. Because full-span fragments all share
the same amplicon center, `nearest` sends nearly every read to a single tile (on the GT-seq
benchmark, one tile captured almost all depth at 163 of 164 tiled loci). In both modes, each window
counts a given fragment at most once.

During fresh window placement, `normalize-reads` ensures tiles in a group excise distinct window
sequences so reads do not tie ambiguously during assignment. The QC JSON lists adjusted tiles under
`locus_groups.window_dedup_nudged`.

## Putting It Together

The recipe validated on GT-seq is to merge, normalize against a frozen panel with tile rows, and
generate.

```bash
madcats merge-pairs --fastq-dir raw/ --out-dir merged/ --jobs 8

madcats normalize-reads \
  --probe-design markers_with_tiles.tsv \
  --fastq-dir merged/ \
  --out-dir normalized/ \
  --reuse-tags frozen_panel.csv \
  --group-routing covered \
  --tag-length 81 \
  --jobs 8

madcats generate \
  --fastq-dir normalized/ \
  --fastq-glob "*.fastq" \
  --reference-tags normalized/window_reference_tags.csv \
  --tag-length 81 \
  --output project_MADC.csv
```

Against an independent truth VCF, original markers reproduced the R1-only accuracy (98.80%) on the
same cells, while the added tiles contributed 54% more truth-validated genotype calls at 98.43%.

On the cranberry Flex-Seq capture benchmark, pooled mates with a three-tile panel and `covered`
routing gave 3.7x the callable genotypes of a single-window R1 run, at higher concordance.
