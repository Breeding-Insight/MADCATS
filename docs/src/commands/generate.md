# madcats generate

Generate a MADC microhaplotype count table from per-sample FASTQs and a panel.

## Synopsis

```bash
madcats generate --fastq-dir <DIR> --reference-tags <FILE> --output <FILE> [OPTIONS]
```

## Description

`generate` produces the MADC count table used by downstream filtering, validation, and genotype
calling commands. It runs in seven sequential stages matching the option groups below:

1. Load the panel definition from a reference-tag CSV and discover one FASTQ file per sample.
2. Assign each read to its target locus using its left-primer or anchor prefix, extract the
   fixed-length tag, and accept reads meeting `--min-identity` against the marker's canonical Ref or
   Alt tag. Reads that fail the substitution-only check for all candidate markers receive one banded
   gapped alignment under the same edit limit so undesigned indels are recovered. When a read
   matches multiple tiled markers from the same amplicon, MADCATS credits it to each matching tile
   and drops other ties as ambiguous. Reads shorter than the tag length are credited to a
   full-length allele whose prefix they match unambiguously. For longer reads, MADCATS retains the
   downstream bases following each tag for Stage 6 and caches per-sample results.
3. Count exact tag sequences per sample.
4. Evaluate the evidence rules. Canonical Ref and Alt rows are always reported, while novel
   sequences are reported only if they pass at least one enabled evidence route.
5. Denoise counts. Within each sample, rare sequences within one substitution of a much more
   abundant parent are absorbed into that parent. A pooled pass then merges evidence-failing
   sequences into a protected or canonical parent carrying the same target allele.
6. Classify each row as Ref, Alt, RefMatch, AltMatch, or Other and annotate its variants against the
   Ref tag. If a row's target falls in an unresolved end, MADCATS re-evaluates it using the
   downstream bases that extend past the tag.
7. Write the MADC table, the QC/provenance JSON, and the variants sidecar CSV.

See the [Evidence Model](../reference/evidence-model.md) for a detailed description of stages 2–6.

> **Process a cohort in one invocation.** The reproducibility route counts supporting samples
> within the run, so splitting a cohort into batches weakens discovery. `--cache-dir` makes
> re-running one large invocation cheap.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--fastq-dir <DIR>` | Folder containing one FASTQ(.gz) per sample |
| `--output <FILE>` | MADC CSV to write |
| `--reference-tags <FILE>` | Reference-tag CSV that defines the panel. Run [`design`](design.md), [`infer-design`](infer-design.md), or [`normalize-reads`](normalize-reads.md) to write this CSV |

## Panel and Samples (stage 1)

| Option | Default | Description |
|--------|---------|-------------|
| `--fastq-glob <GLOB>` | `*` | FASTQ filename glob within `--fastq-dir` |
| `--target-metadata <FILE>...` | `targets_*.csv` in the FASTQ folder | Target-manifest CSV(s) for sample metadata |
| `--sample-name-field <FIELD>` | `targetid` | Target-metadata column whose unique values name the sample columns. The default, `targetid`, is the FASTQ stem |
| `--sample-lookup <FILE>` | none | Two-column CSV/TSV mapping FASTQ-derived ids to sample names. Every run sample needs an entry |
| `--tag-length <INT>` | no check | Tag length in bp that every marker must have. `generate` stops with an error if any marker in the reference-tag CSV has a different tag length. See [Mixed-Length Panels](#mixed-length-panels) |
| `--primers <FILE>`, `--probe-design <FILE>` | none | Deprecated and will be removed in 0.16. Until then, `generate` builds the panel from the DArT design files and prints the [`design`](design.md) command to run instead |

## Read Assignment (stage 2)

| Option | Default | Description |
|--------|---------|-------------|
| `--min-identity <FLOAT>` | 0.80 | Minimum substitution-only identity to the marker's Ref or Alt tag. Gapped rescue alignments use the same edit limit |
| `--leading-anchor <SEQ\|auto>` | none | Constant sequence preceding the amplicon in raw deliveries (for DArT, `GATGGATCCAGTGC`). MADCATS cuts each read immediately after the anchor, which must end within 40 bp beyond the anchor's length. `auto` detects the prefix from up to 24 FASTQ files (with only one or two files, the detected prefix may include sample barcode bases and MADCATS prints a warning). The value must be a sequence of A, C, G and T, or `auto`. Any other value, such as `off` or `none`, stops with an error. Omit the option for no anchor |
| `--leading-anchor-mismatches {0,1}` | 0 | Substitutions allowed in the leading anchor. `0` requires an exact match (matching 0.13.0). With `1`, reads without an exact anchor match are cut after their unique one-substitution match and tallied as `reads_leading_anchor_mismatch`. Anchors shorter than 12 bp always require an exact match |
| `--primer-mismatches {0,1}` | 1 | Mismatches allowed when matching a read's start to a left primer or assignment anchor. Setting `0` drops reads from Match haplotypes that carry a SNP inside the primer or anchor |
| `--gapped-rescue {on,off}` | `on` | Rescue indel reads via gapped alignment and classify targets and `Variants` through accepted gaps. With `off`, indel rows are read at fixed offsets and may receive the wrong category (see [Classification](../reference/evidence-model.md#classification)) |
| `--max-indel-length <INT>` | 10 | Maximum gap length (alignment band width) allowed during gapped alignment |
| `--tile-groups {auto,declared,off}` | `auto` | Credit reads matching multiple tiled markers from the same amplicon to each matching tile instead of dropping them as ambiguous ties. `auto` links declared `LocusGroup` tiles and detects undeclared tiles, `declared` links only declared groups, and `off` disables tile linking (see [Tiled Markers](../getting-started/input-formats.md#tiled-markers)) |
| `--partial-read-mode {on,off}` | `on` | Credit reads shorter than the marker's tag to a single evidence-passing full-length allele whose prefix they match, provided the read is longer than any prefix shared by two alleles at that locus. `off` discards partial reads |
| `--min-partial-length <INT>` | the marker's tag length − 9 | Minimum length for a partial read to be salvaged |
| `--cache-dir <DIR>` | none | Directory for reusable per-sample assignment caches |
| `--cache-gzip-level <INT>` | 6 | gzip compression level of the caches written to `--cache-dir`, from 1 (fastest) to 9 (smallest files). The level changes the run time and the cache size, not the results, and `generate` reuses a cache written at any level |
| `--jobs <INT>` | up to 4 | Number of samples processed in parallel (also parallelizes denoising) |

## Evidence (stage 4)

| Option | Default | Description |
|--------|---------|-------------|
| `--min-global-count <INT>` | 1 | Minimum total reads across the project required for a novel allele |
| `--reproducible-min-reads <INT>` | 10 | Minimum reads per supporting sample for the reproducibility route |
| `--reproducible-min-samples <INT>` | 2 | Minimum supporting samples required by the reproducibility route (`0` disables the route) |
| `--depth-min-reads <INT>` | 30 | Reads within a single sample sufficient to establish a novel allele via the depth route (`0` disables) |
| `--quality-min-clean-reads <INT>` | 0 | Project-wide clean reads required to establish a novel allele via the quality route (`0` disables) |
| `--discovery-min-quality {10,20,30,40}` | 20 | Minimum Phred score every tag base must meet for a read to count as clean |
| `--min-supporting-freq <FLOAT>` | 0 | Minimum fraction of a sample's locus reads required before that sample supports a sequence via the reproducibility or depth route |

## Denoising (stage 5)

| Option | Default | Description |
|--------|---------|-------------|
| `--denoise-distance {0,1,2}` | 1 | Maximum Hamming distance (in substitutions) between a rare sequence and its parent during per-sample denoising (`0` disables) |
| `--global-denoise-distance {0,1,2}` | 1 | Maximum Hamming distance allowed during the pooled same-allele merge (`0` disables) |
| `--denoise-alpha <FLOAT>` | 2.0 | UNOISE2 abundance-skew exponent |

## Output (stages 6–7)

| Option | Default | Description |
|--------|---------|-------------|
| `--qc-output <FILE>` | `OUTPUT.qc.json` | Path for the QC/provenance JSON report |
| `--annotations {on,off}` | `on` | Repurpose `PICSnp` as `Variants` and `AvgPIC` as `MarkerType`, and write `OUTPUT.variants.csv`. `off` restores the exact vendor header and omits the sidecar |
| `--remove-primers {on,off}` | `off` | Trim primer sequences from emitted rows and sum counts for rows that become identical (requires `--annotations on`, see [Removing Primers](#removing-primers)) |
| `--number-match-ids` | off | Append stable per-file serial numbers to Match and Other `AlleleID`s |
| `--adapter SEQUENCE` | none | List the rows that contain this sequence in the QC JSON, without changing any row or count (see [Adapter Rows](#adapter-rows)) |
| `--dart-preamble` | off | Prepend the seven vendor-style starred preamble rows expected by HapApp |
| `--preamble-project <STR>` | output name before its first dot | Project or service label written in the first preamble row |

## Removing Primers

By default, each row's `AlleleSequence` contains the full tag as sequenced, starting with the left
primer. When the amplicon is shorter than the tag length plus the right primer, the tag also ends
with leading bases of the right primer. Because primer bases come from the assay oligos rather than
biological variation in the sample, `--remove-primers on` removes them before writing the table:

- **Left primer.** MADCATS strips the exact length of `LeftPrimerSequence` from the start of every
  row. Because read assignment does not allow indels inside the left primer, this boundary is exact.
- **Right primer.** `generate` infers the right-primer start position directly from the panel
  definition. On platforms with a uniform amplicon length (such as DArTag), tags that reach the
  right primer share a consistent amplicon length. Because an upstream indel shifts where the right
  primer begins, MADCATS cuts each row where its alignment to the Ref tag reaches the right primer,
  so trimmed rows at the same marker can differ in length. When the reference-tag CSV gives a
  marker's `RightPrimerStartInTagSequence`, MADCATS uses that position and infers nothing for the
  marker. See [Right-Primer Start](../getting-started/input-formats.md#right-primer-start).
- **Merged rows.** Rows within the same allele group that become identical after primer removal are
  merged into a single row with summed read counts. Most merged pairs differed only within a primer
  region.
- **Annotations.** `ClusterConsensusSequence`, `Variants`, `MarkerType`, and the variants sidecar
  all reflect the trimmed sequences, with 1-based positions starting at the first base after the
  left primer.

Primer removal applies only when writing the output table. Read assignment, counting, denoising,
and allele classification still run on the full tags exactly as with `--remove-primers off`. No
reads are gained or lost, and no reads move between target allele groups.

Important considerations before enabling `--remove-primers on`:

- **The panel must contain physical primer sequences.** In panels built by `infer-design`,
  `normalize-reads`, or from a vendor MADC, `LeftPrimerSequence` is an assignment anchor whose
  length may differ from the physical primer. Enabling primer removal on those panels strips the
  anchor instead. Use `--remove-primers on` only with a reference-tag CSV from `design`, because
  `design` copies the physical primer sequences from the DArT primer CSV.
- **The right primer is trimmed only where detected.** The QC JSON reports the inferred amplicon
  length and per-marker outcomes under `primer_removal`. If a panel lacks a uniform amplicon length
  or its tags end before the right primer, rows lose their right primer only when a short product
  brings either the full right primer or at least its first 10 bp into the tag. To trim such a
  panel, give each marker's `RightPrimerStartInTagSequence` in the reference-tag CSV. The QC JSON
  counts those markers as `supplied` under `markers_by_right_primer`.
- **Right-primer cuts are estimates.** Evaluated against full-length reads on pecan and sweetpotato
  DArTag cohorts, 99.4% and 99.2% of reads belonged to rows cut at the exact primer boundary. Rare
  misplaced cuts are usually caused by an indel within ~5 bp of the right primer, which appears as
  substitutions in a fixed-length tag. An insertion read this way costs the row some of its own
  bases, up to the number inserted, and a deletion leaves primer bases in the row. In simulated
  rows, insertions up to about 12 bases before the right primer were sometimes read this way.
- **Trimming of designed indel markers is tested on simulated rows only.** With
  `RightPrimerStartInTagSequence`, the Alt row of a designed deletion longer than
  `--max-indel-length` can keep its primer bases. Setting `--max-indel-length` to at least the
  deletion's length trims more of these rows, but it also changes which reads the gapped alignment
  assigns. None of the real panels we ran has a designed indel whose tags reach the right primer,
  so check these rows against known sequences. The simulation figures are in the
  [development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md).
- **Protective retention rules.** A row keeps its right primer whenever trimming would remove the
  base used to classify its target allele (even if that base overlaps the primer) or leave fewer
  than 10 bp. Rows with an unread target have no target base to protect and are trimmed wherever
  their right primer is found. The QC JSON tracks these counts, and `rows_right_primer_removed`
  includes canonical Ref and Alt rows even at markers with zero reads.
- **Rows from different allele groups are never merged.** If trimming the right primer would make
  rows from different allele groups (Ref/RefMatch, Alt/AltMatch, or Other) identical, non-canonical
  colliding rows retain their right primer and remain separate so reads never move between target
  alleles. The QC JSON records these events under `rows_right_primer_kept_collision`, while
  canonical Ref and Alt rows are still trimmed.
- **Rows that keep their right primer are reported.** The table does not mark these rows, so
  `generate` prints how many rows kept their right primer, and for which reason, when it finishes.
  The QC JSON lists each row under `primer_removal.rows_right_primer_kept` with its marker,
  `AlleleID`, sequence as written, and reason (`target`, `short`, or `collision`). On the pecan,
  alfalfa, and sweetpotato DArTag cohorts, fewer than 0.2% of rows kept their right primer.
- **Trimmed tables are incompatible with untrimmed allele databases.** Any tool that matches full
  `AlleleSequence` strings requires the same primer setting on both sides (including `validate`
  against a vendor MADC). In particular, HapApp matches whole sequences against its allele database:
  passing a primer-trimmed table to a database built from untrimmed tables causes HapApp to assign
  brand-new fixed IDs for every allele while carrying over untrimmed Ref and Alt sequences. Keep one
  consistent setting across all projects that share a HapApp database.
- **Requires `--annotations on`.** Because `Variants` records how each trimmed row was aligned and
  classified, `generate` stops with an error if `--remove-primers on` is combined with
  `--annotations off`. Downstream steps that drop annotation columns (such as HapApp's
  fixed-allele-ID table) discard that record, so retain the original MADC and its variants sidecar.
- **Downstream variable-length compatibility.** `BIGr::madc2vcf_targets` and `BIGr::madc2vcf_all`
  successfully processed a primer-trimmed pecan table in HapApp's fixed-allele-ID format, whereas
  `BIGr::madc2vcf_multi` did not produce a VCF because polyRAD truncates every row at a marker to
  the shortest row's length. `filter-paralogs` has not yet been evaluated on primer-trimmed tables,
  where shorter sequences are harder to place uniquely on a reference genome.

## Adapter Rows

A product that is shorter than the tag does not fill it. The read continues through the right primer
into the adapter, so the row holds adapter bases and often a run of `G` after them. Such a row can
end before the target. The base at the target position is then not from the sample.

`--adapter SEQUENCE` lists these rows. Give the sequence that follows the right primer in the reads,
at least 8 bases. For DArTag reads this is `ACCGATCTG`. `generate` searches each row as the table
shows it, after the left primer, and writes what it finds to the QC JSON under `adapter_rows`:

- `rows`, `reads` and `markers`: the rows that hold the sequence, their reads, and their markers
- `rows_target_not_before_adapter` and `reads_target_not_before_adapter`: the rows whose designed
  target position is at or after the adapter, so the row cannot show the target
- `rows_listed`: each row's marker, `AlleleID`, sequence, the 1-based position of the adapter, its
  reads, and `target_before_adapter`
- `markers_with_adapter_in_design`: the markers whose own Ref or Alt row holds the sequence.
  `generate` does not search these, because there the sequence belongs to the design

The option only reports. It does not change any row, count or category, and `generate` reuses its
caches when you add it. Decide downstream whether to drop the listed rows.

A longer sequence matches less often by chance. With equal base frequencies, an 8-base sequence is
expected about 7 times in 10,000 rows of 50 bases, and a 9-base sequence about twice.

Two limits apply:

- `target_before_adapter` compares positions only. In a short product the right primer sits before
  the adapter, and the target position can fall inside that primer. The row then reports `true`
  although it does not show the target.
- With `--remove-primers on`, a row that MADCATS cut before the adapter no longer holds it and is
  not listed.

## Mixed-Length Panels

A panel can mix tag lengths, for example 71 bp and 109 bp markers from two design rounds. The
reference-tag CSV holds each marker's tags, so `generate` reads each marker's tag length from the
file and processes the whole panel in one run.

MADCATS assigns the reads of each tag length separately, exactly as it would in a single-length
panel. A mixed-length run therefore writes the same rows as one run per tag length with the same
settings, including the same `--leading-anchor` (with `auto`, pass the detected anchor to the
separate runs, since each length alone may detect a different one or none):

- **Each read is cut once per tag length.** The 71 bp markers see the first 71 bases of a read and
  the 109 bp markers see the first 109, so every row has its marker's tag length.
- **`--min-identity` scales with the tag.** The default 0.80 allows 14 mismatches on a 71 bp tag and
  21 on a 109 bp tag.
- **A read can count at both lengths.** A 100 bp read is a full tag for a 71 bp marker and a partial
  read for a 109 bp marker. When markers of both lengths accept a read, each of them gets it, as in
  two separate runs. The QC JSON counts the read once and reports the second credit under
  `cross_length_extra_credits_full_length` or `cross_length_extra_credits_partial`. These are
  read-pass counts: a partial credit becomes a count only if the partial-read stage accepts it
  (`partial_reads_added_to_counts`).
- **Tiled markers are linked within each tag length.** Tiles and `LocusGroup` declarations of one
  length do not change how the other length is assigned.
- **`--remove-primers on` infers one amplicon length per tag length.** A marker with a
  `RightPrimerStartInTagSequence` uses its own position.

**Markers of two lengths that accept the same reads.** Separate runs count a read for every marker
that accepts it, even when the two markers are different loci such as paralogs or homeologs. A
single-length panel holding both markers would give the read to the closer one instead. After the
run, `generate` lists the marker pairs of different tag lengths that accepted the same reads, under
`mixed_tag_lengths.shared_read_pairs` in the QC JSON. Each pair gives its relation (declared in one
`LocusGroup`, the shorter tag is the start of the longer one, or the tags differ), the reads both
markers accepted at full length, and each marker's full-length credits over all samples. With
partial reads on, it also gives the reads that at least one of them accepted as a partial read, and
each marker's partial credits. All of these are read-pass counts, taken before N reads are resolved,
partial reads are accepted, and sequences are denoised, so a pair never shares more reads than
either marker has. The list changes no count. Identical tag starts do not prove that two markers
read one locus, so check the undeclared pairs against the panel design.

The provenance line and the QC JSON list every tag length (`tag_length=71/109` in the provenance
line). A single-length panel is read as before. `infer-design`,
`normalize-reads`, and `window-scan` still build single-length panels.

## Output Differences From 0.13.0

Running with `--tile-groups off` restores the 0.13.0 read-assignment behavior. However, three
classification and annotation improvements are always active in 0.14.0:

- **Unresolved ends and read continuation.** Rows whose trailing bases have a cheaper but unverified
  gapped alignment are now marked `unresolved` (and classified as `Other` if the target falls in the
  unresolved region), unless downstream bases past the tag settle the alignment. This affects
  2.2–3.2% of rows across the four benchmark cohorts (see
  [Classification](../reference/evidence-model.md#classification)). Because pooled denoising groups
  rows by target allele category, a small number of adjacent rows can also shift counts slightly.
- **Fewer-gap tie-breaking.** When gapped alignments to the Ref and Alt tags have identical edit
  distances, MADCATS now selects the alignment with fewer separate gaps. This reclassifies
  0.03–0.10% of rows from `RefMatch` or `Other` to `AltMatch`.
- **Alt-derived variant annotations.** Rows classified from the Alt tag alignment now report their
  `Variants` directly from that alignment (in Ref tag coordinates) so the category and variant
  annotations always agree on the target base.

The provenance header and QC JSON metadata fields also reflect the 0.14.0 format.

## Examples

### DArTag with a reference-tag panel

```bash
madcats generate \
  --fastq-dir fastqs/ \
  --reference-tags reference_tags.csv \
  --cache-dir work/cache \
  --jobs 8 \
  --output results/project_MADC.csv
```

### Raw DArT delivery, HapApp-ready output

```bash
madcats generate \
  --fastq-dir raw_fastqs/ \
  --reference-tags reference_tags.csv \
  --leading-anchor auto \
  --dart-preamble \
  --sample-lookup sample_names.csv \
  --output results/project_MADC.csv
```

### High-depth AgriSeq after normalization

```bash
madcats generate \
  --fastq-dir normalized/ \
  --fastq-glob "*.fastq" \
  --reference-tags normalized/window_reference_tags.csv \
  --tag-length 41 \
  --min-supporting-freq 0.10 \
  --output results/project_MADC.csv
```

### Stricter discovery

```bash
madcats generate ... --reproducible-min-reads 20
```

### Exhaustive discovery

With every route disabled, `generate` writes every sequence with at least `--min-global-count`
reads:

```bash
madcats generate ... --reproducible-min-samples 0 --depth-min-reads 0 --quality-min-clean-reads 0
```

## Output

| File | Contents |
|------|----------|
| `OUTPUT` | MADC table, described in [Output Formats](../reference/output-formats.md) |
| `OUTPUT.qc.json` | Parameters, provenance, per-sample read accounting |
| `OUTPUT.variants.csv` | One variant event per line (`--annotations on`) |

With `--remove-primers on`, all three describe the rows without their primers.

`OUTPUT.qc.json` and `OUTPUT.variants.csv` append to the full output name, so `--output MADC.csv`
writes `MADC.csv.qc.json` and `MADC.csv.variants.csv`.

## Tuning by Depth

Evidence thresholds are absolute read counts, so they do not scale with sequencing depth.

| Depth regime | Recommendation |
|--------------|----------------|
| Low (~60x) and standard DArTag depth | Defaults |
| Very high (above ~500x per sample per marker) | `--min-supporting-freq 0.10` |
| Unreplicated designs relying on the depth route | Consider `--min-supporting-freq 0.01` |
| Low-depth diploid, more sensitivity needed | `--reproducible-min-reads 5 --depth-min-reads 15 --min-supporting-freq 0.10`, confirming extra rows by segregation or replicates |

## See Also

- [Evidence Model](../reference/evidence-model.md)
- [Output Formats](../reference/output-formats.md)
- [madcats validate](validate.md)
