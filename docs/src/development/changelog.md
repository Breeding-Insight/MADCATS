# Changelog

Notable changes by version. Measurements behind each change are in the
[development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md) on GitHub.

## 0.16.0

- **New optional, experimental command `call` (`madcats_call.py`).** Calls diploid and polyploid
  genotypes from a MADC and writes VCF 4.3 files. It accepts MADCs from `generate` and
  `filter-paralogs`, vendor DArT MADCs, and HapApp fixed-allele-ID MADCs. `--vcf` selects target
  variants, target variants plus additional SNPs within each tag, or microhaplotypes. Requires
  NumPy (`pip install 'madcats[call]'`), imported only when running this command so core MADCATS
  remains dependency-free. Marked experimental in 0.16.0, so its options, defaults, and VCF field
  names may change. See [madcats call](../commands/call.md).
- **Genotype model.** Ploidy is the only value the user must supply (`--ploidy`, `--ploidy-file`),
  and it can differ among samples. `call` estimates the overdispersion, background rate, allelic
  bias, and inbreeding from the MADC, and it can estimate a sample's allele frequencies from its
  most similar samples (`--no-neighbors` turns this off).
- **Sample selection.** `call --samples` and `--exclude-samples` call a subset of the samples in
  the MADC. `call` treats the other samples as absent from the table, so they do not contribute to
  the model parameters, allele frequencies, or neighbors.
- **Inbreeding coefficient.** `call --inbreeding` sets the center of the prior on `F` instead of
  estimating it, for tables with too few samples to estimate `F`.
- **Model fitting options.** `call --bias off` calls genotypes without an allelic bias, and
  `call --learning-markers` sets the number of markers used to estimate the model parameters
  and select neighbors (default 1,000).
- **VCF fields.** Each sample receives its most probable genotype (`GT`) with `GQ`, `MPP`, the
  posterior mean dosage (`DS`), and an outlier probability (`OP`). INFO reports `AC`, `AN`, `AD`,
  `DP`, a dosage-based `AF`, `PMC`, and `F`, plus `BIAS`, `EP`, and `EPQ` for biallelic target and
  all-site records. By default, no sample with reads is filtered (`--min-dp 1`, `--min-gq 0`). See
  [INFO Fields](../commands/call.md#info-fields) and
  [FORMAT Fields](../commands/call.md#format-fields).
- **Genome coordinates.** `call --genome-positions` writes records on the forward strand of the
  genome from each marker's chromosome, target position, and strand. Without it, `CHROM` is the
  marker and `POS` is a position in the Ref tag.

## 0.15.0

- **Adapter rows.** `generate --adapter SEQUENCE` lists the rows that contain the sequence that
  follows the right primer in the reads, in the QC JSON under `adapter_rows`. These rows come from
  products shorter than the tag, and some of them end before the target. The option does not change
  any row or count. See [Adapter Rows](../commands/generate.md#adapter-rows).
- **Right-primer start in the reference tags.** The reference-tag CSV accepts an optional
  `RightPrimerStartInTagSequence` column, the 1-based position in `RefSequence` where the right
  primer begins. `generate --remove-primers on` uses it for that marker and infers nothing, so
  MADCATS can now trim a panel with several amplicon lengths. The position may lie past the end of
  the tag. `generate` stops if `RefSequence` does not match `RightPrimerSequence` from that
  position. MADCATS trims a panel without the column as before. See
  [Right-Primer Start](../getting-started/input-formats.md#right-primer-start).
- **`design` reports every marker it cannot build.** `design` used to stop at the first such marker.
  It now checks all markers, prints the number that failed for each reason, and lists them in
  `OUTPUT.failed_markers.tsv`. The reason says, for example, that the left primer differs from the
  probe-design sequence by one base. `design` still writes no table when any marker fails.
- **Right-primer cuts near the end of a row.** `--remove-primers on` no longer removes a row's own
  bases in three cases. MADCATS cut a row when its last bases happened to match the start of a
  primer that begins more than 10 bases past the tag. It accepted a deletion at the end of a row
  from two matching primer bases, and now requires three. It also accepted a deletion that left the
  row's last base unread. These cases occur at markers whose right primer starts at or just past
  the end of the tag. A row that ends in 8 or more primer bases is now cut there even when a few
  bases at the expected position match the primer by chance. One case is cut less often than
  before: a row with a deletion longer than `--max-indel-length` keeps its primer bases when it
  holds fewer than 8 of them. With `RightPrimerStartInTagSequence`, the Alt row of a designed
  deletion longer than `--max-indel-length` can keep its primer bases. Setting `--max-indel-length`
  to at least the deletion's length trims more of these rows, but it also changes which reads the
  gapped alignment assigns.
- **`--leading-anchor` accepts only a sequence or `auto`.** `generate` and `infer-design` stop when
  the value is anything else. Before, a value such as `off` or `none` was used as the anchor, no
  read carried it, and the run assigned no reads.
- **Mixed-length panels.** `generate` now reads each marker's tag length from the reference-tag
  CSV, so a panel that mixes lengths (for example 71 bp and 109 bp) runs in one command. MADCATS
  assigns the reads of each tag length as in a single-length panel, so one run writes the same rows
  as one run per tag length. The QC JSON reports the marker pairs of different lengths that accepted
  the same reads. `--tag-length` is optional with `--reference-tags`, and `design` accepts a
  `TagLength` column in the probe design. A single-length panel is read as before. See
  [Mixed-Length Panels](../commands/generate.md#mixed-length-panels).
- **Deprecated `--primers` and `--probe-design` in `generate`.** `generate` still builds the panel
  from the DArT design files and prints a warning with the `design` command to run instead.
  MADCATS will remove both options in 0.16, so run `design` once and pass the reference-tag CSV
  with `--reference-tags`. See [`design`](../commands/design.md).
- **Caches are matched by FASTQ content.** Each cache now records the SHA-256 of its FASTQ, and
  `generate` reuses a cache only for a file with the same content. Before, a different FASTQ with
  the same sample ID, size and modification time was read from the old cache. `generate` does not
  reuse caches written by 0.14.0, so the first run with this version repeats the read pass.
- **Partial-read identity.** `generate` now applies `--min-identity` to the bases a partial read
  covers, for example allowing 16 mismatches in an 80 bp read at the default 80%. Before, the limit
  was rounded down twice and could be one lower (15 in that example). Tables change only where a
  partial read has exactly as many mismatches as the new limit allows.
- **Input checks.** `design` and `generate` now stop when the primer CSV's `VariantRef` and
  `VariantAlt`, given on the tag's strand, describe a different indel from the probe-design bracket.
  `generate` stops when `--reference-tags` is given with `--primers` or `--probe-design`, when
  `--qc-output` names the table or its variants file, including through a hard link, and when two
  FASTQs share one sample ID.
- **Sample names and provenance.** `--sample-name-field sample_id` now takes sample names from the
  `sample_id` column of the target metadata, as any field other than `targetid` does. Before,
  `sample_id` and `filename` gave the FASTQ stem. `--number-match-ids` now appears in the provenance
  line (`number_match_ids=on`) and in the QC parameters.

## 0.14.0

- **New optional command `filter-paralogs` (experimental).** It drops or flags MADC rows that a
  reference genome places at another locus, for panels where co-amplified paralogs inflate
  heterozygosity. It requires the `mappy` aligner (`pip install 'madcats[genome]'`), and its
  options and outputs may change. See [`filter-paralogs`](../commands/filter-paralogs.md).
- **`generate --remove-primers on` (default `off`).** MADCATS writes each row without its primers
  and sums the counts of rows that become identical. A row keeps its right primer when the cut
  would remove its target base, leave fewer than 10 bp, or merge it with a row of another allele
  group, and the QC JSON lists those rows. See
  [Removing Primers](../commands/generate.md#removing-primers).
- **Unresolved ends.** When a gapped alignment leaves fewer than 12 bp after its last gap, there
  are too few trailing bases to distinguish an indel from substitutions. `generate` now marks
  these rows `unresolved` (`unresolved=k` in `Variants`) and classifies them as `Other` when the
  target falls in the unresolved region. When reads extend at least 12 bp past the tag, MADCATS
  uses those downstream bases to resolve the alignment where possible. Default tables differ
  slightly from 0.13.0. See [Classification](../reference/evidence-model.md#classification).
- **Ref and Alt alignment ties.** When gapped alignments to the Ref and Alt tags need the same
  number of edits, `generate` now selects the alignment with fewer gaps, classifying Alt haplotypes
  with an indel adjacent to the target as `AltMatch`. MADCATS also derives `Variants` from the same
  alignment used for classification, and it writes an indel at base 1 or directly after a
  substituted base without an anchor base (`1:.>GG`).
- **Tiled markers (`--tile-groups auto|declared|off`, default `auto`).** When a read matches
  multiple tiled markers on the same amplicon, `generate` now credits it to each matching tile
  instead of dropping it as an ambiguous tie. `--tile-groups off` restores the 0.13.0 read
  assignment. See [Tiled Markers](../getting-started/input-formats.md#tiled-markers).
- **Leading anchor.** `--leading-anchor auto` now handles inline barcodes of different lengths.
  `--leading-anchor-mismatches 1` accepts an anchor with one substitution (the default `0` requires
  an exact match, as in 0.13.0). `infer-design --leading-anchor` now cuts raw reads in its fuzzy
  pass as well.
- **gzip level (`merge-pairs --gzip-level`, `generate --cache-gzip-level`, default 6).**
  `merge-pairs` now writes its merged FASTQs at gzip level 6 instead of 9, and `generate` does the
  same for the caches in `--cache-dir`. Both steps run faster, and the files are 4% to 6% larger.
  The level does not change the merged reads or the MADC, and the two options set it from 1
  (fastest) to 9 (smallest files).
- **Other changes.** MADC readers accept a header whose first column is not `AlleleID`, as in
  HapApp's fixed-allele-ID output. `validate` and `filter-paralogs` warn when a MADC contains
  negative read counts. The cache format is now 0.8.0, so existing caches rebuild once.
  `generate` also runs faster: three DArTag cohorts took 41% to 47% less time than with 0.13.0.
  This release also revises the CLI help text across subcommands.

## 0.13.0

- Removed the `madc_pipeline` compatibility module. Import `madcats` instead, as the bundled
  scripts already do.
- `--partial-read-mode` takes `on`/`off` like the other switches, and the old value `assign` still
  works as `on`, with a warning.
- Command-line help is clearer. Every command has a description, every option has help text, and
  usage lines name the program `madcats`.
- The docs site no longer publishes the development record (`docs/DEVELOPMENT.md`), which stays in
  the repository.
- A small simulated example project, with its true haplotypes and genotypes, is included in
  `examples/madcats-demo` and attached to each release as `madcats-demo.tar.gz`.
- The test suite checks that the command reference pages match each command's `--help`.

## 0.12.1

- Packaged for PyPI, so `pip install madcats` installs a `madcats` command.
- Each release comes with standalone binaries for Linux and macOS.
- New documentation site. The former README is now the development record, `docs/DEVELOPMENT.md`.
- Licensed under GPL-3.0-or-later.
- `generate`'s finalization (per-sample denoising and the pooled pass) runs across the `--jobs`
  workers. The selection is identical to the sequential passes. On a 44-run rhAmpSeq family the
  pooled pass alone had taken 1,123 s in one process.

## 0.12.0

- For raw DArT deliveries, `generate` and `infer-design` take `--leading-anchor SEQ|auto`. They
  cut reads where the common sequence ends, and runs on an undeclared constant prefix stop and name
  it.
- On the design route, a reconstructed tag must contain the bracketed variant, so primer occurrences
  in duplicated flanks are no longer candidates.
- The denoiser scales better. At distance 1, it finds parents by enumerating single-substitution
  neighbors once centroids outnumber them, fixing quadratic time at highly paralogous loci.
  Output is identical.

## 0.11.0

- With partial reads (`--partial-read-mode assign`, now `on`, the default), reads shorter than the
  tag count toward an allele that already passed the evidence rules and whose start they match,
  only when this cannot change an allele ratio.
  `--min-partial-length` defaults to tag length − 9. The experimental `extend` mode was removed.
- Classification and annotation share one reading per row (`row_reading`), so they cannot
  disagree.
- For freeze health, `normalize-reads --reuse-tags` scores frozen windows against the new run's
  reads.
- `window-scan --scan-draws` reports recommendation stability across seeded sample subsets.

## 0.10.0

- For undesigned indel recovery, reads that fail substitution-only identity get one gapped
  alignment under the same edit limit (`--gapped-rescue`, `--max-indel-length`), with substitution
  and gap limits that keep paralogs out and a bit-vector prescreen for speed.
- Target base read through the gapped alignment when that reading is cheaper and verified.
- Annotations (`--annotations on`, default) add `Variants` and `MarkerType` columns and the
  `OUTPUT.variants.csv` sidecar.
- The pooled denoising pass merges only into a same-allele parent, and credits or drops N-bearing
  tags, never emitting them.
- `window-scan` gains `--scan-seed` and `--generate-args`.
- Cache format 0.5.0 (caches rebuild once).

## 0.9.0

- Paired-end intake, with the `merge-pairs` command and pooled mates for dual-anchored designs.
- Multi-window tiling, with the `LocusGroup` column, `--group-routing nearest|covered`, and the
  check that tiles excise distinct windows.
- The `window-scan` command.
- `--primer-mismatches` default changed from 0 to 1.

## 0.8.3

- `normalize-reads` assigns anchors per locus, growing past `--anchor-length` only where prefixes
  collide.

## 0.8.2

- Uncomputed statistics columns emit `.` instead of blank cells.
- `--dart-preamble`, `--preamble-project` and `--sample-lookup` for HapApp-compatible output.

## 0.8.1

- `normalize-reads --reuse-tags` freezes window placement across runs.
- Auto placement penalizes tandem repeats (`--str-penalty`).

## 0.8.0

- The `normalize-reads` command for bidirectional, variable-start platforms such as AgriSeq.

## 0.7.0

- Indel markers and degenerate (IUPAC) primers, with one general window rule for SNPs, insertions,
  deletions and homopolymer shifts, and tags built as primer overlay plus genomic suffix.

## 0.5.0

- Evidence model redesign, with reproducibility (primary), depth and optional quality routes,
  combined by OR. Flags renamed so old commands stop with an error:
  - `--min-quality-support` → `--quality-min-clean-reads` (route now off by default)
  - `--novel-min-reads-per-sample` / `--novel-min-samples` → `--reproducible-min-reads` /
    `--reproducible-min-samples`
  - `--depth-min-reads` added
  - `--allele-catalog` / `--known-only` removed (now downstream HapApp responsibilities)
- Per-sample processing 7.1x faster through memoized assignment decisions.

## Earlier

- `infer-design` for panels without a primer file.
- 0.3.x–0.4.x brought quality-gated discovery and the exploratory audits that motivated 0.5.0.
- The tool was renamed from `madc_pipeline` to MADCATS, with `madc_pipeline.py` kept as a
  compatibility shim until 0.13.0.
