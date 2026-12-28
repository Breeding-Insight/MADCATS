# MADCATS development reference

**Marker-Anchored Discovery and Counting of Alleles from Targeted Sequencing**

> This long-form development record holds design rationale, version-by-version
> changes, and the measurements behind every default. It was the project README
> through 0.12.1. For installation and everyday usage, start with the
> [README](../README.md) or the [documentation site](https://madcats.readthedocs.io).
> Command examples below use `python3 madcats.py`. After `pip install madcats`
> the same commands run as `madcats <command>`.

A platform-independent tool for recovering design-specified alleles and
discovering additional alleles from targeted sequencing reads, with MADC
and VCF-ready output. `madcats.py` uses only Python 3's standard library,
exposes all analysis thresholds on the command line, and writes a QC and
provenance JSON beside every result. (The name also reflects the tool's
origins as a FASTQ-to-MADC workflow, where MADC denotes the Missing
Allele Discovery Counts format.)

**A prior MADC is not an input to the workflow.** Generation uses the FASTQs
plus the assay design, either the DArTag primer/probe files or a
platform-neutral Ref/Alt tag manifest.

Every generation run consumes one panel definition, a platform-neutral
reference-tag CSV holding each marker's primer-started, fixed-length Ref and
Alt tag sequences. Three routes produce that definition, differing only in
which inputs they require:

1. **Design route** (`design` command). It takes the vendor's primer CSV
   plus the bracket-notation probe-design file and reconstructs the tags
   deterministically from these design files alone, with no sequencing
   data involved. Use when both files are available. It is the reference
   implementation for validating the other routes. A tag is the
   primer-started window that carries the bracketed variant, so a primer
   occurrence in a duplicated flank that never reaches the variant is not
   a candidate (the pecan 3K panel has one such marker, which this route
   reported as ambiguous before the rule). Any DArT
   marker table with `MarkerName` and a bracket-notation `TargetSequence`
   serves as the probe design, extra markers and columns included.
   Raw DArT deliveries (older orders) keep an inline barcode and the
   library's common sequence `GATGGATCCAGTGC` in front of every amplicon.
   `--leading-anchor GATGGATCCAGTGC` cuts each read where that sequence
   ends (it must end within 40 bases beyond its own length) and counts
   reads without it as `reads_no_leading_anchor`. With
   `--leading-anchor-mismatches 1` (0.14.0; the default is `0`), a read with no
   exact copy is cut after its one placement within a single substitution
   and counted as `reads_leading_anchor_mismatch`. Preprocessed deliveries
   are primer-started and need no anchor. The anchor is part of the cache
   key and the provenance line. `infer-design` takes `--leading-anchor`
   as well, so the primer-free route reads raw deliveries too. Both commands
   check a sample of the FASTQs (up to 24, spread across the run) before
   any read pass. When almost no read starts with a panel tag but most
   carry one after a constant prefix, the run stops and names that prefix
   (the suffix that the sampled files' prefixes share),
   and `--leading-anchor auto` applies the detected sequence instead,
   recording it in the QC as detected.
2. **Vendor-MADC bootstrap** (`scripts/madc_to_reference_tags.py`). It
   takes any delivered MADC from the same panel. The vendor's canonical
   Ref/Alt rows carry the exact tags, their first difference gives the
   variant position, and a tag prefix substitutes for the primer as the
   assignment anchor. Use when a prior vendor report exists but design
   files are private. The result reproduces the vendor's tags exactly,
   including their IUPAC curation. The script announces markers that
   cannot become loci with a `WARNING:` per reason and lists them with
   their reason in `OUTPUT.skipped.tsv`. The main case is Ref and Alt rows
   that carry the same sequence, which means the target lies one base past
   the window (or the design is presence/absence). On one DArTag project
   that was 46 of 3,086 markers, invisible until the sidecar existed.
3. **Primer-free inference** (`infer-design` command). It takes the
   probe-design file plus the project's own FASTQs and never consults the
   primer file. It enumerates candidate tag windows from the design
   targets and selects among them by exact read-prefix votes (an
   identity-envelope fuzzy pass covers loci with no exact support). Use
   when the primer file is withheld and no vendor MADC exists. The
   validation sections below measure its accuracy per project.

A hand-curated CSV from any other source (for example a public panel
database) is equally valid input, because the reference-tags CSV is the
contract, not its producer.

Platforms whose reads are not primer-started take one extra stage first.
`normalize-reads` locates each raw read against the probe-design targets by
k-mer, orients it forward, and excises a fixed tag-length window containing
the variant, emitting pipeline-ready per-sample FASTQs together with the
matching window reference-tags CSV and a QC ledger. The window is the
platform-neutral substitute for a primer-defined tag. After normalization,
generation runs unchanged. Because the window is an analytical choice
rather than a physical one, every later run of the same panel should pass
`--reuse-tags` with the first run's window CSV. Freezing placement keeps
microhaplotype sequences comparable across sequencing runs.
See the AgriSeq pathway section below.

Paired-end platforms add one geometry decision before normalization,
which is to merge overlapping pairs (`merge-pairs`) or pool
non-overlapping mates. Panels may also tile several windows onto one
locus (`LocusGroup`). Both are 0.9.0 features with their own section
below. No route requires adapter trimming, because reads are located
middle-out, and adapter content beyond the fragment cannot enter a fully
covered window.

## Performance at a glance

One engine covers five platforms, each validated against the strongest
comparator its data permits. "Usable windows" is the fraction of raw
reads that survive filtering to become counted evidence at a panel
window (see the read-accounting guardrails below). Some loss is correct
rejection of off-target and dimer reads, and external pipelines'
percentages use different denominators.

| platform (dataset) | reads -> usable windows | accuracy | validated against |
|---|---|---|---|
| DArTag (hexaploid sweetpotato, diploid red clover, mixed-ploidy blackberry) | 56.5% of delivered records, against the vendor's own 50.9% on the same FASTQs (19.6% of records are shorter than the 81-bp tag and unusable by any pipeline) | Red clover 3-bin dosage agreement with the vendor table is 96.98% (DP>=20, 682,226 cells, 0.11.0), and updog on both tables agrees at 99.73% (DP>=10, 0.9.x). Sweetpotato count correlation is r=0.9997 on 1.20M shared-row cells (0.11.0). Blackberry dosage agreement is 95.39% (967,299 cells), and blackberry design tags match the vendor canonicals at 3,015/3,015 (2,881 identical, 134 differ only by the vendor's IUPAC codes). The alfalfa panel-paper validation set (two 2021 orders, 54-bp design, raw deliveries cut at the common sequence, 0.12.0) has category agreement 99.60% and 99.83%, dosage agreement 98.40% and 97.40%, and F1 and BC1 progeny haplotypes within the parental sets at 98.6–98.7% (vendor table 98.9%). Pecan 3K (2023 order, 81-bp design, 0.12.0) has category agreement 98.89%, dosage agreement 98.78% on 1.02M cells, F1 progeny haplotypes within the parental set at 99.82% (vendor 99.86%), and 93.3% agreement with skim-sequencing genotypes on 11 shared cultivars (vendor 93.3%) | vendor MADC + vendor/updog dosage calls + families + skim-sequencing VCF |
| AgriSeq, Ion Torrent (2 honeybee chips, 372-sample oyster) | 88.4% | 94.9% vs Torrent VariantCaller (152,698 cells, core 97.8%, 94.5% before 0.10.0's indel recovery), and honeybee replicate concordance 98.0%, cross-chip 98.2% | vendor caller + replicates |
| GT-seq (96-sample delta smelt) | 84.5% merged | 99.49% R1-only (98.80% before 0.10.0, a gain from one real insertion allele the fixed-offset reading misclassified), 98.67% with tiles on +54% cells, end-of-chain (HapApp->BIGr->updog) 98.42% targets + 98.79% on 38K off-target SNPs, and `infer-design` 368/368 primer-free | independent BWA/bcftools truth VCF |
| Flex-Seq capture (192-sample cranberry) | 81.9% (110-bp windows) | end-of-chain 95.13% targets (295,068 cells), trio incompatibility 3.6% vs 6.2% for the comparison VCF's own source, and locus recovery 80.7%/99.84% vs vendor 83.1%/99.8% | published population VCF + 20 pedigree trios |
| rhAmpSeq (608 runs, 8 biparental grape families) | 86.6% (cohort-discovery panel, 79.3% on the original 16-sample-discovery panel) | family transmission 99.92-99.99% (~14.9K locus-family tests). Head-to-head against the platform's own `analyze_amplicon` pipeline on identical reads, MADCATS reaches 93.0% exact haplotype-genotype agreement, +19%/+79% more callable cells at 10x/30x, and the more Mendelian-consistent calls of the pair (99.947% vs 99.850% within the inferred parental four). Cohort-scale discovery (per-family union across all 8 families) designs 1,993/2,000 panel amplicons and delivers +43% genotype calls over the subset-discovery panel at held three-nines transmission, with every added locus 100.000% family-consistent (84,757 calls, zero violations) | Mendelian family constraints + same-reads tool head-to-head (no public truth matrix) |
| synthetic truth suite | — | dosage 100% on clean/linked/paralog/repeat classes, 50.8% on engineered null alleles (the correct negative), and paired-end merge 100% with 98.6% molecular recovery | exact simulated truth |

Version 0.10.0 adds recovery of *undesigned* indel haplotypes through a
general gapped reading (see its section below). On a private in-house
109-bp DArTag project with 447 assembly-predicted indel microhaplotypes
that the vendor MADC lacked, 78% became MADC rows at 97% read recall
(0.4% under 0.9.x), and the SNP calls on every truth-scored set above
held or improved.

Accuracy tracks comparator quality more than platform. Where the truth
set is reliable (GT-seq, DArTag), MADCATS scores 98-99%+. Against noisier
comparators (TVC, raw mpileup) the *mutual* agreement is 94-95%, while
internal instruments (replicates, trios) show MADCATS' own calls at the
more accurate end of each pair. On cranberry they are measurably more
Mendelian-consistent than the raw calls behind the comparison VCF.

## Important scope

DArT describes its analytical pipeline as proprietary. MADCATS therefore
cannot guarantee exact vendor equivalence, because DArT does not document
its adapter/quality filtering, partial-read handling, consensus
construction, and error-correction rules. This implementation is an open
and deterministic replacement, not a claim to be DArT's undisclosed
implementation.

The generated file preserves the MADC fields needed for microhaplotype work,
which are `AlleleID`, `CloneID`, `AlleleSequence`,
`ClusterConsensusSequence`, and one integer read-count column per sample,
following the vendor conventions
observed in the supplied report (canonical rows carry their own sequence as
the consensus, and Match/Other rows carry the Ref consensus). `AvgCountRef` and
`AvgCountSnp` are nonzero means, and `CallRate` holds the fraction of
samples having canonical Ref or Alt reads at the locus. The remaining vendor
dosage/genotype summary fields are downstream calls rather than FASTQ
evidence, so the pipeline emits them as `.` (a missing value, described in
the output-format section).

Matching is substitution-only first, comparing reads to same-length
tags at each position. Designed indel markers are fully supported, because
vendors report indel alleles as fixed-length windows whose suffix shifts at
the indel, and both tags are ordinary same-length sequences to the counting
layer. Since 0.10.0, undesigned indels are recovered too. A read that
frameshifts against every canonical tag gets one gapped reading under
the same edit budget (gaps of up to `--max-indel-length` bases, 10 by
default, count as edits), and the pipeline keeps it as an ordinary
fixed-length shifted-suffix row when that reading has the composition of
an indel haplotype (few substitutions, few gap events). The pipeline reads
the target base through the alignment. Indels longer than the band and
gapped readings that need many substitutions remain out of scope. Those
are co-amplified paralogs, not alleles, and stay off-target.

## Quick start for the supplied sweetpotato project

The defaults are the recommended configuration, so the command needs no
evidence flags:

```bash
python3 madcats.py generate \
  --fastq-dir DSp25-10607_leafRoot_1plate \
  --primers 'SweetPotato_DArTag_BI_Cornell_University_(1.0)_primer_sequence.csv' \
  --probe-design 20221216-BI-Sweetpotato_3K_SNPs_DArTag-probe-design.txt \
  --cache-dir work/count-cache-v05 \
  --jobs 8 \
  --output results/DSp25-10607_v05_default_MADC.csv
```

A stricter, higher-precision view for high-depth projects raises the
reproducibility depth with `--reproducible-min-reads 20`.

To inspect or reuse the reconstructed 3,120 Ref/Alt tags, run the separate
design command:

```bash
python3 madcats.py design \
  --primers 'SweetPotato_DArTag_BI_Cornell_University_(1.0)_primer_sequence.csv' \
  --probe-design 20221216-BI-Sweetpotato_3K_SNPs_DArTag-probe-design.txt \
  --output sweetpotato_reference_tags.csv
```

Other targeted platforms can pass this same reference-tag format with
`--reference-tags`. The validate command uses the provided DArT report only
after generation, as an external validation target:

```bash
python3 madcats.py validate \
  --generated results/DSp25-10607_v05_default_MADC.csv \
  --expected Report-DSp25-10607/DSp25-10607_MADC.csv \
  --report results/validation.v05_default.json
```

## The evidence model

For each marker, the pipeline locates the left primer in the supplied target
sequence in either orientation, extracts the primer-started tag, verifies the
target-SNP position, and constructs the Alt tag by substitution. It assigns
each FASTQ read by its left-primer prefix, retains it as a raw full tag of
the configured length (81 bp by default), and accepts it when it has at
least 80% substitution-only identity to Ref or Alt, or, when every
candidate rejects it, under one gapped reading that spends the same 20%
edit budget (`--gapped-rescue on`, the default, described in the 0.10.0
section).

The pipeline always emits canonical Ref and Alt rows, including at zero
counts. A non-canonical sequence becomes an output row when it reaches
`--min-global-count` project-wide reads and passes at least one enabled
evidence route:

- **Reproducibility route** (primary, default on). It requires at least
  `--reproducible-min-reads` reads (default 10) in each of at least
  `--reproducible-min-samples` samples (default 2). Identical 81-mers
  recurring independently across samples are strong evidence even when a base
  position is systematically low-quality.
- **Depth route** (default on). It requires at least `--depth-min-reads`
  reads (default 30) within a single sample. This keeps private alleles
  discoverable in unreplicated designs such as diversity panels of
  singleton accessions. On the replicated project below it adds a single
  row, because deep sequences there always recur across the paired extracts.
- **Quality route** (default off). It requires at least
  `--quality-min-clean-reads` reads whose every tag base is at or above
  `--discovery-min-quality` (default Q20). On the supplied project this
  route's marginal precision was 3% (2,159 extra rows for 73 additional
  vendor-matching rows), and whole-tag cleanliness vetoes real alleles
  with one systematically low-quality cycle, so it is no longer a default
  gate.

An optional HaploCharmer-style dosage-aware floor, `--min-supporting-freq`
(default 0 = off), also requires a sample's reads for the sequence to
reach that share of the sample's locus total before the sample can support
the reproducibility or depth route. Measured on the supplied project, a 0.01
floor raises precision 2.2 points and costs 0.35 recall points (17,319 rows,
86.2%/77.2%), but it removes 33 of the vendor-confirmed rows the evidence
redesign recovered, because amplicon pools inflated by co-amplified
paralogs leave real minor haplotypes at sub-percent shares. The floor
therefore stays off by default. It is most useful as an artifact guard on
the depth route in unreplicated designs, where around 0.01 is a
reasonable starting point.

Evidence thresholds are absolute read counts and therefore do not scale
with sequencing depth. At the honeybee AgriSeq run's ~750x per sample per
marker, 10 reads sits below the Ion error noise floor, and the defaults
admitted 1,752 novel rows of which roughly 92% were error haplotypes
(median carrier share near zero). Sweeps back the following guidance by
depth regime. At low depth (~60x) and at standard DArTag depth the
defaults stand. At very high depth (above roughly 500x per sample per
marker), enable `--min-supporting-freq 0.10`. On the honeybee run it
collapsed the novel rows to 147 while raising caller concordance from
89.8% to 90.6%, and locus-share floors dominate rescaled absolute
thresholds because per-marker depth varies tenfold within a single run.

Setting every route's threshold to 0 emits every sequence at or above
`--min-global-count` (exhaustive discovery). The same rule protects
qualifying sequences from abundance-skew denoising and gates partial-read
extension, so discovery, protection, and extension stay consistent.
Abundance-skew denoising (UNOISE-style, `2^(alpha*d+1)`, closest parent
first) then absorbs low-abundance neighbors within each sample. A pooled
pass (`--global-denoise-distance`, default 1) afterward folds an
evidence-failing sequence into the protected parent the project-wide skew
names, but only when both carry the same target allele, so no move can
change a sample's Ref/Alt dosage (0.9.x moved reads across alleles, which
could turn a private 25/25 heterozygote into Ref=50). The denoiser never
absorbs evidence-passing and canonical sequences. Reads whose sequences
pass no route remain visible in the QC read accounting rather than silently vanishing. At the default distance of 1 the eligible parents of a sequence are its single-substitution neighbors, which the denoiser enumerates and looks up rather than finding by scanning every centroid. The selection is identical, and a paralogous locus with thousands of unique sequences per sample (the pecan 3K panel has one) no longer makes the pass quadratic.

Classification against the design is IUPAC-aware on the design side. With an
ambiguity-coded design allele, a compatible concrete observed base classifies
as RefMatch/AltMatch. An ambiguous observed base such as N is missing data
and classifies as Other, matching the vendor's convention. Ref/Alt category
assignment and per-row counts always use exact sequence equality, so an
ambiguity-coded canonical tag reports zero exact counts. The pipeline does
not guess which concrete variants a curated IUPAC consensus was meant to
absorb (DArT uses such codes to encode real secondary SNPs, so collapsing
them would merge genuine microhaplotypes, as measured on the blackberry
panel). The pipeline never counts a read whose tag contains an N as a
haplotype of its own. It credits the read to the one N-free sequence at
its locus that the read is compatible with, or drops it
(`reads_n_mapped` / `reads_n_dropped`).

By default (`--partial-read-mode assign`) the pipeline salvages reads
shorter than the tag length. It credits a trimmed prefix to the one
learned full tag it matches, and only when the prefix is longer than every
prefix shared between two learned alleles of its locus (see the 0.11.0 section
"Truncated reads: partial-read salvage with a locus guard"). `off` excludes such
reads. A partial read never establishes an allele, so a prefix of nothing
learned stays unmapped. The pipeline judges a partial read's quality over
its observed bases only.

## Recovering a panel without the primer file (`infer-design`)

Some providers treat the primer file as proprietary. Its only irreplaceable
content is where each tag starts inside the probe-design target. The tag must
be a tag-length window of the bracket-expanded target containing the SNP, so
inference selects among a closed candidate set (~4x tag-length windows per
locus) rather than reconstructing sequences freely. Because reads are
primer-started, exact read prefixes identify the true window almost
digitally, and Ref/Alt identity comes from bracket order (the first allele is
the reference-genome base, verified at all 3,120 loci of this panel with
zero swaps).

```bash
python3 madcats.py infer-design \
  --probe-design 20221216-BI-Sweetpotato_3K_SNPs_DArTag-probe-design.txt \
  --fastq-dir DSp25-10607_leafRoot_1plate \
  --jobs 8 \
  --output inferred_reference_tags.csv
```

Inference uses two evidence tiers in strict order. Exact read-prefix votes
decide first and are authoritative. An identity-envelope fuzzy pass
(seeded matching within the same 80% identity rule as generation, with
already-resolved tags acting as competition sinks) runs only for loci
with zero exact support and can never overrule exact evidence. Each locus
needs a dominant window (default 10x the runner-up). The written anchor
(`LeftPrimerSequence`) is the shortest panel-unique tag prefix, since
the reads do not show the true primer boundary and assignment does not
need it. `--tag-length`
sets the panel's reported tag length (54, 81, 109, ...). Reads must reach it
and the design flanks must contain a full window, and inference checks
both per locus.

In a blinded run on this project (primer file untouched, ~11 minutes),
inference resolved 3,068/3,120 loci, 2,742 by exact evidence (100.0%
correct against the primer-derived truth) and 326 by the fuzzy tier (319
correct, 97.9%). It made zero Ref/Alt swaps or variant-position errors
and excluded 52 loci with stated reasons (no reads within identity,
support below threshold, or ambiguous windows). Running `generate` on
the inferred panel reproduces 99.1% of the full-input MADC's rows (novel
Match/Other rows 99.65%) with 100% classification agreement. Count totals
run 0.6% high because the short anchors reject fewer error-carrying reads
than the truer, longer primers.
The `*.qc.json` report records each locus's route, support, margin, anchor
length, and flags. The fuzzy tier is the review tier. Its errors win by
large margins (paralog haplotype pools), so no internal statistic can catch
them. Cross-check `fuzzy_anchor` loci against any delivered MADC's
canonical rows or a public panel asset, and prefer those sources outright
when available (a single delivered MADC reconstructs the panel exactly).
Inference is a one-time operation per panel, so freeze its CSV and reuse it.
`scripts/validate_inferred_design.py` compares an inferred panel against a
ground-truth reference-tag CSV, with per-route accuracy breakdowns.

## Migration from 0.4.x

Version 0.5.0 changed the discovery semantics and renamed the evidence
flags so that old commands fail loudly rather than silently change meaning:

- `--min-quality-support` became `--quality-min-clean-reads` (and the route
  is now optional and off by default).
- `--novel-min-reads-per-sample`/`--novel-min-samples` became
  `--reproducible-min-reads`/`--reproducible-min-samples`, and the
  reproducibility test moved from a post-hoc AND filter into the core
  evidence rule (routes combine by OR).
- `--depth-min-reads` is new.
- `--allele-catalog`/`--known-only` are gone, because fixed allele-ID
  assignment and the cross-project allele database are downstream HapApp
  responsibilities, and reprocessing against a frozen catalog is no longer
  this pipeline's job.
- The per-sample cache format version rose to 0.4.0 (fuzzy primer matches now
  resolve across all matched depths by tag identity instead of preferring the
  deepest primer), so caches rebuild on first use. Rebuilding is cheap
  because the pipeline memoizes assignment decisions per unique sequence,
  which made per-sample processing 7.1x faster. The full 80-sample,
  154.6M-read project processes from scratch in about 4.5 minutes with 8
  workers and regenerates from a warm cache in about a minute.

## Validation on the supplied project

Against the vendor MADC (19,319 rows), with every retained shared row having
the identical Ref/Alt/RefMatch/AltMatch/Other classification:

| configuration | rows | shared | precision | recall |
|---|---|---|---|---|
| 0.4.0 benchmark (`5/10x4`, quality AND sample filter) | 16,424 | 14,611 | 89.0% | 75.6% |
| 0.5.0 default (reproducibility 10x2 OR depth 30x1) | 17,844 | 14,988 | 84.0% | 77.6% |
| 0.5.0 `--reproducible-min-reads 20` | 16,517 | 14,839 | 89.8% | 76.8% |
| 0.5.0 `--min-supporting-freq 0.01` | 17,319 | 14,921 | 86.2% | 77.2% |

The strict view now dominates the old benchmark on both axes. Across shared
row/sample cells the default's Pearson correlation is 0.99928, 68.2% of cells
are exactly equal, and the shared count total is 2.0% above DArT's.

### Why the evidence model changed

The 0.4.x discovery gate required project-wide reads whose every tag base
reaches Q20. Auditing the raw caches showed this vetoed 286 vendor rows that
are present as exact 81-bp FASTQ prefixes with strong support, up to 6,626
reads spread across as many as 70 samples, because one base position is
systematically low-quality (for many, below Q10, so no clean-read
threshold can rescue them). Symmetrically, the old `10x4` post-filter
removed 598 vendor rows that had clean-read support but narrower sample
spread. The reproducibility-primary rule recovers both classes, and every
vetoed-but-reproducible vendor row is present in the 0.5.0 default output.

The vendor's own file shows DArT applies no within-project support threshold
of this kind. Of its positive-count rows, 27.3% have fewer than 10 reads in
fewer than 2 samples of its own counts, 4,081 rows have under 10 total reads,
and 1,417 rows are all-zero. Its row list reflects proprietary clustering
plus a cross-project haplotype database, which supplies reproducibility
evidence at the database level that a single-project de novo run cannot see. The
within-project evidence rule is therefore this pipeline's explicit,
configurable substitute, not an imitation of a vendor threshold.

### Independent validation: red clover (diploid, 109-bp tags, low depth)

MADCATS processed the DCl25-10856 red clover project (376 samples, 3,000
loci, 109-bp tags, mean read length ~88 bp so only ~65% of reads reach the
tag length, ~60x mean locus depth) with no primer file. The probe-design
targets plus `infer-design` recovered 2,968 loci. Of these, 2,902 match the
vendor's canonical tags exactly, 56 differ only by the vendor's IUPAC
curation, and the remaining handful sit at loci where the vendor's own
tags have zero reads. `scripts/madc_to_reference_tags.py` converted the
delivered MADC into the equivalent panel (3,000/3,000) as the
cross-check route.

Generation at the defaults gave 85.4% precision and 62.9% raw recall with
100% classification agreement and a 0.9975 shared-count total ratio. A
structural ceiling dominates the raw recall. Of the vendor's
positive-count rows, 36.7% fail every within-project evidence route on
the vendor's own counts (their cross-project catalog at low depth). Against
evidence-bearing vendor rows, recall is 94.1%. Softening to
`--reproducible-min-reads 5 --depth-min-reads 15` captured nearly the whole
recoverable band (67.2% recall against a 67.0% ceiling) at a 10-point
precision cost. Carrier-frequency profiling shows why the bare soft
view is not recommended. Its vendor-shared additions look like real alleles
(median 44% of their carrier's locus reads, matching the 48% of established
rows), while its generated-only additions sit at a median 7.5%, which is
not a diploid genotype. The defaults remain the recommendation for diploid and
polyploid projects alike. When a low-depth diploid project needs more
sensitivity, add the diploid-justified frequency floor. With it,
`--reproducible-min-reads 5 --depth-min-reads 15 --min-supporting-freq 0.10`
recovers about 40% of the available recall band while excluding the
artifact-profile rows, and segregation or replicates should still confirm
its extra rows downstream. On this project the pre-0.10 partial
salvage (minimum length 30, no locus guard) added the ~24M primer-bearing
short reads to counts without changing the row set, and lowered count
concordance with the vendor (Pearson 0.976 to 0.941), showing the vendor
does not count short fragments. The 0.10.0 default (minimum length
`--tag-length` minus 9) excludes those fragments, and `--partial-read-mode
off` restores the exact pre-salvage counts when vendor comparability matters.

Segregation-based validation closed the loop on this project. The run
contains a 152-progeny bi-parental mapping family with both parents, and
both MADCs went through the same updog (diploid) + BIGr workflow.
Updog imputes dosages at low or zero depth (about a third of calls sit at
DP=0), so all comparisons are depth-filtered. Dosage concordance between
the two pipelines' calls is 99.73% at DP>=10 in both (99.77% at DP>=20).
Mendelian-violation rates in the family are statistically identical, at
3.38% for this pipeline versus 3.35% for the vendor MADC (parents DP>=20,
progeny DP>=10, MPP>=0.9), so the shared violation floor reflects the
assay and family, not either counting implementation. Family transmission
of microhaplotype rows (present at >=5 reads in >=2 progeny must appear in
a parent) adjudicates the discovery tiers directly. Parents confirm
vendor-shared novel rows at 97.4% (the assay background), the default
configuration's generated-only rows at 72.0% (mostly transmitted alleles
absent from the vendor's catalog), and the soft band's generated-only
rows at only 28.4%. That independently confirms the carrier-frequency
verdict that the bare soft view admits mostly artifacts.
The symmetric test on the vendor's own counts completes the picture. Only
313 of their 10,175 exclusive novel rows segregate in the family at all
(the rest are read-starved catalog content this project can neither
validate nor falsify), and those confirm at 67.7% against a 97.8%
consensus background on the same count matrix. Each pipeline's exclusive
rows therefore carry the same real-but-imperfect profile (72.0% versus
67.7%, indistinguishable at n=313), while this pipeline contributes about
three times as many transmission-validated alleles (~633) as it forgoes
(~212), and the forgone ones sit in known, tunable territory immediately
below the evidence thresholds.

The canonical Ref/Alt rows, which are the input to downstream dosage
calling, compare to the vendor's as follows. Of our 5,936 canonical rows, 5,827
(98.2%) are sequence-identical to the vendor's. The 109 differences are 89
vendor-IUPAC-curated sequences plus the Ref/Alt pairs of the 10 loci whose
vendor tags carry zero reads in this project. Across the 2.19 million
matched count cells, Pearson correlation is 0.975 with a mean absolute
error of 1.29 reads and totals within 0.8%. On the dosage-relevant
Ref/(Ref+Alt) ratio, evaluated over the 499,414 locus-by-sample cells where
both files have at least 20 reads of canonical depth, the median ratio
difference is 0.0000 (95th percentile 0.015) and 99.68% of cells imply the
identical naive diploid genotype class. The zero-count canonical structure
also mirrors the vendor's (644 all-zero rows versus their 604), reflecting
the germplasm-divergent loci both pipelines observe.

### Independent validation: blackberry (mixed ploidy, 109-bp tags, indels, degenerate primers)

The DBla25-10927 blackberry project (376 samples of mixed *Rubus* species
and ploidies, 3,015 loci, 109-bp tags, ~59-70% of reads reaching tag
length) is the panel that motivated version 0.7.0's indel support and is
the first project validated through all three panel-definition routes.
Its design contains 10 indel markers, encoded with anchored VCF-style
brackets in the probe-design file but unanchored dash notation in the
primer CSV. As the data revealed, it also has primers synthesized with
degenerate IUPAC bases over flanking SNPs, whose oligo sequence the
vendor's tags carry verbatim. DArT misassigned the delivered sample names
for this project (a correction crosswalk exists), but this pipeline's
targetid-named columns are immune to that class of error.

Version 0.7.0 replaced the SNP-only window construction with one general
rule, that the divergence point of a tag pair is the shared prefix of the
two full allele expansions. The rule handles SNPs, insertions, deletions,
anchored brackets, and homopolymer shifts identically, and reconstructs
tags as primer-sequence overlay plus genomic suffix so degenerate oligo
bases persist. SNP-panel outputs are byte-identical through the change.

Route-by-route results against the vendor's canonical tags:

- **Design route.** 2,881/3,015 tags are exact, all 134 differences are
  vendor-IUPAC loci, and none is unexplained. All 10 indel loci
  reconstruct exactly, including divergence positions shifted past
  homopolymer runs.
- **Bootstrap route.** The tags are exact by construction (3,015/3,015
  converted, none skipped, indels included). Generation from this panel
  gives 92.9% precision, 73.7% raw recall against a 75.7% within-project
  evidence ceiling (23.7% of the vendor's positive rows carry no such
  evidence on their own counts), and 94.7% fair recall, the third project
  inside the 94-95% band. It also gives 100% canonical row recovery,
  Pearson 0.981, and 99.2% classification agreement (557 of the 639
  disagreements sit at IUPAC-canonical loci and 68 at indel loci, where
  the positional variant heuristic and vendor curation legitimately
  differ). Family transmission in the reciprocal Columbia Star x Kotata
  families (both parents sequenced, 92 progeny) reproduces the red clover
  profile, with vendor-shared novel rows 98.5% parent-confirmed
  (n=12,064) and generated-only rows 74.0% (n=2,027). The test asserts
  only that progeny alleles exist in a parent, so unknown hexaploid
  inheritance and segmental allopolyploidy do not affect it.
- **Primer-free inference.** Inference resolved 2,943/3,015 loci and
  excluded 72 with stated reasons. It found 2,796 exact tags, 126 concrete
  realizations of vendor-IUPAC tags, and 18 wrong windows (0.6%). The
  realizations are identical under IUPAC compatibility, the
  information-theoretic limit when the oligo's degeneracy is unknowable
  without the primer file. Of the 10 indel loci, 9 resolve exactly by
  read votes (one via the fuzzy tier at a locus whose canonicals carry no
  reads), and inference excludes 1 as ambiguous rather than guessing it.

The 18 wrong windows fall into three classes, none an inference
defect in read-bearing data. Of these, 8 are read-starved loci anchored
on scraps, 2 are short-amplicon loci (72-bp and 105-bp amplicons, real
reads that never reach tag length), and ~8 are loci where the vendor counted
thousands of reads for tags occurring zero times in the delivered FASTQs
in any form. The leading explanation for the last class is the vendor's
pre-delivery overrepresented-read filtering (quantified for sweetpotato
above). Dominant amplicons are precisely what such a filter removes, the
vendor counts predate it, and the affected loci are then unknowable to any
FASTQ-based pipeline.

The same run raised a germplasm question. The project's two "Marion"
samples are genetically different individuals (canonical-count
correlation 0.47 where technical replicates approach 1). One is
near-clonal with the "Newberry" sample (r=0.958) and the other matches
nothing in the panel. Targetid-level fingerprinting caught this
plate-provenance question for curation.

### AgriSeq (Ion Torrent) pathway: honeybee validation

AgriSeq reads violate the primer-started model in three ways. The platform
sequences amplicons from both ends (~50/50 orientation split), primer
digestion and primers placed outside the submitted targets disperse read
starts, and Ion Torrent's dominant error is the homopolymer indel (a
median 24% of reads per marker carry one across ~100 bp on the honeybee
run, up to 77% at run-rich loci, and the rate climbs monotonically with
the longest run in the window). The pathway is two commands:

```bash
# first run of a panel: learn window placement from observed coverage
madcats.py normalize-reads --probe-design markers.tsv \
  --fastq-dir raw_fastqs/ --out-dir normalized/ --jobs 8

# every later run of the same panel: freeze the first run's windows
madcats.py normalize-reads --probe-design markers.tsv \
  --fastq-dir raw_fastqs_run2/ --out-dir normalized_run2/ \
  --reuse-tags normalized/window_reference_tags.csv --jobs 8

madcats.py generate --fastq-dir normalized/ --fastq-glob "*.fastq" \
  --reference-tags normalized/window_reference_tags.csv \
  --tag-length 41 --primer-mismatches 1 --min-supporting-freq 0.10 \
  --output project_MADC.csv
```

The 41-bp default window comes from a measurement. Sweeping 41/61/81 bp on
the 81-marker honeybee validation (24.2M reads, 81 samples of mixed drone
and worker material) showed that longer windows lose coverage and
indel-free reads faster than they add context, with end-to-end read yield
64%/59%/44% and genotype call rate 96.6%/93.9%/85.6%. The 81-bp
concordance uptick is a survivor artifact of scoring only the easiest
cells. Data-driven window
placement (per marker, from observed read coverage, keeping the variant
out of the anchor) raised adapter yield from 66% to 85.5% of raw reads.
Since 0.8.1, auto placement scores coverage minus a soft tandem-repeat
penalty (`--str-penalty`, default 0.002 per repeat bp beyond 4, unit
sizes 1-3). The original homopolymer tiebreak provably never fired,
because real coverage fractions are never exactly tied, and it was blind
to dinucleotide repeats entirely.

Genotypes called from target-base dosage agree with the vendor's Torrent
caller at 90.6%, and both pipelines agree with an independent pre-existing
reference genotype set at 94.4% versus 94.5%, a dead heat. Disputed
cells split 48:48, and the residual disagreement concentrates at a
handful of three-way-inconsistent markers, most of which the second-chip
study below traced to window placement rather than to the loci
themselves. For row accuracy against the Amel_HAv3.1 genome, all 81
real markers' Ref tags occur verbatim at their named coordinates and every
Alt tag is structurally exact. The only four failures are the vendor's
four design-failed markers, whose submitted target sequences do not match
the genome at their named positions. A pre-submission target-versus-genome
check would have caught them before synthesis. The caveats are a single
project, two imperfect arbiters, and mixed-ploidy material, which the
row-level checks tolerate by construction.

### Second chip, replicates, and window freezing (0.8.1)

A second honeybee chip on the same panel (96 wells holding 65 unique
samples, 30 within-chip technical replicate pairs and one no-template
control, with 40.8M reads at 2.5x the first chip's depth) ran the recipe
unchanged. It normalized 84.8% of raw reads, its control held only 119
reads against a 160,000-read median sample, and vendor-caller
concordance was 92.4%. The first truth-free accuracy instrument, genotype
concordance across the 30 replicate pairs, reached 98.2%. The
depth-scaling law reproduced. Default evidence thresholds admitted 4,410
novel rows at this depth (1,752 on chip 1), while
`--min-supporting-freq 0.10` pinned the count near 145 on both chips and
improved every concordance metric, settling the frequency floor as the
AgriSeq default.

The chips also exposed a stability failure with consequences for
microhaplotype databases. Re-learning window placement per run moved 42
of 85 windows, which made 58% of the second chip's haplotype sequences
spuriously "novel" against the first chip. Those technical artifacts are
indistinguishable from biology in any downstream database. Freezing the
panel with `--reuse-tags` (the emitted window CSV is byte-identical to
the source panel, every row validated against the design, partial
mismatches refused) raised cross-chip haplotype sharing from 42% to 88%,
with the remainder consistent with new germplasm on the second chip.

Window placement also turned out to be the dominant cause of apparently
bad markers, through allele-biased read dropout. Where a variant allele
extends an adjacent tandem repeat, its reads carry longer runs and die
preferentially inside any window spanning the repeat, faking
monomorphism. Surgical single-marker re-windowing rescued four of the
five worst markers on both chips (9%->100%/96%, 27%->99%/96%,
48%->100%/99% vendor concordance), leaving only two markers plus one
sub-amplicon-spaced marker cluster bad on every window tried. Those form
the true redesign list. The settled production workflow is to run the
first chip with penalized auto placement, patch the few coverage-forced
windows the cross-run comparison exposes, freeze the curated panel, and
run every subsequent chip with `--reuse-tags`. The curated frozen honeybee panel
scores 93.4%/93.9% vendor concordance on the two chips with 98.0%
replicate concordance.

Re-sweeping window sizes under the new scoring (31/41/61 bp, frequency
floor on) confirmed 41 bp at the knee of the concordance-versus-
information curve. At 31 bp, genotyping is marginally better (92.7% vs
91.8%) but the panel carries 20% fewer distinct discovered
microhaplotypes (110 vs 137), while 61 bp adds almost none (138) and
loses two concordance points. On this chemistry, indel exposure destroys
the extra flanking variation as fast as a longer window adds it.
Curation matters more than size. The curated 41-bp panel outscores every
uncurated size.

### External benchmarks on public datasets (GT-seq, rhAmpSeq)

Public datasets extend the validation record beyond in-house data, with
intake converters archived beside each dataset (the 0.9.0 section below
documents the Flex-Seq capture benchmark).

**Pacific oyster AgriSeq** (PRJNA1118744, 372 Ion S5 samples, 591
amplicons of median 170 bp, design published as Ion AmpliSeq Region +
Hotspot BEDs converted against the oyster_v9 genome with zero REF
mismatches). With the honeybee-derived defaults unmodified, 88.4% of
144.6M raw reads normalized and genotypes agreed with the vendor's
Torrent VariantCaller at 94.52% (143,383/151,693 cells across 371
name-matched samples, depth >= 20), 97.85% on the 460/542 markers above
90%. This result is within half a point of the curated in-house honeybee panel,
on a foreign lab, species, chip generation, and target length. One
panel-size effect appeared on schedule. Assignment anchors of 12 bp
collide at 591 markers (the birthday bound predicts it), which
`--anchor-length 13` resolved at the time. Since 0.8.3, normalize-reads
assigns anchors per locus instead (the same allocator infer-design uses).
Every marker keeps
the `--anchor-length` minimum, only colliding prefix groups grow, and
windows identical all the way to the variant share an anchor with a
surfaced warning (their reads resolve by full-tag identity downstream).
A 17,500-marker genome-wide stress panel measured the necessity, with 111
colliding 12-mer groups, far above the random-sequence bound. It runs
in ~820 MB with 17,291 markers at the minimum and 209 grown to 13-32 bp.

**Delta smelt GT-seq** (Zenodo 10.5281/zenodo.19069550, 96 PE100
samples, 410 loci, and, uniquely, the panel's real primer file).
GT-seq R1 reads are primer-started, so this platform needs no
normalize-reads stage and exercised the primer-informed `design` route
on non-DArT data for the first time, unchanged. Genotypes from the
R1-only MADC agreed with the archive's independent BWA/bcftools
reference VCF at 98.80% (33,928/34,340 cells, 99.72% on the
well-behaved core, per-sample median 98.9% across all 96 samples). That
was the pipeline's best platform result, on indel-free Illumina
chemistry. The same dataset settled the primer-free question. With the
primer file withheld, `infer-design` recovered 368/368 loci's Ref and Alt
tags exactly as the physical primers define them, a 100% inference score
against ground truth rather than a vendor report.

**Vitis rhAmpSeq** (PRJNA281110, Cornell, the published 2,000-marker
collinear-core panel, NextSeq PE150, 200-300-bp amplicons). The panel
was designed on the collinear core of multiple *Vitis* genomes, so many
markers have no exact home on any single reference. Intake is therefore
reference-free, and each marker's target frame is the consensus of its
own primer-anchored read pileup. An R1-only first pass recovered 1,405
markers at 63% read assignment. The paired-end route then measured the
geometry (94.8% of pairs overlap and merge, and the platform's own
published pipeline merges with FLASH, independently confirming
merge-first) and rebuilt consensus from full merged amplicons. That gave
1,759 markers (+25%), frames of median 228 bp, up to three 110-bp tiles
per amplicon (2,951 markers, 1,030 multi-SNP amplicons), and 79.3% read
extraction with `covered` routing. The tiled windows capture ~90% of
all segregating sites (production's full-insert haplotypes span ~174 bp
and capture all sites plus cross-tile phase, and the trade buys
fixed-length, frozen, cross-run-comparable MADC haplotypes). Tests
against FLASH 1.2.11, vsearch, and fastp on a four-regime exact-truth
pair set put the merger equal to the best (vsearch) in every regime,
with zero false merges. On real NextSeq data the only inter-tool
differences are equal-quality overlap ties, where a per-locus pileup
jury rules our R1-preferring pick correct 62.6% of the time.

No public genotype matrix exists for these accessions, but family
structure is its own truth. Progeny of a biparental cross can carry at
most four haplotypes per locus (two per parent), and each individual at
most two. All eight biparental families in the submission (763 runs,
~17.5 GB) went through the pipeline family-by-family under a 56 GB disk
budget against one frozen 2,951-window panel (`--reuse-tags`), so
haplotypes are identical objects across families:

| family | progeny | informative loci | <=4 family haps | <=2 per progeny | calls within inferred parental 4 |
|---|---|---|---|---|---|
| MM531 | 165 | 1,324 | 99.17% | 99.17% | 99.94% |
| MM532 | 166 | 2,055 | 99.22% | 99.29% | 99.92% |
| Y533 | 166 | 2,632 | 99.51% | 99.66% | 99.98% |
| Y519 | 49 | 2,181 | 99.54% | 99.62% | 99.99% |
| Y312 | 44 | 1,852 | 99.57% | 99.62% | 99.98% |

(Three additional tiny families, n = 2-7, are consistent at 99.5-100%.)
Across ~14,900 locus-family tests spanning eight independent crosses
and three sequencing batches, 99.92-99.99% of all haplotype calls in
every family are alleles of that locus's four inferred parental
haplotypes. At three nines, the microhaplotypes the MADC reports in
763 offspring are the parental alleles Mendelian transmission requires.

### Read accounting

The QC JSON now reports where every read goes. The default run had
154,584,628 FASTQ records, of which the pipeline assigned 88,126,464 to a
locus at full length and retained 87,373,009 (99.1% of assigned) in
emitted rows. It dropped 753,455 with their 558,194 low-evidence
sequences (mean 1.3 reads each). Within-sample denoising moved 3,294,541
between sequences and cross-sample denoising moved 103,628 (moved reads
stay in the table under their centroid). Per-sample
`reads_in_emitted_rows` joins the existing per-sample QC. Twelve samples have
fewer than 100,000 assignable 81-bp tags (the lowest, `4404075`, has 23).
Short or primer-less reads dominate these FASTQs, so review their
downstream completeness. (Those figures are from the 0.5.0 run. Since
0.10.0 the pooled pass folds same-allele sequences only, though
`reads_moved_by_global_denoise` keeps its name, and the ledger gains
`reads_assigned_gapped`, `reads_n_mapped` and `reads_n_dropped`.)

### Historical exploratory analyses (0.3.x)

The `results/v03_*` files document the audits that motivated the redesign,
covering characterization of generated-only rows, right-primer support,
cross-extract reproducibility of paired leaf/root samples, and a
diagnostic BLAST against the public NSP306 *I. trifida* reference
following the open `dartag_alleles` pattern (best hit at the designed
locus for most high-support extra rows, and off-target best hits flagged
for paralog review, without automatic exclusion because cultivated
sweetpotato is hexaploid and the reference is diploid).
Those analyses used the 0.3.x quality-gated outputs. The evidence model
above supersedes their row lists, but the current defaults implement
their biological conclusions, which are to filter the low-support tail,
keep reproducible on-target microhaplotypes, and flag multimappers.

### Evidence about prior FASTQ filtering and tag length

Every vendor `AlleleSequence` and `ClusterConsensusSequence` is 81
bp long. The panel design reconstructs a 97-bp primer-to-primer amplicon at all
3,120 loci, so an 81-bp tag is an observed prefix of a longer amplicon. The
two target manifests report 175,642,223 `tagcounttotal` observations versus
154,584,628 delivered FASTQ records. Applying each manifest's `overreppct`
predicts 18,989,753 removed overrepresented reads, and per-sample predicted
and observed deficits are strongly correlated. The vendor therefore
filtered the delivered FASTQs before release, which supports the preprocessing
hypothesis without identifying the exact vendor commands. A raw-data audit
finds 17,334 of the vendor's 18,677 pure-ACGT rows as exact 81-bp FASTQ
prefixes. The vendor also reports 569 Ref/Alt rows with curated IUPAC
ambiguity (their concrete groupings are not derivable from the A/C/G/T probe
design) and 73 Match/Other rows containing `N`. All 6,238 81-bp prefixes of
the public Breeding Insight PanelHub 109-bp design sequences agree exactly
with this pipeline's independently reconstructed tags.

## Output format and HapApp compatibility (0.8.2)

Statistics columns the pipeline does not compute (`OneRatioRef` through
`AvgPIC`, and `RatioAvgCountRefAvgCountSnp`) emit `.` rather than a blank
cell in every data row (with `--annotations on`, the default, `PICSnp` and
`AvgPIC` instead carry the `Variants` and `MarkerType` annotations
described in the 0.10.0 section). This is a 0.8.2 format change, so byte
comparisons against MADCs from earlier versions will differ in those
nine columns only.

Three `generate` flags reproduce the raw-MADC framing that
preamble-expecting consumers such as HapApp and HapApp_utils rely on:

- `--dart-preamble` prepends the vendor-style seven starred rows above the
  header. They are the service/project label, plate barcode, plate number,
  plate row, plate column, plate name, and the targetid row, which carries
  the FASTQ-derived sample ids directly above the header row's sample
  names, the same fastq-id-over-sample-name adjacency as vendor files.
  Every preamble cell without a value is `*`, as in vendor output, with
  one exception. The file's very first cell holds a full provenance string
  (pipeline, version, and every generation parameter as `key=value`,
  prefixed with `* ` so consumers that skip preamble lines by their
  leading star still skip it), so the file records how it was made even
  when separated from its QC sidecar. The preamble includes no timestamp,
  so output stays byte-reproducible.
- `--preamble-project` sets the label repeated across the first preamble
  row's sample cells (by default the output filename before its first dot).
- `--sample-lookup` takes a two-column CSV/TSV (FASTQ-derived sample id,
  desired sample name, with any header line detected and skipped) and replaces
  the output column names while the targetid row keeps the FASTQ ids.
  Validation is deliberately strict, because a rename table with holes
  silently mislabels count columns. The table must map every run sample,
  ids matching no sample are errors, and duplicate names are errors.

`read_madc` round-trips preambled output. It finds the header by its
`AlleleID` cell and adopts a numeric, unique targetid row for sample
identity, as when reading vendor files.

## Paired-end reads and multi-window tiling (0.9.0)

The single-window model reads one excised window per locus, which caps
usable data whenever the sequenced fragment is larger than one read. On
a dual-probe capture platform (Flex-Seq, ~300-bp probe-to-probe
fragments, NovaSeq 2x150) only ~52% of reads could ever overlap the one
window, by geometry rather than by quality. 0.9.0 adds the two missing
pieces, paired-end intake and multiple windows per locus, as explicit,
separately validated mechanisms.

**Paired-end intake is one explicit decision, never auto-detected.**
Measured read geometry decides it:

- **Overlapping pairs** (insert shorter than R1+R2, e.g. GT-seq PE100
  over 130-200-bp amplicons). Merge first with the `merge-pairs`
  subcommand, then feed merged fragments to `normalize-reads` or
  `generate`. The merger reverse-complements R2, scans overlaps longest
  first, and handles both geometries. The merged read is always R1's
  head plus the overlap plus R2's tail. In the extended geometry this
  covers the whole fragment. In engulfed read-through, R1's adapter tail past
  the fragment end falls outside the overlap and drops out by
  construction (no adapter trimming step), while the merger keeps R2
  bases past R1's end when the reads differ in length. Disagreeing
  overlap bases take the higher-quality call, `--unmerged r1|pool|drop`
  states what happens to the remainder, the merger pairs mates by read
  ID (out-of-step names or unequal counts are a hard error), and samples
  are independent, so `--jobs` merges them in parallel processes. On a
  synthetic paired-end truth set with modeled adapter read-through, 100%
  of 513,715 pairs merged and molecular count recovery was 98.6%, so each
  fragment gave one count.
- **Non-overlapping dual-anchored designs** (Flex-Seq, where R1s anchor
  the left probe, R2s the right, and mates cover opposite halves of a
  fragment neither read spans). Pool both mates as independent reads.
  Merging is geometrically impossible there and pooling cannot
  double-count a window, because the two mates never cover the same
  window.

**Multi-window tiling** puts several markers on one physical locus. An
optional `LocusGroup` column (probe-design TSV and reference-tags CSV)
declares markers as tiles of one target region. Tiles must share an
identical Ref expansion frame (validated at load), share one k-mer
territory, and reads locate to the group before routing to member
windows. Panels without the column behave as before, to the byte.

**Routing between a group's windows** is `--group-routing`:

- `nearest` (default) feeds each read to a single tile, the fully
  covered window whose center is nearest the read's center.
- `covered` emits the read's excision at every member window it
  fully covers. Each window still sees each fragment at most once in
  both modes, and the QC separates the extra per-window emissions
  (`tile_extra_emissions`) from the read-fate accounting.

The distinction matters because merged full-span fragments all share
the amplicon's center, so `nearest` degenerates to winner-take-all. On
the GT-seq benchmark, one tile took almost all depth at 163 of 164
tiled loci and the other went dark. Use `covered` whenever reads span
more than one tile (merged fragments, or long reads over closely spaced
tiles), because a fragment that covers two windows observes both SNPs.

**Distinct-window guard.** Tiles share a coverage profile, so fresh
window placement can collapse two members onto the same start, and two
markers with identical Ref tags make every ref-carrying read an exact
tie, which the assignment layer drops as ambiguous. On GT-seq,
that silently zeroed a locus's ref depth and flipped its calls from
100% to 3% concordance. Fresh placement therefore forces member windows
to excise distinct sequences (a colliding member takes its best-ranked
distinct start, QC lists the nudge in `locus_groups.window_dedup_nudged`,
and no distinct start at all is an error), and `--reuse-tags` refuses a
frozen panel containing twin windows instead of replaying the defect.

**Paired-end modes depend on window freezing.** A four-way GT-seq
experiment ran on identical reads and truth (96 samples, 409
original + 206 added tile/rescued markers, DP >= 20 against the
archive's independent BWA/bcftools VCF):

| variant | original markers | added markers | scored cells |
|---|---|---|---|
| R1-only | 98.80% | — | 34,340 |
| pooled mates + fresh windows | 95.18% | 87.92% | — |
| merged + fresh windows | 92.99% | 90.06% | — |
| merged + frozen tags + tiles, `covered` | 98.80% | 98.43% | 52,971 |

Every fresh-placement regression was window drift (all 368 windows
moved, and the worst landed on twin-window ambiguity). The recipe that
holds is `merge-pairs`, then `normalize-reads --reuse-tags` with the
proven panel plus tile rows, then `generate`. With it, original markers
reproduce the R1-only result on the same cells while the tiles add 54%
more truth-validated genotype calls at parity.

On the dual-probe capture benchmark (cranberry Flex-Seq, 24 samples,
17,242 reconstructed clusters scored against the population truth VCF),
the same mechanisms lift the geometry ceiling. R1-only single-window
calling scores 92.39% on 32,675 cells with median 7,733 loci recovered
per sample. Pooling both mates raises it to 93.24% on 57,577 cells and
13,421 loci (the published vendor pipeline recovered 14,550 of 17,502).
A three-tile 41,033-marker panel with `covered` routing reaches 82.9%
read extraction and 94.59% on 120,261 cells, 3.7x the callable
genotypes of the single-window R1 run, at higher concordance. A
subsequent full-cohort campaign (192 samples, K=4 tiles at 45-bp
spacing with 110-bp windows, one cohort-level `generate`) raised
capture of the population's segregating-site catalog from 64.5% to
78.4% while *improving* trio incompatibility from 4.5% to 3.6%.
Window geometry solved the coverage gap (outside-window misses fell
from 18.6% to 1.9% of sites), and cohort-scale evidence produced a more
accurate haplotype catalog as well as a larger one.

**Adapter trimming is not required, and adapter cannot reach the
emitted haplotypes.** There are three structural guarantees, one per
read mode. Windows live in frame coordinates and the frame bounds them
(`window start + length <= frame length`), so on amplicon platforms,
where the frame is the amplicon, a window cannot reach past the
biology into adapter by construction. Merge mode removes read-through
adapter geometrically (the engulfed merge drops R1's tail past the
overlap, and on the synthetic paired-end set with modeled read-through
it gave 100% merged and zero length errors). Pooled mode exists precisely for
long-fragment designs whose reads end before the fragment does, so
there is no read-through to leak. The residual theoretical path
(capture platforms whose genome-slice frames outrun a short fragment,
on the unmerged tail) funnels into identity-gate rejection, because
variable shear junctions never reproduce as one sequence. The census
agrees. Across 127,667 emitted rows in six MADCs spanning five
platforms (GT-seq at two window lengths, rhAmpSeq pooled and
family-scale, the 41K-tile capture panel, Ion AgriSeq), zero rows
contain TruSeq or Ion P1 adapter at a strict 13-mer probe. (A loose
10-mer probe flags one capture locus whose genome happens to contain
`AGATCGGAAG` diverging from TruSeq at base 11. It is a chance genomic
k-mer inside the reference tag itself, not contamination.) Measured on
the capture benchmark, trimming adapters before the run changed dosage
concordance by 0.05 points (92.24% untrimmed vs 92.19% trimmed) while
costing 2 points of extraction from the shortened reads.

## Choosing the window length (`window-scan`)

Earlier versions chose tag/window length per platform against external
truth (the honeybee 41-bp knee came from a concordance-versus-length
sweep against vendor calls). `window-scan` makes the same decision from
the project's own reads. One coverage pass predicts retention
(fraction of located reads fully covering the best window) for a dense
grid of lengths, and each candidate length then runs the real
normalize-and-generate machinery on a sample subset to measure
cleanliness (assigned reads not absorbed by denoising or dropped as
failed evidence, which falls as per-base error and indel exposure
accumulate with length) and information (evidence-passing novel
haplotype rows per 100 markers, which rises with length until the local
linked variation runs out). The recommendation is survival-first, where
survival = retention x assignment x cleanliness. Candidates within `--info-band`
(default 10%) of the best survival are eligible, and the most
informative eligible length wins, ties breaking short. Information
deliberately cannot lead the decision, because the rows one fears can
inflate it. Systematic errors (Ion homopolymer indel
families recur across samples) pass the reproducibility route and
masquerade as haplotype diversity. An earlier score that weighted
information directly followed that inflation long. On Ion oyster data
it recommended 81 bp against the externally validated 41-bp knee, and
the survival-first rule was the correction. The output is a TSV of the
curves, a QC JSON, and per-length run directories. The scan reports a
candidate the distinct-window guard refuses (tiles inseparable at that
length) as failed rather than aborting the sweep.

Under the survival-first rule the scan reproduces every externally
arbitrated choice. It picks 41 bp for Ion oyster (assignment falls 15
points from 31 to 81 bp as indel-bearing reads fail the substitution-only
identity gate, so the Ion damage shows in assignment rather than
cleanliness), 81 bp for GT-seq (the frozen-validated length, and the
96-sample truth test measured 110 bp at only -0.08 points, so the band's
conservatism is cheap), and 61 bp for capture. On merged rhAmpSeq
amplicons, with low-error chemistry, fragments dwarfing every candidate,
and information unsaturated through 150 bp, the rule recommends 81 while
the family instrument cleared 110 and the platform's own pipeline uses
full inserts. Where richer haplotypes are the goal and an external or
genetic arbiter is available, widening `--info-band` expresses that
choice explicitly.

**Seed sensitivity (0.11.0).** The scan runs on a sample subset (six files
by default), and a recommendation can be a property of that subset rather
than of the panel. `--scan-draws N` repeats the whole sweep on N
independent seeded draws (seeds `--scan-seed`, +1, +2, ...) into
`draw_1/`, `draw_2/`, ... and reports each draw's recommendation, the
votes per length, and their agreement (`recommendation_stability`).
The consensus is the most-voted length, ties breaking short. A
recommendation that flips between draws is the signal to scan more
samples or to arbitrate externally. It is the one check a user without
truth can make on the length decision itself.

Falling cleanliness deserves a precise reading. A churned read is one
whose exact sequence the denoiser recognized as an error neighbor and
folded back into its parent. The count survives and no error row
appears, so churn measures error-handling load, not leakage. The
narrow leak path is a systematic error (same position, same
substitution, recurring across samples) clearing the reproducibility
route and emitting as a false Match row. The scan's information
metric cannot distinguish that from real linked variation, so the scan
is a screening instrument whose recommendation still wants an external
or genetic arbiter. On GT-seq the arbitration is done. The scan
recommended 110 bp over the historical 81, and against the archive's
independent truth VCF on all 96 samples (identical merged reads,
identical fresh placement), 110 bp scores 98.62% versus 81 bp's 98.70%.
The longer window costs at most 0.08 points of dosage while emitting 27%
more Match haplotypes (1,568 vs 1,231 rows). The information the scan saw is not
corrupting target genotypes. The family instrument settles whether each
added Match row is linked biology or a systematic error family (on
rhAmpSeq at 110 bp it found under 1% family-bound violations across 763
progeny). The same experiment refined the window-drift picture. Fresh
81-bp placement WITH the distinct-window guard scores 98.77/98.57
(old/new markers) versus the pre-guard 92.99/90.06, so the drift
"catastrophe" was entirely the twin-window defect, and the remaining
drift costs only 0.03-0.14 points against frozen windows. Freezing
remains mandatory for cross-run haplotype identity, but accuracy no
longer depends on it.

## General indel recovery and review fixes (0.10.0)

Two independent code reviews and a colleague's finding on a DArTag project
motivated this release. In that project, genome assemblies predicted
indel-bearing microhaplotypes (1–13 bp, often several events per tag)
that the vendor MADC never reported, and neither did 0.9.x. The 0.9.x
identity gate was substitution-only, so an undesigned indel frameshifts
the tag against every canonical sequence and the gate dropped the read as
off-target. On that project only 6 of 447 read-supported indel
microhaplotypes fell inside the envelope, while 423 lay within the same
20% budget once gaps count as edits.

**One general mechanism, not a catalog of cases.** When every primer
candidate rejects a read, `select_marker` offers one gapped reading. It is a
start-anchored banded alignment (band = `--max-indel-length`, default 10)
whose end may overhang by up to a band on either side (a read tail past
the reference is a deletion's signature, a reference tail past the read an
insertion's), scored under the same edit budget as substitutions. The
pipeline accepts the reading only when its composition is that of an
indel haplotype, with at most 6 substitutions and 6 gap events alongside
the gaps, because a
co-amplified paralog reaches the budget through many substitutions (the
captured reads on the motivating project carried a median of 13
substitutions per read against 2 for true indel haplotypes, and one locus
would otherwise have swollen from 351 to 38,653 reads). Accepted reads
count as ordinary fixed-length rows in the vendor's shifted-suffix
convention, and the counting layer, evidence rules and denoiser are unchanged.
`classify_sequence` reads the target base at the position the *cheaper*
explanation puts it. This position is the fixed offset unless a gapped
reading is strictly cheaper, well composed, and verified by at least 12
bases after its last gap (clustered errors at a read end must not
masquerade as a shift). A target inside a deletion or pushed past the
read is `Other`. This also corrects in-envelope indel reads that 0.9.x
classified at a shifted offset.
The delta smelt locus `NC_061083`, whose real 1-bp insertion scored 26%
against the truth VCF, is now concordant. An exact lower bound limits the
cost. A Myers/Hyyrö bit-vector edit distance (C-speed integer
operations) proves that most hopeless tags cannot meet the budget before any
alignment runs, so a 15-sample DArTag run takes 75 s against 41 s
(a prototype without the prescreen took 150–290 s). `--gapped-rescue off`
restores the 0.9 assignment path, and QC reports `reads_assigned_gapped`.

**Review fixes adopted.** The pooled denoising pass now folds an
evidence-failing sequence only into a protected parent carrying the same
target allele (0.9.x moved reads across alleles). Parent ranking is
closest-first, then deepest. An observed N counts as a mismatch, and the
pipeline credits N-bearing tags to their unique compatible sequence or
drops them, never emitting them. A k-mer repeated at two positions
inside one target frame no longer anchors reads (it kept only its last
position). `merge-pairs` keeps
R2's extension when the reads differ in length and errors on mates out of
step. `window-scan` takes `--scan-seed` for a random sample subset and
`--generate-args` to forward evidence flags to the candidate runs. The
per-sample cache format is 0.5.0, so existing caches rebuild once.

**Considered and not adopted, with the measurement.** Collapsing reads onto
IUPAC-coded canonical tags failed because DArT uses those codes to encode
real secondary SNPs. On the blackberry panel the collapse lost 272
vendor-matching rows and moved count agreement from 0.982 to 0.976, so
rows stay exact and ambiguity-coded canonicals keep reporting zero exact
counts. The release left out a synthesized-primer mask (worse still on
blackberry), an unconditional merge of indel families in long homopolymer
runs (it absorbed 66 real indel alleles on the DArTag project at its
Ion-safe default), a hard-coded ubiquity filter, and a single-gap-only
indel tier with its downstream-context columns, in favor of the one
mechanism above.

**Validation on identical inputs, 0.9.1 → 0.10.0, for every platform in
the corpus.** Delta smelt GT-seq vs the BWA/bcftools VCF rose 98.80% →
99.49% R1-only and 98.80% → 99.49% on the merged tiled panel (core
99.80%, 358/361 markers ≥90%). Oyster AgriSeq vs Torrent VariantCaller
rose 94.51% → 94.91% (460 → 472 markers ≥90%). Honeybee AgriSeq chip 2
vs the vendor caller rose 91.60% → 93.84%, with replicate concordance
across 30 pairs 97.64% → 98.49% and depth per sample-marker +28%.
Cranberry Flex-Seq (24-sample subset, pooled mates, frozen K4 panel) vs
the truth VCF rose 94.50% → 94.78% on 3.8% more callable cells. Vitis
rhAmpSeq MM531, 165 progeny, rose 193,737 → 202,811 calls (+4.7%) at
within-parental-four transmission 99.890% → 99.894%, and the 16-sample
head-to-head against `analyze_amplicon` rose 93.0% → 94.9% exact
agreement at 99.953% Mendelian consistency. The three in-house DArTag
projects `validate`d against their vendor MADCs kept every
substitution-side number (sweetpotato count Pearson 0.9992 → 0.9993, red
clover 0.9733 → 0.9733, blackberry 376 samples 0.9814 → 0.9814) while
adding 1,544 / 2,393 / 8,313 indel-type rows respectively, rows the
vendor pipeline structurally cannot report. In the private DArTag
project (15 checked samples), recovered assembly-predicted indel
microhaplotypes rose 2 → 348 of 447 at 97% read recall, including 72–82%
of those with two or more indel events. The new heterozygotes those rows
create have allele fractions indistinguishable from vendor-agreeing
heterozygotes, and the same sample's genome assembly confirms a third of
them. Indel-rich loci gain reads (about 60 markers
more than doubled on that project, the same set two independent indel
implementations found), and Ion row counts rise about 9% (5,890 → 6,443
on oyster) as the pipeline now assigns slippage haplotypes rather than
dropping them. It still reads their target base correctly, which is why
SNP accuracy rose. Two vendor-agreement effects are expected and
explained. DArT emits
N-bearing rows that 0.10.0 never does (29 of the 30 sweetpotato rows that
"disappeared"), and at indel-shifted rows inside the substitution envelope
the vendor classifies at the fixed offset while 0.10.0 reads through the
gap (153 sweetpotato rows, mostly vendor `Other` becoming Ref/AltMatch or
Ref/AltMatch swapping). The smelt truth VCF settled that question in
favor of the gapped reading. Where an indel allele carries the alternate
base, the recovered rows create heterozygotes the vendor calls homozygous
(in red clover, updog dosage agreement with the vendor MADC fell 97.86% →
95.95% at DP≥10, with 13,797 new indel-driven heterozygotes). The
152-progeny red clover mapping family with both parents adjudicates
them. With every MADC pushed
through the same updog (diploid, norm) fit, the Mendelian-violation rate is
1.59% under the vendor MADC, 1.61% under 0.9.1 and 1.30% under 0.10.0
on 2% more tests (parents DP≥20, progeny DP≥10, MPP≥0.9). The new
heterozygotes are inherited, and the vendor's disagreement is the vendor
missing real alleles.

**Band width.** `--max-indel-length` 10 is the validated default. On the
private DArTag project's full 558-sample order, band 10 recovered 374 of
the 447 read-supported assembly-predicted indel microhaplotypes (84%, as
the extra samples let 26 more clear the reproducibility route than in the
15-sample run), and band 20 recovered 393 (88%) by adding 76 rows, all
11–20 bp indel haplotypes with a median of ~5,600 reads each. The wider
band kept the same row-plausibility profile, vendor SNP concordance within
0.04 pp (97.87% vs 97.83% over 1.5M cells) and equal runtime. That order also
carries a 264-progeny F2 family and three genotypes in technical
quadruplicate, which arbitrate the rows directly. Indel-haplotype calls
fall inside the founders' four haplotypes at 99.86–99.96%, the same rate
as substitution haplotypes (99.91–99.94%, and the vendor's own rows
99.95%). An indel haplotype called in one replicate is re-called in its
twins 98.4% of the time against 99.3% for substitution haplotypes. These
are inherited alleles, and the replicate gap fits indel alleles
amplifying a little less well. Widen the band on panels where long
indels are expected. The composition guard, not the band, keeps
paralogs out.

**The `MarkerType` and `Variants` annotations and the variants sidecar
(`--annotations on`, the default).** The pipeline repurposes two vendor
statistics it never computes, header included, and writes a sidecar
next to the table. `--annotations off` restores the exact vendor header
and writes no sidecar. The column positions are unchanged, so positional
consumers see the same 16-column layout.

- `AvgPIC` becomes `MarkerType`, which records what the row carries
  *beyond its canonical*, derived from its Variants. The Ref row is `.`.
  The design itself labels the Alt row (`snp` for a designed SNP, `indel`
  for a designed indel). Every other row takes its label from its events
  after removing the marker's designed events, so it is `snp`
  (substitutions only), `indel` (gaps only), `both`, or `.` (no concrete
  event beyond the canonical, as in a row that merely realizes an
  ambiguity code). A downstream user who wants
  SNP-only microhaplotypes drops `indel`/`both` rows by this label alone
  and keeps designed-indel markers intact.
- `PICSnp` becomes `Variants`, which lists the row's events against the
  Ref tag, one token per event, `;`-separated, in 1-based coordinates on
  the tag as printed (design strand, and a consumer that knows the strand
  flips them, as it already does for substitutions). Substitutions are
  `91:A>T`. Insertions and deletions are VCF-anchored on the preceding
  reference base and left-normalized (`55:C>CAAAA`, `70:TAG>T`). Then
  comes the window geometry a fixed-length row cannot show, with `clip=k`
  when an insertion pushed the last *k* Ref bases out of the window and
  `overhang=k` when a deletion pulled *k* downstream bases in. The Ref
  row is `.`, the Alt row of a designed SNP is exactly the design
  (`46:C>G`), and an AltMatch row lists the designed substitution among
  its events. A position where the Ref tag carries an ambiguity code is
  never an event (a concrete base realizes the code), matching the IUPAC
  handling elsewhere.
- **`OUTPUT.variants.csv`** lists the same events one per line, as
  `CloneID, AlleleID, AlleleSequence, Position, Ref, Alt, Type` with Type
  `snp`, `ins`, `del`, `clip` (Ref holds the unobserved bases) or
  `overhang` (Alt holds the pulled-in bases). It is keyed by CloneID and
  sequence so it survives allele-ID renumbering downstream.

The pipeline describes every row by its cheapest reading against Ref (a
gapped reading only when strictly cheaper than substitutions), through
the alignment with the fewest gap openings among equal-edit ones (a
three-state banded table). An inserted block is therefore one event even
where its bases happen to match the reference, as an affine-gap aligner
would describe it. Rows of a marker whose own Alt differs from Ref by a
gap always get a gapped reading, so an AltMatch of a designed insertion
that adds one SNP lists the inherited insertion plus the SNP (and carries
the label `snp`) rather than a run of shifted substitutions. MarkerType
comes from the same events, so the two annotations cannot disagree.
The alignment, its prescreen and the substitution count alike score
canonical tags that share an ambiguity code as matching at that column,
which is the relation `tag_mismatches` uses. Rerunning an output with
`--annotations off` removes a sidecar left by an earlier run. A
microhaplotype with several SNPs and indels gives a longer list. Phase
lives in the row, and a per-site consumer emits one record
per event, which is what `BIGr::madc2vcf_all` does today for
substitutions by realigning each row to Ref. In the checks, the Alt-row token
reproduces the design's own `position:Ref>Alt` for 3,120/3,120
sweetpotato, 3,005/3,015 blackberry-design, 2,982/3,000 red clover and
3,030/3,040 private-DArTag-panel loci (every remainder is an Alt tag that
is not a single SNP, such as ambiguity codes, or a vendor Alt tag that
carries an 8-bp insertion, reported as such). Replaying each annotated
row's events onto its Ref tag returns the row's own sequence for all 9,430
annotated rows of the public sweetpotato plate (16,954 rows with 43,766
substitutions, 1,700 insertions, 1,830 deletions), the delta smelt GT-seq
run (1,775 rows) and the private project's 15-sample run (9,430 rows, a
median of two events per annotated row, 41 on the most heavily
substituted one). The annotations add no measurable runtime (the
15-sample run took 78.7 s off and 76.8 s on). Row counts by
label (`marker_types`) and by event kind, plus the sidecar path
(`variants`), are in the QC summary.

Among consumers, HapApp's fixed-allele-ID step keeps columns 1–3 plus the
samples, so these columns do not travel through it to
`BIGr::madc2vcf_all` (the sidecar does not need to). BIGr's raw-MADC
readers (`get_countsMADC`, `filterMADC`) drop statistics columns by
name, so until `MarkerType` and `Variants` are on their list, generate
files headed there with `--annotations off` or add the two names.
polyRAD's `readDArTag` and HapApp locate samples positionally and are
unaffected.

## Raw deliveries, tag reconstruction and denoiser scaling (0.12.0)

Three changes came out of setting up the alfalfa (DAl21-5779, DAl21-6024)
and pecan (DPec23-8107) panel-paper datasets, and none of them alters a
table produced from a preprocessed delivery.

**Raw DArT deliveries.** Older DArT FASTQs keep the inline barcode and the
library's common sequence `GATGGATCCAGTGC` in front of every amplicon
(alfalfa 2021 has 12 + 14 bases, then the 54-bp tag, on 83-bp reads, and
pecan 2023 has the same 26 bases, the 81-bp tag, then adapter and poly-G
on 138-bp reads), so nothing is primer-started and a 0.11.0 run assigned no read.
`generate --leading-anchor SEQ` and `infer-design --leading-anchor SEQ`
cut each read where the anchor ends (it must end within 40 bases beyond
its own length) and count reads without it as `reads_no_leading_anchor`.
The anchor is part of the cache key, the provenance line and the QC
parameters (so assignment caches written by 0.11.0 rebuild once, as they
did when the partial-read length joined the key). Both commands check
the first files before any read pass.
When almost no read starts with a panel tag but most carry one after a
constant prefix, the run stops and names that prefix (the suffix shared by
the bases in front of the tag at the modal offset, sampled across files so
per-sample barcodes do not survive), and `--leading-anchor auto` applies
the detected sequence instead (`leading_anchor_detected` in the QC). A
preprocessed delivery passes the check silently (in red clover, 87% of
reads start with a panel tag and 0.3% carry one further in), and `auto`
refuses on it rather than cutting anything. In the measurements, alfalfa
assigns 5–6% more reads per sample than the vendor counted, as the other
DArTag panels do. The primer-free route on the raw alfalfa reads, with
no primer file, resolves 2,999 of 3,000 loci in the exact tier, all
identical to the design tags.

**One substitution in the leading anchor (0.14.0).** A read whose common
sequence carries a sequencing error has no exact anchor, and 0.13.0
counted it as `reads_no_leading_anchor`. With
`generate --leading-anchor-mismatches 1`, such a read is cut
after the one placement within a single substitution in the search window
and counted as `reads_leading_anchor_mismatch`. An exact copy is tried
first, so a read that has one is cut as before. A read with no such
placement, or more than one, still counts as having no anchor. The match
counts substitutions only, but an indel at the anchor's last base reads as
one substitution there, and the cut is then one base off. On made-up reads
such a read then finds no primer (`reads_no_primer`). An anchor shorter than 12
bases is always matched exactly. The setting joins the cache key only when
an anchor is matched with a substitution. `infer-design` still matches the
anchor exactly, since its reads only vote. The default is `0`. On the alfalfa
cohort `1` added 715 rows (213,514 reads); 531 of them are one G>T away from
their Ref or Alt row, and 20 are in the vendor's table.
Measured on the salmon 3K DArTag plate (DSalm21-6350, 1,104 raw FASTQs,
54-bp tags, `--gapped-rescue off`): with `0`, the table is byte for byte
the 0.13.0 table after the provenance cell. With `1`, reads without an
anchor fall from 13,505,332 to 2,048,910 (2.4% to 0.4% of reads),
2,789,193 more reads are assigned (+1.06%) and 2,304,149 more reach emitted
rows (+0.90%, and 0.65% to 3.20% per sample). 16 new rows pass the evidence
rules, none is lost and no row changes category. The Alt fraction per
marker and sample (depth of 20 or more) changes by 0.0000 at the median and
0.0185 at the 99th percentile, and 379 of 2,501,106 cells move by more than
0.05. Against the vendor MADC, recall is unchanged (99.50%), precision goes
from 77.40% to 77.27% (the 16 rows), and the share of cells with exactly
the vendor's count rises from 64.65% to 66.95%. In one sample, 2,441 of
5,468 recovered on-target reads had the substitution at the anchor's last
base (C read as T in 2,223), spread over 1,106 markers.

**In the design route, a tag carries its variant.** Tag reconstruction from the
primer table and probe design now keeps only the primer-started windows
that contain the bracketed variant. The pecan design has one marker
(Chr04_45131234) whose target carries a duplicated primer-bearing flank.
Both placements showed the Ref base at the variant offset, so the design
route reported the marker as ambiguous. With the rule, the pecan design
tags match the vendor's Ref/Alt rows at 3,100 of 3,100 markers (3,084
identical, 16 under vendor IUPAC codes). Any DArT marker table with
`MarkerName` and a bracket `TargetSequence` serves as the probe design,
extra markers included.

**Denoiser scaling.** At the default distance of 1 the eligible parents of
a sequence are its single-substitution neighbors, which `denoise_counts`
now enumerates and looks up once the centroids outnumber those neighbors
(the scan stays cheaper at an ordinary locus with a few dozen centroids,
and the function chooses per sequence). The selection is identical (a
randomized test checks it against the scan, the sweetpotato table
regenerates byte-identically from cache, and the alfalfa tables
re-stamped with 0.12.0 are byte-identical in body to the ones made with
the 0.11.0 denoiser).
The pecan panel has one paralogous locus (Chr04_23494647, with reads 10–16
mismatches from the design tags around a GGGGGG homopolymer, about 6,000
unique sequences per sample, and 409 rows in the vendor table) that made
the old pass quadratic. Its finalization ran for more than 90 minutes
before being stopped, and now completes in minutes. The generate QC does
not flag the locus yet, and a per-locus diversity and paralog warning is
the natural next addition.

At 0.12.0, the test suite had 80 unit tests.

**In 0.12.1 the finalization runs across the workers.** `generate`'s
finalization (protection, per-sample denoising, the pooled pass, the
bookkeeping) ran in one process. On a family of 169 rhAmpSeq runs with
150-bp windows and 637K reads per sample (311K distinct sequences per
sample, 67 per locus, so the lookup rule above never triggers) that stage
took 107 minutes against 32 for the eight-worker assignment. Stage timers
(`finalize: ... in N s` on stderr) showed where it went on a 44-run
family, with protection at 30 s, per-sample denoise at 154 s, and the
pooled pass at 1,123 s. Both
denoising passes are independent per unit of work, the per-sample pass per
sample and the pooled pass per locus (its aggregate, the protected set and
the gapped classifier that checks a move keeps the target allele), so
`finalize_counts(..., jobs=N)` now maps each over a process pool with the
panel and protected set sent once per worker. The selection is identical
to the sequential passes (a test asserts it on two loci and five samples
with reads moved by both passes, and the 0.12.0 tables regenerate
byte-identically from cache). Protection, the final bookkeeping and the
table write stay in the main process. The table is unchanged with
`--jobs 1`.

**Raw deliveries with barcodes of several lengths (0.14.0).** The 0.12.0
detection of the leading anchor pooled the
sampled reads and built the anchor from the prefixes at the modal tag
offset. DArT inline barcodes have 10 to 14 bases, about a fifth of the
samples each, so of 8 sampled files only two or three sit at the modal
offset, and the anchor grew into the barcode bases those few shared. On
the salmon validation plate (DSalm21-6350: 1,104 FASTQs, 2,979 loci,
common sequence `CGATGGATCCAGTGC` in the delivery's targets file; three
truncated files left out of the draws), detection from random subsets of
1, 2, 3 and 4 files (60 draws each) and of 8 files (150 draws) returned
the exact 15 bases in 0, 9, 19, 39 and 133 draws. Of the 17 misses with 8
files, 13 were one base too long and 4 two. A barcode on this plate ends
in A, G or T, 30–36% each, so an anchor one base too long fits about a
third of the samples and the others lose every read.

Detection now works per file. A barcode is constant within a file, so
each file gives one prefix, the most common among its shifted reads
(seen at least twice). That also absorbs a tag found a base early, which
the modal offset used to. The anchor is the longest suffix that every
file's prefix shares, and the check samples 24 files instead of 8. On the
same draws the exact sequence came back in 0, 39, 57, 58 and 150, and in
150 of 150 draws of 16 and of 24 files. In 3,000 further draws of 8 files
two anchors were one base too long, about what the barcode endings
predict (the chance that 8 barcodes end alike is 1 in 1,900). In 1,000
further draws of 24 files none was. Sampling 24 files of the plate takes
about 0.02 s.

Two rules cover files that are not one clean sample. A file that mixes
barcodes has its prefix shortened until 90% of its shifted reads would be
cut by it. The plate's three truncated files are such files (variants of
one barcode, the commonest in 18–27% of the shifted reads), and alone each gives
the common sequence plus the 2 or 3 bases its variants share, which cuts
95–96% of its tag-carrying reads. Files holding 90% of the shifted reads
must end in the same 8 bases, and the rest are set aside, so a failed
sample does not hide the anchor.

With up to 24 files the sample is the whole run, and the anchor is in
every file's prefix by construction. It then cuts every file where the
amplicon starts, even when it is longer than the common sequence: from
one file it is the whole prefix, barcode included, and from two files it
kept one to five barcode bases in 21 of 60 draws. In 40 draws each of 1, 2
and 3 files, the detected anchor was found in at least 97% of the
tag-carrying reads of every file in the run. So `auto` uses an anchor from
fewer than three files and warns not to reuse it for other samples, and
the stop message for an undeclared prefix says the same.

## Truncated reads: partial-read salvage with a locus guard (0.11.0)

A DArTag order whose delivered files were trimmed to 109–113 bp per file,
with several amplicons 1–9 bases shorter than the 109-bp window, showed
what the 0.10 rule "reads shorter than the tag are dropped" costs. Two loci
with 101- and 102-bp amplicons had no reads at all in the table (the vendor
counted 104,507 and 69,381), and a Y-specific locus lost 46 of 211 carrier
samples because one plate's reads were 106 bp. In cells where one
allele's amplicon is shorter than the other's, the rule discarded every
read of that allele, so the pipeline called the cell homozygous for the
other allele (546
Ref reads of 109 bp against 478 Alt reads of 108 bp in one sample).
**Truncated reads support alleles but never invent them (partial-read
salvage, on by default).** The pipeline primer-assigns reads shorter than
the window (adapter- or quality-trimmed reads at amplicons a few bases
short of the tag, or files trimmed to fewer bases than the tag) and then
credits them to the one full-length allele that has already earned a row
and of which the read is an exact prefix. Two guards keep this from
moving a call. The read must be longer than the longest
prefix shared between any two learned alleles of its locus (a locus credits
truncated reads for both target alleles or for neither, so a ratio can
never shift, and a read that does not reach the target base is always
ambiguous), and `--min-partial-length` defaults to `--tag-length` minus 9,
so at most nine tail bases go unobserved and primer-dimer fragments never
qualify. The default is `--partial-read-mode assign`, and `off` restores
the drop behavior. An `extend` mode that borrowed the design Ref suffix
to turn an unmatched prefix into a provisional allele existed through
0.11.0 and is now gone, because on the project above it manufactured a
RefMatch row from a 30-bp primer-dimer. A tag table that carries identical Ref
and Alt tags (presence/absence designs) shares its whole tag between the two
alleles, so the pipeline never credits a partial at such a locus. The QC
reports `partial_reads_assigned`, `partial_reads_ambiguous` and
`partial_reads_unmapped` per sample. The minimum partial length is part
of the cache fingerprint, so runs that relied on the old default of 30
rebuild their cache once.

**Measured on that project (564 samples, 3,040 markers, band 20).** The
default salvage credits 3.04M reads (+0.98%) to 37,359 cells at 979 loci,
makes 15,987 more cells callable for dosage, and raises count agreement with
the vendor on the 24,755 shared rows (Pearson r over nonzero cells) from
0.961 to 0.971, because the vendor counts these near-full reads too. Dosage
agreement with the vendor moves from 97.83% to 97.85% on 1.53M cells, and
BIGr `madc_summary` missingness (cells under 10 reads) falls from 7.55% to
6.62% across all cells against the vendor's 6.74% (per-sample median
7.20% → 6.22% against 6.38%). The locus guard, run against the same cache
without it, removes 504,677 of the salvaged reads from 7,914 cells at 269
loci, which are loci with a learned Match row that differs from Ref or
Alt only beyond the truncated length. It also reverts
469 of the 472 dosage-class changes that unguarded crediting introduces.
The 2,316 cells (0.15%) whose dosage class differs from the no-salvage table
are the allele-specific amplicon-length cases above, which the no-salvage
table calls homozygous. Two independent instruments show that the new
calls are right. Their haplotypes fall within the locus's four founder
haplotypes in the F2 families at 99.8% (GEN, n=1,067) and 100% (DV,
n=558), the F2 rate, and re-call in technical replicates at 98.6%
against 98.5% for the calls they replace. The vendor's own call agrees
with the new call in 1,276 of 2,164 cells and with the old one in 737.
Reads that stop before the target (a 35-bp junction product at one
Y-specific locus, 90-bp amplicons whose target sits beyond them,
primer-dimers) stay out, because they are below the length minimum and
would be ambiguous between Ref and Alt even above it.
The assign stage adds under a minute to a 50-minute run. The preamble now
records `min_partial_length=` beside `partial_read_mode=`.

**Measured on three other DArTag panels (salvage on against off, with the
same code, scripts and band 10).** Sweetpotato (80 samples, 81-bp tags)
gains +40,438 reads (0.04%) at 304 loci. Of 196,494 called dosage cells,
5 change class, and the vendor's own call agrees with the salvaged class
in all 5. Leaf/root replicate re-call is 90.11% either way, and count
correlation with the vendor table goes 0.9993 → 0.9997. Red clover (376
samples, 109-bp tags, primer-free panel) gains +941,538 reads (1.3%) at
823 loci and 8,733 more callable cells, and 786 of 717,768 called cells
change class (the vendor sides with the salvaged class in 714, with the
unsalvaged in 14). Dosage agreement goes 96.87% → 96.98% and count
correlation 0.9765 → 0.9845. Blackberry (376 samples, 109-bp tags) gains
+1,552,191 reads (0.76%) at 634 loci and 6,160 more callable cells, and
2,112 of 1,006,967 change class (1,994 against 50). Dosage agreement goes
95.18% → 95.39% and count correlation 0.9823 → 0.9867. Rows are
identical in every pair, because a partial read never establishes one.
The credited reads sit at loci whose
amplicons run short of the tag, where the counts land on the vendor's totals
(one red clover locus went 2,606 → 83,324 reads against the vendor's
83,303). Loci whose amplicons are shorter than the partial minimum (78–84
bp at the largest red clover examples) or whose reads end before the
distinguishing base stay uncredited, by design.

**One reading per row (0.11.0).** 0.10.0 read a row twice. Classification
confirmed a gapped reading on a unit-cost traceback with the composition
guard and the 12-base verified suffix, while `Variants`/`MarkerType` took
the fewest-openings alignment unconfirmed, so a row could list an indel its
category ignored, or be classified through a gap its annotation placed
elsewhere. Both now use `row_reading`. The cheaper of the two
substitution-only readings is the bound, the fewest-openings alignment is
the reading, and the function accepts it only when GAP_VERIFIED_SUFFIX
bases after its last gap verify it and it is well composed. It judges
composition on the equal-edit explanation that needs the fewest
substitutions (`fewest_substitution_alignment`), because the
fewest-openings explanation trades a gap opening for a substitution
wherever it can, and against the canonical the row is read from, so a
designed substitution never counts against an AltMatch row's indel
reading. A reading that fails is not a reading of the row at all. Both
consumers then classify the row at the fixed offset and describe it as
substitutions. On the project above this
re-labeled 76 of 28,793 rows (53 `Other` rows became RefMatch/AltMatch,
16 swapped between RefMatch and AltMatch, 7 became `Other`) and rewrote the
annotation of 554 rows whose listed indel sat inside the last 12 bases or
whose composition failed the guard (`both`/`indel` → `snp`). Counts moved by
97 reads in 66 rows through the category-aware pooled denoise.

**Freeze health (0.11.0).** Freezing a window panel (`--reuse-tags`)
keeps haplotype identity comparable across runs, but read geometry
drifts run to run and a frozen window can slide off the reads a new run
delivers. `normalize-reads --reuse-tags` therefore still runs the coverage
pass fresh placement would use and scores every frozen window against it.
The QC's `markers` table carries each window's predicted full coverage on
this run beside the window fresh placement would choose today and its
coverage, and `freeze_health` summarizes the read-weighted coverage of
the frozen panel against the fresh one, the markers losing more than ten
points, and the ten worst. One line on stderr reports what freezing costs
this run, and `--window-placement center` skips the pass. The check
leaves the excised FASTQs and the tag table unchanged.

**Vendor-only markers, re-derived.** Of the 53 markers in the tag table that
had no reads in the 0.10 table, 46 carry vendor counts (40,101 called
cells). By class, 33 markers (29,861 cells) have only primer-bearing
fragments that end before the target (the vendor counts them as Ref), and
10 (8,478 cells) have 44–77-bp amplicons that do contain the target,
recoverable only by a per-locus window and not by salvage, or, for two of
them, reads that are largely absent from the delivered files. Another 2
(1,762 cells) have 101/102-bp amplicons, which the pipeline has counted
since 0.11.0, and 7 have no reads anywhere and no vendor counts. The 46
markers whose vendor Ref and Alt rows are identical are a separate class.
Their target sits at position 110, one base past the
109-bp window (the vendor's SNP report lists them without a position, and
the 110th base segregates in the plates whose reads are longer than 109 bp).

## Tiled markers share their reads (`generate --tile-groups`, 0.14.0)

Tiles are markers that read the same tag window. They have a shared or
nested left primer, and Ref tags that agree except at the markers' variant
positions. A read that is reference at every one of those positions fits
each tile equally well, and up to 0.13.0 `generate` dropped it as a tie.
It now credits such a read to every tile of the amplicon that it fits.
`--tile-groups auto|declared|off` (default `auto`) links `LocusGroup`
members and finds undeclared tiles, and the design route also reads
`LocusGroup` from the probe design. Ties across tile families are still
dropped. The QC counts the extra credits as `tile_extra_credits_*`, so
`reads_assigned_full_length` still counts each read once. The tile families
are part of the per-sample cache key.

On the lettuce 3K DArTag panel (376 samples), 13 markers in 6 amplicons now
get, in one full-panel run, the same table cells as running each tile in a
panel of its own. 11 had zero reads before (now 6,562–103,852 each), and one
pair with identical Ref tags had split its reads 12,299 / 80,306 (now about
112,400 each). All other markers' rows are unchanged.

Against 0.13.0, and against published genotypes. This was measured on the
tile change alone, before the other 0.14.0 changes to how `generate` reads
rows. On 12 of those samples it wrote, with `--tile-groups off`, the MADC
and the variants table of 0.13.0, byte for byte. With the default only the
13 tiled markers differed, and the 8,898 rows of the other 2,987 markers
were the same. `call --ploidy 2` then called both tables, and the calls at
the tiled markers were set beside the genotypes of the published
realignment (96 sample-by-marker cells have one):

| Table | Right | Wrong | Not called |
|---|---|---|---|
| 0.13.0 | 11 | 0 | 85 |
| 0.14.0 | 92 | 0 | 4 |

In 0.13.0 a tile kept only the reads that carry its own alternate allele,
so a sample that is reference at the marker had no reads there and no call.
The samples are inbred lines, so this did not test a heterozygote.

## Genome paralog filter (`filter-paralogs`, 0.14.0)

On the public lettuce 3K DArTag data about two thirds of the reads come from
paralogous copies. A paralog read that carries the target base becomes a
RefMatch/AltMatch row, and `BIGr::madc2vcf_all` sums it into the target SNP,
so inbred lines look heterozygous. Raising `generate --min-identity` removes
the diverged copies but not the close ones. `filter-paralogs` is an opt-in
filter for such panels. It reads any MADC, from MADCATS or the vendor, with
or without the preamble, so it also filters vendor deliveries, and HapApp's
fixed-allele-ID output (columns `Code_version`, `AlleleID`, `CloneID`,
`AlleleSequence` and samples, IDs such as `|Ref_0001`, and merged counts
written as `12.0`). The command lives in `madcats_paralogs.py`, which imports
the MADC helpers it shares with `validate` from `madcats`, and `build_parser`
imports it when it builds the parser. Run as `python3 madcats.py`, the file
is `__main__`, so it registers itself as `madcats` before the filter module
imports it. Otherwise the module would load a second copy whose `MadcError`
`main` does not catch.

Design:

- **Aligner.** The command uses minimap2 through `mappy`, an optional extra
  imported only by this command, so MADCATS still has no required
  dependency. The index is a standard `-x sr` index (k=21, w=11). At map
  time the command allows single-seed chains (`min_cnt=1`,
  `min_chain_score=20`) and 50 hits (`best_n`). mappy reports neither AS
  nor XS, so the command recomputes each hit's DP score from CIGAR, NM,
  matching bases and block length with the pinned short-read scoring
  (+2/−8, gaps 12+2 or 24+1, ambiguous −1). Ties are exact.
- **Marker placement.** The command aligns each marker's Ref tag and keeps
  every equal-best site the search returns. It reads the CloneID
  `CHROM_POS` as a position on the genome given. The position picks among
  equal-best Ref-tag sites and stands in (±tag length) when the Ref tag does
  not align. When no equal-best site covers it, the command realigns the Ref
  tag to a k=11 index of the window around the position (±tag length +
  20 bp), and an alignment covering the position becomes the marker's site
  (`clone_id_site`), even when the tag scores better elsewhere. Without one
  the marker is `unplaced`. `--clone-positions ignore` turns these uses off,
  for a genome other than the one the CloneIDs refer to. On the lettuce
  vendor MADC against v8 it changes 11 markers. The 9 fallback windows
  become `unplaced`, keeping 1,032 rows labeled `paralog`, and 1 tie stays
  multi-copy. `Chr2_001081815` goes back to Chr4, dropping 11 rows that
  `use` keeps. The id95 labels do not change.
- **Labels.** Each haplotype gets its best score at its marker's site and
  its best score elsewhere. A haplotype that scores higher at the marker is
  `on_target`, one that scores higher elsewhere is `paralog`, and a tie is
  `ambiguous`. The command also realigns every haplotype to a k=11 index of
  its own marker's sites (±20 bp), and the site score is the higher of that
  and the genome-wide hit there. Without that realignment, 18% of id95
  haplotypes had no hit at their own marker, and 326 that bwa places on
  target were unmapped. Each marker's sites get an index of their own, so
  markers sharing a site never compete for the preset's hit limit. Hits are
  one locus when they share at least half of the shorter interval, both
  when the command merges a sequence's hits and when it matches a hit to its
  marker's site.
- **Actions.** The command drops paralog and ambiguous rows by default, or
  flags them in the `PICRef` column, renamed `GenomeLabel`. It never drops
  canonical rows. Every input row, dropped or kept, gets a line in the
  labels sidecar.

Measurements (lettuce v8 genome, 2.4 Gb, 12-core laptop):

| | id95 MADCATS MADC | DArT vendor MADC |
|---|---|---|
| Rows / distinct sequences | 17,847 / 17,846 | 732,534 / 732,154 |
| Run time, prebuilt index | 12 s (8 threads) | 2 min 15 s (8 threads), 9.4 GB |
| Rows kept | 12,695 | 113,667 |
| Reads in paralog rows | 16.0% | 63.3% |
| Keep/drop agreement with bwa-mem labels | 98.2% | 94.9% |
| Keep/drop agreement with the bwa prototype's output, rows / reads | 98.2% / 99.7% | 94.9% / 99.4% |
| Het rate (proxy), unfiltered → prototype → `filter-paralogs` | 12.6% → 6.44% → 6.40% | 19.9% → 6.79% → 7.02% |

Indexing took 50 s and 10.6 GB at peak, and the `.mmi` is 5.7 GB. The het
proxy sums Ref+RefMatch and Alt+AltMatch reads per marker and sample, calls
cells with ≥10 reads, and counts het where the minor allele has ≥10%. The
bwa-mem labels came from aligning the same haplotypes with `bwa mem -T 20`
(AS > XS unique). Variants tried and rejected:

- With default sr chaining, keep/drop agreement on id95 was 97.3%, against
  98.2% with single-seed chains and `best_n` 50.
- A k=15, w=10 index gave a DArT agreement of 94.4%, against 94.9% with
  k=21, and slower mapping.
- Also dropping site-realigned DArT haplotypes with ≥6 mismatches gave a
  het proxy of 6.93%, against 7.02%. The rest of the gap to bwa is minimap2
  finding fewer distant copies of highly diverged vendor haplotypes.

Count overflow. The counts of the lettuce vendor MADC passed through a signed
byte before the file was shared, so 90,913 cells across 1,108 markers are
negative (minimum −128) and the largest count is 127. The file does not show
which step did it, and none of six other vendor MADCs (alfalfa, red clover,
blackberry, sweetpotato, pecan) has a negative count. Counts of 128–255
appear as count − 256 (adding 256 matches MADCATS's counts for the same
cells), and larger counts wrap again. `read_madc` (and so `validate`) and `filter-paralogs`
now warn and record `count_overflow` in their reports. They never correct
the counts, since the wrapped ones are indistinguishable from real small
counts. The figures in the table above use the counts as stored.

HapApp layout. The id95 MADC rewritten in HapApp's layout (fixed IDs,
leading `Code_version`, every tenth row's counts as floats) gets the same
label, action and scores for all 17,847 rows as the raw MADC, and the same
QC totals. Moving the command into its own module left the id95 output, both
sidecars included, byte-identical.

Review fixes. An external review of the first version (cd2d7cb) gave a
counterexample for each of the defects below, and each is now a test
(`ReviewCaseTests`, and `FilterTests` with the fake aligner). Effects on
the lettuce MADCs, default `use` mode:

| Fix | Effect |
|---|---|
| Ref tag realigned at its CloneID position on disagreement | For `Chr2_001081815` the genome-wide search returned 51 hits, best on Chr4 (96), none at its Chr2 design site (156). Placed on Chr2, 11 of its 14 dropped DArT rows become `on_target` |
| Every haplotype scored at its own site, and the higher of the two scores kept | 530 DArT rows that the shared site index had crowded out get a site score, and 1 row (`Chr5_323370531`, genome-wide 86 at the site, 88 elsewhere, 94 realigned) becomes `on_target` |
| One locus rule for merging hits and for target membership | No label changes, but 850 DArT sequences had adjacent hits merged before |
| Every equal-best Ref-tag site kept for placement | No lettuce Ref tag has more than 8 |
| Multi-part `.mmi` refused | The lettuce index is one part, and reading its layout takes 0.03 s |

Together, 12 DArT rows (994 reads) go from dropped to kept and none the
other way. Keep/drop agreement with bwa-mem on the 726,693 DArT Match/Other
rows with bwa labels rises from 94.8128% to 94.8136% (+6 rows), and id95
labels do not change (97.3484% on 11,842 rows). The DArT run took 76 s,
against 78 s for cd2d7cb in the same session.
For `Chr2_001081815`, both the hit limit and the ambiguity codes matter. The
vendor tag, or the tag with R and M read as N, misses the design site at
`best_n` 50, 200 and 1,000 and finds it at 5,000. With the codes resolved
to bases the search finds it at `best_n` 50. bwa agreement is concordance,
not truth, and source-known fixtures for both errors (target evidence
removed, paralog evidence kept) are still missing.

Module audit. A code and test audit of `madcats_paralogs.py` identified and
fixed three defects:

| Defect | Effect before | Now |
|---|---|---|
| A minimap2 index in several parts was refused only as `--genome-index` | Given as `--genome` it loaded, mappy searched its first part, and the command judged markers on later contigs without their own site | Refused whichever option names it |
| `validate` and `filter-paralogs` took a processed MADC's `readCountSum` column for a sample | QC read totals of `filter-paralogs` doubled, and `validate` listed it among the samples | Skipped by the helper both use |
| A run that failed while writing (a non-numeric count in a late row) | A truncated MADC and labels file stayed on disk | Removed |

The rest changed no output. `filter_paralogs`, 211 lines doing five jobs, is
now five functions, and both passes read their rows through one generator.
The command checks the MADC's header before it loads the index. Names and
comments now agree with the code. They say that a marker's CloneID position
places it as well as its Ref tag, that the score is that of the reported
alignment and not minimap2's `AS`, and that the genome-wide search returns
up to 51 hits and not 50. The module says what is minimap2's (Li 2018 and
Li 2021) and what is MADCATS's own.
The outputs of eight runs on the data below were the same before and after,
byte for byte, and the same on one thread and on four.

Both passes skip rows with an empty `AlleleID`, or too short to hold the
identity columns, and the QC totals do not count them. That is now
documented and tested. Counting them would add a key to the QC JSON and was
left for a decision.

What the kept rows of the vendor MADC are. The filter keeps 113,667 of the
lettuce DArT MADC's 732,534 rows. Read counts in this paragraph and the next
add 256 to the negative cells.

| Kept rows | Rows | Share of the kept reads |
|---|---|---|
| Canonical Ref and Alt, `on_target` | 5,687 | 87.5% |
| RefMatch, AltMatch and Other, `on_target` | 105,913 | 12.4% |
| `unmapped`, and 9 canonical rows kept despite their label | 2,067 | 0.1% |

Most of the 105,913 are not haplotypes that recur in the germplasm. In
89,070 of them (84%) no sample has 5 reads. Another 8,779 reach 5 reads only
in 25 samples that stand apart from the other 351. The 25 are the samples in
which the designed alleles hold less than three quarters of the kept reads
(4 to 71%, against a median of 90% in the others), and the filter drops
76.1% of their reads at the median, against 57.5%. The sample table names
them (PI accessions, SAL lines, IVT 280, UC96US23, two other lines and two
mixes of Salinas DNA with one of them) but not their species. Of the
remaining rows, 6,367 reach 5 reads in one to four of the 351 samples and
1,697 in five or more. These 1,697, at 1,037 markers, hold 95% of the reads
that all 105,913 rows have in the 351 samples, and 1,290 of them are within
3 differences of the reference at their site. bwa mem keeps 71% of the
105,913 rows and 92% of their reads.

Lettuce against blastn. blastn 2.17.0 (`-task blastn -word_size 11`, no
masking, as for alfalfa below) aligned a sample of 18,763 rows of the vendor
MADC to the v8 genome. Each row got a label from the bit scores by the
filter's rule, with the marker's site widened by 20 bases as its home. The
sample holds every kept `on_target` RefMatch, AltMatch and Other row that
has 5 reads in a sample and reads in 5 samples ("well supported"), and
random draws of the other rows. The whole table would have taken about 11
hours on 8 threads. "Same decision" is to keep or to drop, as the default
does.

| Rows | In the sample | Filter and blastn, same decision | Filter and bwa mem | bwa mem and blastn |
|---|---|---|---|---|
| Dropped as `paralog`, well supported | 3,000 of 65,119 | 99.6% | 99.8% | 99.5% |
| Dropped as `paralog`, others | 2,000 of 528,208 | 99.4% | 99.2% | 99.0% |
| Dropped as `ambiguous` | 1,500 of 25,540 | 91.5% | 89.3% | 87.2% |
| Kept as `on_target`, well supported | 8,763 of 8,763 | 68.9% (88.9% of reads) | 80.4% | 85.0% |
| Kept as `on_target`, others | 3,000 of 97,150 | 50.8% (71.1% of reads) | 71.9% | 75.3% |
| `unmapped`, which the filter keeps | 500 of 2,056 | 7.2% | 31.2% | 74.4% |

The three agree on what the filter drops. They differ on what it keeps, and
the difference grows with the row's distance from the reference at its own
site (the score lost there, 10 for a substitution). Of the well-supported
kept rows:

| Distance from the site | Rows | Share of their reads | Kept by bwa mem and by blastn | Dropped by both |
|---|---|---|---|---|
| 1 to 3 | 3,726 | 76.9% | 97.4% | 0.8% |
| 4 or 5 | 2,001 | 12.0% | 71.2% | 12.3% |
| 6 or more | 3,036 | 11.1% | 27.4% | 42.5% |

blastn aligns 86% of the rows 6 or more from the site over the whole tag
there, at 95% identity or less, so they are diverged sequences and not
partial reads. The genome-wide search seeds with 21 bases and misses copies
of such sequences that bwa mem and blastn find, while the realignment at the
site seeds with 11. Of the 1,697 rows that recur in the 351 samples, both
aligners keep 1,480 (87%, with 91% of the reads) and both would drop 122
(7%, with 5%). Rows the filter keeps and bwa mem would drop hold 0.97% of
all kept reads, well-supported rows that blastn would drop hold 1.26%, and
well-supported rows that both would drop hold 0.71%. These reads are
concentrated. Of 2,986 markers, 61 have a tenth or more of their kept reads
in rows bwa mem would drop, 61 in rows blastn would, 33 in rows both would,
and 10 have a quarter or more in rows both would. blastn places 90% of the
sampled `unmapped` rows elsewhere, but all 2,056 of them hold 26,000 reads.
So both aligners confirm the rows the filter drops, and it keeps about 1% of
reads that they would not, in rows far from the reference. The two aligners
share the reference with the filter, and their agreement is still not truth.

Delta smelt GT-seq, placement against the primers. The public delta smelt
GT-seq dataset (Zenodo 10.5281/zenodo.19069550, 96 samples) provides a second
species and platform along with an independent answer for where each marker
lies. That answer is the 81 bases from its forward primer,
found by exact search of both primers in the genome (GCA_021917145.1,
437 Mb). The MADC has 368 markers, 1,527 rows and 10.2 million reads.

| Run | Markers at the expected site | Unplaced | Rows labeled |
|---|---|---|---|
| CloneIDs renamed to CHROM_POS of the target | 368 | 0 | 1,527 on_target |
| The same, `--clone-positions ignore` | 368 | 0 | 1,527 on_target |
| 29 markers' positions moved 5,000 bases and 15 put on another chromosome | 324 | 44, the moved ones | 1,350 on_target, 177 unplaced |
| The same, `--clone-positions ignore` | 368 | 0 | 1,527 on_target |
| CloneIDs as generated (locus names such as `NC_061060_1_U618`) | 354 | 14 | 1,494 on_target, 33 unplaced |

The filter labeled no row `paralog` or `ambiguous` and dropped none. The
panel has no paralogs in this genome, so this checks placement and false
positives. A marker with a wrong position is left unplaced, not misplaced.
In the last run 100 locus names end in an underscore and digits, and the
filter reads them as CHROM_POS. For 14 the number is not within the tag and
the marker stays unplaced. The filter takes a CloneID that looks like a
position for one, which `--clone-positions ignore` avoids. Eight runs took
38 s on four threads, building the index once.

Planted paralogs. The record above says the agreement with bwa mem is
concordance and that cases with a known answer were still missing. They
were built in the smelt genome. For each of 105 markers drawn at random, a
changed copy of the genome around its tag (the tag and 100 bases either
side) went into the genome as a contig of its own, and the MADC got the rows
a co-amplified copy would give (the copy's tag, and that tag with one more
substitution, with half the Ref row's reads each). The runs used fifteen
markers per class, three random draws, CloneIDs in CHROM_POS form and the
default options:

| Planted copy | Rows from the copy labeled `paralog` | Rows of the marker itself labeled `on_target` |
|---|---|---|
| None (263 markers per draw) | | 3,348 of 3,348 |
| 1 substitution from the Ref tag | 90 of 90 | 173 of 179 (4 `ambiguous`, 2 `paralog`) |
| 2 substitutions | 90 of 90 | 168 of 170 (2 `ambiguous`) |
| 4 substitutions | 90 of 90 | 165 of 165 |
| 8 substitutions | 90 of 90 | 183 of 183 |
| 1 substitution and a 2-base deletion | 90 of 90 | 167 of 167 |
| Identical copy | | 1 of 192 and 191 `ambiguous`, of which the filter kept 90 canonical rows |
| 4 substitutions, copy not added to the genome | 0 of 90 because all are `on_target` | 177 of 177 |

- The filter labeled every row from a copy that is in the genome `paralog`
  and dropped it, 450 of 450, and mislabeled no row of an unplanted marker.
- Of the 864 rows of markers with a copy in the genome, the filter lost 8
  rows, all at copies one or two bases from the Ref tag. An allele of the
  marker that is as near the copy as its own site is `ambiguous`, and one
  that carries the copy's base is the copy's sequence.
- An identical copy makes the marker's rows `ambiguous`, and the default
  drops them and keeps the canonical Ref and Alt rows.
- The filter cannot see a copy that is not in the assembly, so it keeps that
  copy's rows as alleles of the marker.

The same design, twenty markers on a random genome, is in the test suite
(`PlantedCopyTests`).

Alfalfa, two aligners and two families. The alfalfa 3K panel is a second real
panel with paralogs, in an autotetraploid, and its public data allow three
checks that the lettuce record lacks. They place each marker from more
sequence than its tag, label each row with two other aligners, and map each
row genetically.

- The MADCs are the two F1 families of the G3 article jkag131, with fixed
  allele IDs. I195 x J432 has 186 samples, 2,999 markers and 7,517 rows of
  54-base tags, and E115 x F628 has 374 samples, 2,989 markers and 8,731
  rows of 81-base tags. The filter also ran on the panel's haplotype
  database (23,469 haplotypes, Zenodo doi:10.5281/zenodo.10681524) as a
  third table.
- The first genome is the monoploid assembly of cultivar Bolivia
  (GCA_051527215.1, eight gapless chromosomes, 776 Mb), a genome of another
  cultivar than the panel's. The panel's 361-base design sequences differ
  from it at a median of 3 bases, and at 17 or more for a tenth of the
  markers. The second is the genome the panel was designed on, chromosome
  set 1 of XinJiangDaYe (see "The design genome" below). The first shows
  what a user gets without the design genome, the second what the filter
  does in its intended use.
- A marker's home on this genome is where its design sequence (180 bases
  either side of the target, from the panel's probe table) aligns. bwa mem
  placed 2,745 of the 3,000 uniquely and minimap2 2,780. The 2,735 that both
  place uniquely are at the same base in both, and are the markers judged
  below. Another 22 have a unique place on a chromosome with another number
  than the panel names, and the rest have no unique place.
- Each table had two runs, one with `--clone-positions ignore`, as a user
  must run it on a genome the CloneIDs do not refer to, and one with the
  default after renaming the CloneIDs to the chromosome and target position
  on this genome, as it runs on a design genome. The first run took 47 s and
  5.2 GB with the index built, the others 7 to 8 s.

Placement, for the markers with a home:

| | E115 x F628, 81-base tags (2,730 markers) | I195 x J432, 54-base tags (2,734) |
|---|---|---|
| `ignore`, at home | 2,669 | 2,487 |
| `ignore`, several equal-best sites with one at home | 17 | 28 |
| `ignore`, somewhere else | 15 | 25 |
| `ignore`, not placed | 29 | 194 |
| Positions on this genome, at home | 2,730 | 2,727 (7 not placed) |

Without positions, the filter places a Ref tag that differs from this genome
where it matches best, or nowhere. It puts 0.5 to 0.9% of the markers in
another copy and leaves 1% (81 bases) to 7% (54 bases) unplaced, keeping all
their rows. With positions, it aligns the tag again at its own site and
places every marker but seven.

Rows and reads by label, with positions. In E115 x F628 7,928 rows are
`on_target` (90.9% of reads), 357 `paralog` (4.3%), 297 `ambiguous` (3.8%),
9 `unmapped` and 140 `unplaced` (0.9%). The filter drops 437 rows with 4.1%
of the reads and keeps 217 canonical rows with 4.0% despite their label. In
I195 x J432 the shares are 88.7%, 4.7%, 4.5%, 0.3% and 1.8%, and the filter
drops 4.2% of the reads. Of the database's 23,469 haplotypes 1,145 are
`paralog` and 930 `ambiguous`. Lettuce lost 63% of its reads, while alfalfa
has little to remove.

Labels against bwa mem and blastn. bwa mem (`-a -k 12 -T 20`) and blastn
(word size 11, no masking) each aligned every row to the same genome, and
each row got a label from the aligner's own score by the rule the filter
uses. The best score is at home, is equalled elsewhere, or is elsewhere. The
table counts rows of the markers placed at home. "Same decision" joins the
labels by what the default does with the row, which keeps `on_target` and
`unmapped` and drops `paralog` and `ambiguous`:

| Table, run | Rows | Same label and same decision as bwa mem | Same label and same decision as blastn |
|---|---|---|---|
| E115 x F628, positions | 7,916 | 99.42%, 99.81% | 99.42%, 99.68% |
| E115 x F628, `ignore` | 7,716 | 99.49%, 99.86% | 99.49%, 99.74% |
| I195 x J432, positions | 6,768 | 98.63%, 99.44% | 98.73%, 99.56% |
| I195 x J432, `ignore` | 6,145 | 99.27%, 99.56% | 99.35%, 99.63% |
| Haplotype database, positions | 21,155 | 99.14%, 99.53% | 98.90%, 99.28% |
| Haplotype database, `ignore` | 20,551 | 99.17%, 99.54% | 98.99%, 99.35% |

bwa mem and blastn give each other the same decision for 99.82% and 99.65% of
the two families' rows and 99.37% of the database's, so the filter is as near
to each of them as they are to one another. For RefMatch and AltMatch rows alone the filter and bwa mem
agree on 99.5% (81 bases) and 98.8% (54 bases). All 297 rows the filter calls
`paralog` in E115 x F628 are `paralog` for bwa mem.

Where the rows map genetically. In a full-sib family a haplotype is inherited
with the haplotypes near it on the same chromosome copy, so across the
progeny its share of the marker's reads rises and falls with theirs, and a
row from a paralogous copy follows the haplotypes around that copy instead.
For each row whose share varies in the family, the check finds the ten rows
of other markers that correlate with it most strongly (0.4 or more in
absolute value, three or more needed) and looks up their markers' homes. The
row is linked at home when 60% or more of them lie within 15 Mb of its
marker, and linked elsewhere when 60% or more lie on one chromosome and
fewer than 20% near the marker. No alignment of the row enters this.

| Family, run | Rows judged | Kept rows linked at home | Rows labeled `paralog` that are linked elsewhere, at home with the other site far away, and at home with it near |
|---|---|---|---|
| E115 x F628, positions | 2,877 | 2,701 of 2,768 (97.6%) | 38, 7, 29 |
| E115 x F628, `ignore` | 2,816 | 2,671 of 2,736 (97.6%) | 36, 5, 21 |
| I195 x J432, positions | 2,585 | 2,425 of 2,485 (97.6%) | 22, 4, 31 |
| I195 x J432, `ignore` | 2,408 | 2,286 of 2,340 (97.7%) | 20, 1, 21 |

- Of the rows the filter keeps, 97.6% map to their marker in both families.
  More than half of the others are at some 30 markers where every kept row
  maps elsewhere. There the marker itself is somewhere else in the family
  than its design sequence is on this genome, which no row label can mend.
  The rest, 22 to 28 rows or about 1% of the kept rows judged, are rows from
  another place that the filter did not catch, because it cannot see a copy
  that this genome lacks or holds in another form.
- Of the `paralog` rows that linkage can decide, 84 to 95% map elsewhere, and
  for 25 of 38 and 18 of 22 the region they map to holds the site the filter
  named.
- For 21 to 31 `paralog` rows the better site is on the marker's own
  chromosome within 15 Mb, for most of them 1 kb to 1 Mb away. Such a copy is
  inherited with the marker, so linkage says nothing about them.
- RefMatch and AltMatch rows that map elsewhere are 9.2% of those judged
  before the filter and 5.5% after in the larger family, and 8.3% and 5.2% in
  the smaller.
- A RefMatch or AltMatch row with reads in every sample of the family is two
  to three times as common among `paralog` rows as among `on_target` rows,
  at 23% against 8%, and 43% against 13%.

Genotypes. An experimental beta-binomial genotype caller (`madcats call --prior norm`,
moved to the separate `madcats-call` branch rather than 0.14.0) ran on each
family before and after the filter, and the comparison is with the article's
published dosages, which
come from the same reads. Over the 986 and 974 published targets the share
of equal dosages moved from 89.80% to 89.87% and from 90.11% to 90.33%. Of
the 211 markers that lost a row in the larger family only 29 are among the
published ones (2.9%, against 7.1% of the panel), and there the share rose
from 86.3% to 86.9% with 11% of the genotypes changed. The estimated
overdispersion rose from 40 to 50 and from 30 to 40 because with those rows
gone the counts scatter less.

A count of the progeny genotypes that the two parents' genotypes cannot give
was tried as a test and is not one. Reads of a paralog make a parent look
heterozygous, and a heterozygous parent allows every progeny genotype, so the
count rewards the rows the filter removes. It was 1.86% before and 2.20%
after at the markers that lost a row. At chr4.1_040870396 it went from 0 to
189 of 372 when the filter dropped one row. That row has a quarter to three
quarters of the marker's reads in every one of the progeny, which no allele
of a tetraploid cross has (two copies in each parent leave 1 progeny in 36
without it). The row differs from the Ref tag at five bases and matches a
copy 10 kb away better.

The design genome. The panel's probe table names
`M_sativa_genome_XinJiangDaYe_set1_v1.fasta`, and every CloneID is on a
chromosome named `chrN.1`, so the panel was designed on one of the four
chromosome sets of the XinJiangDaYe assembly (figshare,
doi:10.6084/m9.figshare.12327602, CC BY 4.0, with `chr1.1` to `chr8.4` and
9,789 unplaced sequences). Set 1, `chr1.1` to `chr8.1`, served as the
genome, and the MADCs ran as they are, in the default mode, so that their
own CloneIDs are the positions. bwa mem places 2,984 of the 3,000 design
sequences uniquely and minimap2 2,992, every one at the position its CloneID
names and without a single difference, so here a marker's home is its CloneID
position.

| | E115 x F628, 81-base tags | I195 x J432, 54-base tags | Haplotype database |
|---|---|---|---|
| Markers placed at their CloneID position | 2,989 of 2,989 | 2,999 of 2,999 | 3,000 of 3,000 |
| Of them, Ref tags with several equal-best sites, settled by the position | 17 | 34 | 17 |
| Rows `on_target`, `paralog`, `ambiguous` | 8,388, 207, 136 | 7,211, 145, 159 | 22,309, 680, 480 |
| Share of reads on those rows | 96.0%, 2.2%, 1.8% | 94.6%, 2.6%, 2.8% | |
| Rows dropped, and their reads | 296, 2.6% | 202, 3.0% | 1,113 |
| Same label as bwa mem, same decision | 99.61%, 99.85% | 99.48%, 99.76% | 99.32%, 99.69% |
| Same label as blastn, same decision | 99.59%, 99.72% | 99.49%, 99.68% | 99.10%, 99.43% |
| Kept rows linked at home | 3,053 of 3,184 (95.9%) | 2,740 of 2,845 (96.3%) | |
| `paralog` rows linked elsewhere, at home with the other site far away, and at home with it near | 29, 3, 27 | 17, 1, 33 | |

- On the design genome no marker is unplaced or put in another copy, with
  CloneID positions or without them (`ignore` leaves the 17 and 34 Ref tags
  with several sites unsettled and makes no other change), and the filter
  places the 54-base tags as well as the 81-base ones. On the other
  cultivar's genome 1 to 7% were unplaced.
- Fewer rows are labeled, with 207 `paralog` and 136 `ambiguous` in the
  larger family against 357 and 297 on the other genome, and no row
  `unplaced` against 140. A genome of another cultivar makes some alleles
  look like copies.
- The filter keeps or drops the same rows as bwa mem for 99.7 to 99.9% and as
  blastn for 99.4 to 99.7%, as on the other genome.
- Of the `paralog` rows that linkage can decide, 91% (29 of 32) and 94% (17
  of 18) map elsewhere. Of the kept rows 96% map to their marker, and the
  others are mostly at some 60 markers where every kept row maps elsewhere
  (102 of 131 rows at 63 markers, and 86 of 105 at 54), where the marker is
  somewhere else in the family than in this assembly. Apart from those, 29
  and 19 kept rows, under 1% of those judged, map away from their marker.
- Genotypes do not gain. Against the published dosages the larger family
  stays at 89.80% and the smaller goes from 90.11% to 89.93%. In alfalfa the
  filter removes 2.6 to 3.0% of the reads, its labels hold up against two
  aligners and against inheritance, and it has no measurable effect on the
  target genotypes. Alfalfa is a panel that does not need the filter.

A haplotype-resolved reference. The assembly the alfalfa panel was designed
on has four copies of every chromosome, and the panel used one set of them.
Another tetraploid cultivar whose haplotypes are in the INSDC archives
(RegenSY, with haplotype 3, GCA_054855475, and haplotype 4,
GCA_054883285) shows what the filter does when it gets more than one set.
The genome was chromosomes 1 to 3 of one haplotype, then of both, and the
table was the 3,378 rows of the larger family at the 1,193 markers designed
on those chromosomes.

| Genome, run | Markers placed at one site | Ref tag with several equal-best sites | Rows `on_target` | `ambiguous` | `paralog` | RefMatch and AltMatch rows dropped |
|---|---|---|---|---|---|---|
| One haplotype, `ignore` | 1,077 | 27 | 2,921 | 115 | 71 | 114 of 992 |
| One haplotype, positions | 1,103 | 16 | 2,954 | 103 | 94 | 115 of 992 |
| Two haplotypes, `ignore` | 648 | 518 | 1,372 | 1,565 | 361 | 655 of 992 |
| Two haplotypes, positions | 1,148 | 29 | 1,171 | 1,490 | 670 | 637 of 992 |

With the second haplotype in the genome the filter drops two thirds of the
RefMatch and AltMatch rows where it dropped one in nine, and keeps 1,271 to
1,523 Ref and Alt rows only because it always keeps canonical rows. A row
that is the other haplotype's allele matches that haplotype better and is
labeled `paralog`, and one that both haplotypes carry is `ambiguous`.
CloneID positions place the markers (1,148 at one site against 648) and do
not help the rows.

The design assembly itself says the same. With sets 1 and 2 of XinJiangDaYe
as the genome and the larger family's whole MADC, 1,199 of the 2,989 Ref
tags have an identical copy on set 2 (all settled by the CloneID position),
3,757 rows are `ambiguous` and 1,229 `paralog` where 136 and 207 were, and
the filter drops 1,969 of the 2,753 RefMatch and AltMatch rows where it
dropped 296. It keeps 3,017 Ref and Alt rows only as canonical rows.
Indexing two sets (1.6 Gb) took 8.3 GB of memory, and three sets and all
four (2.7 Gb) did not fit in the 13 GB available here. A polyploid or
haplotype-resolved assembly has to be cut down to one set of chromosomes
before it goes to the filter, and for this panel that is set 1.

This record does not cover FASTQs of this panel, and so a MADC from
`generate` (a search found no public alfalfa DArTag reads), or planted
copies in these genomes.

Tiled markers with the paralog filter. `generate` credits a read
that fits several tiles of one amplicon to each of them (`--tile-groups`).
That work and the paralog filter were written on separate branches and
first met at the merge. A synthetic panel checks them together
(`tests/test_tiled_markers.py`). It has two tiles with variants at tag
positions 31 and 56 of one 81-base window, a third marker elsewhere, ten
diploid samples with every combination of the two variants, and the tags
written both ways a tile's tag can carry the other tile's variant, as an
ambiguity code (the DArTag way) and as the reference base.

- `generate` gives both tiles all 60 reads of every sample. With ambiguity
  codes in the tags no read equals a Ref or Alt tag, so those two rows are
  empty and every read is on a RefMatch or AltMatch row. A genotype taken
  from the Ref and Alt rows alone would have no reads.
- `filter-paralogs` places both tiles at the one site and labels every row
  `on_target`, so the filtered table is the same as its input.

## How `generate` reads rows, and primer removal (0.14.0)

The changelog says what each change does. The figures here are from the pecan, sweetpotato,
alfalfa and blackberry DArTag cohorts and from three sets of simulated haplotypes.

**Unresolved ends.** 2.2% to 3.2% of rows get the `unresolved` token (0.7% to 2.0% of reads), and
0.12% to 0.22% of reads move from `RefMatch` or `AltMatch` to `Other`. None moves to the other
allele. On the simulated haplotypes the rows counted for the wrong target allele fall from 1.2% to
0.13%, and the substitutions written that no haplotype carries from 108,592 to 8,312, while 1.0%
fewer rows are counted for the right allele. Rows without the token are written as before, except
a few whose counts change because the pooled denoiser groups rows by category. Read at the fixed
offsets, as before, such an end shows substitutions that no sample carries, and an insertion or
deletion before the target can put the other allele's base on it. Read through the unverified
gap, it is right more often but shows gaps in rows that have none.

**A gap before the unresolved end.** A row can carry a real insertion or deletion and, later, a
gap too close to its end to verify. `generate` first read such a row as unresolved from the
earlier gap on. It now keeps an earlier gap when the 12 bases after it read with at most 2
mismatches, and leaves the row unread only from the later gap on. On haplotypes made up with a
known allele, 2,072 rows go from `Other` to the right allele and 2 to the wrong one. On the real
cohorts, with this and the read-continuation changes below, 18 rows (78,992 reads) leave `Other`
on sweetpotato, 7 (8,444) on pecan and 5 (2,215) on alfalfa. Of the sweetpotato rows whose whole reads were aligned by hand, 34,282 reads now get the
base the read carries and 1,569 the other allele; all 19 rows whose target lies past the row end
stay `Other`. Without the test on the 12 bases, an alfalfa row that is a left primer followed by a
sequencing adapter (43,048 reads, no insert) read as `RefMatch`. Where reads run past the tag,
read continuation is asked first, so a row it can settle is settled as before.

**Read continuation.** On the simulated haplotypes the rows counted for the right allele rise from
91.7% to 94.8% (v0.13: 92.2%), and unread rows fall from 3.2% to 0.06%. Rows counted for the wrong
allele stay at 0.14% (v0.13: 1.15%). On pecan 140 rows are settled (133,213 reads), and on
sweetpotato 53 (140,465 reads).

The read pass counts a tag's continuations once a sample has three reads of it, the first two
included, so the order of reads in a FASTQ changes nothing. A continuation counts when 60% of the
tag's reads that reach the compared length carry it. Each tag is compared at the longest length
90% of its own reads reach. As first built, the share was taken over each sample's three commonest
continuations, and nine more pecan rows were settled. Recounted from the reads, the commonest
continuation of those nine has 40% to 59%. In seven of them it is far ahead of the second (45
reads against 7): read errors scatter the rest. The pooled denoiser reads rows with the same
continuations as the table.

Counting continuations from a tag's first read, without the three-read rule, added 39% to the
pecan cohort's run time (1,929 s against 1,384 s when it was measured).

**Ties between the Ref and Alt readings.** When the Alt tag needs fewer separate gaps for the same
number of edits, 0.03% to 0.10% of rows change category (0.002% to 0.04% of reads), all of them to
`AltMatch`.

**`Variants` from the reading the category came from.** 0.07% to 0.25% of rows get other
`Variants` (28 to 75 rows). With primers kept, no row is left whose `Variants` and category put
different bases on the target. Without primers up to 27 rows per panel still do, nearly all of them
rows of another length than the Ref row, which are read again as printed.

**Where the right primer cut lands.** Against the full-length reads of a pecan and a sweetpotato
DArTag cohort, 99.4% and 99.2% of reads were in rows cut at exactly the right base. The rest were a
few bases off, with primer bases left or sample bases removed. Nearly all of those rows show five
or fewer bases of the primer, or a primer copy that differs from the primer, or a repeat in which
two cuts fit equally well. The tag itself then cannot settle where the primer starts. An insertion
or deletion within about 5 bases of the right primer is the usual cause. A cut at the designed
position in a row whose last 8 bases and primer bases are as designed was wrong in 0.2% to 0.3% of
rows, and any other cut in 3% to 5%. These figures predate the rule in the next paragraph. Without
primers, the rows of a 54-base alfalfa tag are about 25 bases long.

**The cut keeps the base a row's category was read from.** 14 rows on pecan and 5 on alfalfa now
keep their right primer, and none on sweetpotato or blackberry. 10 rows on pecan, 17 on alfalfa, 3
on sweetpotato and 1 on blackberry, all `Other`, are now cut where their primer is found. No row
merges or splits, and no read moves between alleles. Rows whose category and `Variants` disagree
fall from 37 to 27 on pecan and from 22 to 18 on alfalfa. Against pecan's full reads, 7 of the 14
rows are now cut right or one base late. The other 7 took their category from a primer base, and
now keep 1 to 16 primer bases.

**Rows of two allele groups stay apart.** Rows that `generate` put in different allele groups can
become the same sequence once the right primer is cut. They now keep their right end and stay
separate. This happens at one alfalfa marker (2 rows) and nowhere on pecan or sweetpotato. There
the tag ends where the primer starts, and the cut removes a last base that is not the primer's.
Merged, 1,378 Alt reads had joined an `Other` row. With primers removed, no read changes allele
group on the three cohorts.

**Tile groups.** `--tile-groups auto` no longer joins two declared groups through an undeclared
marker. A marker that leads its group has an empty `LocusGroup` cell and now counts as declared.
On the grapevine panel `auto` had linked `12_996164__t192` with `13_13607473` that way; their
shared window is chromosome 12 sequence.

**Run time and memory.** With 8 jobs, and run back to back with 0.13.0, the sweetpotato cohort
(80 samples) takes 189 s against 323 s, and the alfalfa cohort (356) takes 221 s against 417 s.
The pecan cohort (376) took 657 s against 1,249 s. Those two pecan runs were not back to back, and
the 657 s is from before the caches moved to gzip level 6. The main process peaks at 7.0 GB on
pecan, 4.1 GB on alfalfa and 1.8 GB on sweetpotato, against 12.5 GB, 9.4 GB and 2.9 GB with 0.13.0
(peak memory footprint, which counts compressed pages).

Each worker holds one sample at a time. Its read pass peaks at 136 MB to 293 MB on one sample of
these cohorts (peak resident size). That is 2% to 9% more than without the shortcuts, because the
primer search keeps a store of 5 MB to 13 MB.

The read pass is about four fifths of a run, and three things dominate it. Each is done the cheap
way that gives the same answer. A tag with an N is compared with a sequence in the stretches
between its N's. The gapped prescreen makes a design tag's bit masks once, runs that tag's pass
first, stops at the first of its two passes that settles the question, and skips the Alt tag when
the Ref tag's bound is already too far. The primer search is taken up from its state after 12
bases, which reads of one amplicon share. A start that leads to no primer is not kept. Reads that
match no primer share few starts, and keeping theirs added about 100 MB to a worker on a sample of
random reads.

Most of a run's memory is sequences seen once or twice: 82% of the sequences of an alfalfa sample
have one read. Partial reads are added without copying a sample's tables. Evidence is tallied
only for sequences that reach a route's read count in some sample, because no other sequence can
pass. A sample as read is let go once it is denoised. The per-sequence quality tallies are
counted and cached, and they stay in the worker unless the quality route is on.

Each shortcut gives the answer of the plain computation (`tests/test_same_answers.py`). With the
shortcuts, the three cohorts' tables and variants sidecars are the same byte for byte as without,
the cache contents are the same, and the QC files are the same apart from the time stamp and the
output paths.

## Mixed-length panels (0.15.0)

A DArTag panel can mix tag lengths, for example 71 bp and 109 bp markers from two design rounds.
`generate` reads each marker's tag length from its tags and makes one pass per tag length over each
read. Each pass uses only that length's markers, mismatch limit, and partial-read rule, and resolves
tile families and `LocusGroup` declarations within the length. The passes share one primer lookup,
and a read start seen before reuses its answer. The reference is one run per tag length with 0.14.0,
and a mixed-length run must write the same rows in every case.

Markers of different lengths do not compete for a read. Comparing them would need a rule across
lengths, such as edits per base, and no data could set one. Sequencing errors also gather toward
the end of a read, so a 109 bp tag carries more errors per base than a 71 bp tag cut from the same
read.

**A mixed-length panel beside one run per length.** On the simulated haplotypes of the pecan and
sweetpotato panels, about a quarter of the markers were cut to 61 bp (805 of 3,100 and 816 of
3,120). One run wrote the same rows, cell for cell, as two 0.14.0 runs, one per length (37,612 rows
on pecan and 37,877 on sweetpotato). Rows with an unresolved end (5,020 and 4,785) and rows settled
by read continuation (946 and 1,145) matched the two runs. The mixed runs took 85 s and 87 s with 4
jobs and peaked at 0.41 and 0.44 GB. The two separate runs took 111 s and 104 s together, and the
longer-tag run of each peaked at 0.35 and 0.38 GB.

**Reads that two lengths take.** The cut sweetpotato panel held one pair across the lengths with
the same tag start (`Chr06_006128887` at 61 bp and `Chr06_006128910` at 81 bp). Both markers got
its 6,000 reads, as in the two separate runs. The QC JSON counts each read once and reports the
second credit under `cross_length_extra_credits_full_length`, so `reads_assigned_full_length` is
6,000 lower than the sum of the two runs and `reads_assigned_gapped` is 720 lower. The QC JSON lists
the pair under `mixed_tag_lengths.shared_read_pairs`, with its 6,000 shared reads beside the read-pass
credits of each marker over all samples (6,360 for the 61 bp marker and 6,000 for the 81 bp marker).
No pecan pair shared a read.

**Loci under similar primers.** When two loci share a primer and fall within the identity limit
of each other, as paralogs or homeologs can, a pass can count a read of one locus for the marker of
the other length. Two separate runs do the same, while a single-length panel holding both markers
would give the read to the closer one. After the read pass, `generate` lists the pairs that shared
reads in the QC JSON and warns about the pairs not declared in one `LocusGroup`. No real mixed-length
panel was available, so how often such pairs occur is not known.

**A single-length panel is unchanged.** On the simulated haplotypes of the pecan, sweetpotato, and
alfalfa panels, the table and the variants sidecar match 0.14.0 byte for byte, from a fresh read
pass and from cache. The QC JSON differs only in its timestamp and file paths. The read pass of one
simulated pecan sample, run alone three times and alternating with 0.14.0, took 51.2 to 52.7 s
against 50.3 to 52.9 s (means 51.9 and 51.7 s). With 1% of its bases changed at random, which turns
38,384 distinct tags into 629,153, it took 140.8 and 143.8 s against 142.0 and 143.5 s. Whole cold
runs with 4 jobs took 104, 107, and 65 s against 102, 114, and 64 s, and peaked at 0.40 to 0.45 GB
against 0.37 to 0.46 GB.

**The cache of a mixed-length run.** A mixed-length run also caches each marker's read-pass credits,
so the shared-read pairs come out the same from cache. Those counts add about 5 KB to a 1.8 MB cache
file per pecan sample. A warm run read all four samples from cache, and wrote the same table,
sidecar, and QC JSON as the cold run. Its cache key carries a format number of its own,
`MIXED_CACHE_FORMAT`, so a change to what it stores leaves single-length caches valid.

## Cache identity, partial reads, and indel alleles (0.15.0)

A 0.14.0 cache matched its FASTQ only by sample ID, size and modification
time, so a different FASTQ that matched on all three was read from the old
cache. In a test on the example data, every G in sample S01's FASTQ was
changed to C, which leaves no read on a primer, and the run still took
S01's 543 reads from the old cache. Each cache now records the FASTQ's
SHA-256. Hashing a 48 MB FASTQ takes 0.02 s (about 2 GB/s on the test
Mac), while its read pass takes about 50 s. The cache format version is
now 0.15.0, so `generate` does not reuse 0.14.0 caches.

In 0.14.0, a partial read's mismatch limit was the full-length limit
scaled by the ratio of read length to tag length, then rounded down a
second time. At the default identity of 0.80, this limit was one below
floor(0.2 × read length) for 2 of the 9 partial lengths of an 81 bp tag
(75 and 80 bp), and for 8 of the 9 partial lengths of 54 bp and 109 bp
tags. An allele 16 substitutions from its tags was counted from its 81 bp
reads, while its 80 bp reads were dropped as off-target. Both limits now
come from one rule, floor((1 − min_identity) × length). The cache key
records `min_identity` instead of the full-length limit, because two
identities with the same full-length limit can differ for partial reads
(0.80 and 0.81 both allow 10 mismatches in 54 bp, but 9 and 8 in 47 bp).
The three simulated cohorts (pecan, sweetpotato, alfalfa) contain no reads
shorter than the tag, so their tables are unchanged. The real cohorts with
partial reads have not been rerun. Hop, for example, had 3.2 million
partial reads assigned at 109 bp under 0.13.0.

`design` now checks that the primer CSV's `VariantRef` and `VariantAlt`
describe the indel in the probe-design bracket. The primer CSV gives indel
alleles on the tag's strand, while the bracket is on the TargetSequence's
strand, so for a marker whose primer lies on the reverse strand the check
reverse-complements the bracket's expansions. Blackberry's design files
hold 10 indels, 9 with the primer on the forward strand. The tenth,
Ra04_033706991, has `-`/`CTCTGGAA` in the primer CSV and `[C/CTTCCAGAG]`
in the probe design, and CTCTGGAA is the reverse complement of the
inserted TTCCAGAG. On the eight real pairs of primer CSV and probe design
we have (blackberry, pecan, alfalfa, sweetpotato, two delta smelt panels,
and two grapevine panels), `design` writes the same tags as 0.14.0. Only
blackberry has indels.

## Right-primer start and cuts near the row end (0.15.0)

The changelog says what each change does. This section separates what was checked on real panels
from what rests on simulated rows.

**Real panels.** Every row of the pecan, sweetpotato and alfalfa DArTag cohorts was cut with
`RightPrimerStartInTagSequence` filled in and without it. The column held the start MADCATS infers
for each marker, so this shows that a supplied start is cut like an inferred one. It does not test
starts from an independent source. Each row's cut was compared with where that row's
full-length reads put the primer. The reads settle the position for 12,346 of pecan's 13,880 rows
and 14,856 of sweetpotato's 18,865. Among those rows, 99.2% of pecan's reads and 99.6% of
sweetpotato's are in rows cut at exactly that base. Rows cut too far hold 0.23% and 0.17% of the
reads (73 and 58 rows), and three quarters of them lose 1 to 3 bases (8 at most). Rows with primer
bases left hold 0.49% and 0.24%. On alfalfa's 54-base tags the reads settle only 549 of 8,302
rows; none is cut too far and 18 keep primer bases. The change for chance primer matches leaves
every pecan and sweetpotato cut as it was and changes 3 alfalfa rows (809 reads), all short
products that were cut at the wrong place before and now keep their primer and are listed in the
QC JSON.

**Designed tags.** On pecan, sweetpotato, alfalfa and blackberry, every Ref and Alt tag of a SNP
marker is cut at the supplied start (12,225 markers). Blackberry is the only one of these panels
with designed indels. Its 10 indel markers have a right primer that starts 23 or more bases past
the 109-base tag, so neither tag holds primer bases and both rows are left whole. No panel we ran
has a designed indel whose Alt tag reaches the right primer. How those rows are trimmed is
therefore known from simulated rows and unit tests only.

**Simulated rows.** Two sets of random markers, each with one amplicon length and right primers of
several lengths, so that some primers start inside the tag and some past it. Set A has 3,000
markers with 81-base tags, a 20-base left primer, a 104-base amplicon and right primers of 18 to
30 bases. Set B has 2,000 markers with 64-base tags, a 24-base left primer, an 86-base amplicon,
right primers of 17 to 26 bases and 66% A+T. Each marker has one row with one event, placed at
least 5 bases after the left primer and at least 6 before the right primer. Every row carries the
event, so these counts are not rates for a real table.

*Designed deletions of 11 to 20 bases, start column given.* At the default `--max-indel-length` of
10, the Alt row is cut correctly in 336 of 3,000 markers in set A and 217 of 2,000 in set B, and
keeps primer bases in the rest. At 20 it is cut correctly in 2,986 and 1,979. No row is cut too
far at either limit. We tried a rule that looked for the primer's shifted position in the Alt tag
and dropped it: it removed 8 of the row's own bases from an Alt tag that carries a second
substitution near its end.

*Insertions of 1 to 10 bases.* The cut removes some of the row's own bases in 93 of 3,000 rows in
set A (1 to 9 bases) and 125 of 2,000 in set B, with the start column given (122 in set B when the
insertion is the marker's designed Alt allele). MADCATS reads these insertions as substitutions
and cuts at the designed position. It happens where the insertion is close to the primer:

| Bases between the insertion and the primer | Set A | Set B |
|--------------------------------------------|------:|------:|
| 6 to 8 | 44 of 170 | 45 of 182 |
| 9 to 12 | 35 of 263 | 48 of 302 |
| 13 to 20 | 12 of 455 | 26 of 548 |
| 21 or more | 2 of 2,112 | 6 of 968 |

0.14.0 cuts 110 of set A's rows too far. Without the start column, set A gives the same 93, and
set B's tags show at most 4 primer bases, so no start is inferred there and no row is trimmed.

*A row end that matches the primer by chance.* A row is cut too far when its last 3 to 8 bases
equal the primer's first bases and two or more of them differ from the Ref tag, because MADCATS
reads that end as a deletion that moved the primer. An Alt tag designed with two such
substitutions is cut the same way, as it is in 0.14.0. On the four panels above, no Alt tag
differs from its Ref tag at more than the target position, apart from blackberry's indel markers.

## Genotype calling (`call`)

`madcats call` calls genotypes from a MADC and writes VCFs. The user gives
the ploidy of each sample (`--ploidy`, `--ploidy-file`), and the command
learns the rest of the model from the table. The command and its model are
in `madcats_call.py`. `call` is the only command that needs numpy
(`pip install 'madcats[call]'`). Without numpy the other commands still
run, and `call` stops with a message that names the extra.

Design:

- **Read model.** Read counts follow a Dirichlet-multinomial distribution.
  At two alleles this is the beta-binomial read model of updog (Gerard et
  al. 2018). polyRAD (Clark et al. 2019) also uses a beta-binomial, without
  an allelic bias and with a contamination rate in place of the background
  rate. The background rate is the chance that a read shows an allele the
  sample does not carry.
- **Allelic bias.** A two-allele marker has an allelic bias in the form of
  Gerard et al. (2018). A bias h changes an expected read share s to
  s / (h (1 - s) + s). The command applies the bias after the background
  rate, as updog does (see "Order of the bias and the background rate").
  It tries nine values of the log-bias and then refines around the two
  best. With `--bias off` the command fits no bias. Pass 1 then judges each
  read model by the markers' evidence at no bias and learns no spread of
  the bias. On one table this took a tenth of the time (see
  "`--learning-markers` and `--bias off` on one table").
- **Genotype prior.** The prior uses the marker's allele frequencies and one
  inbreeding coefficient F. At F = 0 it is Hardy-Weinberg. Above 0 it is the
  Dirichlet-multinomial (Balding and Nichols 1995), which for two alleles is
  the beta-binomial that updog calls `bb` (Gerard and Ferrão 2020). The
  prior is written as a Polya urn (Eggenberger and Polya 1923), so that F
  can also be below 0. Below 0, the allele copies are drawn without
  replacement from a small pool. At F = -1 the pool is the smallest possible
  and holds one genotype's worth of copies. A negative F measures how evenly a sample's copies are spread, as
  far as the allele frequencies allow. It is not a model of a family. Every
  child of an AA x BB cross is AB, but two copies drawn from the pool AABB
  give AB only two times in three. Where the pool runs out of a rare allele,
  a floor of 0.001 keeps those genotypes possible, and the expected share of
  the allele is then above its frequency (0.18 for a frequency of 0.1 at
  ploidy 4 and F = -1). At ploidy 1 there is no F. The command fixes it at
  0 and leaves F out of a record whose samples with reads are all haploid.
  The user does not choose a population type. The scale of negative F is
  new in MADCATS.
- **Outliers.** A sample whose reads fit no genotype is an outlier. The
  outlier class is a second component of the mixture, with a prior
  probability of 0.001. The command still writes the sample's most probable
  genotype and reports the outlier probability (OP) next to it.
- **Sum over genotypes.** The command sums over all genotypes exactly, for
  any number of alleles, with one convolution per allele on the log scale.
  This sum is new in MADCATS.
- **Fitting.** The command fits the allele frequencies and F by
  expectation-maximization (Dempster et al. 1977). It keeps a new value
  only where the value does not lower the expected log-prior, so no pass
  lowers the probability of the reads times the prior on F (generalized
  EM). The check matters below F = 0, where the expected share of copies is
  not the best frequency and taking it unchanged could lower the fit. The
  command compares fits at different biases or ploidies by the log-evidence
  plus the log-priors of F and the bias, which is the same quantity each
  fit maximizes.
- **Values learned from the table.** Pass 1 keeps the target counts of up
  to 1,000 markers (`--learning-markers`), which it picks by a hash of the
  CloneID. A smaller number keeps the first of those markers, and when
  they hold too few observations the command prints a note. From these
  markers and up to 150 samples, the command learns the overdispersion, the
  background rate, the standard deviation of the log-bias across markers,
  and the typical F with its width. This is empirical Bayes. The command
  takes the log-bias and F to be normally distributed across markers, which
  is new in MADCATS. It learns from every kept marker, so a marker added to
  the MADC or removed from it changes the markers learned from by one at
  most. It picks the samples by a hash of their names and works on them in
  that order, so neither the order of the markers nor the order of the
  columns changes what it learns. A standard deviation of 0 means that no
  bias is fitted. A table gets default values (overdispersion 50,
  background rate 0.002, no bias, F near 0) and no neighbors when it has
  fewer than 300 sample-marker observations of two reads or more, or when
  those observations come from fewer than three samples. One sample reaches
  300 observations at 300 markers. A simulated table of one tetraploid then
  learned a typical F of -1 and stated 99% certainty for genotypes that
  were right 85% of the time. The floor counts samples and not how evenly
  their reads are spread, so a table with one deep sample and two samples
  read at one marker each still passes it. Observations of one read do not
  count,
  because one read says next to nothing about the overdispersion or F. Its
  chance of showing an allele depends on neither, apart from the allelic
  bias and, below F = 0, the prior's floor.

  The command learns the typical F only from markers where both alleles are
  among the most probable genotypes of samples of ploidy 2 and more with
  two reads or more. At the other markers the fit still gives the missing
  allele a frequency above 0. That frequency comes from the half copy the
  fit keeps for each allele, from a sample with one read of the allele, or
  from a haploid that carries it. The homozygotes then favor the highest F,
  because a diploid is homozygous with probability (1 - p)² at F = 0 and
  1 - p at F = 1. Judging by the most probable genotypes is a rule of
  thumb, because a marker can hold some evidence of a rare allele that no
  single genotype shows. The markers left out still count for the read
  model. Of the 1,000 learning markers, this rule leaves out 93 in the DHE
  MADC, 98 in alfalfa and 110 in sweetpotato. The typical F needs 300 such
  observations, from three samples or more, at the markers it is learned
  from. With fewer, it keeps the default (0, width 0.2). The VCF header and
  the QC JSON say when defaults were used.

  `--inbreeding` gives the typical F. The command then does not learn it,
  in a table of any size, and uses the default width of 0.2. The option is
  for tables that cannot show F, such as two inbred lines, and for tables
  of a few samples, where the learned F is too low (see the known limits).
  The fit with neighbors does not use the typical F, whether the table's or
  the user's (see "A typical F given by the user"). A value of 1 is
  accepted, and a record's F still stops at 0.98.

  The F of the model is the departure of the genotype frequencies from
  Hardy-Weinberg proportions among the samples called. It is not a pedigree
  inbreeding coefficient, and the two can differ. In a diploid family the
  expected F is -1 from AA x aa, -1/3 from AA x Aa and 0 from Aa x Aa. One
  generation of selfing gives a non-inbred diploid a pedigree F of 1/2 and
  an autotetraploid 1/6, under random chromosome segregation without double
  reduction. The help and the command page therefore give no value for a
  mating scheme.
- **Neighbors.** In a table with several groups or families, one allele
  frequency per marker fits no sample well. The command ranks each sample's
  nearest neighbors, which are the samples most similar to it across
  markers. Each sample uses 0, 5, 10, 20, 40 or 80 of them, whichever
  number makes its reads at held-out markers most probable. The command
  ranks the neighbors on the first half of the kept markers and judges the
  numbers on the second half, and then the other way around. Borrowing from
  similar samples is k-nearest-neighbor imputation (Money et al. 2015), and
  choosing the number on held-out markers is cross-validation. Choosing a
  number for each sample is new in MADCATS. To call a marker, the command
  first calls it with the table's frequencies, then sets each sample's
  frequencies from its neighbors, and fits F again. The second fit does not
  use the typical F. The command learns the typical F without neighbors, so
  it includes the excess of homozygotes that mixing groups causes, and the
  neighbors already account for that excess. `--no-neighbors` turns
  neighbors off. Samples then still share the values learned from the table
  and each marker's allele frequencies.
- **Effective ploidy.** Two-allele records carry the effective ploidy (EP,
  with quality EPQ). EP is the ploidy, among those that divide the samples'
  ploidy, under which the reads are most probable. The command reports EP
  and does not filter on it. Comparing ploidies by the evidence of the
  whole marker is new in MADCATS.
- **VCF fields.** FORMAT has GT, AD, DP, GQ, MPP, OP and DS. Target and
  all-site records also have XD, and two-allele records have GP and PL. GQ,
  MPP, DS and GP assume that the sample is not an outlier, and OP reports
  the outlier probability separately. INFO has NS, AC, AN, AD, DP, NOUT
  (samples with OP above 0.5), AF, PMC and F, plus BIAS, EP and EPQ for
  two-allele records. Many samples with OP above 0.5 at one record point to
  a problem with the record, for example alleles that are not read equally
  or more alleles than the ploidy allows. In a table of mixed ploidy, EP is
  stated for a sample of the highest ploidy. The header descriptions say
  what each value is, and this record holds the advice on how to use them.
  The names OP, NOUT, F, EP and EPQ may change.
- **Allele counts and frequencies.** INFO describes a record's alleles in
  three ways. AD and DP are the reads of all samples. AC and AN are the
  allele copies in the called genotypes, so they change with the filters. AF
  is the sum of DS divided by the sum of ploidies, both taken over the
  samples with reads. A user can compute AF from the sample columns, and
  neither the filters nor the neighbors change how it is computed. A sample
  whose genotype a filter withheld still counts in AF. So does a probable
  outlier, because DS assumes that the sample is not an outlier, and NOUT
  says how many such samples a record has. AF is not the frequency in the
  genotype prior. The command fits that frequency together with F and BIAS,
  keeps it at or above the frequency of half an allele copy, weights each
  sample by 1 - OP, and does not write it. With neighbors, each sample has
  its own prior frequency. At low depth, AF and AC / AN differ, because a
  genotype with one or two reads is often the most probable one under the
  prior (74 to 86% of them in the thinned pecan and alfalfa tables), and DS
  keeps the other genotypes' probabilities (see "Allele frequencies in
  INFO"). DS also keeps some of the prior. At F = 0, a sample of ploidy P
  whose only read is of the reference allele has an expected alternate share
  close to (P - 1) / P of its prior frequency. A record where only a few
  samples have reads can therefore have an AF above 0.05 with no read of the
  alternate allele. AC, AD and DP identify such a record, and the command
  does not set its AF to 0.
- **Filters.** By default the command filters no sample with reads.
  `--min-dp` is 1 and `--min-gq` is 0, so every sample with reads gets its
  most probable genotype, whatever its probability, and MPP and GQ give
  that probability. We chose these defaults because, in thinned tables, the
  mean MPP matched the share of genotypes that agree with the full-depth call down
  to one read, and because a floor on GQ removed heterozygotes far more often
  than homozygotes (see "Filter defaults"). The command writes a genotype as
  missing when it is below `--min-dp` or `--min-gq`, or above
  `--max-other-fraction` or `--max-outlier-probability`. The last two are off
  by default. The command keeps the other values of a filtered genotype. GQ
  assumes that the sample is not an outlier, so a filter on GQ alone can keep
  probable outliers.
- **Sample selection** (`--samples`, `--exclude-samples`). Each option takes
  a file with one sample name per line, and the two cannot be combined. The
  command reads only the columns of the chosen samples, so the other samples
  do not contribute to the learned values, the allele frequencies or the
  neighbors. Removing samples from a VCF after calling does not have this
  effect. The samples keep the order of the MADC's columns. A listed name
  that is not in the MADC gives a note and a count in the QC JSON, as a name
  in `--ploidy-file` does, so one list can serve several tables. The command
  stops when no sample is left.
- **Two passes.** Pass 1 reads the MADC one marker at a time and keeps the
  learning markers. Pass 2 calls batches of markers in worker processes and
  writes each batch before reading the next. Memory does not grow with the
  number of markers. If a marker's rows are not together in the MADC, the
  command holds the table in memory and prints a note.
- **Genome coordinates** (`--genome-positions`). By default CHROM is the
  CloneID and POS is a position on the Ref tag. With a table of `CloneID`,
  `Chrom`, `Pos` and `Strand`, the command writes genome coordinates on the
  forward strand. `Pos` is the position of the target as a design VCF gives
  it. For an indel that is the base before the event, left-aligned. `Strand`
  is `+` or `-`. The command places the tag from its target and places the
  other records from their position on the tag. For a marker on the `-`
  strand it reverse-complements the alleles. It left-aligns indel targets
  (Tan et al. 2015), so a marker on either strand gives the same record.
  The command sorts each VCF by chromosome and position after writing it.
  Chromosomes are in the order the table first names them. The sort keeps
  only the location of each record in memory (about 40 bytes per record
  with the sort itself). Pass 1 also keeps the CloneIDs it has seen.
- **Input checks.** A CloneID must be a name that VCF allows as CHROM
  (without `--genome-positions`) and as ID, and a `Chrom` must be a name
  that VCF allows as CHROM. A sample name may not hold a tab or a line
  break. The first line of the ploidy file is a header only if its second
  column is `ploidy` or `ploidy level`, in any case. A typo such as `6x`,
  `NA`, `ploidy=4` or an empty cell is therefore an error and not a skipped
  header. The command checks each event of a Variants cell against the Ref
  tag and the row. An event must sit on the Ref tag with the tag's bases
  and must change something, and the new base of a substitution must be the
  row's base. When the events do not fit, the command treats the cell like
  one that this version cannot read. It leaves the row out and counts it.
  A byte order mark at the start of a sample list or a ploidy file, which
  Excel writes in a "CSV UTF-8" file, is skipped. An empty value for an
  option that names a file is an error, so that an unset shell variable is
  not taken for no option.
- **Ambiguity codes.** VCF allows only A, C, G, T and N in an allele. The
  command does not write a haplotype record that has any other ambiguity
  code in an allele, and it counts the record in the QC JSON. VCF has no
  base for "A or G" in an alternate allele, and writing one base for it in
  REF could make REF the same as an allele that was read. Target and
  all-site records are written as usual. In the full DHE table, 11 of 3,040
  markers have such a code.
- **Values set by hand.** We set six values by hand: the prior floor (0.001
  of the allele frequency), the outlier probability (0.001), the limit of
  the bias search (7.4-fold), the highest F (0.98), the size of the
  learning sample and the list of neighbor counts. Moving each one changed
  accuracy by 0.2 points at most (see "Values set by hand, varied"). The
  searches also have their own limits, such as the 10 halvings of a
  frequency step that would make the fit worse. These limits set how long a
  search tries, not what the model is.

The list names updog and polyRAD where they use the same method, so that a
user of those tools can relate the two. The references are under
"Interpretation and references".

Limits of `--genome-positions`:

- The command does not read a genome. REF is the allele of the Ref tag,
  whether or not the genome agrees.
- A marker that is missing from the table, or that has no identifiable
  target, gets no record. The same holds for a marker whose target is an
  insertion or deletion at the start of the tag, when its leftmost place
  depends on bases before the tag, and for a marker whose tag would start
  before position 1 at the position and strand given. The QC JSON counts
  each of these.
- Record IDs keep the tag position (`CloneID_20`), and the haplotype allele
  table keeps the MADC sequences.

Tests (`tests/test_call.py`, 128 tests):

- **Against updog 2.1.7.** updog has the same two-allele read model and two
  of the same priors, so its numbers are an independent check.
  `scripts/make_updog_fixture.R` writes
  `tests/fixtures/updog_reference.json`, so the tests run without R. The
  read model matches updog's with and without a bias (largest difference
  6e-12). The prior above F = 0 matches updog's `bb`. Eight complete fits at
  ploidies 2 to 8 give the same genotypes, with posteriors within 0.001.
- **Against a list of every genotype.** The tests compare the convolution
  sum with a direct sum for 2 to 5 alleles and ploidies 2 to 8.
- **Stored calls.** `scripts/make_call_golden_fixture.py` writes
  `tests/fixtures/call_golden.json`, which holds five simulated markers
  with known genotypes and the calls made from them. The five markers are
  a marker with six alleles at 800 to 4,000 reads, a marker with diploids
  and tetraploids together, octoploid markers with two alleles and with
  four alleles, and a marker where four samples have reads split at random
  over the alleles. The tests fit the markers again and compare the fits
  with the stored calls and with the simulated genotypes.
- **Properties.** No pass of a fit lowers the quantity it maximizes. The
  tests check this on markers of a family and on markers with three
  alleles. The learned values and each sample's neighbors do not depend on
  the order of the columns. A marker taken out of the list changes the
  learning sample by that marker. The numbers of neighbors are judged on
  the first and second half of the list. With fewer learning markers, the
  command keeps the first of the markers it keeps by default. With
  `--bias off` the command learns no spread of the bias and writes no BIAS.
  A table of two samples gets the default model
  however many markers it has. With the default filters every sample with
  reads gets a genotype. AF equals the sum of DS divided by the sum of
  ploidies at ploidies 2, 4 and 6 and in a table of mixed ploidy. AC and AN
  follow the filters, and AF, AD and DP do not. Markers of two tag lengths
  in one MADC give the same records as tables of one length. With
  `--samples` or `--exclude-samples`, the three VCFs equal those of a table
  that holds only the chosen samples' columns. A typical F given with
  `--inbreeding` replaces the learned or default one and leaves the rest of
  the learned model as it is. F keeps its
  default at
  markers where the samples it is learned from show one allele. This holds
  when another sample has a single read of the other allele or is a haploid
  that carries it. One heterozygote, or one homozygote of the other allele,
  is enough to learn F.
- **Genome coordinates.** The tests cut markers from a simulated genome.
  Each record's REF must equal the genome at POS, and applying ALT must
  give the Alt haplotype. The tests check this for SNPs and indels on both
  strands.

Results. Unless stated, we measured the figures below with the bias applied
before the background rate. Calling the benchmark tables with the current
order moved their mean by 0.01 points (see "Order of the bias and the
background rate"). Unless stated, we also measured them with a learning
sample of 100 of the kept markers. Learning from every kept marker changed
0.46% of the genotypes of the alfalfa MADC and 0.05% of the pecan MADC at
full depth. Timings are from a machine with 2 processors and vary by up to
30% between runs.

*updog's simulator* (R 4.3.3, updog 2.1.7, polyRAD 2.0.1). Nine tables of
100 samples by 150 two-allele markers. Mean % of genotypes correct:

| updog `norm` | updog, prior of the simulation | polyRAD | `call` |
|---:|---:|---:|---:|
| 86.1 | 86.5 | 75.9 | 86.6 |

updog needs its prior chosen. `call` was given only the ploidy.

*polyRAD's simulator.* Five tables with 2 to 6 alleles per locus. % of whole
genotypes correct:

| Table | polyRAD, own overdispersion test | polyRAD, simulated overdispersion | `call` |
|---|---:|---:|---:|
| 2x random mating | 98.1 | 98.3 | 98.3 |
| 4x random mating | 80.4 | 80.6 | 80.6 |
| 4x random mating, 10 reads | 65.4 | 65.7 | 65.9 |
| 4x inbred (F = 0.3) | 80.5 | 83.4 | 85.0 |
| 6x random mating | 66.0 | 66.7 | 66.8 |

*Potato DArTag against SNP-array genotypes* (current model). 96.6% of
genotypes match at full depth and 86.6% with reads thinned to a tenth.
Genotypes with OP of 0.1 or less match the array 96.8% of the time (130,754
genotypes). Genotypes with OP above 0.5 match 62.4% of the time (194
genotypes). GQ does not separate these genotypes. Among genotypes with at
least 10 reads and GQ of 10 or more, those with OP above 0.5 match 63.6% of
the time and the rest match 97.6%.

*Filter defaults.* We thinned the pecan MADC (376 diploids) to a mean of
3.8 reads and the alfalfa MADC (356 tetraploids) to 7.6. The reference was
the certain genotype of the full-depth call (20 reads or more in pecan and
40 in alfalfa, MPP of 0.99 or more, OP below 0.1). The table therefore
shows agreement with the same model at full depth, not accuracy against
independent genotypes. Share of genotypes that agree with the reference
and mean MPP, by reads after thinning:

| Reads | Pecan, agree | Pecan, mean MPP | Alfalfa, agree | Alfalfa, mean MPP |
|---|---:|---:|---:|---:|
| 1 | 0.848 | 0.863 | 0.705 | 0.700 |
| 2 | 0.908 | 0.909 | 0.719 | 0.713 |
| 3 to 4 | 0.950 | 0.951 | 0.739 | 0.734 |
| 5 to 9 | 0.981 | 0.982 | 0.776 | 0.782 |
| 10 to 19 | 0.992 | 0.991 | 0.841 | 0.855 |
| 20 to 49 | 0.972 | 0.993 | 0.873 | 0.915 |
| 50 or more | 0.922 | 0.998 | 0.840 | 0.960 |

Up to 19 reads the mean MPP is within 1.5 points of the share that agrees.
The default keeps a genotype at every depth above 0, and users can filter
as their analysis needs. The rows from 20 reads are under "Known limits".

The pecan MADC holds an F1 family of 188 children with both parents. At
228 markers the full-depth call gives the parents as homozygous for
different alleles, so Mendel expects every child to be heterozygous. At
full depth, 96.85% of the children's certain genotypes at these markers
are heterozygous, and 15 of the 228 markers carry most of the
disagreement. In the thinned table, GQ of 10 or more kept 19.6% of the
children's genotypes at these markers at 1 read, 52.3% at 2 reads, 79.9%
at 3 to 4 and 95.7% at 5 to 9. At the 1,396 markers where both parents are
called homozygous for the reference allele, it kept 99.8% or more of the
children's genotypes at each of these depths. A GQ filter at low depth
therefore removes expected heterozygotes far more often than expected
homozygotes.

*Neighbors.* % of genotypes correct:

| Table | Without neighbors | With neighbors |
|---|---:|---:|
| Simulated tetraploids, about 12 reads, mean of eight population types | 79.4 | 80.1 |
| Same, ten families of 20 | 78.2 | 80.9 |
| Same, one population | 77.5 | 77.4 |
| Alfalfa, thinned to about 10 reads | 87.5 | 88.5 |
| Sweetpotato, thinned | 90.3 | 90.6 |
| Blackberry, thinned | 95.9 | 95.6 |

Principal components instead of neighbors were as accurate when the number
of components was chosen the same way. Three components gave about half the
gain.

*Time and memory* (2 processes):

| MADC | Time | Largest process |
|---|---:|---:|
| Alfalfa, 615 tetraploids, 2,838 target records | 139 s (44 s learning, 95 s calling) | 77 MB |
| Alfalfa five times over, 15,000 markers | | 79 MB |
| Blackberry, 376 samples by 3,015 markers, called as hexaploids | 345 s | 66 MB |

*Learning time* (4 processes, the read model and the typical F without the
neighbor search). The command learns from every kept marker. The second
column is the time from 100 of them:

| MADC | Every kept marker (1,000) | 100 markers |
|---|---:|---:|
| Pecan, 376 diploids | 41 s | 5 s |
| DHE, 564 diploids | 39 s | 4 s |
| Alfalfa, 356 tetraploids | 58 s | 7 s |
| Sweetpotato, 80 hexaploids | 98 s | 10 s |

The neighbor search took 3 to 4 s on each table. On pecan and alfalfa, ten
sets of 100 markers gave an overdispersion of 39 to 153 and 86 to 159.

*`--learning-markers` and `--bias off` on one table.* A pecan family of 40
diploids by 3,100 markers, with 4 processes. The last column counts the
target genotypes that differ from the default run, of 124,000:

| Run | Reading and learning | Overdispersion | Genotypes that differ |
|---|---:|---:|---:|
| Default (1,000 markers, bias on) | 35.5 s | 155 | |
| `--learning-markers 250` | 12.3 s | 297 | 174 |
| `--learning-markers 3100` (every marker) | 109.5 s | 149 | 18 |
| `--bias off` | 3.6 s | 20 | 1,247 |

This table has a learned sd of the log-bias of 0.7. Without the bias, the
overdispersion takes up the spread of the read shares that the bias
explained. We have no known genotypes for this table. In the simulated
tables under "Low depth", calls without a bias were as accurate where the
reads had no bias and less accurate where they had one.

*A typical F given by the user* (`--inbreeding`). Simulated tables of 400
markers at 3 to 10 reads, with an overdispersion of 50 and a background
rate of 0.002. A sample is homozygous with probability F and is otherwise
drawn as under random mating. % of genotypes correct, with the mean MPP in
brackets:

| Table | True F | Without the option | Right F given | Wrong F given (the F) |
|---|---:|---:|---:|---:|
| 2 diploids | 0.95 | 98.6 (0.966) | 99.5 (0.996) | |
| 2 diploids | 0 | 95.5 (0.978) | 95.5 (0.978) | 94.5 (0.975) (0.95) |
| 2 tetraploids | 0.95 | 91.9 (0.844) | 97.4 (0.979) | |
| 2 tetraploids | 0.5 | 77.2 (0.787) | 80.9 (0.843) | 79.4 (0.859) (0.95) |
| 2 tetraploids | 0 | 65.5 (0.739) | 65.5 (0.739) | 59.6 (0.733) (0.95) |
| 8 diploids | 0.95 | 98.6 (0.990) | 98.6 (0.994) | 74.5 (0.923) (0) |
| 8 diploids | 0 | 95.8 (0.965) | 96.0 (0.968) | 95.1 (0.976) (0.95) |
| 8 tetraploids | 0.95 | 96.7 (0.962) | 96.7 (0.967) | 91.6 (0.723) (0) |
| 8 tetraploids | 0 | 65.3 (0.714) | 65.7 (0.718) | 64.0 (0.754) (0.95) |
| 3 groups of 20 diploids | 0.9 | 99.2 (0.993) | 99.2 (0.993) | 99.2 (0.993) (0) |
| 3 groups of 20 diploids | 0 | 96.8 (0.972) | 96.8 (0.972) | 96.9 (0.972) (0.9) |
| 3 groups of 20 tetraploids | 0.9 | 95.6 (0.957) | 95.4 (0.956) | 94.0 (0.921) (0) |
| 3 groups of 20 tetraploids | 0 | 73.0 (0.732) | 73.0 (0.732) | 73.1 (0.732) (0.9) |

Tables of two samples get the default model, whose typical F is 0. A right
F then helps, most for inbred tetraploids. Tables of 8 and 60 samples learn
F. A right F moved the share of right genotypes by -0.2 to +0.4 points
there. A wrong F cost 0.7 to 24 points in the tables of 8 samples. In the
tables of three groups it moved the share by +0.1 to -1.6 points. Every
sample uses neighbors there, and the fit with neighbors does not use the
typical F. We also tried the given F as a prior in that fit. With a right
F the results were the same (95.4% for the tetraploids at F = 0.9), and
with a wrong F they were worse (92.9% against 94.0%, with a mean MPP of
0.864), so the fit with neighbors stays without it.

Each row is one simulated table. A sample that is homozygous with
probability F and otherwise drawn as under random mating is one pattern of
inbreeding. In a polyploid, identity by descent can also be partial, as
after selfing, and these tables do not cover that.

*Markers removed from the MADC.* We removed one kept marker (two runs), or
a random 5% of the markers, and learned and called the table again. % of
genotypes that changed:

| Table | One marker, without neighbors | One marker, with neighbors | 5%, without | 5%, with |
|---|---:|---:|---:|---:|
| Pecan, full depth | 0 | 0.0003 to 0.0005 | 0.010 | 0.041 |
| Alfalfa, full depth | 0 | 0.08 to 0.12 | 0 | 0.35 |
| Pecan, thinned to 3.8 reads | 0.023 | 0.08 to 0.09 | 0.017 | 0.58 |
| Alfalfa, thinned to 7.6 reads | 0 | 0.60 to 0.68 | 1.26 | 2.36 |

Without neighbors, a change comes from the learned model, which moved in 5
of the 12 runs. It moved most in thinned alfalfa after the 5% removal,
where the overdispersion went from 173 to 208 and the sd of the log-bias
from 0.6 to 0.5. With neighbors, the rest comes from samples that choose
another number of neighbors. After one marker was removed, 0 to 1 of the
376 pecan samples and 20 to 41 of the 356 alfalfa samples did so at full
depth.

Two other ways to pick the markers were less stable. With 100 learning
markers taken at every tenth position, one removed marker changed 0.09 to
0.10% of the pecan genotypes and 0.28 to 0.36% of the alfalfa genotypes
without neighbors. With every other marker in each half of the neighbor
search, one removed marker changed the number of neighbors of 126 to 192
samples, and 0.03 to 0.04% of the pecan genotypes and 0.25 to 0.33% of the
alfalfa genotypes with neighbors at full depth.

*Allele frequencies in INFO.* We compared AF (the sum of DS divided by the
sum of ploidies), the same sum with each sample weighted by 1 - OP, and AC /
AN on the alfalfa and pecan MADCs, at full depth and thinned to 7.6 and 3.8
reads. Markers at or above a minor allele frequency of 0.01, 0.05 and 0.10:

| Table | AF | Weighted by 1 - OP | AC / AN |
|---|---:|---:|---:|
| Alfalfa, full depth | 2,670 / 2,376 / 2,228 | 2,668 / 2,373 / 2,226 | 2,666 / 2,372 / 2,218 |
| Alfalfa, thinned | 2,641 / 2,322 / 2,155 | 2,638 / 2,322 / 2,153 | 2,585 / 2,216 / 1,982 |
| Pecan, full depth | 2,921 / 2,090 / 1,731 | 2,913 / 2,088 / 1,727 | 2,918 / 2,086 / 1,729 |
| Pecan, thinned | 2,840 / 1,971 / 1,654 | 2,834 / 1,969 / 1,654 | 2,784 / 1,868 / 1,578 |

The weights changed a count by 8 markers at most, so AF is not weighted. At
full depth, AF and AC / AN differ by a median of 0.0006 in alfalfa and
0.0002 in pecan. In the thinned tables, AC / AN passes fewer markers. To see
what each of them does at low depth, we compared the thinned values with the
full-depth AF of the same marker, for the 2,711 alfalfa and 2,830 pecan
markers with reads in half the samples or more at both depths:

| | Alfalfa, AF | Alfalfa, AC / AN | Pecan, AF | Pecan, AC / AN |
|---|---:|---:|---:|---:|
| Mean thinned minor allele frequency minus full-depth | -0.005 | -0.025 | -0.003 | -0.019 |
| Mean absolute difference from the full-depth AF | 0.041 | 0.047 | 0.020 | 0.028 |
| Markers at or above 0.10 at full depth | 2,084 | 2,084 | 1,595 | 1,595 |
| Of these, at or above 0.10 when thinned | 2,007 | 1,867 | 1,524 | 1,467 |
| Below 0.10 at full depth, at or above it when thinned | 18 | 3 | 14 | 9 |

In these two tables, AC / AN gives a lower minor allele frequency at low
depth than AF does, and it is further from the full-depth value. AF keeps
more of the markers that pass at full depth and also passes more of the
markers that do not. The full-depth table is the reference here, and it is
not a known truth. Markers without a read of the alternate allele in any
sample had an AF above 0.05 at 0 to 2 markers per table, and each of these
markers had 1 to 4 samples with reads.

*Genome coordinates on a real MADC.* 564 samples by 380 markers, with
positions taken from the CloneIDs and made-up strands. All 374 placed
markers kept the same genotypes as in the marker-local run in all three
VCFs. bcftools compressed and indexed the files without a separate sort.
Sorting the 77 MB `all` file took 0.2 s.

**Order of the bias and the background rate.** `call` applies the bias
after the background rate, as updog applies it after its sequencing error.
The other order applies the bias to an allele's share of the copies, before
the background rate. A homozygote's reads then do not depend on the bias.
In a table of inbred samples, the model with the bias first explained the
few off-allele reads in homozygotes as heterozygotes with a strong bias.
Simulated tables with no bias (40 markers by 80 samples) show this:

| Table | Bias first: learned sd of log-bias, % correct | Bias after (updog) | True read model |
|---|---|---|---|
| Diploid, all samples inbred | 1.5, 99.34 | 0, 100.00 | 100.00 |
| Tetraploid, all samples inbred | 1.5, 99.34 | 0.3, 99.81 | 100.00 |
| Tetraploid, 2% of samples not inbred | 1.5, 98.31 | 0, 99.44 | 99.56 |
| Tetraploid, 10% of samples not inbred | 0.5, 96.84 | 0, 97.78 | 97.88 |

A value of 1.5 is the largest that pass 1 tries. With the bias after the
background rate, the bias also changes the off-allele reads of homozygotes,
so a wrong bias does not fit them.

We called the 29 benchmark tables both ways, each with the model learned
under that order. Change in % correct with the bias after the background
rate:

| Group | Tables | Change |
|---|---:|---|
| updog's simulator | 9 | +0.08 mean (-0.35 to +0.43) |
| Potato against the array | 2 | -0.02 full depth, +0.03 thinned |
| Simulated panel, no bias | 7 | none |
| Simulated panel with bias (simulated with the bias first) | 7 | -0.07 mean (-0.60 to +0.32) |
| Mixed populations | 4 | -0.03 to 0 |
| All | 29 | +0.01 mean, 3,439 of 552,374 genotypes changed |

The two largest losses are F1 tables. On updog's F1 table the loss is one
marker of 150 whose bias fits a second mode. At the same overdispersion,
the bias after the background rate is ahead (13,257 against 13,226
genotypes correct). On the simulated F1 panel, the learned width of F
explains all but 13 of 71 genotypes. With the bias after the background
rate, calling took 3% more processor time over the 29 tables and learning
took 9% more. One marker of 564 diploids takes 17 ms instead of 15.

**Low depth.** Simulated Hardy-Weinberg tables of 200 samples by 150
markers (overdispersion 30 and background rate 0.003, with polyRAD 2.0.1
using its own overdispersion test). % of genotypes correct at 4 / 8 / 16
reads:

| Table | `call` | `call`, no bias allowed | polyRAD |
|---|---|---|---|
| Diploid, no bias | 90.5 / 96.3 / 98.5 | same | 90.3 / 95.6 / 97.3 |
| Diploid, sd of log-bias 0.5 | 89.5 / 95.1 / 98.5 | 89.1 / 94.6 / 98.1 | 89.1 / 94.3 / 98.2 |
| Tetraploid, no bias | 63.3 / 71.5 / 80.0 | same | 63.7 / 71.4 / 78.4 |
| Tetraploid, sd of log-bias 0.5 | 61.7 / 70.4 / 78.9 | 59.6 / 66.4 / 73.0 | 59.4 / 66.4 / 72.7 |

Where the reads have no bias, pass 1 learns an sd of 0, and the calls are
those of the model without a bias. Where they have one, `call` without a
bias is within 0.3 points of polyRAD.

The learned table values cost little at low depth. On six more tables
(overdispersion 70 and sd of log-bias 0.4, diploid and tetraploid at 4, 12
and 40 reads), calls with the learned values were within 0.04 points of
calls with the true values, except for tetraploids at 4 reads (63.32
against 63.65). Learning from every marker and sample of the table did not
change that. The largest miss was a learned overdispersion of 38 for a true
value of 70 (tetraploids, 12 reads), which cost 0.12 points.

**Relatedness from the calls.** A prior from similar samples could make
samples look more related than they are. We checked this on simulated
tetraploids, 200 samples by 400 markers. The genomic relationship matrix
(VanRaden 2008) of the most probable genotypes was regressed on that of the
true genotypes, over all pairs of samples. A slope of 1 is unbiased, and a
slope below 1 means that relatives look less related than they are. Slope
at 12 / 60 reads:

| Population | Table frequencies only | Neighbors | polyRAD, Hardy-Weinberg | polyRAD, population structure |
|---|---|---|---|---|
| One population | 0.67 / 0.85 | 0.69 / 0.85 | 0.60 / 0.64 | 1.02 / 0.83 |
| Three groups | 0.78 / 0.89 | 1.01 / 1.00 | 0.64 / 0.66 | 1.17 / 1.01 |
| Ten families of 20 | 0.68 / 0.84 | 0.89 / 0.97 | 0.60 / 0.64 | 1.04 / 0.96 |
| Diversity panel and an F1 | 0.68 / 0.85 | 0.79 / 0.92 | 0.61 / 0.63 | 1.05 / 0.98 |

One prior for the whole table pulls every sample toward the table's mean,
so relatedness is underestimated. Neighbors remove most of that and
overshoot by 1% at most. The one population has no structure to find, and
30 of its 200 samples chose any neighbors. The pairs that did were 0.004
more related than without neighbors (on a scale where a sample with itself
is 1), and accuracy was unchanged (76.6%). polyRAD's structure prior
overshot by 2 to 17% at 12 reads, and in the one population its accuracy
fell from 76.1% to 74.4%. Each cell is one simulated table.

**Values set by hand, varied.** We moved each value down and up, learned
the table's model again and called every marker again. The tables were
potato against the array (full and thinned), two tables from updog's
simulator, and simulated Hardy-Weinberg, allotetraploid and
mixed-population tables. Change in % correct:

| Value | Moved to | Tables | Change |
|---|---|---:|---|
| Prior floor, 0.001 | 0.0001 and 0.01 | 7 and 5 | -0.05 to +0.16 |
| Outlier probability, 0.001 | 0.0001 and 0.01 | 5 and 2 | -0.03 to +0.10 |
| Limit of the log-bias, 2 | 1.5 and 3 | 2 | -0.01 to 0 |
| Highest F, 0.98 | 0.95 and 0.995 | 2 | -0.01 to +0.11 |
| Learning sample, measured at 100 markers by 150 samples | 50 by 75 and 200 by 300 | 2 | -0.18 to 0 |

The other fixed values are grids and tolerances of the searches, not parts
of the model.

**Additions tested on simulated tables.** Each addition was suggested by a
platform paper or by another field (see the references). We tested each one
on simulated tables before writing any code for it.

| Addition | Test | Result |
|---|---|---|
| Stray reads drawn from the other samples (cross-contamination and index hopping, Jun et al. 2012) | 3, 10 and 30 stray reads per 1,000 added to diploid and tetraploid tables at 12 and 60 reads | With 3 and with 10 per 1,000, three of four tables scored 0 to 0.35 points below the table without stray reads and one scored 0.8 above, which is the difference between two simulated tables. 30 per 1,000 cost 0.1 to 2.2 points. The learned background rate rose to absorb the stray reads (from 0.002 to 0.003, 0.005 and 0.01). Homozygotes in three real tables had 1.6 to 2.8 such reads per 1,000. |
| An overdispersion for each sample (van de Geijn et al. 2015, Delomas et al. 2021) | Samples simulated with overdispersion from 18 to 262 (5th to 95th percentile, the spread seen in the diploid panel), called in four classes with the table's value and with each class's own value | Own values gained 0 points in diploids, 0.1 in tetraploids at 12 reads and 0.3 at 60 reads |
| A flag for an allele the assay does not capture (Cooke et al. 2016) | 50 of 200 tetraploid markers given a null allele at frequency 0.15 | Samples with every copy captured were called as well as at ordinary markers. No existing field marks the null markers. The effective ploidy differed at 2 of 50 at 15 reads and at none at 60, and no sample was an outlier. |
| A check of each sample's stated ploidy (Delomas et al. 2021) | 20 of 180 samples given a ploidy other than the stated one (3x and 4x among diploids, 2x and 6x among tetraploids). Each sample's reads over 300 markers were scored at each ploidy with the fitted frequencies and bias | The highest-scoring ploidy was the true one for every sample at 15 and at 60 reads. The closest case was hexaploids among tetraploids at 15 reads. |
| A separate prior for allopolyploid markers | A prior given each marker's true pattern, against the one prior with F | Gained 1.1 points at 12 reads and 0.6 at 40 |

Tried and not adopted:

- A grid search for F instead of the golden-section search. It was 5 to 10%
  slower and the fits were no better.
- A looser tolerance on the coarse bias grid. It saved 12% of the work and
  changed 95 of 552,374 genotypes.
- Refining the bias around all nine grid values instead of two. It took 2.8
  times the work and changed 81 genotypes.
- Repeating the neighbor step until it settles. It could cycle, and setting
  the frequencies once was as accurate.
- Sample groups instead of neighbors.
- A term for stray reads from other samples, an overdispersion for each
  sample, and a separate prior for allopolyploid markers. The table above
  shows what each would gain.

Known limits:

- F1 families with a strong bias. A marker's bias can fit a second mode,
  and the learned overdispersion decides which markers do. On updog's F1
  tetraploid table this moved 75 of 15,000 genotypes.
- A table of only inbred tetraploids still learned a small sd of the
  log-bias in one simulation (0.3, with 6 false heterozygotes in 3,200
  genotypes).
- Pass 1 is slow for small tables. Learning took 100 s for 120 markers by
  60 tetraploids, and calling them took about 2 s.
- Haplotype records with ten or more alleles in a diverse panel take 0.1 to
  2 s each.
- Not yet run: a vendor MADC with a marker's rows apart (only a shuffled
  copy), a MADC from a platform other than DArTag, and real octoploid or
  allopolyploid data with known genotypes. In blackberry the model's
  evidence separated diploids from tetraploids but not hexaploids from
  octoploids.
- The command does not flag an allele that the assay does not capture. A
  sample that carries one gets a genotype of its captured copies only. A
  depth-based test would have to beat the spread of depth between samples.
  At one marker this spread is 20 to 25% of the mean in the alfalfa and
  diploid tables after scaling by sample and marker, and 43% in
  sweetpotato. One null copy of four lowers depth by 25%.
- The command does not check a sample's stated ploidy. On simulated tables
  the fitted model identified the true ploidy of every sample (see
  "Additions tested on simulated tables").
- The overdispersion and the background rate trade off, and the choice of
  the 150 learning samples moves the pair along that ridge. On the diploid
  panel (564 samples), five sets of 150 gave an overdispersion of 45 to 57
  at a background rate of 0.002, and a sixth gave 89 at 0.001. The two
  extremes call 0.19% of genotypes differently. The command uses the sixth
  set.
- Stated certainty is too high in small polyploid tables. The command
  treats a marker's fitted allele frequencies, F and bias as known. On
  simulated Hardy-Weinberg tables (600 markers, 40 reads, three tables per
  size), the mean MPP of tetraploids was 4.1 to 6.7 points above the share
  right with 4 samples, 2.0 to 4.7 with 16 and 1.2 to 1.8 with 64. Diploids
  were within 0.5 points at every size.
- Stated certainty is too high at 20 reads or more in the thinned pecan and
  alfalfa tables (see "Filter defaults"). In alfalfa the share that agrees
  with the full-depth call was 0.873 against a mean MPP of 0.915 at 20 to 49
  reads, and 0.840 against 0.960 at 50 or more. The gap is concentrated in a
  few markers. After thinning, 99.7% of the genotypes with 50 reads or more
  come from the deepest tenth of the markers in both tables. Among the
  markers with 20 or more genotypes at 20 reads or more, we picked those
  where 30% or more of these genotypes disagree with the full-depth call.
  They are 40 of 587 markers in alfalfa and 3 of 88 in pecan, and they hold
  32% and 69% of the disagreements. Because we picked them by their
  disagreement, we repeated the pick on a random half of the samples and
  scored the other half, for three splits. At 20 reads or more, the picked
  markers disagreed at 52 to 57% of the other half's genotypes in alfalfa
  and 43 to 48% in pecan, against 9% and 1% at the other markers. Without
  the picked markers, the mean MPP was 0.6 to 0.9 points above the share
  that agrees in alfalfa and 0.3 to 0.6 points in pecan, against 3.5 to 3.7
  and 2.7 to 2.9 points with them. The picked markers also disagree at lower
  depth (47% agreement at 5 to 9 reads in alfalfa). At these markers the
  fitted bias differs between the full-depth and the thinned table, by a
  median factor of 1.8 in alfalfa and from one limit of the search to the
  other in pecan, so the two tables give different genotypes. In alfalfa,
  95% of the genotypes at these markers are heterozygous and the median F is
  -0.41. The three pecan markers have 55 to 89 allele rows in the MADC,
  against a median of 7 for the markers outside the deepest tenth. A
  duplicated locus that the assay reads as one marker would look like this.
  We have not checked these markers against a genome or tested whether depth
  changes the fit at them, and we do not know which of the two calls is
  wrong.
- The typical F learned from a few samples is too low. Simulated diploids
  at F = 0 learned -0.22, -0.12 and -0.06 on average from 3, 5 and 8
  samples (500 markers, two tables per size). These values are close to
  -1 / (2N - 1), which is -0.20, -0.11 and -0.07 and is the bias expected
  when the allele frequencies come from the same N samples. Tetraploids
  learned -0.32, -0.18 and -0.10. The floor of three samples does not
  remove this bias.
- With neighbors, a record's F is what the neighbors leave unexplained, and
  it ends at a limit of its search (-1 or 0.98) more often: at 6.3% of the
  pecan records and 9.2% of the alfalfa records, against 0.5% and 0.3% in
  the first call. Genotypes at those records were as accurate as without
  neighbors. Using the typical F in the second fit removed most of these
  and changed accuracy by 0.04 points at most. We did not adopt it, because
  it pulled F toward the excess of homozygotes that the neighbors had
  already explained (median F of 0.11 against 0.01 in simulated diploid
  groups with an Fst of 0.4).
- A sample's number of neighbors is a choice among six values, and two of
  them often fit a sample almost equally well. A small change of the
  markers then changes the number for some samples, and with it some
  genotypes at low depth (see "Markers removed from the MADC").
- Genotypes at low depth are not independent between samples. At one read,
  81% of the alfalfa genotypes and 86% of the pecan genotypes in the thinned
  tables are the most probable genotype under the sample's prior. In the two
  F1 families, pairs of siblings at 1 or 2 reads both disagreed with the
  full-depth call 3.2 to 3.5 times as often as independent errors would give
  in pecan and 1.45 times in alfalfa, with or without neighbors. Neighbors
  add dependence between similar samples. In a simulated panel of 300 samples
  in three groups, a replicate at 1 or 2 reads agreed with its 40-read
  replicate 2.7 to 3.9 points more often with neighbors, and it was right 2.6
  to 3.9 points more often. Where the 40-read replicate of a tetraploid was
  wrong, the low-depth replicate had the same wrong genotype in 37 to 40% of
  cells with neighbors and in 33 to 35% without. A check that needs
  independent calls, such as replicate concordance or parentage, can use a
  depth filter or `--no-neighbors`.
- Some tools count two alleles for each genotype. For a polyploid record,
  `vcf-validator` of VCFtools 0.1.17 and the `fill-tags` plugin of bcftools
  1.22 report an AC and AN that differ from the values the command writes.
  bcftools itself counts every allele copy when it subsets samples (`view
  -s`), and its counts equal the command's.
- Below F = 0 a fit can stop at a frequency that is not the best one, when
  the fit gets worse on the way to the better frequency. A constructed
  marker shows this (24 tetraploids at 100 REF reads and six at 50:50, F
  prior -0.52 with width 0.05). Started from 0.05 instead of the read
  share, the fit is 5.6 log units better and calls the six balanced samples
  differently. On four benchmark tables (815 markers, nearly all fitted
  below 0), we started the fit again from ten other frequencies. No start
  beat the usual one by more than 0.4 log units, and the best starts would
  have gotten 3 more genotypes right (63,563 against 63,560), so the
  command does not try other starts.
- Not measured: whether the background rate should be lower for a MADC that
  `generate` has denoised.

## Downstream fixed allele IDs

This pipeline's responsibility ends with generation of the raw MADC-like
microhaplotype count table, and end-to-end tests certify that boundary.
They carried MADCATS output through the full production stack
(HapApp_utils fixed allele IDs -> `BIGr::madc2vcf_all()` -> updog
dosage) on two platforms and scored it against external truth at the far
end. On GT-seq the whole downstream stack costs 0.25 points (98.42% at
the end of the chain vs 98.67% at the MADC), and the off-target SNPs
recovered from Match haplotypes score *higher* than the targets (98.79%
on 38,244 additional cells). On the 192-sample capture cohort the chain
delivers 95.13% on 295,068 target cells and reproduces the source
publication's population-genetic findings from MADCATS calls alone. Fixed
allele-ID assignment and maintenance of the cross-project panel allele
database are downstream HapApp responsibilities, so MADCATS dropped the
former `--allele-catalog` reprocessing mode.

## Input contracts

The DArT primer CSV must contain:
`MarkerName, LeftPrimerSequence, RightPrimerSequence, VariantRef, VariantAlt,
VariantPositionInTagSequence`. Indel markers use dash notation (`-` on the
empty side, the inserted or deleted bases on the other) with the position
naming where the affected span begins. The pipeline's stored variant
position becomes the first base at which the two tags actually differ,
which can sit beyond the declared position when the flank repeats the indel
content. Primers may contain IUPAC codes (degenerate oligos over flanking
SNPs). The pipeline reconstructs tags as the primer sequence verbatim plus
the genomic continuation, matching the vendor's representation.

The probe-design TSV/CSV must contain `MarkerName` and `TargetSequence`,
with a single bracketed variant, either a SNP such as `[C/T]` or an
anchored-base indel such as `[A/ACTTG]` or `[TTTTTTG/T]`. Panel
construction rejects designs whose variant lies inside the left primer
(Alt reads could never carry the primer), identical alleles, and SNP
designs whose constructed Alt tag does not appear among the bracket
expansions (a primer-table/probe-design disagreement). For an indel,
panel construction replaces `VariantRef` with `VariantAlt` in the
bracket's Ref sequence, read on the tag's strand, and requires the
result to equal its Alt sequence. Any position counts, so dash notation
agrees with an anchored bracket, and so does a description shifted
within a repeat. An optional
`LocusGroup` column declares markers as tiles of one physical locus
(see the 0.9.0 section). Members of a group must present the same
target region, with identical Ref expansions that differ only in which
variant carries the brackets, and violations are load-time errors. The
reference-tags CSV accepts and emits the same optional column, and it
only appears in output when some locus actually uses it, keeping
ungrouped panels byte-identical to earlier versions.

The platform-neutral reference-tag CSV must contain:
`MarkerName, LeftPrimerSequence, RefSequence, AltSequence`. Add
`VariantPositionInTagSequence` when Ref and Alt differ at more than one base.
The pipeline checks that it is an in-range number pointing at an actual
Ref/Alt difference, and rejects identical Ref/Alt sequences or alleles.
`VariantRef`, `VariantAlt` (validated for IUPAC compatibility with the tag
bases), and `RightPrimerSequence` are optional. Curated tags may contain
IUPAC codes. The classification note above explains what that means for
canonical counts.

The pipeline supports left primers that are strict prefixes of other panel
primers, and under the default `--primer-mismatches 1` it considers every
primer within the mismatch budget regardless of depth or mismatch count, so
an exact short primer cannot suppress a longer one-mismatch primer.
Full-tag identity resolves reads matching several primers, and the pipeline
drops unresolvable ties as ambiguous. The default changed from 0 to 1 in
0.9.0, because every validated benchmark on every platform ran with 1, and
exact-only matching silently drops Match-haplotype reads whose
distinguishing SNP falls inside the assignment anchor, which biases depth
by haplotype. Pass `--primer-mismatches 0` to restore exact-only
assignment.

Process a cohort in ONE `generate` invocation whenever novel-allele
discovery matters. The evidence model's reproducibility route counts
supporting samples within the invocation, so splitting a cohort into
several smaller `generate` runs weakens discovery in proportion to the
split. A real haplotype spread thinly across sample subsets can fail
the `--reproducible-min-samples` gate in every subset while passing it
cohort-wide (a 192-sample capture cohort processed as 8 batches gave a
materially thinner Match-row catalog than one full-cohort pass).
Batch the expensive `normalize-reads` stage freely, since its outputs
are per-sample and windows stay frozen, but feed all samples to a
single `generate`. The per-sample cache (`--cache-dir`) makes
re-running one large invocation cheap after the first pass.

**gzip level.** `merge-pairs` writes its merged FASTQs at gzip level 6 (`--gzip-level`), and
`generate` writes its caches at level 6 (`--cache-gzip-level`). Python's default is level 9. On the
96 delta smelt GT-seq samples (14.4 million pairs, 8 jobs), `merge-pairs` took 210 s at level 9
and 122 s at level 6, and the merged files were 3.9% larger at level 6. Writing one sample's cache
took 1.9 s to 3.3 s at level 9 and 0.7 s to 1.2 s at level 6 on the alfalfa, sweetpotato and pecan
cohorts, and the caches were 5% to 6% larger at level 6. The alfalfa cohort (356 samples, 8 jobs)
ran in 422 s with its caches at level 9 and in 363 s at level 6, and peak memory was the same
(9.4 GB). The level changes no merged read, cache content or MADC row, so it is not part of the
cache key.

FASTQ input to `generate` is one primer-started single-end file per
sample, while `normalize-reads` accepts any read that contains a panel
window. Paired-end data enters through one of the two 0.9.0 routes,
`merge-pairs` for overlapping pairs or pooling both mates into one
per-sample FASTQ for non-overlapping dual-anchored designs. Choose the
route explicitly from the assay's measured geometry. Target manifests
(`targets_*.csv`) are optional and serve only for sample names/metadata.
By default sample columns use the unique FASTQ filename stem.

## Tests

```bash
python3 -m unittest discover -s tests -v
```

The suite contains 484 unit and end-to-end tests across thirteen files:

- `test_madcats.py` (124): core `generate` pipeline and intake subcommands
- `test_unresolved.py` (28), `test_read_continuation.py` (27), and `test_reading_ties.py` (16):
  row alignment, unresolved-end handling, read continuation, and Ref/Alt tie-breaking
- `test_remove_primers.py` (47): `--remove-primers` trimming, merging, and collision guards
- `test_adapter_rows.py` (6): the rows `--adapter` lists, with primers kept and removed
- `test_filter_paralogs.py` (49): genome-based paralog filtering (13 tests invoking the
  real `mappy` aligner are skipped when `mappy` is not installed)
- `test_tiled_markers.py` (6): tiled markers across `generate`, `filter-paralogs`, and `call`
  (1 `mappy` test is skipped when `mappy` is not installed)
- `test_same_answers.py` (17): each shortcut that saves time or memory in `generate` beside the
  plain computation it stands in for
- `test_mixed_tag_lengths.py` (29): a mixed-length panel beside one run per tag length, the read-pass
  cases where two lengths meet, and the shared-read pairs, fresh and from cache
- `test_call.py` (128): the genotype caller `call`: its model against updog's numbers, against
  listings of every genotype and against stored calls, then the command. The file is skipped
  when numpy is not installed, and so are the eight tests in other files that run `call`
- `test_example.py` (6): bundled `examples/madcats-demo` project against simulated truth
- `test_docs.py` (1): synchronization between `docs/src/commands/` tables and the CLI parser

Coverage in `test_madcats.py` includes:

- **Core assignment and discovery:** evidence-route protection and emission, single-sample depth
  discovery, the supporting-frequency floor, exact and fuzzy prefix-nested primer resolution,
  design-guard rejections, vendor-preamble sample-ID detection, and read-accounting invariants.
- **Design inference and indels (0.7.0):** `infer-design` window enumeration, anchor selection,
  exact and fuzzy end-to-end inference, ambiguous-window exclusion, general indel window
  enumeration, indel panel round-tripping, end-to-end indel inference, and primer overlay.
- **Normalization, framing, and anchors (0.8.0–0.8.3):** `normalize-reads` window-placement
  invariants, orientation, extraction, and end-to-end normalization into `generate`, verbatim
  `--reuse-tags` round-trips, shifted-window honoring, design-mismatch refusal, tandem-repeat
  penalties, vendor preamble formatting with provenance and dotted statistics columns,
  `--sample-lookup` validation, `read_madc` round-trips, and per-locus anchor growth on colliding
  prefixes.
- **Paired-end merging, tiling, and window scanning (0.9.0):** pair merging across extended and
  read-through geometries with quality-selected overlap bases, `LocusGroup` tile routing in
  `nearest` and `covered` modes, distinct-window deduplication and homopolymer guards, and
  `window-scan` length selection.
- **Gapped rescue and review hardening (0.10.0+):** Myers bit-vector prescreen parity against
  reference DP on random indels, through-the-gap classification of early, two-event, and
  target-deleting indels, composition and verified-suffix guards, closest-parent denoising,
  same-allele pooled merging on private heterozygotes, N-read crediting and dropping, intra-target
  k-mer deletion, R2 extension on unequal-length merges, mate-ID validation, seeded scan subsets,
  design-side IUPAC handling during gapped alignment, window-scan N-read churn accounting, and
  FASTQ record length validation.

The diagnostic scripts in `scripts/` refuse cache directories holding multiple fingerprints for one
sample (pass `--cache-fingerprint` to select one) and run directly without `PYTHONPATH`
configuration. Byte-for-byte regressions also gated the 0.5.0 refactor: fresh per-sample processing
reproduces every 0.4.0 cache payload across all 80 samples, and the quality-only configuration
reproduces the 0.3.x `full_s5` output file byte-for-byte.

## Interpretation and references

Breeding Insight describes MADC rows as 81-bp amplicon microhaplotypes with
per-sample counts. Ref and Alt contain only the designed target difference,
while RefMatch and AltMatch have the respective target base plus other
differences.
The official format overview is at
<https://breeding-insight.github.io/BIGr_documentation/posts/madc-file-format/>.

Breeding Insight's processing guidance discusses minimum per-sample support
for Other alleles and depth-based duplicate-site flags:
<https://breeding-insight.github.io/BIGr_documentation/posts/madc-data-processing/>.

The open `dartag_alleles` repository documents the reference-BLAST/paralog
audit pattern used for the historical diagnostics here:
<https://github.com/Breeding-Insight/dartag_alleles>.

Breeding Insight's public panel metadata and design Ref/Alt database are in
PanelHub:
<https://github.com/Breeding-Insight/BIGapp-PanelHub/tree/long_seq/sweetpotato>.

The sweetpotato panel publication gives the same classification definitions
and states that DArT supplies the MADC from its pipeline:
<https://pmc.ncbi.nlm.nih.gov/articles/PMC11354173/>.

References for the genotype model of `call` (see "Genotype calling" for the
part each one is used for):

- Balding DJ, Nichols RA (1995) A method for quantifying differentiation
  between populations at multi-allelic loci and its implications for
  investigating identity and paternity. Genetica 96:3-12.
- Dempster AP, Laird NM, Rubin DB (1977) Maximum likelihood from incomplete
  data via the EM algorithm. J R Stat Soc B 39:1-38.
- Eggenberger F, Polya G (1923) Uber die Statistik verketteter Vorgange.
  Z Angew Math Mech 3:279-289.
- Money D, Gardner K, Migicovsky Z, Schwaninger H, Zhong G-Y, Myles S (2015)
  LinkImpute: fast and accurate genotype imputation for nonmodel organisms.
  G3 5(11):2383-2390. <https://doi.org/10.1534/g3.115.021667>
- Tan A, Abecasis GR, Kang HM (2015) Unified representation of genetic
  variants. Bioinformatics 31(13):2202-2204.
  <https://doi.org/10.1093/bioinformatics/btv112>
- Clark LV, Lipka AE, Sacks EJ (2019) polyRAD: genotype calling with
  uncertainty from sequencing data in polyploids and diploids. G3
  9(3):663-673. <https://doi.org/10.1534/g3.118.200913>
- Gerard D, Ferrão LFV, Garcia AAF, Stephens M (2018) Genotyping polyploids
  from messy sequencing data. Genetics 210(3):789-807.
  <https://doi.org/10.1534/genetics.118.301468>
- Gerard D, Ferrão LFV (2020) Priors for genotyping polyploids.
  Bioinformatics 36(6):1795-1800.
  <https://doi.org/10.1093/bioinformatics/btz852>
- de Silva HN, Hall AJ, Rikkerink E, McNeilage MA, Fraser LG (2005)
  Estimation of allele frequencies in polyploids under certain patterns of
  inheritance. Heredity 95:327-334. <https://doi.org/10.1038/sj.hdy.6800728>

References for the additions tested and the relatedness check:

- Cooke TF, Yee M-C, Muzzio M, et al. (2016) GBStools: a statistical method
  for estimating allelic dropout in reduced representation sequencing data.
  PLoS Genet 12(2):e1005631.
- Delomas TA, Willis SC, Parker BL, et al. (2021) Genotyping single
  nucleotide polymorphisms and inferring ploidy by amplicon sequencing for
  polyploid, ploidy-variable organisms. Mol Ecol Resour 21(7):2288-2298.
- Jun G, Flickinger M, Hetrick KN, et al. (2012) Detecting and estimating
  contamination of human DNA samples in sequencing and array-based genotype
  data. Am J Hum Genet 91(5):839-848.
- van de Geijn B, McVicker G, Gilad Y, Pritchard JK (2015) WASP:
  allele-specific software for robust molecular quantitative trait locus
  discovery. Nat Methods 12(11):1061-1063.
- VanRaden PM (2008) Efficient methods to compute genomic predictions.
  J Dairy Sci 91(11):4414-4423.
