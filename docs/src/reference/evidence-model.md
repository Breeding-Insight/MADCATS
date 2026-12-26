# Evidence Model

This page describes the internal analytical steps `madcats generate` uses to assign reads to target
loci, identify novel microhaplotypes, remove sequencing errors, and classify alleles. The design
rationale and benchmark measurements behind each default are recorded in the
[development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md) on GitHub.

## Read Assignment

For each marker, the panel definition specifies a fixed-length canonical Ref tag and Alt tag, both
beginning with an assignment anchor (either the physical left primer or a synthetic assignment
prefix). Markers of one panel usually share a tag length, but each marker's tags set its own length.

1. **Primer trie lookup.** `generate` walks the start of each read along a trie containing every
   panel anchor, allowing up to one mismatch by default (`--primer-mismatches 1`) to account for
   sequencing errors or SNPs inside the primer region. Because a shorter anchor can be a prefix of a
   longer anchor, MADCATS evaluates every candidate marker matched within the mismatch limit. When a
   read matches multiple markers, it is assigned to the marker whose canonical tag it matches most
   closely. Ties across unrelated markers are dropped as ambiguous, except within a family of
   [tiled markers](#tiled-markers).
2. **Substitution-only identity check.** MADCATS cuts the read to the marker's tag length and
   compares it against the marker's canonical Ref and Alt tags. The read is accepted if it meets
   `--min-identity` (default 80%) to either canonical tag using substitutions alone (for example, up
   to 10 mismatches on a 54 bp tag).
3. **Indel rescue.** If a read matches at least one primer but fails the substitution-only identity
   check across all candidate markers, MADCATS attempts a single banded gapped alignment under the
   same 20% edit limit with gaps up to `--max-indel-length` (default 10 bp). To reject divergent
   paralogous reads that require many substitutions, an alignment is accepted only if it contains at
   most 6 substitutions and 6 gap events. A Myers bit-vector prescreen skips tags that cannot meet
   the edit bound before running dynamic programming.
4. **Partial-read salvage.** Reads shorter than the marker's tag (but at least `--min-partial-length`,
   default tag length − 9) are credited to a full-length allele only when they match its start
   exactly, that allele already passes the evidence rules, and the read is longer than any prefix
   shared by two alleles at that locus. Partial reads can therefore add depth to an established
   allele without creating new alleles or distorting allele ratios. A partial read must meet the
   same `--min-identity` as a full read, measured over the bases it covers (up to 16 mismatches in
   80 bp at the default 80%).

### Mixed-length panels

When a panel mixes tag lengths, MADCATS applies the steps above to each tag length separately, as if
each length were its own panel. The mismatch limit follows the tag (14 mismatches at 71 bp and 21 at
109 bp for 80% identity), and a read counts as partial only for markers whose tag is longer than the
read. Tile families and `LocusGroup` declarations are resolved within each tag length.

Markers of different lengths never compete for a read. When markers of both lengths accept one,
`generate` credits each of them, as two separate runs would. That is correct when the two markers
read one amplicon. When they are different loci under similar primers, reads of one locus can be
counted for the other, and `generate` reports the marker pairs that accepted the same reads (see
[Mixed-Length Panels](../commands/generate.md#mixed-length-panels)).

### Tiled markers

Tiled markers are markers that read the same tag window of a single amplicon. DArTag panels
frequently target multiple SNPs within one amplicon under a shared (or nested) left primer, encoding
neighboring target SNPs as IUPAC ambiguity codes in each tile's tag. Because reads from that
amplicon match every tile equally well, standard tie-breaking would discard them as ambiguous and
leave all tiles with zero reads. `--tile-groups` (default `auto`) links tiled markers into families,
using declared `LocusGroup` labels and sequence-based detection (see
[Tiled Markers](../getting-started/input-formats.md#tiled-markers) for the same-window criteria).

When the best match, or all tied best matches, belong to the same tile family, the read originated
from that family's amplicon. `generate` credits the read to every tile in the family that it matches
within the identity limit (either by substitutions alone or through a single gapped alignment),
recording the read's exact tag sequence for each tile. Each tile therefore receives the same counts
it would get in a standalone single-marker panel, matching DArT's pipeline. Partial reads follow the
same rule. Ties between markers from different tile families, or between a tile and an unlinked
marker, are still discarded as ambiguous.

Because tiled markers share underlying reads, their read counts are not statistically independent.
Treat linked tiles as one locus, or retain one tile per family, in downstream analyses that assume
independent markers.

## Which Sequences Become Rows

`generate` always emits the canonical Ref and Alt rows for every marker, even when their read counts
are zero.

Any novel sequence becomes an emitted row only if it reaches `--min-global-count` total reads across
the project and passes at least one enabled evidence route:

| Route | Default | Rule |
|-------|---------|------|
| Reproducibility (primary) | on | At least `--reproducible-min-reads` (10) reads in at least `--reproducible-min-samples` (2) samples |
| Depth | on | At least `--depth-min-reads` (30) reads within a single sample (retains private alleles in unreplicated designs) |
| Quality | off | At least `--quality-min-clean-reads` project-wide reads where every tag base meets `--discovery-min-quality` (Q20) |

Enabled routes combine by logical OR. Identical tag sequences that recur independently across
multiple samples provide strong biological evidence even if one base position has systematically low
base quality. Reproducibility is therefore the primary route, while the whole-tag quality route is
disabled by default.

### Supporting-frequency floor

`--min-supporting-freq` (default 0, disabled) sets the minimum fraction of a sample's locus reads a
sequence must represent before that sample can support it in the reproducibility or depth route:

- At very high sequencing depth (above roughly 500x per sample per marker, such as AgriSeq), use
  `0.10`. At these depths, recurring sequencing errors pass absolute read thresholds, and per-marker
  depth can vary tenfold within a run, making a proportional floor more effective than raising
  absolute count thresholds.
- For unreplicated designs relying heavily on the depth route, a small floor around `0.01` helps
  suppress low-level error artifacts.
- Otherwise, leave it disabled. Co-amplified paralogs inflate total read depth at a locus, which can
  push genuine minor alleles below 1% of locus reads.

## Denoising

Canonical Ref and Alt sequences, along with any novel sequences that pass the evidence rules, are
protected and are never absorbed into another sequence during denoising.

1. **Per-sample denoising (UNOISE2 abundance skew).** Within each sample and locus, `generate`
   absorbs low-abundance non-protected sequences into a parent differing by at most
   `--denoise-distance` (default 1) substitutions whenever the parent has at least
   `2^(alpha · d + 1)` times as many reads (`--denoise-alpha`, default 2.0, giving an 8x ratio at
   `d = 1`). When multiple candidate parents qualify, MADCATS picks the closest Hamming distance
   first and breaks ties by highest read count.
2. **Pooled same-allele merge (`--global-denoise-distance`, default 1).** After per-sample
   denoising, `generate` pools read counts across all samples per locus and merges any remaining
   evidence-failing sequence into the protected or canonical parent identified by project-wide
   abundance skew, provided both sequences carry the **same target allele**. Restricting pooled
   merges to the same target allele prevents the pooled merge from altering a sample's Ref/Alt
   dosage.

Reads belonging to non-protected sequences that fail every evidence route and do not merge into a
parent are dropped and tallied in the QC JSON read accounting. Disabling all evidence routes emits
every sequence meeting `--min-global-count` (exhaustive discovery).

The same `EvidenceRule` governs discovery, denoising protection, and partial-read salvage so all
three stages remain consistent.

## Classification

`generate` classifies each emitted row by comparing its target allele against the marker's canonical
Ref and Alt tags:

| Category | Meaning |
|----------|---------|
| `Ref` | Exact match to the canonical Ref tag |
| `Alt` | Exact match to the canonical Alt tag |
| `RefMatch` | Carries the Ref target allele along with one or more secondary differences |
| `AltMatch` | Carries the Alt target allele along with one or more secondary differences |
| `Other` | Carries neither target allele (a third base, a deleted target, or an unread target) |

With `--gapped-rescue on` (default), `generate` reads the target base at its fixed offset unless a
banded gapped alignment explains the sequence with strictly fewer edits, stays within the
substitution and gap limits, and leaves at least 12 aligned bases after its final gap. If the target
base falls inside a deletion or is shifted past the end of the tag by an upstream insertion, the row
is classified as `Other`.

`generate` aligns each row against both the canonical Ref tag and the canonical Alt tag and selects
the alignment with fewer total edits. If both alignments tie on total edits, MADCATS chooses the one
with fewer separate gaps. This ensures that an Alt haplotype carrying a single indel beside the
target SNP is classified as `AltMatch` rather than as a `RefMatch` haplotype with two separate
indels flanking the target. If the alignments also tie on gap count, the Ref tag alignment is used.

Gapped classification applies even to rows whose reads passed the initial substitution-only identity
check, because an upstream insertion shifts the target base right and a deletion shifts it left.
`Variants` annotations are derived from the same winning alignment (reported in 1-based Ref tag
coordinates with indels left-normalized), ensuring that a row's allele category and its `Variants`
column always agree on the target base.

**Unresolved ends.** Sometimes a gapped alignment explains a row with fewer edits than substitutions
alone, yet leaves fewer than 12 bases after its final gap. In that trailing region, there are too
few downstream bases inside the tag to distinguish a true indel from a cluster of substitutions.
Rather than guessing, `generate` reads the sequence up to the first position where the two
explanations diverge and stops there:

- If the target position lies at or after the divergence point, the row is classified as `Other`.
- If the target position lies before the divergence point, it is classified normally.
- The `Variants` column appends `unresolved=k`, and `MarkerType` is set to `unresolved` (see
  [Output Formats](output-formats.md)).
- The QC JSON tallies these rows and their reads under `output_summary.unresolved_ends`.

If an alignment contains an earlier gap whose following 12 bases match with at most 2 mismatches,
that earlier gap is accepted and only the trailing region starting at the later unverified gap is
marked unresolved.

**Read continuation.** When sequencing reads extend past the tag length, those extra downstream
bases can resolve an ambiguous trailing gap. During the read pass, `generate` collects downstream
bases following the canonical Ref and Alt tags and any tag whose target falls in an unresolved end,
pooling them across samples. It then re-evaluates each affected row across the extended window
(appending each sequence's pooled downstream bases to the row, Ref tag, and Alt tag). The extended
alignment either confirms the gap and classifies the target through it, confirms the substitution
reading at the fixed offset, or leaves the row unresolved. Settled rows are reported normally with
`Variants` covering the tag length, while any target pushed past the tag by an insertion remains
`Other`. Read continuation only re-evaluates rows whose target lies in an unresolved end, so it
never alters the category of any other row.

To keep per-sample processing fast, `generate` starts recording continuations for a tag once a
sample accumulates at least 3 reads of that tag. Across the cohort, a continuation sequence is used
only when supported by at least 3 reads and at least 60% of the tag's reads reaching the comparison
length (defined per tag as the longest length reached by at least 90% of its reads). The extended
window must add at least 12 bases beyond the tag and align those added bases with at most 2
substitutions. Because reads must extend at least 12 bp past the tag, read continuation does not
trigger on fixed-length `normalize-reads` output. The QC JSON reports the comparison length and
settled row/read counts under `output_summary.read_continuation`.

**Fixed offsets.** With `--gapped-rescue off`, both classification and variant annotation use fixed
tag offsets and never emit `unresolved` rows. Indel reads that still pass the 80% substitution-only
identity check can then receive incorrect categories, with the indel reported as multiple
substitutions. Even with `--gapped-rescue on`, `generate` falls back to fixed offsets when no gapped
alignment meets the edit and gap-length limits (for example, a deletion wider than
`--max-indel-length`). Agreement between a row's category and its `Variants` column confirms
internal consistency rather than independent proof of the underlying biological event.

`--remove-primers on` operates after classification and preserves every row's assigned category,
changing only the printed sequences and coordinates. If removing the right primer would cause rows
from different allele groups to collapse into the same sequence, non-canonical colliding rows retain
their right primer and remain separate so reads never move between target alleles
(`primer_removal.rows_right_primer_kept_collision` in the QC JSON, see
[Removing Primers](../commands/generate.md#removing-primers)).

## IUPAC Codes and N Bases

Classification respects IUPAC ambiguity codes in the panel design: an observed base compatible with
a design ambiguity code matches it without incurring a mismatch and classifies as `RefMatch` or
`AltMatch`.

Row identity and read counts rely on exact sequence equality, so a canonical tag containing an IUPAC
code reports zero exact counts. MADCATS does not collapse concrete haplotypes into an IUPAC
consensus because ambiguity codes often represent genuine secondary SNPs that distinguish real
microhaplotypes.

Reads containing an ambiguous base `N` never form their own MADC row. `generate` credits each N-read
to the single N-free sequence at that locus compatible with it, or drops it if zero or multiple
sequences match (`reads_n_mapped` and `reads_n_dropped` in the QC JSON).

## Indels

`generate` handles designed indel markers identically to SNP markers. Following vendor convention,
designed indel alleles are represented as fixed-length tags whose trailing sequence shifts at the
indel, so both canonical tags share the same length.

The gapped rescue alignment recovers undesigned indels and emits them as fixed-length rows using the
same shifted-suffix convention. Indels wider than `--max-indel-length`, or alignments requiring more
than 6 substitutions or 6 gaps (typical of diverged paralogs), are not rescued.

## Read Accounting

The QC JSON accounts for every input read, reporting total FASTQ records, full-length assignments,
gapped rescue assignments (`reads_assigned_gapped`), partial reads credited, ambiguous reads,
unassigned reads, reads absorbed in each denoising pass, reads dropped in low-evidence sequences, and
per-sample `reads_in_emitted_rows`.

A read credited to multiple tiled markers is counted once in `reads_assigned_full_length`
(`reads_assigned` per sample), while additional tile credits are tracked separately under
`tile_extra_credits_full_length` and `tile_extra_credits_partial` (`tile_extra_credits` and
`partial_tile_extra_credits` per sample). From assignment onward, the accounting ledger tracks
`(marker, read)` credits across `reads_n_mapped`, `reads_n_dropped`, `partial_reads_added_to_counts`,
`reads_in_final_count_table`, denoising transfers, and `reads_in_emitted_rows`. On panels without
tiled markers, credits and reads are identical. The ledger satisfies:

```
reads_in_final_count_table = reads_assigned_full_length + tile_extra_credits_full_length
                             − reads_n_dropped + partial_reads_added_to_counts
```

A mixed-length panel also counts each read once. A read credited at a second tag length adds to
`cross_length_extra_credits_full_length` or `cross_length_extra_credits_partial`, and
`reads_multiple_tag_lengths` counts those reads. The ledger then adds
`cross_length_extra_credits_full_length` to the right-hand side. A read that no tag length accepts
is also counted once, under one reason. When the read is too short for a longer marker whose primer it
carries, MADCATS counts it as `reads_too_short`, as a run of the longer markers alone would.
