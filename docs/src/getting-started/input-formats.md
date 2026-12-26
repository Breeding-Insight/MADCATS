# Input Formats

MADCATS reads CSV/TSV design tables and FASTQ files. It finds columns by their header names, so it
ignores extra columns.

## FASTQs

One FASTQ per sample, optionally gzipped, in a single folder (`--fastq-dir`). Restrict which files
MADCATS reads with `--fastq-glob` (default `*`).

- `generate` expects primer-started single-end reads, so every read must begin at the
  assignment anchor. `--leading-anchor` handles raw DArT deliveries with a barcode and common
  sequence in front.
- `normalize-reads` accepts any read that contains a panel window, in either orientation.
- `merge-pairs` expects mate files named by a shared stem plus `--r1-suffix` / `--r2-suffix`
  (defaults `_R1.fastq.gz` / `_R2.fastq.gz`), with mates in the same order.

MADCATS names sample columns by the unique FASTQ filename stem unless a `--sample-lookup` table
renames them. It picks up target manifests (`targets_*.csv`) in the FASTQ folder automatically for
sample metadata. They are optional.

## Primer CSV (DArT)

Used by `design`.

| Column | Description |
|--------|-------------|
| `MarkerName` | Marker identifier, matching the probe design |
| `LeftPrimerSequence` | The primer every read starts with, which may contain IUPAC codes for degenerate oligos |
| `RightPrimerSequence` | Reverse primer |
| `VariantRef`, `VariantAlt` | Alleles on the tag's strand, which is the reverse complement of the `TargetSequence` when the primer is on the reverse strand (for example `T`/`C` for `[A/G]`). Indels use dash notation, with `-` on the empty side |
| `VariantPositionInTagSequence` | Position of the variant (or the start of the indel span) in the tag |

MADCATS reconstructs each tag as the primer sequence verbatim plus the genomic continuation,
matching the vendor's representation of degenerate primers.

## Probe Design (TSV/CSV)

Used by `design`, `infer-design`, `normalize-reads` and `window-scan`.

| Column | Description |
|--------|-------------|
| `MarkerName` | Marker identifier |
| `TargetSequence` | Target region with exactly one bracketed variant |
| `LocusGroup` | *Optional.* Declares markers as tiles of one physical locus. See [Tiled Markers](#tiled-markers) |
| `TagLength` | *Optional.* The marker's tag length in bp. `design` uses it in place of `--tag-length` for that marker. When any marker's tag length differs from `--tag-length`, `design` prints the number of markers of each length |

The bracketed variant can be a SNP such as `[C/T]` or an anchored-base indel such as `[A/ACTTG]` or
`[TTTTTTG/T]`, with the reference allele listed first. Any DArT marker table containing `MarkerName`
and bracket-notation `TargetSequence` columns is supported, and extra markers or columns are
ignored.

```
MarkerName	TargetSequence
Chr01_000123	TGCAGGTCAAGTTCAAGGT[C/T]GATCCATTGACAAGG...
```

Panel construction rejects:
- designs whose variant lies inside the left primer (Alt reads could never carry the primer)
- identical alleles
- SNP designs whose constructed Alt tag is not among the bracket expansions (a primer-table /
  probe-design disagreement)

For `normalize-reads` and `window-scan`, members of a `LocusGroup` must present the same target
region (identical Ref expansions differing only in which variant is bracketed), or the panel does
not load. `design` copies `LocusGroup` into the reference-tag CSV and does not require the same
target region.

## Reference Tags (CSV)

This is the platform-neutral panel definition that `generate --reference-tags` consumes. `design`,
`infer-design` and `normalize-reads` write it, or you can curate it by hand from any source.

| Column | Required | Description |
|--------|----------|-------------|
| `MarkerName` | yes | Marker identifier |
| `LeftPrimerSequence` | yes | Assignment anchor, the prefix MADCATS assigns reads by |
| `RefSequence` | yes | Full-length Ref tag |
| `AltSequence` | yes | Full-length Alt tag |
| `VariantPositionInTagSequence` | when Ref and Alt differ at more than one base | Validated to point at a real Ref/Alt difference |
| `VariantRef`, `VariantAlt` | no | The single bases at `VariantPositionInTagSequence` in `RefSequence` and `AltSequence`. Leave them empty and MADCATS reads them from the tags. MADCATS checks them for IUPAC compatibility with the tag bases |
| `RightPrimerSequence` | no | |
| `LocusGroup` | no | Tile grouping, written only when some locus uses it. See [Tiled Markers](#tiled-markers) |
| `RightPrimerStartInTagSequence` | no | 1-based position in `RefSequence` where the right primer begins, used by `generate --remove-primers on`. See [Right-Primer Start](#right-primer-start) |

Markers may differ in tag length. `generate` reads each marker's length from its `RefSequence`, so
the file needs no length column. The `RefSequence` and `AltSequence` of one marker must have the
same length.

The two tags hold a designed indel: they match up to the indel, and the Alt tag is shifted after it.
For an indel marker, give the first position where the tags differ in `VariantPositionInTagSequence`
and leave `VariantRef` and `VariantAlt` empty, or give the single bases at that position. Do not
copy the primer CSV's indel notation (for example `AAGCCCTT`/`-`) into these columns. `design`
converts that notation and its position when it writes this file.

MADCATS rejects identical Ref/Alt sequences. Curated tags may contain IUPAC codes, and the
[evidence model](../reference/evidence-model.md#iupac-codes-and-n-bases) explains what that means
for counts.

## Right-Primer Start

`generate --remove-primers on` needs to know where each marker's right primer begins. On a panel
with one amplicon length, MADCATS infers this from the tags. When amplicon lengths differ among
markers, MADCATS cannot infer it, so add a `RightPrimerStartInTagSequence` column to the
reference-tag CSV to give the position for each marker:

- The value is the 1-based position in `RefSequence` where the right primer begins. This is the
  left primer length plus the Ref insert length plus 1.
- The position may lie past the end of the tag. The tag then holds no primer base, but a deletion
  can still bring the primer into a row, and MADCATS uses the position to find it.
- Give `RightPrimerSequence` in the same orientation as the tag, not reverse-complemented. MADCATS
  cannot check this when the position lies past the end of the tag, and `generate --remove-primers
  on` prints how many markers that applies to.
- Where the tag overlaps the primer, `RefSequence` must match `RightPrimerSequence` from that
  position. MADCATS treats IUPAC codes in either sequence as compatible base sets. `generate` stops
  with an error if the two disagree, or if the position is at or before the variant.
- For a marker with an empty cell, MADCATS infers the position from the panel's amplicon length, as
  before.

`design` does not write this column. Add it to the reference-tag CSV from the panel design. The
cache key includes each position, so `generate` repeats the read pass after you add or change one.

## Tiled Markers

DArTag panels often tile multiple target SNPs within the same amplicon. These tiled markers share a
left primer, or one primer extends the other by one or two bases, so reads from the amplicon start
with both primers. Each tile's tag encodes its neighboring markers' SNPs as IUPAC ambiguity codes:

```
MarkerName,LeftPrimerSequence,RefSequence,...,VariantPositionInTagSequence,LocusGroup
Chr1_121673941,GGAAGACATGCTGAGGGYAC,GGAAGACATGCTGAGGGYACGTGTCATCRATTTCGG...,23,amp_Chr1_121673
Chr1_121673947,GGAAGACATGCTGAGGGYAC,GGAAGACATGCTGAGGGYACGTKTCATCGATTTCGG...,29,amp_Chr1_121673
```

Because reads from this amplicon match both tiles equally well, standard tie-breaking would discard
them as ambiguous and leave both markers with zero reads. With tile handling enabled, `generate`
instead credits each read to every tile in the family that it matches, matching DArT's pipeline (see
the [evidence model](../reference/evidence-model.md#tiled-markers)).

Two markers qualify as tiles of the same amplicon when they cover the same tag window:

- Their tags have the same length.
- One marker's left primer matches the start of the other marker's tag.
- Their Ref tags agree (allowing IUPAC codes) at every position except their respective target
  variants.

Markers linked by this rule form a tile family. `generate --tile-groups` controls which tile links
are active:

| `--tile-groups` | Linked markers |
|-----------------|----------------|
| `auto` (default) | Markers sharing a `LocusGroup`, plus undeclared markers that pass the same-window test. Markers declared in different groups are never linked, directly or through an undeclared marker |
| `declared` | Only markers sharing a `LocusGroup` that also pass the same-window test |
| `off` | None (`generate` drops all ties as ambiguous) |

You can declare `LocusGroup` in the reference-tag CSV or in the probe-design file. `design` copies
the `LocusGroup` column from the probe-design file into the reference-tag CSV. Tile detection uses
only the primers and tag sequences, because reference-tag CSVs do not carry genomic coordinates and
any two markers covering the same tag window tie during read assignment regardless of annotation.
`generate` reports every active tile family on stderr and in the QC JSON (`tile_families`). Under
`declared` or `off`, it warns about markers that pass the same-window test but remain unlinked.

In `normalize-reads`, tiles within a `LocusGroup` are excised as distinct sequence windows rather
than sharing one tag window, so `generate` assigns each normalized read to a single marker as usual.

## Sample Lookup (CSV/TSV)

`generate --sample-lookup` accepts a two-column table mapping each FASTQ-derived sample ID to its
desired output sample name. An optional header line is detected and skipped automatically.

```
fastq_id,sample_name
4404075,Beauregard_rep1
4404076,Covington_rep1
```

MADCATS validates this table strictly to prevent mislabeled sample columns. Every sample in the run
must have an entry, and any unmatched ID or duplicate output name stops the run with an error.

## Expected MADC

`validate --expected` reads any MADC, with or without the vendor's starred preamble rows, because it
finds the header by its `AlleleID` cell.
