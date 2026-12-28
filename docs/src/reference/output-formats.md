# Output Formats

## MADC Table

`madcats generate --output` writes a CSV with one row per allele and one integer read-count column
per sample. It groups rows by marker and orders them Ref, Alt, RefMatch, AltMatch, Other.

```
AlleleID,CloneID,AlleleSequence,ClusterConsensusSequence,CallRate,...,RatioAvgCountRefAvgCountSnp,4404001,4404002,...
Chr01_000123|Ref,Chr01_000123,ACGT...,ACGT...,0.975,...,.,412,388,...
Chr01_000123|Alt,Chr01_000123,ACGT...,ACGT...,0.975,...,.,0,377,...
Chr01_000123|RefMatch,Chr01_000123,ACGT...,ACGT...,0,...,.,57,0,...
```

### Columns

| Column | Contents |
|--------|----------|
| `AlleleID` | Marker name and category joined by a pipe, e.g. `Chr01_000123\|AltMatch`. With `--number-match-ids`, Match/Other rows get a stable serial, such as `Chr01_000123\|RefMatch_0001` |
| `CloneID` | Marker name |
| `AlleleSequence` | The row's tag sequence. With `--remove-primers on`, the tag without its primers |
| `ClusterConsensusSequence` | Canonical rows carry their own sequence. Match/Other rows carry the Ref tag (the Ref row's sequence), following vendor convention |
| `CallRate` | For canonical rows, the fraction of samples with canonical Ref or Alt reads at the locus. For other rows, `0` |
| `OneRatioRef` … `PICRef` | Vendor downstream statistics, not FASTQ evidence, so emitted as `.` |
| `PICSnp` → `Variants` | With `--annotations on` (default), the row's events against the Ref tag. Otherwise `.` |
| `AvgPIC` → `MarkerType` | With `--annotations on` (default), what the row carries beyond its canonical. Otherwise `.` |
| `AvgCountRef`, `AvgCountSnp` | For canonical rows, nonzero means of the Ref and Alt counts. For other rows, the row's own nonzero mean, in both columns |
| `RatioAvgCountRefAvgCountSnp` | `.` |
| one column per sample | Integer read counts |

MADCATS names sample columns by the FASTQ stem (or by a unique `--sample-name-field` column of the
target manifests), or `--sample-lookup` renames them.

### Annotations

`--annotations on` (the default) repurposes two statistics columns the pipeline never computes. The
column *positions* stay the same, so positional consumers see the same 16-column layout.
`--annotations off` restores the exact vendor header and writes no sidecar.

**`MarkerType`** summarizes what variants a row carries beyond its canonical allele:

| Value | Meaning |
|-------|---------|
| `.` | The Ref row, or a row that only realizes an IUPAC ambiguity code |
| `snp` | Substitutions only (the Alt row of a designed SNP is `snp`) |
| `indel` | Gaps only (the Alt row of a designed indel is `indel`) |
| `both` | Both substitutions and gaps |
| `unresolved` | The trailing end of the row is unread (`unresolved=k` in `Variants`), regardless of earlier events, because a trailing gap is likely but unverified |

To retain SNP-only microhaplotypes downstream, filter out `indel`, `both`, and `unresolved` rows
using this column.

**`Variants`** lists each row's variant events relative to the Ref tag, separated by `;`, in 1-based
coordinates on the printed sequence. Events come from the same alignment that assigned the row's
category, so both columns report the same base at the target position. When `--remove-primers on`
produces a trimmed row whose length differs from the trimmed Ref row, `generate` realigns the
trimmed sequences for annotation, which can shift secondary event representation while keeping the
original classification and target base.

| Token | Meaning |
|-------|---------|
| `91:A>T` | Substitution |
| `55:C>CAAAA` | Insertion, VCF-anchored on the preceding reference base and left-normalized |
| `70:TAG>T` | Deletion |
| `clip=4` | An upstream insertion pushed the last 4 Ref bases past the window end |
| `overhang=3` | An upstream deletion pulled 3 downstream bases into the window |
| `unresolved=9` | The last 9 Ref bases are unread because the trailing end could reflect either a gap or substitutions ([Classification](evidence-model.md#classification)). Always appears last |
| `1:.>GG`, `1:TT>.` | An insertion before base 1, or a deletion starting at base 1, with no preceding anchor base (`.` represents empty sequence: `GG` inserted before base 1, or bases 1–2 `TT` deleted) |
| `31:G>A;32:CACG>.`, `31:G>A;32:.>TT` | An insertion or deletion immediately following a substituted base, leaving no unmodified anchor base (bases 32–35 deleted, or `TT` inserted before base 32) |

For example, `55:C>CAAAA;91:A>T;clip=4` describes an insertion at position 55, a SNP at position 91,
and 4 clipped trailing Ref bases. The canonical Ref row is `.`, and the Alt row of a designed SNP
matches the assay design (e.g., `46:C>G`).

Each `position:REF>ALT` token specifies replacing `REF` with `ALT` starting at that 1-based Ref
position. `clip=k` removes the final `k` Ref bases, `overhang=k` appends the row's final `k` bases,
and `unresolved=k` removes the final `k` Ref bases before appending the remaining observed suffix.
Because no two tokens overlap on the same Ref base, applying them sequentially reconstructs the
exact printed row sequence from the Ref tag. The exception is a Ref tag that contains an IUPAC
code. `generate` writes no token when the row carries a base that the code allows (an `A` at an
`R`), so the reconstructed sequence keeps the code at that position. Read the exact base from
`AlleleSequence`.

`generate` writes indel tokens only with `--gapped-rescue on` (the default). With
`--gapped-rescue off`, `generate` compares every row with the Ref tag base by base from the start.
It then reports an indel as a run of substitutions and records a length difference as `clip` or
`overhang` (see [Classification](evidence-model.md#classification)). The rest of this section
describes the default.

For designed indel markers, `generate` annotates all rows against the Ref tag using gapped alignment
and counts any unresolved suffix in Ref coordinates. A designed indel does not resolve a separate
unverified gap near the end of the row.

A row carrying `unresolved=k` makes no call on Ref positions from `length - k + 1` onward (neither a
variant nor a reference match). Downstream scripts aggregating per-position counts should exclude
the row's reads in that suffix just as they do for `clip`, and parsers encountering an unfamiliar
token should not infer calls directly from the raw sequence.

With `--remove-primers on`, coordinates are measured on the trimmed Ref sequence, with position 1 at
the first base after the left primer. `generate` still decides whether to use a gapped alignment on
the full untrimmed tag. It also uses a gapped alignment for a trimmed row whose length differs from
the trimmed Ref row by up to `--max-indel-length`. When `generate` cuts both the Ref row and a given
row at their right primer, it compares them end to end within the same limit, so trailing
differences appear as indels rather than `clip` or `overhang`. All other trimmed rows represent
fixed-length windows and retain `clip` and `overhang`. If a row's trimmed length differs from the
Ref row by more than `--max-indel-length`, `generate` compares it base by base from the start and
records the remainder as `clip` or `overhang`.

A trimmed row preserves the `unresolved=k` suffix from its full-tag alignment (recounted in trimmed
Ref coordinates), omitting the token only if the entire unresolved stretch lay inside the removed
right primer.

## Variants Sidecar

`OUTPUT.variants.csv` (with `--annotations on`) lists the same events one per line, keyed by
`CloneID` and sequence so it survives allele-ID renumbering downstream:

| Column | Contents |
|--------|----------|
| `CloneID`, `AlleleID`, `AlleleSequence` | Row identity |
| `Position` | 1-based position on the Ref tag |
| `Ref`, `Alt` | Event alleles |
| `Type` | `snp`, `ins`, `del`, `clip` (Ref holds the unobserved bases), `overhang` (Alt holds the pulled-in bases) or `unresolved` (Position is the first Ref base not read, Ref the Ref bases from it on, Alt the row's bases that stand there) |

## QC / Provenance JSON

`OUTPUT.qc.json` records:
- the pipeline version and every parameter
- input paths
- per-sample read accounting of records read, reads assigned, gapped and partial assignments, reads
  in emitted rows, reads moved by denoising, reads dropped and why
- the tile families (`tile_families`) and the extra credits they add (`tile_extra_credits_*`,
  described in [Read Accounting](evidence-model.md#read-accounting))
- row counts by category, by evidence route, and by `marker_types`
- `unresolved_ends`: the rows with an unread end and their reads, and how many of them have the
  target in that end (those rows are `Other`). `generate` counts them on the full tags, so the
  figures do not depend on `--remove-primers` or `--annotations`
- `read_continuation`: how many bases after the tag `generate` compared (`bases_after_tag`, 0 when
  reads end at the tag), and the rows and reads whose unread target they settled
  ([Classification](evidence-model.md#classification))
- the variants sidecar path
- with `--remove-primers on`, `primer_removal`: the panel's amplicon length, the markers by whether
  `generate` located their right primer (and if not, why), and the rows merged, cut at their right
  primer, or keeping it
- with `--adapter`, `adapter_rows`: the rows that contain the adapter sequence, their reads and
  markers, and how many have the target at or after the adapter (see
  [Adapter Rows](../commands/generate.md#adapter-rows))

`normalize-reads`, `infer-design`, `window-scan`, `filter-paralogs` and `call` write their own QC
JSONs. See each command's page.

## Genome Labels (filter-paralogs)

[`madcats filter-paralogs`](../commands/filter-paralogs.md) writes a filtered copy of any MADC. It
copies kept rows unchanged. In flag mode (`--paralogs flag` or `--ambiguous flag`) it repurposes a
third statistics column, keeping the 16-column layout:

| Column | Contents |
|--------|----------|
| `PICRef` → `GenomeLabel` | `on_target`, `paralog`, `ambiguous`, `unmapped` or `unplaced`, depending on where the reference genome places the row's haplotype |

It also writes `OUTPUT.genome_labels.csv`, with one line per input row (dropped rows included),
and `OUTPUT.genome_markers.csv`, with where it placed each marker. The command page describes both.

## Genotype VCFs (call)

[`madcats call`](../commands/call.md) writes genotypes from any MADC as VCF 4.3 files: target
variants (`PREFIX.targets.vcf`), target variants and additional SNPs within each tag
(`PREFIX.all.vcf`), and microhaplotypes (`PREFIX.haplotypes.vcf`, with
`PREFIX.haplotypes.alleles.csv`). By default,
`CHROM` is the marker and `POS` is a position on its Ref tag. The command page describes the
[header lines](../commands/call.md#vcf-header), the [INFO fields](../commands/call.md#info-fields)
and the [FORMAT fields](../commands/call.md#format-fields).

## Vendor-Style Preamble (HapApp)

`--dart-preamble` prepends the seven starred rows that vendor raw MADCs carry above the header, so
preamble-expecting consumers such as HapApp and HapApp_utils accept the file:

1. service/project label (`--preamble-project`, by default the output filename before its first dot)
2. plate barcode
3. plate number
4. plate row
5. plate column
6. plate name
7. `targetid`, the FASTQ-derived sample ids, directly above the header's sample names

Every empty preamble cell is `*`, as in vendor output. The file's first cell holds a full
provenance string (pipeline, version, and every generation parameter as `key=value`), prefixed with
`* ` so consumers that skip starred lines still skip it. The file has no timestamp, so the output
is byte-reproducible.

Combine with `--sample-lookup` to rename sample columns while the targetid row keeps the FASTQ ids,
matching the raw vendor layout.

## Downstream Processing

A MADCATS table is a raw MADC. Its allele IDs are per-project (`|RefMatch`, `|AltMatch`, ...), not
the panel's fixed allele IDs. Run it through HapApp or HapApp_utils (generate with `--dart-preamble`)
before using it in BIGr, updog or other downstream tools. HapApp assigns the fixed allele IDs and
keeps the panel's cross-project allele database. MADCATS does neither.

polyRAD's `readDArTag` is one example. In polyRAD 2.0.1 it rejects raw MADCs, from MADCATS or the
vendor: Match rows share allele IDs, and it reads the statistics columns as samples. It does read
the processed layout (unique allele IDs, then `AlleleID`, `CloneID`, `AlleleSequence` and the sample
columns).

The tested path is MADCATS → HapApp_utils (fixed allele IDs) → `BIGr::madc2vcf_all()` → updog.
Genotypes from this path agreed with independent reference genotypes at 98.42% on GT-seq and
95.13% on the 192-sample capture cohort.

HapApp's fixed-allele-ID step keeps only columns 1–3 and the sample columns, so the `Variants` and
`MarkerType` annotations do not carry through it. Use the `OUTPUT.variants.csv` sidecar if you need
them later.

## Format References

- [MADC file format](https://breeding-insight.github.io/BIGr_documentation/posts/madc-file-format/) from Breeding Insight
- [MADC data processing](https://breeding-insight.github.io/BIGr_documentation/posts/madc-data-processing/) from Breeding Insight
