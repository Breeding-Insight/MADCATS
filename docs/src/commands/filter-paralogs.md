# madcats filter-paralogs

Drop or flag MADC haplotypes that a reference genome places at another locus. This command is
optional, marked **experimental** in 0.14.0 (so its options, defaults, and outputs may change), and
requires the `mappy` aligner (`pip install 'madcats[genome]'`).

## Synopsis

```bash
madcats filter-paralogs --madc <FILE> --genome <FASTA> [--genome-index <MMI>] --output <FILE> [OPTIONS]
madcats filter-paralogs --madc <FILE> --genome-index <MMI> --output <FILE> [OPTIONS]
```

## Description

In some targeted genotyping panels, paralogous copies of a target locus co-amplify and contribute
reads to the marker's rows. A paralogous haplotype that matches the target base at the variant
position becomes a RefMatch or AltMatch row. When downstream tools sum read counts across all rows
at the target SNP (as `BIGr::madc2vcf_all` does), those paralogous reads push homozygous samples
toward false heterozygous genotype calls. `filter-paralogs` aligns each haplotype to a reference
genome to identify where it originates:

1. **Locate each marker.** `filter-paralogs` aligns each marker's Ref tag to the reference genome.
   For `CHROM_POS` CloneIDs (zero-padding allowed, e.g., `Chr1_000333995`), it uses that coordinate
   as the marker's expected position on the genome. This coordinate breaks ties among multiple
   equal-best hits, serves as a fallback when the Ref tag does not align, and can override a
   higher-scoring off-target hit (see [CloneID Positions](#cloneid-positions)). If a marker has
   multiple equal-best sites that the CloneID position cannot resolve, it is treated as multi-copy.
2. **Align every distinct haplotype.** Each haplotype receives two alignment scores: its best score
   at the marker's target site and its best score anywhere else in the genome. `filter-paralogs`
   also realigns each haplotype locally at its marker site using shorter seeds so genuine divergent
   alleles with multiple SNPs still receive an accurate on-target score even if the genome-wide
   search misses them.
3. **Assign a genome label:**

   | Label | Meaning | Default action |
   |-------|---------|----------------|
   | `on_target` | The marker's target site scores strictly higher than any off-target site | kept |
   | `paralog` | An off-target site scores strictly higher, or the haplotype aligns only off-target | dropped (`--paralogs`) |
   | `ambiguous` | The target site ties with an off-target site, or the haplotype scores best at a marker whose Ref tag is unresolved multi-copy | dropped (`--ambiguous`) |
   | `unmapped` | Does not align anywhere in the reference genome | kept |
   | `unplaced` | The marker itself could not be placed on the genome | kept |

   On a multi-copy marker, `filter-paralogs` still labels a haplotype `paralog` when a site outside
   the marker's equal-best sites scores higher, and `unmapped` when the haplotype does not align.
   For this reason, `--ambiguous keep` does not keep every row of a multi-copy marker.

4. **Write the filtered MADC.** Canonical Ref and Alt rows are never dropped so downstream dosage
   callers always receive both designed alleles. Any canonical row whose label would otherwise have
   caused it to be dropped is recorded as `protected`. Kept rows are copied verbatim while
   preserving the input file's layout (vendor starred preamble, statistics columns, HapApp's
   `Code_version` column, and original column order).

Use `filter-paralogs` on panels known to co-amplify paralogs, and inspect the fraction of `paralog`
reads in the QC JSON. On the lettuce 3K panel, paralogous rows accounted for 63% of all reads in the
vendor MADC, whereas on paralog-free panels the filter removes very few reads.

`filter-paralogs` accepts raw MADCs from `generate`, vendor DArT MADCs, and HapApp fixed-allele-ID
MADCs (`Code_version`, `AlleleID`, `CloneID`, `AlleleSequence`, followed by sample columns with IDs
such as `|Ref_0001`), so you can run it either before or after HapApp.

Alignment scores follow minimap2's short-read scoring: match +2, mismatch −8, and ambiguous base
−1. A gap of `L` bp costs the smaller of `12 + 2L` and `24 + L`, so a 20 bp deletion costs 44.
`filter-paralogs` recomputes each score directly from the alignment so score ties are exact.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--madc <FILE>` | MADC to filter, plain or gzipped: from `generate`, a vendor DArT MADC (with or without its starred preamble), or a HapApp fixed-allele-ID MADC |
| `--output <FILE>` | Filtered MADC to write (must differ from `--madc`) |

Give `--genome`, `--genome-index`, or both.

## Genome

| Option | Default | Description |
|--------|---------|-------------|
| `--genome <FASTA>` | none | Reference genome FASTA, optionally gzipped |
| `--genome-index <MMI>` | none | minimap2 index. The command loads it when it exists, and otherwise builds it from `--genome` and saves it here for the next run |
| `--clone-positions {use,ignore}` | `use` | `use` reads `CHROM_POS` CloneIDs as positions on the genome given (see [CloneID Positions](#cloneid-positions)). `ignore` them when they refer to another assembly |

Indexing a large genome is slow and needs memory: the 2.4 Gb lettuce genome took 50 s and 10.6 GB,
for a 5.7 GB index. Build the index once and reuse it. The first run with both options writes it:

```bash
madcats filter-paralogs --madc MADC.csv --genome genome.fa --genome-index genome.sr.mmi --output MADC_filtered.csv
```

Later runs need only `--genome-index`. An index from the minimap2 command line works too, if it
is in one part. Build it with the short-read preset and `-I` above the genome size:

```bash
minimap2 -x sr -I 20G -d genome.sr.mmi genome.fa
```

minimap2 splits the index of a genome larger than `-I` (8 Gb by default), and mappy searches only
the first part, so the command refuses a multi-part index. An index the command builds itself is
always one part.

The genome should hold each locus once. If the assembly is haplotype-resolved, or carries every
copy of each chromosome of an autopolyploid, index one set of chromosomes only (see
[Limitations](#limitations)).

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--paralogs {drop,flag}` | `drop` | Drop `paralog` rows, or keep them labeled in the `GenomeLabel` column |
| `--ambiguous {drop,flag,keep}` | `drop` | Drop, flag, or keep `ambiguous` rows. Kept rows still carry their label when `--paralogs flag` enables the `GenomeLabel` column |
| `--qc-output <FILE>` | `OUTPUT.qc.json` | QC JSON path |
| `--jobs <INT>` | up to 4 | Number of alignment threads |

By default, ambiguous rows are dropped. On the lettuce dataset, keeping ambiguous rows increased
false heterozygous calls in inbred lines from 0.87% to 3.4%.

## Flag Mode

When either `--paralogs` or `--ambiguous` is set to `flag`, `filter-paralogs` renames the `PICRef`
column to `GenomeLabel`, writes every row's label there (`on_target`, `paralog`, `ambiguous`,
`unmapped`, or `unplaced`), and keeps flagged rows. Because column positions do not shift,
positional consumers still see the standard 16-column layout (in vendor MADCs, this overwrites the
vendor's `PICRef` statistic). HapApp's fixed-allele-ID format does not contain a `PICRef` column, so
use drop mode and inspect the labels sidecar when filtering HapApp tables.

Flagged files are intended for inspection. Tools that validate exact vendor column headers (such as
HapApp-online's upload checker) reject `GenomeLabel` in place of `PICRef`, so pass drop-mode output
to those tools.

## Outputs

| File | Contents |
|------|----------|
| `OUTPUT` | The filtered MADC |
| `OUTPUT.genome_labels.csv` | One line per haplotype row, dropped rows included. A row with an empty `AlleleID` is not a haplotype row, and the filter leaves it out of both files |
| `OUTPUT.genome_markers.csv` | One line per marker, recording where and how the filter placed it |
| `OUTPUT.qc.json` | Parameters, aligner settings, marker placement, haplotypes and reads per label, outcome and allele category, alignment time, and `count_overflow` (see below) |

The filter sums read totals as stored. If the input has negative counts, the command warns and
`count_overflow` records how many cells and markers carry them. A negative count with a maximum of
127 points to signed 8-bit overflow. See the
[FAQ](../reference/faq.md#my-madc-has-negative-read-counts).

When the input carries a MADCATS provenance cell (`generate --dart-preamble`), the filter appends
its settings to it.

### Labels sidecar

| Column | Contents |
|--------|----------|
| `CloneID`, `AlleleID`, `AlleleSequence` | Row identity |
| `Label` | `on_target`, `paralog`, `ambiguous`, `unmapped` or `unplaced` |
| `Action` | `kept`, `flagged`, `dropped`, or `protected` (a canonical row kept despite its label) |
| `TargetScore` | Best alignment score at the marker's site (`.` if none) |
| `TargetFrom` | `genome` (the genome-wide search's hit at the site), `site` (the realignment at the marker's site, when it scored higher or the genome-wide search found nothing there) or `.` |
| `OffTargetScore` | Best alignment score anywhere else (`.` if none) |
| `OffTargetSites` | Distinct sites elsewhere at that score, among the 8 sites kept for a haplotype |
| `OffTargetHit` | The best site elsewhere, 1-based, such as `Chr4:61708465-61708545(+)` |

A perfect 81 bp match scores 162, and each mismatch lowers the score by 10. When a haplotype
aligns over its full length without gaps or ambiguous bases, `TargetScore` and `OffTargetScore`
show how many mismatches separate it from each copy. Gaps, ambiguous bases, and partial alignments
change the score by different amounts, so this conversion does not apply to them.

### Markers sidecar

| Column | Contents |
|--------|----------|
| `CloneID` | Marker |
| `Placement` | `ref_tag`, `ref_tag+clone_id` (multi-copy Ref tag resolved by the CloneID position), `ref_tag_multicopy` (unresolved), `clone_id_site` (the Ref tag's alignment at the CloneID position, though it aligns better elsewhere), `clone_id` (Ref tag did not align) or `unplaced` |
| `RefTagSites` | Equal-best genome sites of the Ref tag (0 when it did not align). The genome-wide search returns at most 51 hits, so this counts the sites found, not necessarily every copy |
| `CloneIDCheck` | `agree`, `disagree`, `no_position` (CloneID is not `CHROM_POS`), `contig_absent`, `fallback` or `ignored` (`--clone-positions ignore`) |
| `Sites` | The marker's site(s), 1-based, `;`-separated |

## CloneID Positions

With `--clone-positions use` (default), `filter-paralogs` interprets `CHROM_POS` CloneIDs as the
marker's expected coordinates on the provided design assembly. If the Ref tag fails to align, a
window around that coordinate becomes the marker's target site (`clone_id`). If none of the Ref
tag's equal-best genome hits matches the CloneID coordinate (`CloneIDCheck` `disagree`), the command
realigns the Ref tag locally within that window. If it aligns there, that local alignment becomes
the marker's target site (`clone_id_site`) even if an off-target paralog scored higher genome-wide
(for example, when the assembly carries the Alt allele at the target while a paralog carries the Ref
allele). If the Ref tag still fails to align in that window, the marker is marked `unplaced` and all
of its rows are kept.

If more than 10% of markers disagree with their CloneID positions, `filter-paralogs` prints a
warning because either the wrong genome was provided or the CloneIDs correspond to a different
assembly. In that case, rerun with `--clone-positions ignore`.

## Using Another Assembly

Because `filter-paralogs` locates markers by aligning their Ref tags, you can run it against any
reference genome containing the panel's target loci, not only the design assembly. Comparing labels
across two assemblies (such as different cultivars) highlights haplotypes supported differently by
each genome. A haplotype labeled `on_target` against one genome and `paralog` against another aligns
better to an off-target locus in the second genome. Because that difference may reflect either an
extra paralog copy or sequence divergence in a shared copy, confirm structural differences directly
in the assemblies.

Because CloneID coordinates belong to the design assembly, pass `--clone-positions ignore` when
aligning to a different assembly. Otherwise, matching chromosome names will cause `filter-paralogs`
to look up old coordinates on the new genome and misplace markers. Under `ignore`, a marker whose
Ref tag fails to align is labeled `unplaced` (keeping all rows), and a Ref tag with multiple
equal-best hits stays multi-copy (labeling the rows that score best at those hits `ambiguous`).
Keep the default `use` on the design assembly, where CloneID coordinates resolved 11 of 2,987
markers on the lettuce vendor MADC.

Each genome needs its own index:

```bash
madcats filter-paralogs --madc MADC.csv --genome-index v8.sr.mmi --output MADC_v8.csv
madcats filter-paralogs --madc MADC.csv --genome other.fa --genome-index other.sr.mmi \
  --clone-positions ignore --output MADC_other.csv
```

To compare the two runs, join their labels sidecars on `CloneID` and `AlleleSequence`:

```python
import pandas as pd

key = ["CloneID", "AlleleSequence"]
design = pd.read_csv("MADC_v8.csv.genome_labels.csv")
other = pd.read_csv("MADC_other.csv.genome_labels.csv")
both = design.merge(other, on=key, suffixes=("_v8", "_other"))
print(pd.crosstab(both.Label_v8, both.Label_other))
```

## Example

```bash
madcats filter-paralogs \
  --madc DLet22-7611_MADC.csv \
  --genome-index ref/Lsativa_467_v8_Chr.sr.mmi \
  --output DLet22-7611_MADC_filtered.csv \
  --jobs 8
```

On the lettuce 3K DArT MADC (732,534 rows, 376 samples) this took 2 min 15 s and 9.4 GB of memory.
It kept 113,667 rows, with 35.7% of the reads. See the
[paralog filter tutorial](../tutorials/paralog-filter.md) for the whole workflow.

## Limitations

- The reference genome must contain the panel's target loci, so use the design assembly or a closely
  related genome. `filter-paralogs` cannot evaluate markers whose genomic region is missing or
  collapsed in the assembly.
- Paralogous copies present in your germplasm but absent from the reference assembly cannot be
  detected and will look like diverged on-target alleles. Running against a second assembly that
  contains the copy can reveal them (see [Using Another Assembly](#using-another-assembly)).
- minimap2 detects fewer highly diverged copies than bwa-mem, so `filter-paralogs` retains a small
  fraction of distant rows that bwa-mem would drop (accounting for 1.0% of kept reads on the lettuce
  vendor MADC).
- Alignment uses only the MADC tag sequence (81 bp by default) rather than the full sequencing read.
- A true allele that is equidistant from the target locus and a paralogous copy is labeled
  `ambiguous`.
- Index only a single chromosome set (haploid representation). Providing a haplotype-resolved
  assembly or all chromosome copies of an autopolyploid causes genuine alleles on alternate
  haplotypes to be labeled `paralog` and shared alleles to be labeled `ambiguous`, even when CloneID
  positions are used. On alfalfa, adding a second chromosome set increased dropped RefMatch and
  AltMatch rows from 296 to 1,969 out of 2,753.
- When aligning to a different cultivar's genome with `--clone-positions ignore`, some Ref tags may
  match a paralogous copy better than their true locus or fail to place, leaving those markers
  misplaced or `unplaced` (with all rows retained).

## Validation

[Validation & Accuracy](../reference/validation.md#genome-paralog-filter-filter-paralogs) compares
`filter-paralogs` against bwa-mem and blastn on lettuce, alfalfa, and delta smelt datasets, as well
as planted paralog copies and genetic segregation in biparental families. Full benchmarks are
recorded in the
[development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md).
Results are deterministic and do not depend on `--jobs`.

## See Also

- [Paralog filter tutorial](../tutorials/paralog-filter.md)
- [madcats generate](generate.md)
- [Output Formats](../reference/output-formats.md)
