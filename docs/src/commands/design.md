# madcats design

Reconstruct each marker's canonical Ref and Alt tags from vendor design files.

## Synopsis

```bash
madcats design --primers <FILE> --probe-design <FILE> --output <FILE> [OPTIONS]
```

## Description

`design` converts a vendor primer-sequence CSV and bracket-notation probe-design file into a
platform-neutral reference-tag CSV. Because it uses no sequencing data and runs deterministically,
it serves as the ground-truth reference when checking other panel construction routes.

For each marker, `design`:

1. Locates the left primer inside the probe-design target sequence on either strand.
2. Retains only primer-started tag windows that span the bracketed variant (ignoring primer matches
   in duplicated flanking regions that do not reach the variant).
3. Builds the Ref and Alt tags from the verbatim primer sequence followed by the genomic
   continuation, preserving any degenerate (IUPAC) primer bases exactly as reported by the vendor.
4. Checks that the primer table and the probe design agree. If any marker fails, `design` reports
   all of them and writes no table (see [Errors](#errors)).

The same logic handles SNPs, insertions, deletions, and homopolymer-shifted indels, defining the
variant position as the first base where the full Ref and Alt expansions differ.

> **When to use.** Run `design` whenever you have both design files. `design` writes the
> reference-tag CSV that `generate` reads with `--reference-tags`. You can review the reference-tag
> CSV and reuse it without the vendor files.

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--primers <FILE>` | Primer-sequence CSV |
| `--probe-design <FILE>` | Probe/marker design TSV or CSV |
| `--output <FILE>` | Reference-tag CSV to write |

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--tag-length <INT>` | 81 | Tag length to reconstruct (e.g. 54, 81, 109). A `TagLength` column in the probe design gives a marker its own length |

## Examples

### Standard 81-bp DArTag panel

```bash
madcats design \
  --primers SweetPotato_DArTag_primer_sequence.csv \
  --probe-design Sweetpotato_3K_SNPs_DArTag-probe-design.txt \
  --output sweetpotato_reference_tags.csv
```

### 109-bp panel

```bash
madcats design \
  --primers primers.csv \
  --probe-design probes.txt \
  --tag-length 109 \
  --output reference_tags_109.csv
```

## Output Format

A reference-tag CSV with one row per marker. See
[Input Formats](../getting-started/input-formats.md#reference-tags-csv). The command prints the
number of definitions it wrote to stderr.

## Errors

`design` checks every marker before it stops. If any marker cannot be built, it writes no table. It
prints the number of failed markers for each reason and lists every one in
`OUTPUT.failed_markers.tsv`, with the columns `marker`, `reason` and `explanation`:

```text
error: Could not build 4 of 3,000 markers.
  2  left primer differs from TargetSequence by 1 base
  1  variant not at the stated position
  1  VariantRef equals VariantAlt
First markers: marker_0041, marker_0312, marker_1207, marker_2250
Listed in reference_tags.csv.failed_markers.tsv
```

With one failed marker, `design` prints that marker's explanation.

A marker fails when:
- its left primer is not in the probe-design `TargetSequence` on either strand. The reason gives the
  number of bases by which the closest copy differs (1, 2, 3, or more than 3)
- the variant is not at `VariantPositionInTagSequence` in the tag that starts at the left primer.
  The explanation gives the position where the tag holds it, or each position when the left primer
  occurs more than once
- the variant lies inside the left primer (Alt reads could never carry the primer)
- both alleles are identical
- a SNP's constructed Alt tag is not among the bracket expansions (the primer table and probe design
  disagree)
- an indel is described differently in the two files, or one file gives a SNP and the other an indel
- the marker is not in the probe design

A problem with a whole file, such as a missing column or a duplicate `MarkerName`, stops the run at
once.

## Accuracy

| Panel | Design tags vs vendor canonical rows |
|-------|--------------------------------------|
| Blackberry (3,015 markers, 10 indels) | 2,881 identical, and all 134 others differ only by vendor IUPAC codes |
| Pecan 3K | 3,084 of 3,100 identical, and 16 differ only by vendor IUPAC codes |
| Sweetpotato | All 6,238 81-bp prefixes of the public PanelHub 109-bp design sequences agree |

## See Also

- [madcats infer-design](infer-design.md) for the same panel without the primer file
- [madcats generate](generate.md) to use the panel
