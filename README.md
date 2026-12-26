# MADCATS <img src="https://raw.githubusercontent.com/Breeding-Insight/MADCATS/main/docs/src/images/madcats-logo.png" align="right" width="250" alt="MADCATS logo" />

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![PyPI](https://img.shields.io/pypi/v/madcats.svg)](https://pypi.org/project/madcats/)
[![Tests](https://github.com/Breeding-Insight/MADCATS/actions/workflows/tests.yml/badge.svg)](https://github.com/Breeding-Insight/MADCATS/actions/workflows/tests.yml)
[![Documentation](https://img.shields.io/badge/docs-readthedocs-blue.svg)](https://madcats.readthedocs.io)

**Marker-Anchored Discovery and Counting of Alleles from Targeted Sequencing.**

`madcats` is a command-line tool that converts targeted-sequencing FASTQ files into
[MADC](https://softwarehub.breedinginsight.org/learn/what-is-a-madc-file.html) microhaplotype count
tables. A MADC (Missing Allele Discovery Counts) table records the read count of every
microhaplotype across all samples. Because a microhaplotype captures the full target window
amplified by a marker, a locus can carry more than two alleles while retaining secondary variants
alongside the target SNP. `madcats` counts the designed alleles in a panel and discovers additional
microhaplotypes directly from the reads.

`madcats` produces a raw MADC table. Downstream workflows typically pass this table through HapApp,
which assigns fixed allele IDs to support cross-project microhaplotype databases. For SNP-based
genotyping pipelines, the HapApp output can then be converted to a VCF and genotyped with
[BIGr and updog](https://softwarehub.breedinginsight.org/learn/madc-to-vcf.html). The experimental
`madcats call` command can also call genotypes directly from a MADC and write VCFs.

MADCATS works with targeted genotyping data from amplicon and capture panels. At minimum, it requires each marker's target variant and flanking
sequence, or a pre-built reference-tag CSV. For primer-anchored assays, the panel design defines the fixed window that MADCATS counts. When reads do
not start at a fixed primer boundary, MADCATS selects one window per marker around the target variant from the reads (madcats window-scan and madcats
normalize-reads). We have tested it on DArTag, AgriSeq (Ion Torrent), GT-seq, rhAmpSeq, and Flex-Seq capture data (see Validation). The core commands
use only the Python 3 standard library. Every analysis threshold is exposed as a command-line
option, and each run writes a QC JSON file recording its parameters and per-sample read accounting.

> **A prior MADC is not required.** Generation uses only the FASTQ files and the assay design,
> provided as DArTag primer and probe files, a probe design alone, or a platform-neutral Ref/Alt
> reference-tag CSV.

## Highlights

- Closely matches vendor output, with r = 0.9997 read-count correlation against the DArT MADC on a
  sweetpotato DArTag panel and 95–99% dosage agreement across five DArTag panels.
- Builds the panel definition from vendor design files (`madcats design`), infers it from the probe
  design and reads when no primer file is available (`madcats infer-design`), or accepts a curated
  Ref/Alt reference-tag CSV directly.
- Reports novel microhaplotypes only when they are reproducible across samples, reach high depth in
  a single sample, or (optionally) pass a whole-tag base-quality threshold.
- Merges sequencing errors back into their parent alleles while protecting canonical and
  evidence-passing alleles and restricting pooled merges to the same target allele.
- Handles both designed indels and novel undesigned indels through gapped alignment.
- Supports non-primer-started reads such as AgriSeq (`madcats normalize-reads`) and paired-end reads
  (`madcats merge-pairs`).
- Includes an optional genome-based paralog filter (`madcats filter-paralogs`, experimental, requires
  `pip install 'madcats[genome]'`) for panels where co-amplified paralogs inflate
  heterozygosity. It works on MADCATS, vendor, and HapApp fixed-allele-ID MADCs.
- Includes an optional genotype caller (`madcats call`, experimental, requires
  `pip install 'madcats[call]'`) that calls diploid and polyploid genotypes from a MADC and writes
  target, all-site, and microhaplotype VCFs.
- Processes samples in parallel and caches per-sample assignment results for fast reruns.

## Installation

Requires Python 3.9 or newer.

```bash
pip install madcats
madcats --help
```

Each [release](https://github.com/Breeding-Insight/MADCATS/releases) also has standalone executables
for Linux and macOS that need no Python. See
[Installation](https://madcats.readthedocs.io/en/latest/getting-started/installation.html) for
those, for `pipx`, for running from a clone, and for the optional dependencies that
`filter-paralogs` and `call` need.

## Quick Start

To try MADCATS on a small simulated project first, see [Try the Example](https://madcats.readthedocs.io/en/latest/getting-started/example.html).

```bash
# 1) Reconstruct each marker's Ref/Alt tags from the DArTag design files
madcats design \
  --primers panel_primer_sequence.csv \
  --probe-design panel_probe-design.txt \
  --output reference_tags.csv

# 2) Generate the MADC count table from one FASTQ per sample
madcats generate \
  --fastq-dir fastqs/ \
  --reference-tags reference_tags.csv \
  --cache-dir work/cache \
  --jobs 8 \
  --output results/project_MADC.csv

# 3) Optional: compare against a vendor-delivered MADC
madcats validate \
  --generated results/project_MADC.csv \
  --expected vendor_MADC.csv \
  --report results/validation.json

```

The tutorials cover the other routes, which are panels
[without a primer file](https://madcats.readthedocs.io/en/latest/tutorials/primer-free.html),
[AgriSeq and other reads that do not start at a primer](https://madcats.readthedocs.io/en/latest/tutorials/agriseq.html)
and [paired-end reads](https://madcats.readthedocs.io/en/latest/tutorials/paired-end.html).

## Documentation

Full documentation is available at [madcats.readthedocs.io](https://madcats.readthedocs.io), including:

- [Getting Started](https://madcats.readthedocs.io/en/latest/getting-started/installation.html) for installation and first steps
- [Tutorials](https://madcats.readthedocs.io/en/latest/tutorials/dartag.html) with step-by-step examples for DArTag, primer-free, AgriSeq, and paired-end data, plus the paralog filter
- [Command Reference](https://madcats.readthedocs.io/en/latest/commands/overview.html) for every subcommand and option
- [Evidence Model](https://madcats.readthedocs.io/en/latest/reference/evidence-model.html) on how MADCATS counts, discovers, and denoises alleles

The [development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md)
documents the design rationale and version-by-version benchmarks behind each default.

## Commands

| Command | Description |
|---------|-------------|
| `madcats design` | Reconstruct Ref/Alt tags from vendor primer + probe-design files |
| `madcats infer-design` | Infer a reference-tag panel from the probe design plus FASTQ evidence |
| `madcats merge-pairs` | Merge overlapping paired-end reads into single fragments |
| `madcats normalize-reads` | Orient and window non-primer-started amplicon reads (e.g., AgriSeq) |
| `madcats window-scan` | Sweep candidate tag lengths and recommend one from the project's reads |
| `madcats generate` | Generate the MADC count table |
| `madcats validate` | Compare a generated MADC against a reference MADC |
| `madcats filter-paralogs` | Drop or flag MADC rows that a reference genome places at another locus (experimental, requires `mappy`) |
| `madcats call` | Call genotypes from a MADC and write them as VCFs (experimental, requires NumPy) |

Run `madcats <command> --help` for full options. `filter-paralogs` is new in 0.14.0 and is marked
experimental, so its options, defaults, and outputs may change in future releases. `call` is new in
0.16.0 and is also marked experimental, so its options, defaults, and VCF field names may change.

## Input and Output

`generate` takes one FASTQ file per sample (plain or gzipped) and a reference-tag CSV panel
definition generated by `design`, `infer-design`, `normalize-reads`, or curated manually. It writes
the MADC count table, a QC JSON file with run parameters and per-sample read accounting, and a
sidecar CSV listing each row's variants. See
[Input Formats](https://madcats.readthedocs.io/en/latest/getting-started/input-formats.html) and
[Output Formats](https://madcats.readthedocs.io/en/latest/reference/output-formats.html). Breeding
Insight's [MADC file format overview](https://softwarehub.breedinginsight.org/learn/what-is-a-madc-file.html)
describes the table's columns.

`call` takes a MADC and writes VCF 4.3 files and a QC JSON file. See
[madcats call](https://madcats.readthedocs.io/en/latest/commands/call.html) for the record types
and the INFO and FORMAT fields.

## Validation

Each platform was evaluated against the best independent comparison available for its dataset.
"Genotype agreement" refers to updog dosage calls generated from the MADCATS table (via HapApp and
BIGr) compared with independent reference genotypes.

| Platform | Accuracy | Validated against |
|----------|----------|-------------------|
| DArTag (sweetpotato, red clover, blackberry, alfalfa, pecan) | count r = 0.9997, dosage agreement 95.4–98.8% | vendor MADC, vendor/updog dosage, families, skim-seq VCF |
| AgriSeq, Ion Torrent (honeybee, oyster) | 94.9% vs Torrent VariantCaller, 98.0% replicate concordance | vendor caller + replicates |
| GT-seq (delta smelt) | 99.49% | independent BWA/bcftools truth VCF |
| Flex-Seq capture (cranberry) | 95.13% genotype agreement | published population VCF + 20 trios |
| rhAmpSeq (8 grape families) | 99.92–99.99% family transmission | Mendelian constraints + same-reads head-to-head |

> Important Note: Most of our testing has been on DArTag across several published and unpublished species panels. We tested each of the other platforms on one or two datasets, so check your first results on those platforms against known genotypes or replicates.

See [Validation & Accuracy](https://madcats.readthedocs.io/en/latest/reference/validation.html) for details.

## Development

```bash
python3 -m unittest discover -s tests -v
```

See [Contributing](https://madcats.readthedocs.io/en/latest/development/contributing.html) for the
docs build and release process.

## Citation

If MADCATS is useful in your work, please cite:

> Sandercock, A.M. (2026). MADCATS: Marker-Anchored Discovery and Counting of Alleles from Targeted
> Sequencing. GitHub repository: https://github.com/Breeding-Insight/MADCATS

*(A formal article/DOI is planned, and this section will be updated when available.)*

**AI assistance.** MADCATS was developed in collaboration with Claude Opus 5.5 and Fable 5.1
(Anthropic), which helped write its code and documentation. The authors directed the work, reviewed
and tested the results, and are ultimately responsible for the application.

## License

GPL-3.0-or-later
