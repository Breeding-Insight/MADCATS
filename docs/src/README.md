<img src="images/madcats-logo.png" align="right" width="180" alt="MADCATS logo">

# Welcome to MADCATS!

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![PyPI](https://img.shields.io/pypi/v/madcats.svg)](https://pypi.org/project/madcats/)
[![Tests](https://github.com/Breeding-Insight/MADCATS/actions/workflows/tests.yml/badge.svg)](https://github.com/Breeding-Insight/MADCATS/actions/workflows/tests.yml)

**MADCATS** (Marker-Anchored Discovery and Counting of Alleles from Targeted Sequencing) is a
platform-independent command-line tool that converts targeted-sequencing FASTQ files into MADC
microhaplotype count tables. It counts the alleles a panel was designed to target, discovers
additional microhaplotypes present in the reads, and writes a raw MADC table. Downstream workflows
typically pass this table through HapApp (or HapApp_utils) to assign fixed allele IDs before dosage
calling and VCF conversion with BIGr and related tools.

The name also reflects the tool's origins as a FASTQ-to-MADC workflow, where MADC stands for the
*Missing Allele Discovery Counts* format.

## What can MADCATS do?

| Command | Description |
|---------|-------------|
| [`madcats design`](commands/design.md) | Reconstruct Ref/Alt tags from vendor primer + probe-design files |
| [`madcats infer-design`](commands/infer-design.md) | Infer the panel from the probe design plus reads when no primer file is available |
| [`madcats merge-pairs`](commands/merge-pairs.md) | Merge overlapping paired-end reads into single fragments |
| [`madcats normalize-reads`](commands/normalize-reads.md) | Orient and window non-primer-started reads (e.g., AgriSeq) |
| [`madcats window-scan`](commands/window-scan.md) | Evaluate candidate tag lengths using the project's reads |
| [`madcats generate`](commands/generate.md) | Generate the MADC count table |
| [`madcats validate`](commands/validate.md) | Compare a generated MADC against a reference MADC |
| [`madcats filter-paralogs`](commands/filter-paralogs.md) | Drop or flag MADC rows that a reference genome places at another locus (experimental, requires `mappy`) |
| [`madcats call`](commands/call.md) | Call genotypes from a MADC and write them as VCFs (experimental, requires NumPy) |

## Key Features

- **Open and deterministic.** Every threshold is configurable on the command line, and MADCATS
  writes a QC/provenance JSON file beside every output.
- **Platform-independent.** The same codebase supports and has been validated on DArTag, AgriSeq
  (Ion Torrent), GT-seq, rhAmpSeq, and Flex-Seq capture data.
- **Evidence-based discovery.** MADCATS reports a novel microhaplotype only when the reads meet
  within-project evidence thresholds (see the [evidence model](reference/evidence-model.md)),
  protects canonical and evidence-passing alleles during per-sample denoising, and restricts pooled
  merges to the same target allele so cross-sample merging cannot alter Ref/Alt dosage.
- **Indel-aware.** MADCATS supports designed indel markers and recovers undesigned indels using a
  banded gapped alignment that caps substitutions and gap length.
- **Zero required dependencies.** Core commands use only the Python 3 standard library, with
  parallel sample processing and a reusable per-sample cache. Only the optional genome paralog
  filter requires `mappy`, and only the optional genotype caller requires NumPy.
- **Optional paralog filter (experimental).** For panels where co-amplified paralogs inflate
  heterozygosity, [`filter-paralogs`](commands/filter-paralogs.md) drops or flags haplotypes that
  align better to another locus in a reference genome. Because this command is new and experimental
  in 0.14.0, its options, defaults, and outputs may change in future releases.
- **Optional genotype caller (experimental).** [`call`](commands/call.md) calls diploid and
  polyploid genotypes from a MADC and writes target, all-site, and microhaplotype VCFs. Because
  this command is new and experimental in 0.16.0, its options, defaults, and VCF field names may
  change in future releases.

## A prior MADC is not required

MADC generation uses only the FASTQ files and the assay design, provided as DArTag primer and probe
files, a probe design alone, or a platform-neutral Ref/Alt reference-tag CSV. When a vendor MADC is
available, use it only *after* generation as an external benchmark with
[`madcats validate`](commands/validate.md).

## Quick Example

```bash
# Reconstruct the panel from the vendor design files
madcats design \
  --primers panel_primer_sequence.csv \
  --probe-design panel_probe-design.txt \
  --output reference_tags.csv

# Count alleles in every sample
madcats generate \
  --fastq-dir fastqs/ \
  --reference-tags reference_tags.csv \
  --jobs 8 \
  --output project_MADC.csv
```

## Getting Started

New to MADCATS? Begin with these pages:

1. [Installation](getting-started/installation.md) with pip or a downloaded binary
2. [Quick Start](getting-started/quickstart.md) for your first MADC in two commands
3. [Try the Example](getting-started/example.md) to run a small simulated project and check it
   against the truth
4. [Choosing a Workflow](getting-started/workflows.md) to find which commands your platform and
   inputs need

## Scope

MADCATS is an independent implementation of the MADC format and does not aim to reproduce any
vendor's table exactly. [Validation & Accuracy](reference/validation.md) records how closely it
agrees, and against which comparators.

## Getting Help

- Browse the [FAQ](reference/faq.md)
- Report issues on [GitHub](https://github.com/Breeding-Insight/MADCATS/issues)
- Run `madcats <command> --help` for any command's full option list
