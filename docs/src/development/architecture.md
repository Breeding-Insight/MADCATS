# Architecture

`madcats.py` holds the read-processing pipeline and uses only the Python standard library.
`madcats_paralogs.py` holds `filter-paralogs`, which needs the optional `mappy` aligner.
It imports that dependency when the command runs (`pip install 'madcats[genome]'`).
`madcats_call.py` holds `call`, which needs NumPy (`pip install 'madcats[call]'`).
There is nothing to compile, and the same files run as a script
(`python3 madcats.py`), as the installed `madcats` command, or frozen into a standalone binary.

## Repository Layout

| Path | Contents |
|------|----------|
| `madcats.py` | Read processing, count-table generation and the main command line |
| `madcats_paralogs.py` | `filter-paralogs`, with genome alignment, marker placement, labels and the table filter |
| `madcats_call.py` | `call`, with the genotype model, the values learned from the table and the VCF writer |
| `tests/` | Unit and end-to-end tests (`unittest`) |
| `scripts/` | Diagnostic and conversion scripts (e.g. `madc_to_reference_tags.py`, `validate_inferred_design.py`) |
| `docs/` | This documentation (mdBook), plus `DEVELOPMENT.md`, the long-form development record |
| `examples/madcats-demo/` | Simulated example project and the script that generates it |
| `assets/` | Full-size logo (2028 × 2028 PNG). The docs use a 600 px copy in `docs/src/images/` |
| `packaging/` | PyInstaller entry point for the standalone binaries |
| `pyproject.toml` | Package metadata for PyPI |
| `.github/workflows/` | Tests on every push, and PyPI and binary releases on version tags |

## Reading Map of `madcats.py`

The module follows the order a read travels. Each section opens with a banner comment:

| Section | Contents |
|---------|----------|
| 0. Constants, errors and data types | `Locus`, `Sample`, `SampleResult`, MADC column definitions |
| 1. Sequence and file utilities | IUPAC matching, mismatch counts, CSV/FASTQ helpers |
| 2. Alignment engine | Myers bit-vector prescreen, banded DP, `accepted_gapped_reading` / `row_decision` |
| 3. Panel definition | Design-file reconstruction (`build_panel`), reference-tag tables, primer-free inference |
| 4. Platform intake | Pair merging, window location and freezing, tiling and routing, window-scan |
| 5. Per-sample read assignment | `PrimerIndex`, `select_markers`, `process_sample` and its cache |
| 6. Evidence, denoising and partial-read salvage | `EvidenceRule`, `collect_evidence`, `finalize_counts`, `apply_partial_reads` |
| 7. Classification, annotation, and primer removal | `classify_sequence`, `variant_events`, `marker_type_label`, `amplicon_geometry`, `right_primer_cut`, `trim_locus_rows` |
| 8. MADC input/output and QC | `read_madc`, `write_madc`, `validate_madc` |
| 9. Commands and command line | One `run_*` per subcommand, `build_parser`, `main` |

`madcats_paralogs.py` follows the same order on a smaller scale: scoring and alignment
(`GenomeAligner`, `WindowIndex`), marker placement and labels (`place_marker`, `score_at_sites`,
`genome_label`), the two-pass table filter (`filter_paralogs`), then its command line. It imports
the MADC helpers it shares with `validate` from `madcats`, so `build_parser` imports it while
building the parser rather than at the top of `madcats.py`.

## The `generate` Pipeline

```
FASTQs ──► 5. assign reads ──► (per-sample cache)
              │  anchor prefix → identity check → gapped alignment
              ▼
           6. partial reads
              ▼
           6. evidence (reproducibility / depth / quality routes)
              ▼
           6. denoise (per-sample skew, then pooled same-allele merge)
              ▼
           7. classify + annotate each row
              ▼
           8. write MADC + QC JSON + variants sidecar
```

Rows hold the exact sequences observed in reads, with no consensus correction, so you can check
the output against the raw FASTQs.

Decisions that several stages need live in one place. The same `EvidenceRule` decides
discovery, which sequences denoising protects, and partial-read crediting. Classification,
annotation and primer removal read the same `row_decision`, so those stages always agree.

## Parallelism and Caching

- Per-sample read assignment, pair merging, normalization, and design inference run in parallel
  across a `ProcessPoolExecutor` sized by `--jobs`.
- Since 0.12.1, `generate`'s finalization stage also runs in parallel across workers (per sample
  for per-sample denoising and per locus for the pooled pass), producing results identical to
  sequential execution.
- The per-sample cache (`--cache-dir`) is keyed by the panel definition and all read-assignment
  parameters, so downstream evidence or denoising changes do not invalidate it. Each cache records
  the SHA-256 of its FASTQ, and `process_sample` reuses it only for a file with the same hash. Bump
  `CACHE_FORMAT_VERSION` whenever the serialized cache layout or raw-read processing logic changes.
  The gzip level (`--cache-gzip-level`) is not part of the key, because a cache holds the same
  content at every level.
  Each cache entry also stores downstream read-continuation summaries (`keeps_continuation`) used to
  settle unresolved ends during classification.

## Vocabulary

| Term | Meaning |
|------|---------|
| *tag* | The fixed-length sequence a read is measured as |
| *window* | The position of that sequence on a longer read (intake code) |
| *marker* / *locus* | The same panel entry (`Locus` is the record) |
| *canonical* | The design's Ref and Alt tags |
| *category* | Ref, Alt, RefMatch, AltMatch or Other, read at the target base |
| *anchor* | The prefix a read is assigned by, either the left primer or a pseudo-primer |
