# Progressive mass spectrum matching

This standalone Python program takes numerical experimental spectra, a three-peak reference table and the corresponding full MGF library. It screens and refines candidates locally. The reports describe experimental match evidence and use heuristic confidence categories.

## Install and start

Use Python 3.11 or newer. Install the workbook dependency in your preferred Python environment.

```bash
python -m pip install openpyxl
```

The `biohack` Conda environment can also run the program if it has `openpyxl`. RDKit is optional. The program uses it automatically when available to group equivalent isomeric SMILES. Use `--canonicalize` to require it or `--no-canonicalize` to use exact SMILES.

Start the interactive menu from the project root.

```bash
python progressive_spectral_match.py
```

Choose options 1–4 to set the three inputs and destination, then use option 6 to test one spectrum. Paths can be pasted with spaces, with or without shell quoting. With CLI inputs and neither `--spectrum-id` nor `--all`, the program selects the first sorted spectrum ID. Use a new output directory for each independent comparison.

Process one selected spectrum.

```bash
python progressive_spectral_match.py \
  --experimental cache/stage5_results/experimental_combined_v2/combined_spectra.csv \
  --simplified cache/library_top3.csv --reference data/ms_database/library.mgf \
  --output cache/progressive_accuracy_one --spectrum-id 0001 --html
```

Process every spectrum, with one worker by default.

```bash
python progressive_spectral_match.py \
  --experimental cache/stage5_results/experimental_combined_v2/combined_spectra.csv \
  --simplified cache/library_top3.csv --reference data/ms_database/library.mgf \
  --output cache/progressive_accuracy_all --all
```

Resume using the saved paths, selection and scoring settings.

```bash
python progressive_spectral_match.py --resume --output cache/progressive_accuracy_all
```

Runs created with the earlier scoring version stay readable in their original directories. The new matcher rejects their scoring checkpoints and also rejects resuming a current run with different mathematical settings. To reuse a compatible MGF index, pass its path with `--index` while choosing a new output directory.

A completed batch can also be resumed with `--html` to generate diagnostics from the existing checkpoints. Choose a directory under `cache/` or `outputs/` for project-local results. Keep any destination outside this project private as well.

## Inputs and reference association

| Input | Required columns or format |
|---|---|
| Experimental CSV or XLSX | `Spectrum ID`, `m/z`, `Relative intensity` |
| Simplified CSV or XLSX | `SMILES`, `mz_1`, `intensity_1`, `mz_2`, `intensity_2`, `mz_3`, `intensity_3` |
| Reference library | MGF with `BEGIN IONS` and `END IONS` blocks, corresponding to the simplified library |

For XLSX, the first worksheet is read. Store spectrum IDs as text or use an integer format with an explicit zero pad, such as `0000`. A numeric cell without a padding format cannot recover previously lost zeroes. Panel IDs such as `0578a` stay distinct. Duplicate m/z rows in one experimental spectrum are rejected to prevent counting the same input peak twice.

Optional experimental columns include `precursor_mz`, `polarity`, `charge`, `adduct`, `collision_energy` and `extraction_quality`. Missing metadata stays unavailable. The default `--metadata-policy reject` excludes known precursor m/z, polarity, charge and adduct conflicts after reference association. Use `flag` to keep conflicting records for review. A leading candidate with a known conflict stays unresolved. Collision-energy differences are logged separately when reported units agree.

The SQLite index streams the MGF in binary mode and records identifiers, byte offsets, block lengths, metadata, peak counts and three-peak signatures. The program hashes the MGF before reusing an existing index. `--index cache/shared_reference.sqlite3` lets runs reuse one index. `--fresh-index` creates a temporary index valid only for that invocation. The program reads full blocks on demand and caches a bounded number of recently used spectra per worker.

Simplified rows can include `reference_id`, `byte_offset` or `inchikey`. Explicit identifiers narrow the lookup. The exact SMILES and three-peak signature must still agree. Masses are compared as parsed numeric values and relative abundances are normalised to 100 and rounded to four decimal places, in line with the existing compressor. All compatible MGF blocks for a retained fingerprint are preserved. Missing associations and ambiguous references appear in the diagnostics. To create a new fingerprint CSV with identifiers and offsets from a compatible local index, call `ReferenceIndex.write_simplified(path)` in Python.

## Scoring and safeguards

Set `--alpha` to 0, 0.25, 0.5, 0.75 or 1. The default is 0.5. Both spectra use `intensity ** alpha`. At alpha 0, each positive intensity becomes 1 and zero intensity stays zero. The alignment maximises the one-to-one transformed intensity dot product. Full-spectrum cosine includes every peak in each norm. Intermediate stages use the indicated reference peaks and the whole experimental spectrum for the modern models.

The combined score is `100 × (0.30I + 0.25CE + 0.25CR + 0.15M + 0.05W)`. `I` is transformed cosine, `CE` and `CR` divide the matched count by the experimental and reference peak counts, and `W` averages the fraction of transformed intensity explained on each side. `M` averages `max(0, 1 − |error| / tolerance)` over matched pairs. With zero tolerance, an exact match contributes 1. With zero matches, all components are zero.

The default model, `combined_penalty`, ranks by the combined score multiplied by `min(1, matched_peaks / 5)`. A single matched fragment can therefore score at most 20% with the default penalty. Both scores are exported. Use `--model combined` to rank without the penalty, `--penalty-peaks 0` to disable the multiplier, or adjust the denominator. The percentage scores measure spectral evidence and have no probabilistic interpretation.

A spectrum with at most three positive peaks is sparse by default. The default sparse policy requires at least two matches, all its positive peaks matched, and an unadjusted score of at least 60. A sparse result can qualify as preliminary but cannot qualify as strong. These are configurable heuristics. The dense-spectrum strong category requires coverage on both sides, sufficient matched peaks and a score margin from the next candidate.

The default beam goes from 3 peaks → 200 structures, to 5 → 100, 10 → 50, and 15 → 20 before full scoring. Up to five extras within one percentage point of each cutoff may survive. The alternate-reference pass keeps eligible fingerprints per shortlisted structure. MGF records with compatible signatures are evaluated separately. `--conservative` scores the entire initial shortlist with full spectra, including candidates dropped during refinement. RDKit is used for canonical isomeric SMILES when available.

Use `--tolerance 0.1` for an absolute m/z window, or `--ppm 20` for a window of `reference_mz × 20 / 1,000,000`. The ppm option replaces the absolute window. Signed errors are experimental minus reference. Mean and median signed errors report mass bias among matches without automatically shifting the input or widening the tolerance.

Example settings.

```text
--model combined_penalty --alpha 0.5 --combined-weights 0.30 0.25 0.25 0.15 0.05
--progression 3:200,5:100,10:50,15:20 --close-margin 1 --extra-candidates 5
--penalty-peaks 5 --sparse-peaks 3 --sparse-minimum-peaks 2 --sparse-minimum-score 60
--minimum-peaks 3 --minimum-score 45 --strong-score 80 --strong-coverage 0.5 --minimum-gap 5
```

## Results and performance

- `best_molecular_matches.csv` and `best_molecular_matches.xlsx` contain exactly **Spectrum ID**, **SMILES**, and **Similarity (%)**. They use final full-spectrum scores and leave ambiguous or unresolved assignments blank. Use XLSX to open IDs directly in Excel. When importing CSV, explicitly select text for the ID column.
- `top_ranked_predictions.csv` contains the rank-one candidate for each spectrum, when available, including unresolved and ambiguous candidates. It lists the unadjusted and evidence-adjusted scores, matched peaks and decision reason.
- `candidate_rankings.csv` records shortlisted candidates, stage and final score components, metadata, reference alternatives and elimination stages. `peak_match_errors.csv` lists the signed and absolute mass errors for each matched fragment of each final candidate. Unavailable values stay blank.
- `progressive_matching_history.csv` records each stage's retained and eliminated structures, cutoff extras and score gaps. `spectrum_status.csv` compares the two leading distinct candidates and records classification and limitations.
- With `--html`, open `diagnostics/index.html` for the local plots and evidence. Each mirror plot uses a shared m/z axis and shows the matched and unmatched peaks.
- `checkpoint.sqlite3` commits shortlist progress, alternate-reference progress and completed spectra. Screening and the alternate pass stream the simplified file and do not construct a dense library-by-experiment matrix. Progress prints reference rows/s, spectra/s and peak driver RSS where supported. `--workers 2` or higher parallelises refinement only. Each worker adds its own index connection and bounded cache.

## Ground-truth simulation benchmark

Run the benchmark explicitly with the local MGF library. The default grid evaluates six models, two absolute tolerances and two shortlist paths in the tuning split. The default synthetic-from-reference profiles include exact clean controls, a mixture of missing, weak, mismeasured and extra peaks, and sparse detection. The benchmark is a separate computation and can take considerable time on a large reference library.

```bash
python benchmark_spectral_match.py \
  --reference data/ms_database/library.mgf \
  --output cache/accuracy_benchmark
```

The model choices are `cosine` (raw intensity), `legacy_weighted` (previous screening and final scores), `sqrt_cosine`, `bidirectional_coverage`, `combined`, and `combined_penalty`. Compare additional settings with `--alphas 0,0.25,0.5,0.75,1`, `--tolerances 0.05,0.1,0.25`, `--ppm 10,20` or `--shortlists '200:100:50:20;100:50:25:10'`. For a smaller run, reduce `--tuning-molecules`, `--evaluation-molecules`, and `--cross-molecules`. Use the same seed to reproduce the generated queries for identical inputs and settings.

The query identities in tuning and evaluation are disjoint. Each searches the same local library with query-specific exclusions. The benchmark reports exact-reference recovery separately from different-reference recovery, where it holds out the source record and same-structure peak duplicates. The absent control excludes every record of the true molecule from that query's search. By default the benchmark does not copy the source's metadata into the query. Use `--with-metadata` to evaluate a known-metadata scenario.

The tuning winner is selected by top-1 accuracy, with fewer absent-control false accepts as the first tie-break. `--max-absent-false-accept 0.1` can be used as an explicit tuning gate if appropriate to the project. That threshold is optional and for tuning only. The selected configuration is evaluated on held-out queries. Reports include top-1/5/10/50 recall, stage survival, incorrect accepted predictions, absent-control false accepts, runtime and peak RSS. Top-k recall includes all present-spectrum queries in its denominator and ranks only references that were scored in full. Conservative verification is enabled by default for benchmark runs. Use `--progressive-only` to measure the normal pruning path. With only 20 finalists, for example, top-50 recall cannot tell ranks beyond those finalists.

Find the settings and metrics in `benchmark_summary.json`, the model comparison in `tuning_metrics.csv`, and the evaluation details in `held_out_metrics.csv` and `held_out_predictions.csv`. The measurements describe simulated extraction errors, and results depend on the library and chosen noise conditions. Apply the selected settings directly to a new matching run with `--benchmark-summary cache/accuracy_benchmark/benchmark_summary.json` and the same MGF. A manual scoring override changes the configuration from the one measured by the benchmark.

The shortlist can still miss a match that was weak on the strongest three peaks. Conservative verification only covers the initial shortlist. An intensity-maximising assignment need not maximise the composite score in later stages. Spectra remain sensitive to m/z calibration, peak extraction quality and experiment conditions. Sparse alignment uses more time and memory when wide tolerances connect many peaks. The driver holds selected experimental spectra and bounded shortlists in memory, and the report may be large for an all-spectra run.

## Synthetic verification

```bash
python progressive_spectral_match.py --synthetic
```

The end-to-end fixture starts with ten invented molecular candidates sharing the same three strongest peaks. It verifies a reduced 10 → 5 → 3 → 2 test configuration with cutoff extras disabled and checks the 100% winner against exhaustive full-spectrum comparison on the same fixture. The tests also cover mass and intensity controls, one-to-one alignment, MGF provenance, leading zeros, reranking reproducibility and recovery after interruption.
