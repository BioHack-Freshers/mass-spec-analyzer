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
  --output cache/progressive_one --spectrum-id 0001 --html
```

Process every spectrum, with one worker by default.

```bash
python progressive_spectral_match.py \
  --experimental cache/stage5_results/experimental_combined_v2/combined_spectra.csv \
  --simplified cache/library_top3.csv --reference data/ms_database/library.mgf \
  --output cache/progressive_all --all
```

Resume using the saved paths, selection and scoring settings.

```bash
python progressive_spectral_match.py --resume --output cache/progressive_all
```

A completed batch can also be resumed with `--html` to generate diagnostics from the existing checkpoints. Choose a directory under `cache/` or `outputs/` for project-local results. Keep any destination outside this project private as well.

## Inputs and reference association

| Input | Required columns or format |
|---|---|
| Experimental CSV or XLSX | `Spectrum ID`, `m/z`, `Relative intensity` |
| Simplified CSV or XLSX | `SMILES`, `mz_1`, `intensity_1`, `mz_2`, `intensity_2`, `mz_3`, `intensity_3` |
| Reference library | MGF with `BEGIN IONS` and `END IONS` blocks, corresponding to the simplified library |

For XLSX, the first worksheet is read. Store spectrum IDs as text or use an integer format with an explicit zero pad, such as `0000`. A numeric cell without a padding format cannot recover previously lost zeroes. Panel IDs such as `0578a` stay distinct. Duplicate m/z rows in one experimental spectrum are rejected to prevent counting the same input peak twice.

Optional experimental columns include `precursor_mz`, `polarity`, `charge`, `adduct`, `collision_energy` and `extraction_quality`. Missing metadata stays unavailable. Use `--metadata-policy reject` to exclude known conflicts, or the default `flag` to retain them in the diagnostics. The leading candidate remains unresolved if it conflicts with available metadata. Collision energies are compared only if their reported units agree.

The SQLite index streams the MGF in binary mode and records identifiers, byte offsets, block lengths, metadata, peak counts and three-peak signatures. The program hashes the MGF before reusing an existing index. `--index cache/shared_reference.sqlite3` lets runs reuse one index. `--fresh-index` creates a temporary index valid only for that invocation. The program reads full blocks on demand and caches a bounded number of recently used spectra per worker.

Simplified rows can include `reference_id`, `byte_offset` or `inchikey`. Explicit identifiers narrow the lookup. The exact SMILES and three-peak signature must still agree. Masses are compared as parsed numeric values and relative abundances are normalised to 100 and rounded to four decimal places, in line with the existing compressor. All compatible MGF blocks for a retained fingerprint are preserved. Missing associations and ambiguous references appear in the diagnostics. To create a new fingerprint CSV with identifiers and offsets from a compatible local index, call `ReferenceIndex.write_simplified(path)` in Python.

## Scoring and safeguards

- **Screening.** The mass index finds eligible experimental peaks. Three-peak alignment maximises the requested weighted score over one-to-one assignments. The stage score is `100 × (0.60C + 0.20M + 0.20IC)`, using fractional reference coverage, average mass alignment across all considered reference peaks, and cosine with unmatched reference positions set to zero in the aligned experimental vector. Each matched mass contributes `max(0, 1 − |error| / tolerance)`. At zero tolerance, an exact match contributes one.
- **Refinement.** The default sequence is 3 peaks → 10 structures, 5 → 5, 10 → 3, 15 → 2, then all peaks. If a reference is shorter, the score uses its actual peak count. Larger stages maximise the intensity dot product over one-to-one assignments and compute score components on that alignment. This avoids combinatorial enumeration. An alternate-reference pass keeps the strongest eligible fingerprint rows per shortlisted structure. Compatible full MGF records are evaluated separately.
- **Full comparison.** The maximum-dot alignment uses sparse connected components of the mass-window graph. The cosine denominator includes every valid peak in both spectra. The final score is `100 × (0.50 × cosine + 0.30 × intensity-weighted reference coverage + 0.20 × mean matched-peak mass alignment)`. Full and screening scores have different definitions.
- **Safeguards.** Up to five extra candidates within one percentage point of a cutoff are retained by default. `--conservative` performs final comparisons on every initial shortlist candidate with associated references, including candidates eliminated in intermediate stages. The structure key uses RDKit canonical isomeric SMILES when available. If RDKit is unavailable or a parse fails, the key uses the original SMILES string.

Example settings.

```text
--tolerance 0.1 --progression 3:20,5:8,10:4,15:3,20:2,30:2,50:2
--screen-weights 0.60 0.20 0.20 --final-weights 0.50 0.30 0.20
--close-margin 1 --extra-candidates 5 --reference-alternatives 3
--minimum-peaks 3 --minimum-score 45 --strong-score 80 --strong-coverage 0.5 --minimum-gap 5
--precursor-tolerance 0.1 --collision-energy-tolerance 10 --workers 1
```

The thresholds shown are configurable starting heuristics for this implementation. A strong candidate needs the configured score, peak count, reference coverage and observed separation from an alternative, with sufficient experimental peaks and a unique leading association. The small-candidate and metadata checks can lead to preliminary, ambiguous or unresolved results. No threshold establishes molecular identity across instruments or datasets.

## Results and performance

- `best_molecular_matches.csv` and `best_molecular_matches.xlsx` contain exactly **Spectrum ID**, **SMILES**, and **Similarity (%)**. They use final full-spectrum scores and leave ambiguous or unresolved assignments blank. Use XLSX to open IDs directly in Excel. When importing CSV, explicitly select text for the ID column.
- `candidate_rankings.csv` records shortlisted candidates, measured stage scores, alignment and metadata metrics, reference alternatives and elimination stages. Unavailable values stay blank.
- `progressive_matching_history.csv` records each stage's retained and eliminated structures, cutoff extras and score gaps. `spectrum_status.csv` compares the two leading distinct candidates and records classification and limitations.
- With `--html`, open `diagnostics/index.html` for the local plots and evidence. Each mirror plot uses a shared m/z axis and shows the matched and unmatched peaks.
- `checkpoint.sqlite3` commits shortlist progress, alternate-reference progress and completed spectra. Screening and the alternate pass stream the simplified file and do not construct a dense library-by-experiment matrix. Progress prints reference rows/s, spectra/s and peak driver RSS where supported. `--workers 2` or higher parallelises refinement only. Each worker adds its own index connection and bounded cache.

The shortlist can still miss a match that was weak on the strongest three peaks. Conservative verification only covers the initial shortlist. An intensity-maximising assignment need not maximise the composite score in later stages. Spectra remain sensitive to m/z calibration, peak extraction quality and experiment conditions. Sparse alignment uses more time and memory when wide tolerances connect many peaks. The driver holds selected experimental spectra and bounded shortlists in memory, and the report may be large for an all-spectra run.

## Synthetic verification

```bash
python progressive_spectral_match.py --synthetic
```

The end-to-end fixture starts with ten invented molecular candidates sharing the same three strongest peaks. It verifies the default 10 → 5 → 3 → 2 shortlist sizes with cutoff extras disabled and checks the 100% winner against exhaustive full-spectrum comparison on the same fixture. The tests also cover mass and intensity controls, one-to-one alignment, MGF provenance, leading zeros, reranking reproducibility and recovery after interruption.
