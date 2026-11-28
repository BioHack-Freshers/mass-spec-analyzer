# Needles in a Haystack

**Discovering new antibiotics from nature.** Imperial BioHack × Anthropic, Novogaia track.

This repository is your starting point and your submission. Build in it and hand it back.

## The challenge

You're a researcher discovering new antibiotics from nature.

You've run an assay of a natural extract against five known proteins, and you can conclude it contains bioactive compounds that bind to them.

You send the extract off to a collaborator to get the mass spectra. However, your collaborator sends them back to you as a pile of images, and is no longer answering their emails.

**Your task:** work out which compound each spectrum corresponds to, and then which spectrum contains the molecule that binds to each protein.

Some of these compounds have spectra in the reference library. Others only match to molecules we have no spectra for.

## What you are given

| Folder | What is in it |
| --- | --- |
| `data/spectra_images/` | About 1,500 images of MS/MS spectra. Pictures, not data. Some hold several stacked panels. |
| `data/ms_database/` | A reference library of spectra with their structures. |
| `data/proteins/` | Five protein receptors, `target_1.pdb` to `target_5.pdb`, with `pockets.csv` giving the binding site of each. |
| `data/candidates/` | 1,500 candidate structures with no spectra attached. |

**Please do not upload the data provided to a public repository**, such as GitHub. We will provide the code to regenerate it from the source after the hack for you to ship with your repos. `.gitignore` already excludes `data/`; please leave those lines alone.

## What you have to find

Five molecules are hidden in the image pile. Each one binds one of the five proteins.

**Answer with spectrum IDs.**

**The spectrum ID is the image's file name**: `0578.png` is spectrum `0578`, and so is `0578.jpg`. Where an image holds several stacked panels, each panel is a separate spectrum — `0578a`, `0578b`, `0578c`, counting from the top panel down, with the letters printed on the image.

## Information

**1. No internet lookups at run time.** Running on remote compute is fine e.g. Modal, etc... Asking the internet a question is not: no database queries, no web search, no handing an image to a general-purpose model or agent.

After submission we will run your pipeline on a few spectra ourselves to check it works.

**2. You should build your own way of getting peaks out of an image.** 

**3. Where this data comes from**

The spectra are drawn from a public spectral library, credited in `LICENCE.md`. So, **you now know where the answers live. We know you know. Please do not go and fetch them.**

**4. Looking up a protein's known binders is not an answer.** You could read the five PDB files, work out what each protein is, and look up a molecule already known to bind it. We ask for the **spectrum ID** of the picture it came from, so you still have to find it in the pile.

**5. No pre-packaged spectrum-to-structure agents.** Named examples: the Google Antigravity mass spectrometry skills, and the Coley group's `msms-structure-elucidation.skills`. The underlying tools those wrap are fair game.

## Running and submitting

This is a `uv` project. Use `uv`.

```bash
uv sync                    # create the environment
uv add <package>           # add a dependency; this updates pyproject.toml
uv run python -m biohack   # run your code
```

Put your code under `src/biohack/`. Put your answers in `submission_files/`. A filled-in example is in `submission_files/example_submission_files/`.

| File | Format |
| --- | --- |
| `spectra.mgf` | the spectra and metadata you extracted, one block per spectrum, `TITLE=` the spectrum ID |
| `structures.csv` | `spectrum_id, smiles, inchikey14` — either column may be blank |
| `targets.csv` | `target_id, spectrum_id, rank` — which spectrum holds the binder of each protein, up to three guesses per protein (rank your guesses)|
| `poses/target_<n>.sdf` | the docked binder, in the frame of `data/proteins/target_<n>.pdb`. Optional. |
| `proposal.md` | optional notes for yourself; nothing is scored from it |

**On `spectra.mgf`.** Give us spectra, not just peak lists — MGF is the format the rest of the field uses, and it is what you would feed to any downstream tool anyway. Alongside the peaks, record whatever metadata you managed to read off the picture: precursor mass, charge, polarity, adduct, collision energy, instrument etc...

**The metadata is scored**, as part of the 35% for reading the images. Most of that 35% is the peaks and a small part of it is the header. **Only fields that were actually printed on your picture count - Leave a field out if it is not on the picture.**

Make sure to add to this README, under the line below, the commands that reproduce your `submission_files/` from a clean checkout. Keep it short. We will run them on a few spectra to check your pipeline works.

Hand back the whole repository (minus /data) as a zip, including `pyproject.toml` and `uv.lock` so the environment can be rebuilt exactly, **and a two-minute video**. Both are due at **12:00 on Sunday 29 November**.

**What goes in the video:** how you tackled each part — images, molecules, binders — and what you would do if no spectral or molecular database existed (i.e. how you would work out the structure of a never-before-seen molecule from its spectrum). 

## How you are scored

Three quarters of the marks are automatic, from the files in `submission_files/`:

| What | Weight |
| --- | --- |
| Peaks and metadata read off the images | 35% |
| Molecules identified | 25% |
| Binders matched to proteins | 10% |
| Docked pose | 5% |

The remaining 25% is judged by hand from the repository and the video, in four equal parts: approach, presentation, code quality, reproducibility.

**The top three teams then pitch, live, for three minutes.** Teach us your approach, show it working, say where you would take it next, and answer how you would handle a molecule with no library spectrum, no database entry, never seen before — how would you find it? 

**Prizes:** £1,000 grand prize, £500 runner-up. Everyone who takes this track gets strong preference for Novogaia internships next year.

---

## How to reproduce our submission

```bash
uv sync
uv run python -m biohack all          # extract -> identify -> bind
```

Or one stage at a time, which is also how to run it on a handful of spectra:

```bash
uv run python -m biohack extract  data/spectra_images -o submission_files/spectra.mgf
uv run python -m biohack identify                     # -> submission_files/structures.csv
uv run python -m biohack bind                         # -> submission_files/targets.csv, poses/
uv run python -m biohack debug    data/spectra_images/0101.png   # see what the reader saw
```

`extract` takes a folder or a single image, so to check the pipeline on a few spectra:

```bash
uv run python -m biohack extract data/spectra_images -o /tmp/few.mgf --limit 5
uv run python -m biohack identify --spectra /tmp/few.mgf --out /tmp/few.csv
```

Everything runs offline. The only inputs are the files under `data/`.

## How it works

**Reading the pictures** (`raster`, `layout`, `glyphs`, `axes`, `peaks`, `metadata`). The figures
are vector renderings in half a dozen house styles, so the reader works from the plot furniture
outwards: find the horizontal rules, decide which are baselines with stems standing on them, pull
the tick marks out from under (or inside) the axis, and read their labels.

The OCR is ours. Each character is rendered from the fonts matplotlib ships, at the size that
matches the glyph on the page, and scored by normalised cross-correlation with a one-pixel
alignment search. No model weights, no OCR binary, nothing to download. Where a digit is
genuinely ambiguous at twelve pixels — 0 against O, 5 against S — the number patterns carry a
fuzzy digit class and translate only what they capture, so `MS2` keeps its S while `27S048S`
becomes 275.0485.

Two things keep the numbers honest. Tick values are an arithmetic progression, so the axis fit
keeps only the largest mutually consistent set of labels and throws away the misreads. And the
m/z printed above a peak is exact to four decimals, so once those labels are matched to their
stems we refit the axis on them, which sharpens every unlabelled peak in the same panel.

**Identifying the molecules** (`library`, `match`, `fragment`, `identify`). The reference library
is flattened into one array of peaks sorted by m/z, so a query is two `searchsorted` calls per
peak and one scatter-add; a spectrum is matched against all 156,514 references in about twenty
milliseconds. The shortlist is then rescored with a greedy one-to-one cosine. Anything the
library cannot explain goes to the candidate structures, where we predict a spectrum instead:
break the molecule along its acyclic single bonds, allow the hydrogen transfers fragmentation
actually makes, and keep the structure that accounts for most of the measured intensity.

**Finding the binders** (`dock`, `cli_bind`). Every identified molecule is docked into all five
pockets with AutoDock Vina at low exhaustiveness, then the shortlist is re-docked properly.
Ranking blends affinity with ligand efficiency, because raw affinity simply rewards the biggest
molecule in the box.


## Danylo's image-reader pipeline (experimental)

These commands live in the `biohack.danylo` subpackage (`src/biohack/danylo/`).

### Step 1: image binarisation

Install the project dependencies with `uv sync`, then run locally:

```bash
uv run python -m biohack.danylo.binarize data/spectra_images --threshold 20
uv run python -m unittest discover -s tests
```

Each image is read at its original size and converted to RGB. Pixels with Euclidean RGB distance from white greater than the threshold are foreground (1); pixels at or below it are background (0). Use `--threshold 0` for exact white. PNG and JPEG inputs are supported. The command reports elapsed time, the process's peak resident memory so far, and foreground percentage for each image. Compressed, bit-packed masks and their dimensions and threshold are saved under the ignored `cache/binary_masks/` directory; use `biohack.danylo.binarize.load_mask` to restore a mask. Derived caches contain challenge data and must remain private. Transparent inputs are converted to RGB by Pillow without alpha compositing.

To inspect one image as a PNG preview as well as a packed matrix:

```bash
PYTHONPATH=src python -m biohack.danylo.inspect_image data/spectra_images/1031.jpg --threshold 20
```

For this example the files are `cache/binarized_images/1031.jpg/threshold_20/binary_mask.npz` and `cache/binarized_images/1031.jpg/threshold_20/binary_preview.png`. The command prints both paths. Inputs with identical filenames from different folders require distinct names to avoid overwriting each other. The preview is full resolution; black is foreground and white is background. Repeating the command for the same path and threshold replaces its previous outputs. Keep all outputs private.

To process every PNG or JPEG directly inside a folder (without processing subfolders), pass the folder instead of an image:

```bash
PYTHONPATH=src python -m biohack.danylo.inspect_image data/spectra_images --threshold 20
```

Images are processed one at a time. Each has its own folder in `cache/binarized_images/`; the command reports failures and continues with the remaining images.

### Step 2: estimate geometric correction

```bash
PYTHONPATH=src python -m biohack.danylo.geometry cache/synthetic_verification/synthetic_original.png
PYTHONPATH=src python -m unittest discover -s tests
```

The estimator finds dominant approximately horizontal and vertical lines, estimates a rotation or affine map, and saves forward and inverse 3×3 matrices under the ignored `cache/geometry/` directory. It does not change the source or resample the image. Apply `biohack.danylo.geometry.transform_points(points, matrix)` to coordinates in `(x, y)` order; the inverse maps corrected coordinates back to the original. Corrected coordinates can be negative because the transform is relative to the original origin. The method assumes long, straight axes near horizontal and vertical, and its line votes are not proof that the selected lines are axes. It does not correct perspective or nonlinear distortion; inspect results before relying on them. The synthetic tests evaluate peak-coordinate and height geometry, not spectral intensity calibration.

The `biohack.danylo.inspect_image` command also writes `geometry.json` beside each mask and preview. It records an estimated source-to-corrected matrix and its inverse, or a reason why no estimate was possible. The binary matrix and preview always preserve original pixel coordinates; use the matrix on coordinates when needed. Geometry detection can be slow for large batches and may select non-axis lines: review estimates.

List images in a folder, select one by name, or process them all:

```bash
PYTHONPATH=src python -m biohack.danylo.inspect_image data/spectra_images --list
PYTHONPATH=src python -m biohack.danylo.inspect_image data/spectra_images --name 1031.jpg
PYTHONPATH=src python -m biohack.danylo.inspect_image data/spectra_images
```

The name can also omit its extension if it identifies exactly one image. The folder scan is not recursive.

### Candidate peaks in pixel coordinates

For an axis-aligned stick spectrum with a known plotting rectangle, use:

```bash
PYTHONPATH=src python -m biohack.danylo.peaks path/to/binary_mask.npz --plot LEFT TOP RIGHT BASELINE
```

Replace the four names with integer pixel coordinates from the original image. The plot bounds and baseline are inclusive; `x` increases to the right and `y` increases downwards. Results are saved to a private `cache/peak_candidates/` CSV. This is a simple candidate detector: axis ticks, text and grid lines can produce false positives, touching peaks can merge, and rotated or disconnected peaks can be missed. Inspect candidates and geometry; the output is in pixels, not calibrated m/z or intensity.

### Experimental m/z calibration

`biohack.danylo.calibrate_mz` uses local Tesseract OCR to read numeric labels from an automatically estimated axis-label crop and fits a linear scale in corrected coordinates. It requires the `tesseract` command installed separately; it does not access the internet. Example:

```bash
PYTHONPATH=src python -m biohack.danylo.calibrate_mz IMAGE PEAKS_CSV --geometry GEOMETRY_JSON
```

Replace placeholders with paths. The label region is estimated from the peak baseline; optionally override it with `--labels-box LEFT TOP RIGHT BOTTOM` in original pixel coordinates. At least three consistent labels are required. Outputs and OCR diagnostics go to ignored `cache/mz_calibration/`; m/z values outside the labelled span are blank. This experimental method matches label centres rather than detected tick marks, which can bias calibration. Review the OCR labels, scale, pixel coordinates and extracted peaks before relying on the values. The peak CSV must contain `corrected_x` in the same coordinate system as the geometry matrix; the calibration cannot verify its provenance.

### Image to candidate m/z spreadsheet

With Tesseract installed and the `biohack` environment active, process one image or a folder:

```bash
PYTHONPATH=src python -m biohack.danylo.pipeline data/spectra_images --list
PYTHONPATH=src python -m biohack.danylo.pipeline data/spectra_images --name 1031.jpg
PYTHONPATH=src python -m biohack.danylo.pipeline data/spectra_images --all
```

Each run creates a timestamped CSV in ignored `cache/mz_results/` with `image,mz` columns, omitting failed images and candidates outside the labelled range. Binary previews, geometry, and calibration diagnostics stay in the private cache. Geometry and binarisation must precede m/z calibration because pixel locations and axis orientation are needed to read the scale. This experimental workflow handles only some single-panel stick spectra; axis detection, OCR and peak identification require review. It is not validated for profile, stacked, nonlinear or arbitrary spectrum images.

### Recovery and Stage 3 limitations

The Stage 3 recovery modules are experimental and can confuse axes, gridlines and spectral peaks. Existing-result audits expect prior local, ignored batch CSV and diagnostic cache files; they are not included in the repository. The spreadsheet exporter requires a separately available Codex artifact-tool Node runtime, configurable using `ARTIFACT_NODE` and `ARTIFACT_NODE_MODULES`; this runtime is not installed by `uv sync`. Tesseract OCR must also be installed locally. Review all preliminary measurements before using them.
