# Needles in a Haystack

**Discovering new antibiotics from nature.** Imperial BioHack × Anthropic, Novogaia track.

---

## Judges, start here

One program, `biohack`, reads the spectrum pictures, names the molecules and picks the binders.
It runs offline: no network, no API, no model is ever shown an image.

```bash
uv sync
uv run pytest tests -q                 # 33 passed, ~3 min — proves the reader works
uv run python -m biohack check         # validates our answer files against the brief's formats
uv run python -m biohack debug submission_files/example_submission_files/example_spectra/0001.png
```

That second command is the one worth your time: it writes an annotated copy of the figure
showing every peak found and the axis fitted, so you can see which pixels became which number.
Full reproduction commands are [at the bottom of this file](#how-to-reproduce-our-submission).

| Where to look | What is in it |
| --- | --- |
| [`docs/REPORT.md`](docs/REPORT.md) | the full write-up: results, the bugs we found, what we got wrong, limitations |
| [`docs/ALGORITHM.md`](docs/ALGORITHM.md) | how it works, in plain language |
| [`docs/ACCURACY.md`](docs/ACCURACY.md) | every number we quote, and the command that regenerates it |
| [`docs/HOW_TO_TEST.md`](docs/HOW_TO_TEST.md) | step-by-step checks, including a Colab route with nothing to install |
| [`src/biohack/`](src/biohack/) | the pipeline. `peaks.py` and `glyphs.py` are the heart of it |
| [`heldout/`](heldout/) | an independent test set we rendered ourselves, with invented spectra |
| [`submission_files/`](submission_files/) | the answers |

**Two things we want to say up front rather than have you find them.** The docking screen is
incomplete — 187 of 1,607 molecules were never scored, and the bind log prints that hole every
run. And we built a protein-family prior, measured it, and deliberately left it out of the
submission; `docs/REPORT.md` section 2d says exactly what it was and why it is not here.

---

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

If `uv` will not install on your machine — it is blocked by Smart App Control on at least one of
ours — plain pip works and nothing in the pipeline depends on uv:

```bash
python -m pip install -r requirements.txt          # the whole pipeline
python run.py all                                 # every command, same arguments
```

`run.py` is the same entry point with `src/` put on the path, so nothing has to be installed as a
package. `requirements-reader.txt` is a smaller subset that runs the image reader, the debug
overlay and the tests without the chemistry stack — on that install `pytest tests -q` reports
**19 passed, 2 skipped**, the two skips being the identification and binder tests, which need
RDKit. With the full environment it is **33 passed**.

**Use Python 3.11 or 3.12** (`uv.lock` pins 3.12). AutoDock Vina publishes wheels only up to
CPython 3.12, so on 3.13 `pip install vina` tries to build from source and will fail without Boost
headers. `extract` and `identify` never import vina, so on 3.13 the reader and the identification
still run from `requirements-reader.txt`; only `bind` needs it. We found this by unpacking our own
zip onto a bare interpreter rather than assuming it would work.

Or one stage at a time, which is also how to run it on a handful of spectra:

```bash
uv run python -m biohack extract  data/spectra_images -o submission_files/spectra.mgf
uv run python -m biohack identify                     # -> submission_files/structures.csv
uv run python -m biohack bind                         # -> submission_files/targets.csv, poses/
uv run python -m biohack audit                        # -> results/audit.csv
uv run python -m biohack check                        # validate the three answer files
uv run python -m biohack debug    data/spectra_images/0101.png   # see what the reader saw
```

`check` is the last thing we run before handing in, and it needs no challenge data. It verifies
the three answer files against the formats in the brief: the columns are exactly as specified,
every spectrum ID in `structures.csv` and `targets.csv` exists in `spectra.mgf`, no target carries
more than three guesses, no two ranks name the same spectrum, no molecule leads two proteins, and
each pose really is the molecule `structures.csv` names for that spectrum. None of those mistakes
crashes a run — they just quietly cost marks — which is why they get their own command.

`audit` is the one to run if you want to know how much to believe a given answer. It writes one
row per spectrum marking the call **library-supported**, **ambiguous** or **unresolved**, with the
runner-up structure, the margin between them, how many of our peaks the match explains, how many it
does not, the mean mass error, and what evidence the figure did not give us. A shipped copy of that
table is in `results/audit.csv`, so you can read it without running anything. It is a statement
about the evidence, not a probability: nothing in this pipeline produces a calibrated confidence and
we do not present one.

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
