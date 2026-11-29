# How to test this yourself

Plain-language instructions. Two ways: on your own machine, or in Google Colab
(no installing anything).

The code reads mass-spectrum **pictures** and turns them back into numbers. You
can check it works without having the full 1,545-image dataset, because the
challenge template ships six example figures *with their true answers*.

---

## Option A — Google Colab (nothing to install)

Open `BioHack_Novogaia_Colab.ipynb` at https://colab.research.google.com
(File → Upload notebook), then press the play button on each cell from the top.
It installs what it needs, asks you to upload `biohack-novogaia-code.zip`,
downloads the images, and runs everything. Expect about 20 minutes to the
first results.

## Option B — your own machine

You need Python 3.11+ and `uv` (https://docs.astral.sh/uv/ — one command to
install). Then, in a terminal, inside the unzipped folder:

```
uv sync
```

That installs every dependency into the folder itself. Nothing is downloaded
again after this, and nothing touches the internet during a run.

---

## Test 1 — the automated tests (about three minutes)

```
uv run pytest tests -q
```

You should see `33 passed`. These check the reader against the six example
figures whose true peak lists are known, plus the header parsing and the
character recogniser. If a change ever breaks the reader, this catches it.

## Test 2 — look at one figure being read (about 5 seconds)

```
uv run python -m biohack debug submission_files/example_submission_files/example_spectra/0001.png
```

This writes an annotated copy of the picture next to a printout. Open the
annotated image: every peak the program found is marked, the axis it worked
out is drawn on, and the numbers it read off the labels are printed. This is
the fastest way to convince yourself nothing is being guessed — you can see
exactly which pixels became which number.

Try it on any of the six: `0001.png` through `0006.png`.

## Test 3 — the accuracy numbers, regenerated

```
uv run python -m biohack report
```

This works on a clean checkout, with no challenge data: the worked example ships
with its own true peak lists, so the headline accuracy can always be re-derived.

It prints `worked-example mean peak recall: 0.978`. That is the **mean of the
eight per-spectrum recalls**. ACCURACY.md leads instead with **96.7%**, which is
the same eight spectra pooled — every true peak counted once, so the one dense
69-peak figure pulls it down. Two honest ways of averaging the same table, and
the table itself is in ACCURACY.md section 1 if you want to check either.

The run summary (how many spectra got a structure, and from where) needs
`outputs/identification.json`, which only a full `identify` run produces. Without
it the command says so and prints the worked-example number alone.

## Test 4 — the whole pipeline on the real data

You need the image dataset in `data/` first (the Google Drive bundle). Then:

```
uv run python -m biohack extract     # pictures  -> spectra.mgf       ~25 min
uv run python -m biohack identify    # spectra   -> structures.csv    ~10 min
uv run python -m biohack bind        # molecules -> targets.csv       hours
uv run python -m biohack report      # the summary tables
uv run python -m biohack audit       # per-spectrum confidence -> results/audit.csv   ~3 min
```

Or `uv run python -m biohack all` to do all four in order.

---

## What to look for if you want to check our honesty

- **No internet during a run.** Pull your network cable out after `uv sync` and
  everything above still works. There is no API call, no database query, and no
  image is ever shown to a language model.
- **Same input, same output.** Run `extract` twice and compare the two
  `spectra.mgf` files; they are byte-identical. It is arithmetic on pixels, not
  a model's opinion.
- **The reader is ordinary code.** `src/biohack/peaks.py` is where peaks are
  measured and `src/biohack/glyphs.py` is the character recogniser. Both are a
  few hundred lines of NumPy you can read in an afternoon.

## If something goes wrong

- `ModuleNotFoundError: No module named 'biohack'` — you forgot `uv run` in
  front of the command.
- `uv: command not found` — uv is not installed, or not on your PATH; use the
  Colab notebook instead.
- Windows blocks the install — that is Smart App Control. Use the Colab
  notebook; it runs on Google's machines, not yours.
