# Testing it yourself in VS Code

Written for Kenzo. Small steps, in order. Stop at the first one that works.

Your laptop blocks newly installed programs, so **Step 3 may fail on your
machine** — that is expected, and Step 5 is the way round it. Steps 1 and 2
work regardless, and reading the code in VS Code is worth doing on its own.

---

## Step 1 — get the folder onto your machine

1. Download `biohack-novogaia-code.zip` from this chat.
2. Right-click it in File Explorer → **Extract All…** → Extract.
   You now have a folder called `biohack-novogaia-code`.

Windows will not let you run anything from *inside* a zip, so the extracting
matters.

## Step 2 — open it in VS Code

Open VS Code → **File → Open Folder…** → pick the folder you just extracted.

On the left you will see `src/biohack/`. These are the files to show a judge:

- `peaks.py` — finds the vertical lines in the picture and measures them
- `glyphs.py` — our own character recogniser, reads the numbers off the axis
- `axes.py` — turns the axis numbers into "this many pixels = this much mass"
- `metadata.py` — reads the header line at the top of each figure

If VS Code offers to install the **Python** extension, say yes. Extensions are
not programs, so Smart App Control will not block them, and you get syntax
colours and the little ▷ Run buttons.

## Step 3 — see whether Python already works

In VS Code press **Ctrl + `** (the key above Tab) to open the terminal at the
bottom. Type this and press Enter:

```
python --version
```

- **If you get a version number** like `Python 3.12.1` → go to Step 4.
- **If you get an error**, or the Microsoft Store opens → Python is not
  installed and your laptop will block installing it. Skip to Step 5.

## Step 4 — run the tests (only if Step 3 gave a version)

Two commands. The first installs the maths libraries; the second runs the tests.

```
python -m pip install -r requirements-reader.txt
python -m pytest tests -q
```

You want to see **`35 passed`**. That takes about two minutes.

Then the one actually worth looking at:

```
python run.py debug submission_files/example_submission_files/example_spectra/0001.png
```

It prints what it found and writes an annotated picture to
`outputs/debug/0001_debug.png`. Click that file in VS Code's sidebar to open
it. Every peak the program found is marked, and the axis it worked out is drawn
on. This is the thing to put in the video: you can see exactly which pixels
became which number, with no model involved.

Try `0002.png` through `0006.png` too.

> **Why `run.py` and not `uv run python -m biohack`?** They do the same thing.
> `uv` is the proper way in and is what the judges will use, but it needs
> installing. `run.py` is a four-line shim so the same commands work from a
> plain `pip install`, which is what your laptop allows.


> `requirements-reader.txt` deliberately leaves out the chemistry libraries
> (rdkit, vina), because they are big and you do not need them to test the
> image reading — which is the 35% of the marks.

## Step 5 — if your laptop blocks Python

Use **GitHub Codespaces**: it is this same VS Code, in your browser, running on
GitHub's computers. Nothing installs on your laptop.

1. Go to https://github.com/new and make a repository. Name it anything, set it
   to **Private** (the rules say do not publish the data; the code is fine
   private).
2. On the new empty repository page, click **uploading an existing file**, then
   drag in everything from the extracted folder.
3. Click the green **Code** button → **Codespaces** tab → **Create codespace on
   main**. Wait about a minute.
4. You are now in VS Code in the browser. Open its terminal and run the two
   commands from Step 4.

Codespaces is free for 60 hours a month, which is far more than you need.

If that feels like too much on the day, just use the Colab notebook
(`BioHack_Novogaia_Colab.ipynb`) for running things, and VS Code on your laptop
only for reading the code. That combination works right now with no setup.

---

## What to say if a judge asks "is this really deterministic?"

Run the reader twice and compare:

```
python run.py extract submission_files/example_submission_files/example_spectra -o run1.mgf
python run.py extract submission_files/example_submission_files/example_spectra -o run2.mgf
```

The two files are byte-identical — I checked, both come out with MD5
`e13a27fe00a17d23d4ce2292464aa93d`. It is arithmetic on pixel values, so the
same picture always gives the same numbers. A model would not promise you that.
