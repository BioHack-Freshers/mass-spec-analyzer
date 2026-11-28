# BioHack challenge setup

Hi all, here's how to get set up for the BioHack challenge.

## Resources

- Challenge brief (PDF): https://drive.google.com/file/d/1WSi3cmf35HK-U5QcZT_Wks6UWdyDvVkZ/view?pli=1
- Full template download: https://drive.google.com/file/d/1mkWUo-6qizJMRn6Y8lBW-JnF_KLcmox7/view

## 1. Access

The repo is private. You need to be in the BioHack-Freshers org and have write access, which has been set up for you.

Repo: https://github.com/BioHack-Freshers/biohack2026_project-draft

## 2. Clone the repo

```bash
git clone https://github.com/BioHack-Freshers/biohack2026_project-draft.git
cd biohack2026_project-draft
```

## 3. Install the environment

Use uv; Python 3.12 is pinned in `.python-version`.

1. Install uv if needed: `curl -LsSf https://astral.sh/uv/install.sh | sh`
2. Run `uv sync`.

To add a package, run `uv add <package>` and commit the updated `pyproject.toml` and `uv.lock`. The original starter package is empty, so `uv run python -m biohack` does not work in the starter.

## 4. Get the data (not in git)

Download the full template from the resources link above. Do not download Spectraverse or any other copy of the library. Use only the challenge data. Put `data/` in the repo root:

```text
data/spectra_images/          ~1,500 spectrum images (png/jpg)
data/ms_database/library.mgf  reference library (~415 MB)
data/proteins/                target_1..5.pdb and pockets.csv
data/candidates/candidates.csv
```

`data/` is gitignored. Do not use `git add -f` on anything inside it, and do not commit it.

## 5. Branches and workflow

Everyone has their own branch. Do not push directly to main: `tomasz` (Tomasz), `sahasna` (Sahasna), `danylo` (Danylo), `kenzo` (Kenzo).

First time on your branch:

```bash
git fetch origin
git switch -c <your-branch> origin/<your-branch>
```

Each time you work:

```bash
git status
git add <specific files>
git commit -m "what you changed"
git push origin <your-branch>
```

Check that nothing under `data/` appears. Name files explicitly; avoid `git add -A` and never use `-f`.

Pull in latest main regularly before opening a PR:

```bash
git fetch origin
git merge origin/main
```

Open a pull request into main, ask a teammate to review, then merge through GitHub. If `uv.lock` conflicts, run `uv lock` and commit it. Coordinate ownership of `submission_files/spectra.mgf`, `structures.csv`, and `targets.csv` before editing together.

## 6. Read first

Read `CLAUDE.md` and `README.md`. Never commit or publish anything under `data/`, including spectrum images, derived peak files and notebook outputs. Clear notebook outputs before committing. No internet lookups at run time; don't fetch Spectraverse or look up known protein binders. Pre-packaged spectrum-to-structure agents are not allowed, although their underlying tools are permitted.

## 7. Deliverables

Answers go in `submission_files/`: `spectra.mgf`, `structures.csv`, `targets.csv`, and optionally `poses/` and `proposal.md`. See `submission_files/README.md` and its example. Due at 12:00 on Sunday 29 November, with a two-minute video.
