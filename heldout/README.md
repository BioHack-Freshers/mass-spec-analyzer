# Held-out test sets (independent of the organisers' worked example)

Invented spectra rendered with matplotlib: random fragment masses under a random precursor, so
nothing comes from any spectral library and no outside data is used. Safe to publish. True peaks
and the header fields actually printed on each figure are in `setN/truth.mgf`.

| Set | Figures | Spectra | Header fields | Status |
| --- | --- | --- | --- | --- |
| set2 (seed 2026) | 14 | 17 | 39 | used to find and fix header bugs, so no longer held out |
| set3 (seed 777) | 16 | 24 | 53 | first scored blind on build-1845 (header 9/53 on the 17:30 build, 45/53 on build-1845); fixed against afterwards |

Regenerate (identical images):
    python heldout/make_heldout.py heldout/set2 --n 14 --seed 2026
    python heldout/make_heldout.py heldout/set3 --n 16 --seed 777

Score a build:
    uv run python -m biohack extract heldout/set3/images -o /tmp/ho.mgf
    python heldout/score_heldout.py heldout/set3/truth.mgf /tmp/ho.mgf -v

Real-data consistency check (needs a full run's outputs):
    python heldout/precursor_confirmed_check.py .

Caveats: matplotlib's default look (inward ticks especially) is not the organisers' house styles,
so the held-out peak numbers measure robustness to unfamiliar styles, not the expected score. The
header dialects are the ones the real pile uses, so header results transfer better. Scores per build
are in SCORES.md.
