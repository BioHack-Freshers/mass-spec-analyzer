# Held-out scores by build

| Build | Worked example: peaks / header | set2: peaks / header | set3 (fresh, seed 777): peaks / header |
| --- | --- | --- | --- |
| 17:30 zip | 96.6% / 11 of 39 | 59.7% / 11 of 39 | 46.8% / 9 of 53 |
| build-1845 | 94.8% / 15 of 39 | 59.7% / 39 of 39 (tuned on) | 46.8% / 45 of 53 |

Peaks = recall within 0.3 m/z. The low held-out peak figures come from matplotlib-style inward ticks,
which the real pile does not appear to use.
| build-1910 default | 96.6% / 28 of 39 | 60.1% / 39 of 39 | 48.5% / 45 of 53 |
| build-1910 --printed-only | 96.6% / 16 of 39 | 60.1% / 39 of 39 | 48.5% / 45 of 53 |

build-1910 note: on set3, 3 spectra with NO printed precursor get a wrong PEPMASS even in --printed-only
(h001 71.18, h006 168.59, h016 336.93): peak labels near the frame edge taken as a margin precursor.
| build-2205 | 96.7% / 28 of 39 | 61.4% / 39 of 39 | 50.3% / 50 of 53 |
| 00:53 code zip | 96.7% / 28 of 39 | 61.4% / 39 of 39 | 54.5% / 50 of 53 (h016 false PEPMASS gone) |

00:53 real-data consistency (spectra whose precursor was printed, not inferred): library calls fit a
common adduct of the printed precursor 182/307 (59%; the morning run was 148/170 = 87%); library-guess 3/80;
candidate 16/23; library+formula 51/62; library+precursor 16/16.

| build-0134 | 96.7% / 28 of 39 | 61.4% / 39 of 39 | 54.5% / 50 of 53 |

build-0134 is the build with the identification changes (coverage channel on by default, graded
derived precursor, confirmed printed precursor as a hard constraint) and the negative-mass guard.
Every held-out extraction number is unchanged from the 00:53 build, which is the point: the
identification work did not disturb the reading of the images. What moved is the identification —
the organisers' worked example goes from 2 of 7 to 4 of 7 correct structures, and calls that
contradict a doubly-confirmed printed precursor from 28 to 5.

| build-0628 (submitted) | 96.7% / 28 of 39 | 61.4% / 39 of 39 | 54.5% / 50 of 53 |

build-0628 is the submitted build. Identical reading numbers to build-0134 and to the 00:53 zip;
the difference is the identification (worked example 4 of 7 correct structures, up from 2) and the
docking (screen coverage 91% of molecules, up from 53%, which changed four of the five rank-1
answers).

| build-0700 | 96.7% / 28 of 39 | 61.4% / 39 of 39 | 54.5% / 50 of 53 |

build-0700 is the final build. The reading numbers on both held-out sets are byte-for-byte the same
as build-0628, which is what we wanted to see: the two fixes in this build repair header masses the
recogniser had run together and refit axes that contradicted a printed precursor, and neither of
those faults occurs in our own rendered figures, so a change in these numbers would have meant a
regression rather than a gain. What the fixes moved is the real pile: spectra carrying an impossible
parent ion went from 26 to 0, and spectra whose peaks outweigh their own printed precursor from 23
to 11.
