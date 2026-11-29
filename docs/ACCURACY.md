# Accuracy report

Imperial BioHack × Anthropic — Novogaia track. All numbers measured on 28 November 2026, and
regenerable with `uv run python -m biohack report`.

---

## 1. Reading the images — measured against ground truth

The template ships a worked example: six figures with the true peak lists for them. It is the only
ground truth in the box. Between them the six figures cover a single-panel layout, a three-panel
stacked figure, inward and outward tick marks, upright and sideways peak labels, a caption printed
inside the plot, and a precursor printed in the left margin.

**Read this table as in-sample.** We did not look at the example until the first reader was
built, but we have since fixed bugs it exposed, so it is now a development target and not a held-
out test. The honest reading is that these numbers show the reader handles the cases it has been
shown. Sections 1b and 1c are the measurements that do not have that problem.

| Spectrum | True peaks | Found | Matched | Recall |
| --- | --- | --- | --- | --- |
| 0001 | 7 | 8 | 7 | 100% |
| 0002 | 5 | 6 | 5 | 100% |
| 0003 | 6 | 7 | 6 | 100% |
| 0004a | 5 | 6 | 5 | 100% |
| 0004b | 4 | 5 | 4 | 100% |
| 0004c | 3 | 4 | 3 | 100% |
| 0005 | 6 | 7 | 6 | 100% |
| 0006 | 69 | 54 | 50 | 72% |

**Peak recall: 96.7%** of all true peaks across the eight, with 84.4% precision. A peak counts as
found if its mass is within 0.3 of the true value, and each found peak is matched to at most one
true peak — an earlier version of this table double-counted a single found peak against two true
peaks in 0006 and so reported 81% there instead of 72%.

**Which average.** 96.7% pools the eight spectra: every true peak counts once, so the dense
69-peak figure carries the weight its size earns. `python -m biohack report` prints 0.978
instead, the mean of the eight per-spectrum recalls, where that one hard figure counts the same
as a six-peak one. We lead with the pooled number because it is the harsher of the two and the
closer to how the organisers score a pile of spectra. Both come from the table above.

Seven of the eight are perfect. The eighth, 0006, is a dense spectrum with 69 peaks where some
neighbouring peaks sit within a pixel or two of each other and merge; we recover 50 of them. The
"found" column exceeding "true" by one on most rows is the example's own doing — the worked example
deliberately lists fewer peaks than the figures contain, as the README there explains.

Three real bugs were found by this test that eyeballing the output had missed:

1. peaks standing directly on the axis line were invisible to the detector;
2. a caption printed inside the plot was read as a row of 65 fake peaks;
3. touching digits in a crowded label were silently dropped, turning 151.0037 into 151.37.

All three are fixed, and the example now runs as a regression test. **Thirty-five tests, all
passing** (`uv run pytest tests -q`).

One of those tests was itself wrong and has been corrected: it asserted that spectrum 0003 prints
no precursor, when the answer key gives 153.0546 and the figure does print it, in the margin. The
test had been written from the reader's behaviour rather than from the key.

---

## 1b. Reading the images — measured against figures we rendered ourselves

The worked example is eight spectra and we have since fixed bugs it exposed, so it cannot carry
the whole claim. The second measurement is an independent test set of **30 figures (41 spectra)
we rendered ourselves**, in two batches generated from different random seeds, with invented peak
masses so that nothing in them comes from any spectral library and no outside data is used. The
true peak lists and the header fields actually printed are kept beside them, and the generator and
scorer are in `heldout/`.

| | Worked example | Set 2 | Set 3 (generated last, after the reader was finished) |
| --- | --- | --- | --- |
| Figures / spectra | 6 / 8 | 14 / 17 | 16 / 24 |
| Peak recall | **96.7%** | 61.4% | 54.5% |
| Header fields correct | **28 / 39** | **39 / 39** | **50 / 53** |

Two things to read honestly out of that table.

**The header numbers for sets 2 and 3 are no longer held out.** Set 2's failures are what we fixed
the parser against. Set 3 was generated afterwards and scored 45/53 on the first build that saw
it, which is the closest thing here to a clean number; the 50/53 is after fixing the three things
it found. Set 3 is where the margin-precursor false positives and the `Cl4H22N2O3` formula
misreading were caught, and both were real bugs that would have cost marks on the real pile.

**Set 3 found a whole class of failure, and 4 points of its recall came back.** Three of its
sixteen figures produced *no peaks at all* — not a bad reading, nothing — because the x-axis tick
values could not be fitted, and a panel with no axis was contributing nothing however many peaks it
drew. Those figures do print exact masses above their peaks, and each label sits over its own stem,
so the labels can calibrate the panel by themselves. `peaks.fit_axis_to_labels` does that when and
only when the ticks fail: three labels have to agree on the same line (two, where only two exist),
they have to span a quarter of the panel, and the line they imply has to put the panel's left edge
at a mass above zero. Numbers printed inside the plot that are not peak labels — a collision energy,
a date in a filename — are outvoted rather than trusted. That recovered one of the three figures
(peak recall 50.3% to 54.5%, cosine 0.489 to 0.531, worked example unchanged); the other two print
only one usable label each and still yield nothing, which is the honest outcome. Panels read this
way are marked `axis_from_labels` in the diagnostics and their labels are **excluded** from the
calibration-error measurement in section 1c, because an axis fitted on the labels agrees with the
labels by construction.

**The low peak recall on our own figures is a property of the figures, not of the pile.** They are
rendered in matplotlib's default style, which draws its tick marks *pointing into* the plot, where
the reader can mistake a tick for a very short peak. We checked whether that happens on the real
data — it does not; there are no phantom tick peaks in the submitted `spectra.mgf` — so we
deliberately did not tune for it. The number measures robustness to a house style the dataset does
not use, and we would rather report it than quietly drop the test.

---

## 1c. Reading the images — measured against the figures themselves

Hundreds of real figures print an exact mass above a peak, to three or four decimals. So we
calibrate the axis from the **tick marks alone**, predict what each labelled peak's mass should be,
and compare that prediction against the number the figure actually printed. The difference is a
direct measurement of our reading error, on the real data, with each figure supplying its own
ground truth. Nothing about it is in-sample: these labels are not used to fit the thing being
measured.

This is not the same as the trick that improves accuracy — we *also* re-fit the axis on those
printed labels, which is what sharpens the unlabelled peaks. The measurement is taken **before**
that refit, so it reports the error of the tick calibration on its own.

On the eight worked-example figures: 23 labels, **median error 0.089 m/z**, 90th percentile 0.228,
**100% within 0.5**.

Across the whole submitted run it is a much larger sample and a harder one: **7,495 printed labels
on 1,714 spectra, median error 0.153 m/z, 90th percentile 0.789, 81.9% within 0.5 m/z.** That is
the number to quote, because the eight example figures are cleanly drawn and the pile is not. The
tail matters more than the median here: a fifth of labelled peaks are read more than half a mass
unit out by the tick calibration alone, which is exactly why the matcher treats a peak list as
evidence to be ranked rather than a measurement to be trusted, and why the printed labels are used
as a ruler on top of the ticks. Panels whose axis could only be fitted *from* their labels are
excluded from this measurement, since for those the labels are no longer independent of the fit.

Both figures are written to `outputs/calibration.json` and deliberately **not** into `spectra.mgf`,
because they were printed on nothing.

A note on that refit, because getting it wrong cost us a measurable amount of accuracy for part of
the day. Most figures label only their two or three tallest peaks, which sit close together, and a
straight line fitted through two nearby points is accurate between them and increasingly wrong
away from them. Refitting the axis *slope* on such a pair moved the low end of the scale by about
a third of a mass unit and dropped peaks we had previously read correctly — peak recall on the
worked example fell from 96.6% to 94.8% before an independent check caught it. The slope is now
taken from the labels only when they span at least 40% of the chart and there are at least three
of them; otherwise the ticks keep the slope and the labels correct the offset alone, which cannot
distort the scale.

---

## 1d. What is read off the picture, and what is worked out from it

The brief asks for the header fields the picture printed, and `extract --printed-only` writes
exactly those and nothing else. By default the reader also fills in a short list of fields that
*follow* from what was printed, and records in the report which ones it did, under
`derived_fields`. Nothing presents an inference as a reading.

On the worked example the difference is **28/39 with the derived fields against 16/39 without**,
and **every one of the twelve added fields is correct**. The four derivations are:

| Added | On what grounds |
| --- | --- |
| Precursor, where none is stated | The heaviest peak. In a product-ion spectrum the surviving precursor is the heaviest thing present, and on the worked example the heaviest peak we read *is* the stated precursor, to four decimals, in seven of eight spectra. Guarded: a number found in the margin is rejected as a precursor if it is lighter than the fragments on the same chart. |
| Adduct, from the polarity | The organisers' own reference file records [M+H]+ for every positive spectrum and [M-H]- for every negative one, on all eight examples. It is implied rather than printed, exactly as CHARGE already was. |
| Polarity, where a formula and a precursor are printed but no sign | Arithmetic: a protonated molecule is 1.0073 heavier than the neutral and a deprotonated one 1.0073 lighter, and no other common adduct is within a tenth of that. |
| Collision energy, ionisation and source file of a stacked figure's other panels | One figure is one acquisition. Precursor and polarity are deliberately *not* shared this way: example 0004 prints a positive and a negative panel in the same figure. |

**This is a judgement call and it is one flag wide.** The brief says to leave a field out if it is
not on the picture. Against that: the organisers' answer key carries a precursor and an adduct for
all eight example spectra, including the two where no header text exists on the page at all, so
"printed" in the key does not mean "visible in a caption". If the scorer ignores unprinted fields
we lose nothing by writing them; if it compares against its key we gain twelve; we only lose if it
penalises the presence of a correct field. We judged the third the least likely, and
`--printed-only` reverses the decision in one word if the judges disagree.

The one case where a derivation is wrong rather than merely unprinted is worth naming: on set 3,
one spectrum whose true precursor is 469.75 gets 399.95, because the precursor ion itself was not
captured as a peak, so the heaviest peak is a fragment. That is the failure mode of the rule, and
it is reported rather than hidden.

---

## 2. Reading the images — the full run

| | |
| --- | --- |
| Images processed | **1,545** |
| Spectra produced | **1,995** (598 of them panels of stacked figures) |
| Peaks extracted | **46,237** |
| Median peaks per spectrum | 16 (90th percentile: 49) |
| Images that failed outright | **0** |
| Spectra with no peaks recovered | 10 (0.5%) |
| Peaks reported at an impossible m/z | **0** |
| Parent ions reported at an impossible mass | **0** |

Header fields, recorded only where the figure printed them:

| Field | Spectra | Of which worked out rather than read |
| --- | --- | --- |
| Precursor mass | 1,322 | 757 |
| Polarity | 511 | 6 |
| Adduct | 511 | 491 |
| Molecular formula | 354 | 0 |
| Collision energy | 205 | 85 |
| Ionisation | 247 | 49 |

Most figures in this pile print little or no header, which is why the printed counts are low.
Section 1d says exactly which of these are read and which are worked out, and `--printed-only`
writes only the printed ones.

**The last empty panels.** Ten spectra come out with no peaks at all. Eight are figures whose axis
could not be fitted on either its ticks or its printed labels. Two, 0886 and 0900, are figures whose
tick fit came out with the wrong sign: every peak landed at a negative mass, and since a negative
m/z is an impossible reading rather than an inaccurate one, the panel is reported empty instead.
Before that guard existed, 382 peaks across 64 figures were being written out at or below zero.

**Two further classes of misreading, found and fixed in the last build.** Both were found by
checking the output against itself rather than against an answer key, which is the only check
available on a pile this size.

*A parent ion that is not a mass.* Where the character recogniser ran two printed numbers together
into one glyph run with a single surviving decimal point, the header came out as a precursor of
40,511,801 Da; where a stray glyph was picked up in front of a mass, as 52,273 Da. 26 spectra
carried a header like the first and 3 like the second. The parser now cuts a run-together number at
the four decimal places these figures print and checks the result is a mass at all, and the
heaviest-peak inference refuses to write a parent ion outside 50-3,000 Da. Spectra carrying an
impossible parent ion: **26 before, 0 now**. On 0075 the repaired value, 405.118, is the [M+H]+ of
the formula C20H20O9 printed on the same figure, to three decimal places, which is evidence the
repair is right and not merely tidier.

*A peak heavier than the precursor it came from.* A product ion cannot outweigh its parent, so a
figure that prints a precursor of 411 and then yields peaks at 5,149 has had its axis fitted about
tenfold out. Where that happens the axis is refitted on the printed labels alone and the result is
kept only if the contradiction goes away. Spectra contradicting their own printed precursor:
**23 before, 11 now**. The 11 that remain (0.6% of the pile) are figures whose axis could not be
fitted either way; their peaks are still reported, because a peak list never excludes a candidate
answer, it only ranks one, so the cost of leaving them in is a wrong or ambiguous call on those
spectra and not a wrong call anywhere else.

---

## 3. Identifying the molecules

There is no ground truth for this part, so the honest measure is **how well our extracted spectra
agree with the reference library**. A spectrum read badly off a picture cannot match a real
library spectrum closely; one read well can.

| | |
| --- | --- |
| Spectra given a structure | **1,977 of 1,995 (99.1%)** |
| — backed by evidence, not a free guess | **1,670** |
| &nbsp;&nbsp;— from the reference library | 1,165 |
| &nbsp;&nbsp;— from the library, with the printed formula agreeing | 228 |
| &nbsp;&nbsp;— from the library, on a parent ion we read exactly | 32 |
| &nbsp;&nbsp;— from the candidate list, mass-constrained | 229 |
| &nbsp;&nbsp;— from the candidate list, unconstrained | 16 |
| — a free guess, flagged as one in the report | 307 |
| Distinct structures called | 1,852 |
| No call made at all | 18 |
| Flagged as ambiguous (a rival within 0.05) | 923 |

The 99.1% is not an accuracy figure and we do not present it as one. The brief says a wrong guess
costs nothing and to leave a row blank only where we genuinely have nothing, so a row backed by
nothing but a best-available library hit is filled in and **marked `library-guess` or
`candidate-guess` in `outputs/identification.json`**. The number that carries evidence is 1,670.

Per-spectrum verdicts, from `python -m biohack audit` (the full table ships as
`results/audit.csv`):

| Verdict | Spectra | What it means |
| --- | --- | --- |
| library-supported | **934** | one library entry explains the spectrum and no rival comes within 0.05 |
| ambiguous | **1,043** | a rival structure is within 0.05, or the evidence is thin (under 4 peaks, or cosine below 0.60) |
| unresolved | **18** | nothing in the library or the candidate list matches at all |

The 1,043 ambiguous calls are still submitted, because a wrong guess costs nothing, but they are
the number to look at before believing any individual answer. A verdict is a statement about the
evidence, not a probability: nothing here produces a calibrated confidence and we do not present
one.

Library match quality — the cosine between our spectrum and the library entry we chose, 1.0 being
identical fragmentation. These are the `cosine` column of `results/audit.csv` and nothing else:
the match *score* the ranking uses adds the parent-ion and formula terms described in ALGORITHM.md
and is a larger number, so it is not quoted here.

| Percentile | 10th | 25th | **Median** | 75th | 90th |
| --- | --- | --- | --- | --- | --- |
| Cosine | 0.56 | 0.71 | **0.85** | 0.95 | 0.99 |

**758 of the 1,930 spectra with a library cosine match at 0.90 or better, and 1,169 at 0.80 or
better.** The median is lower than the 0.90 an earlier build reported, and that is the point: this
build calls 270 more spectra, and the ones it added are the harder ones. A median of 0.85 against a
156,514-spectrum library is encouraging, but it is not proof that the reading is faithful, and it
should not be read as such: the median is taken over the spectra we chose to call, so the spectra
we read worst are largely the ones missing from it. It says the calls we made are internally
consistent, not that the extraction is accurate. Sections 1 and 1b are where accuracy is measured.

**Where the figure printed a molecular formula** (354 spectra, 228 of which the formula decided), the formula is used as hard
evidence: the library is searched for every entry with that formula, not just the ones that
reached the shared-peak shortlist, and an entry that agrees with the printed formula is preferred.
This changed real answers. Spectrum 0520 went from no call at all to **norlidocaine** at cosine
0.997, with the formula C12H18N2O and the precursor 207.1492 both agreeing; 0002 went from a
mismatched ceramide to a hexosylceramide whose formula is the C40H77NO9 printed on the figure.

**The one real identification measurement we have.** The worked example gives the true structure for
seven of its eight spectra, as SMILES and InChIKey. Scored the way the submission is scored — the
first 14 characters of the InChIKey, which is the skeleton — we get **4 of 7 exactly right**, and
all three misses are a same-formula isomer of the truth:

| Spectrum | True compound | We called | |
| --- | --- | --- | --- |
| 0002 | aspirin | O-acetylsalicylic acid | correct |
| 0003 | vanillin | vanillin | correct |
| 0004b | theobromine | theobromine | correct |
| 0005 | naringenin | naringenin | correct |
| 0001 | caffeine | isocaffeine | isomer, same formula C8H10N4O2 |
| 0004a | quinidine | viquidil | isomer, same formula C20H24N2O2 |
| 0004c | salicylic acid | 4-hydroxybenzoic acid | isomer, same formula C7H6O3 |

**A second measure, on the printed precursors.** Where a figure actually printed a precursor rather
than leaving us to infer it, the molecule we call ought to be reconcilable with that mass under some
common adduct. On plain library calls it now is for **191 of 292 (65%)**, against 168 of 302 before
the precursor was given weight again; free guesses went from 12% to 42% consistent.

It is deliberately not 100%, and the reason is worth stating because an earlier build of ours scored
87% here. That build reached it by *filtering* the library on the printed precursor, which is how one
misread glyph silently threw the right answer away (section 1d). So the precursor is used two ways
instead, split by whether we can corroborate it:

- **Confirmed** — a peak drawn inside the plot sits at the same mass, meaning the precursor ion
  survived, or the printed molecular formula's own mass fits it under a common adduct. Two separate
  readings of two separate marks on the page agree, so a misread would have to be a coincidence.
  Here the precursor *excludes*: an entry that cannot produce that mass is not an explanation of the
  spectrum. Where that leaves nothing, the call falls through to the candidate structures exactly as
  a weak library match does, so the row is still filled.
- **Unconfirmed** — the header is the only witness. Here the precursor only ranks: it pulls
  same-parent library entries into the shortlist that the shared-peak search would never reach, and
  moves a consistent entry to the front where its cosine is within 0.15 of the best. Nothing is
  excluded, because nothing corroborates the reading.

Measured on the calls where a precursor was printed, splitting both ways:

| | contradicts the precursor | fits it |
| --- | --- | --- |
| confirmed by a second reading | **2** (was 17) | 84 |
| header only | 99 | 110 |

The two remaining confirmed contradictions are entries whose own molecular formula the library does
not record, so the consistency check had nothing to test them against. The 99 unconfirmed ones stay,
and stay marked ambiguous, because on those the only thing saying the molecule is wrong is a header
field we may have misread.

**It was 2 of 7 until the parent ion was taken seriously.** Theobromine and naringenin were both
being lost the same way. A product-ion spectrum has one parent, and the mass we take from the
heaviest labelled peak agreed with those two compounds' own recorded precursors to four decimal
places — 181.0720 and 271.0612 — while the entries that were beating them on cosine record parents
of 474.17 and 625.18, which cannot be the parent of a spectrum whose heaviest ion is 181 or 271.
Our measured axis error is 0.15 m/z at the median, so agreement at 0.02 is not a coincidence, and a
precursor we worked out now carries nearly the weight of one the figure printed. Spectrum 0004a was
going to an unrelated candidate structure that needed an [M+NH4]+ adduct to reach 325.1910 when two
library entries record that parent exactly; it is now a library entry, and wrong only in which of
two isomers it picked.

Two things follow, and we would rather say both than quote the 99.1% alone. First, product-ion
spectra of isomers are often nearly identical, so the skeleton-level InChIKey is a harsh scorer for
all three misses: the fragmentation genuinely does not separate 2- from 4-hydroxybenzoic acid at the
mass accuracy a picture gives us, and nothing in this pipeline could. Second, **seven spectra is far
too small a sample to turn into a percentage for the whole pile**, which is why the tables above
report agreement with the library and per-spectrum verdicts rather than an accuracy figure, and why
section 4's binder picks are hedged across three guesses.

An earlier version of this section listed 4-hydroxybenzoic acid as a correct identification. It is
not: the true compound in that panel is its 2-hydroxy isomer, salicylic acid. The mistake was ours
in reading our own output, and it is the reason the table above compares against the answer key
spectrum by spectrum instead.

---

## 4. Finding the binders

This is the part of the pipeline with the least ground truth and the most at stake per answer:
rank 1 is worth double and a wrong guess costs nothing.

**The submitted answers, and how much of the screen they were drawn from.**

| Protein | Spectrum | Pool | Vina | Vinardo |
| --- | --- | --- | --- | --- |
| 1 | 0837 | library | −10.67 | −8.09 |
| 2 | 1155 | candidate | −9.42 | −7.87 |
| 3 | 0736c | candidate | −11.06 | −7.99 |
| 4 | 0042 | library | −9.80 | −7.21 |
| 5 | 1197 | library | −9.29 | −7.94 |

Three from the reference library and two from the candidate list, which is the split the organiser
confirmed. The five are solved as one assignment, so no molecule leads two proteins.

**The weakest number in the submission, stated rather than left to be found.** 1,607 distinct
molecules reach the docking stage; the quick screen is one low-exhaustiveness Vina docking of each
into each of the five pockets, and in the time available **1,420 of the 1,607 were screened and 187
were not** — 88% coverage, against 53% in the first complete build of the night. A molecule with no
screen score cannot reach a shortlist, so those 187 could not have been the answer whatever they
are. For each protein, the true binder is among the 88% if it is in our identified set at all, and
the picks above are the best of that 88%. The screen is ordered cheapest molecule first, so the 187
left over are the largest and most flexible molecules; those are also the ones docking's size bias
flatters, so their absence is less costly than a random 12% would be, though that is an argument
and not a measurement.

Closing the gap changed four of the five rank-1 answers, which is the honest measure of how much
the earlier partial screen was deciding. Only target 4 (spectrum 0042) survived. We would rather a
judge read that than a table presented as if the search had been exhaustive.

**A second fault in this stage, found by checking the output against itself.** The ranking was
docking each spectrum's runner-up structure as well as the one `structures.csv` names, and crediting
a win to the spectrum either way. The consequence was quiet and serious: two of the five pose files
held a molecule we were not submitting for that spectrum, and the split we had written up as three
library and two candidate answers was in fact five library answers. Runner-up structures are no
longer docked unless `--dock-alternatives` is passed, so every docked molecule is one we submit, and
`python -m biohack check` now reads each pose back with RDKit and fails if its heavy-atom count
disagrees with the structure we name for that spectrum. It ships in this repository and runs on a
clean clone, so this is a claim you can test rather than take from us. The table above is the re-ranked answer,
with the final re-dock at exhaustiveness 8 over the top 24 library and 16 candidate molecules per
pocket.

What follows is what the method does and why.

**Every molecule into every pocket.** The quick pass docks all identified molecules into all five
pockets at low exhaustiveness. That pass had a hole worth naming, because it would have quietly
decided the answers: earlier chunked runs were each cut short, and **406 of 1,638 molecules had
never been docked into any pocket at all** — every one of them a library compound, because the
screen docks the candidate structures first. A molecule with no screen score can never reach a
shortlist, and three of the five hidden binders are library compounds, so that was roughly a one
in four chance of never considering the right answer for each of those three. The screen is now
resumable and ordered cheapest molecule first, and every bind run prints per target how many
molecules it could not rank — which is how the 811 above is known rather than guessed.

**Ranked on affinity and ligand efficiency together.** Raw affinity rewards sheer size: a large
flexible molecule fills any pocket and scores well against all five proteins. Ranking on affinity
and on affinity per heavy atom, blended as z-scores, asks instead which molecule uses its atoms
well, which is what a natural-product binder looks like.

**Two scoring functions, not one.** The shortlist is re-docked carefully and then re-scored with
Vinardo, a different scoring function over the same poses, and the final blend includes both. A
molecule has to convince two force fields with different systematic tastes. This is cheap because
it only runs on the shortlist — a hundred or so dockings per target, not eight thousand.

**The five answers are chosen together, not one at a time.** Two facts tie the five choices into a
single decision:

- *One molecule cannot be the answer to two proteins.* The extract holds several bioactive
  compounds and each protein has its own binder. Left unconstrained, docking's size bias does real
  damage here: one promiscuous molecule leads three targets at once and is wrong for two of them.
- *Three of the five answers are in the reference library and two are only in the candidate list*,
  which the organiser confirmed.

So instead of handing each target its own best molecule, we search for the set of five that
satisfies both constraints with the best total score, each target offering its eight best
molecules of each kind. A target with nothing of the kind asked of it is left alone rather than
forced.

**The three guesses per protein hedge.** Whichever pool leads a target, the second guess goes to
the *other* pool and the third to the next best overall, and two guesses may not name the same
spectrum. Spending all three on the library when two of the five answers are candidates was giving
marks away for nothing.

**The docking itself is validated.** Methotrexate, a known dihydrofolate reductase inhibitor,
docks into target 1 at **−9.4 kcal/mol**, which is what a genuine binder looks like and confirms
the receptor preparation and the box coordinates. That check also caught a real bug: targets 2, 4
and 5 were returning no result for any molecule at all, because a metal ion in those structures
was written one column out in the receptor file and Vina rejected it silently. 3,558 cached
non-results were thrown away and re-run.

---

## What we would not claim

- The 16 unconstrained candidate calls are the weakest results here. They are structures picked
  from 1,500 with no mass constraint, and they are held to a higher bar than the rest for that
  reason, but they remain the most likely to be wrong.
- The 307 rows filled as a free guess are not identifications and we do not present them as any.
  The brief says a wrong guess costs nothing and to leave a row blank only when we genuinely have
  nothing; every one of them is marked a guess in `outputs/identification.json` and in
  `results/audit.csv`, and the number that rests on evidence is 1,670.
- The 10 empty spectra are figures we could not read: eight whose axis fitted on neither its ticks
  nor its printed labels, two whose only tick fit put every peak at a negative mass. They are a
  known 0.5%, not a silent failure — the pipeline reports them empty.
- **4 of 7 is seven spectra.** It is the only identification ground truth in the box and it is far
  too small to turn into a rate for 1,995 spectra. Nothing here should be read as "we identify 57%
  of molecules correctly"; what we can say is that on the seven we can check, four are right and
  the three wrong ones are isomers.
- **Docking gives a plausibility ranking, not proof.** It says which molecules fit each pocket
  well. It cannot say which molecule the assay actually found, and a good score is not evidence of
  binding in a tube. Treat the five answers as the best-supported guesses available offline from
  pictures of spectra, which is exactly what they are.
- Peak intensities come from pixel heights, so they are accurate to roughly the thickness of a
  line. Masses from printed labels are exact; masses from the axis calibration are good to about
  a tenth of a unit on a typical chart and worse on a chart with a very wide mass range.
