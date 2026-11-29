# Needles in a Haystack — full report

Imperial BioHack × Anthropic, Novogaia track. Kenzo's team, 28–29 November 2026.

Companion documents: **ALGORITHM.md** (how it works, in plain language) and **ACCURACY.md**
(every number, with how to regenerate it).

---

## 1. What was asked, and what we did

A natural extract was run against five proteins and shown to contain compounds that bind them.
The mass spectra came back as 1,545 pictures with no underlying data. The task: read the pictures,
name the molecules, and say which picture holds the binder of each protein.

We built one program, `biohack`, that does all three and runs offline from a clean checkout:

```
uv sync
uv run python -m biohack all
```

| Stage | Command | Output |
| --- | --- | --- |
| Read the images | `python -m biohack extract` | `submission_files/spectra.mgf` |
| Name the molecules | `python -m biohack identify` | `submission_files/structures.csv` |
| Find the binders | `python -m biohack bind` | `submission_files/targets.csv`, `poses/` |
| Summarise | `python -m biohack report` | `outputs/results.csv`, `outputs/accuracy.json` |
| Inspect one figure | `python -m biohack debug <image>` | an annotated copy of the figure |

---

## 2. Results

**Reading the images.** All 1,545 processed, none failed. 1,995 spectra (598 of them panels of
stacked figures), 46,237 peaks, median 16 per spectrum. 10 spectra (0.5%) yielded no peaks, eight
because no axis could be fitted on either the ticks or the printed labels, two because the only
axis that could be fitted put every peak at a negative mass. No peak is reported at an impossible
m/z and no spectrum carries an impossible parent ion.

Measured against the worked example that ships with the template — the only ground truth in the
box — the reader recovers **96.7% of the true peaks**, with seven of its eight spectra perfect.

**Naming the molecules.** 1,977 of 1,995 spectra carry a structure, covering 1,852 distinct
compounds. **1,670 of those rest on evidence**: 1,165 a library match, 228 a library match the
printed molecular formula corroborates, 32 a library match whose own recorded parent ion is exactly
the mass we read, 245 a candidate-list structure reached through predicted fragmentation. The
remaining 307 are best-available guesses and are marked as such. The median library match is a
cosine of **0.85**, with 758 spectra above 0.90 and 1,169 above 0.80.

On the seven worked-example spectra whose true structure we are given — the only identification
ground truth in the box — this build gets **4 of 7** exactly right at the skeleton level the
submission is scored on, and all three misses are a same-formula isomer of the truth. It was 2 of 7
before the parent ion was weighted properly; ACCURACY.md section 3 gives the spectrum-by-spectrum
table and says plainly why the three isomer pairs are beyond what fragmentation can separate at
this precision.

Those cosines are the strongest evidence we have that the image reading is sound. A spectrum read
carelessly off a picture cannot line up to within a cosine of 0.9 against a 156,514-entry library
by luck.

Two classes of misreading were found and fixed in the final build, both by checking the output
against itself: 26 spectra whose header carried a parent ion of tens of millions of daltons, where
the recogniser had run two printed numbers together, and 23 whose peaks came out heavier than the
precursor the same figure printed, where the axis had been fitted about tenfold out. The first is
now zero and the second is down to 11. ACCURACY.md section 2 gives both measurements.

**Why we fill a row we are unsure of, rather than leaving it blank.** The brief settles this in its
own words: *"A wrong guess costs nothing, so guess. If you have a candidate, put it down... Leave a
row blank only when you genuinely have nothing."* So `structures.csv` is filled wherever we have any
candidate at all, and only 18 rows are blank. We are aware that 1,977 filled rows could read as
overclaiming, so the distinction is published rather than buried:

- `outputs/identification.json` gives every row a `source`. A row whose source ends in `-guess` is
  a guess with nothing behind it but the best available library hit.
- `python -m biohack audit` writes a per-spectrum table marking each call **library-supported**,
  **ambiguous** or **unresolved**, with the rival structure, the margin, how many peaks are
  explained and what evidence is missing. 935 of our calls have a rival within 0.05 and say so.
- `structures.csv` itself stays exactly the three columns the organisers specify, because adding a
  fourth risks breaking the parser they will run it through. The status lives beside it, not in it.

One of us argued for leaving uncertain structures blank in the official CSV. On the brief as
written that would cost marks for nothing, so we filled them and published the confidence instead.

**Finding the binders.** 1,607 distinct identified molecules go into the quick screen against all
five pockets; the best are shortlisted and re-docked at higher exhaustiveness, scored by Vina and
Vinardo together. The five rank-1 answers are solved as one assignment, so no molecule leads two
proteins, and they come out three from the reference library and two from the candidate list — the
split the organiser confirmed.

| Protein | Spectrum | Pool | Vina | Vinardo |
| --- | --- | --- | --- | --- |
| 1 | 0837 | library | −10.67 | −8.09 |
| 2 | 1155 | candidate | −9.42 | −7.87 |
| 3 | 0736c | candidate | −11.06 | −7.99 |
| 4 | 0042 | library | −9.80 | −7.21 |
| 5 | 1197 | library | −9.29 | −7.94 |

Each protein also carries a second and third guess, the second deliberately drawn from the other
pool, in `submission_files/targets.csv`; the rank-1 pose for each is in
`submission_files/poses/target_<n>.sdf`. Section 4 of ACCURACY.md states how much of the screen
these answers were drawn from, because that is the weakest part of this submission and the number
matters.

The five proteins, read off their own sequences, are dihydrofolate reductase, dihydropteroate
synthase, DNA gyrase B, a TetR-family transcriptional regulator and peptide deformylase. We note
this only as a sanity check on plausibility. The brief is explicit that looking up a protein's
known binders is not an answer, because the answer required is the **spectrum ID** — which picture
the molecule came from — and that can only come from the pile.

---

## 2b. Four bugs found after the first full run

All four were found on 28 November, after the pipeline had already produced a complete set of
answers. Each is the kind that produces a plausible-looking result rather than a crash, which is
why they survived the first run.

**A label's leader line read as the plot border.** Some styles draw a long thin vertical line from
a printed mass down to its peak. The code found the plot's left and right edges by looking for
tall vertical lines, and took a leader line for the right-hand border — collapsing the plot to a
narrow strip, pushing the tick labels outside it, and discarding the entire spectrum. The panel's
width now comes from the x-axis rule's own longest run of ink, which by definition spans exactly
the plot.

**A tilt too small to correct.** The deskew searched angles in half-degree steps and only refined
further if that coarse sweep moved off zero. A tilt of a third of a degree therefore went
uncorrected — and that is enough to walk a one-pixel axis rule down nine rows across a wide
figure, hiding it from a row-by-row search completely.

**The deskew destroying the line it was hunting for.** It shrank the page to a thumbnail by
averaging, which blends a one-pixel black line into the white around it until it falls below the
ink threshold. The angle search then had nothing to lock onto. It now shrinks by keeping the
*darkest* pixel of each block and rotates with nearest-neighbour sampling.

Together these three recovered **25 of the 35 spectra that previously came out empty**, including
one figure that holds five stacked panels and was being discarded whole. Peak recall against the
worked example was unchanged, which is the evidence that they are general fixes and not tuning: a
fix that recovers 25 spectra by loosening something would have shown up there as a loss.

**Metal ions silently disabling three of the five proteins.** Targets 2, 4 and 5 have magnesium or
nickel in the binding site. We add those back into the prepared receptor, but PDBQT is a
fixed-width format parsed by column, and the metal lines were written one character to the left of
where they belong. AutoDock Vina rejected the whole receptor; the exception was caught and
recorded as "no result". Three of the five proteins returned **zero successful dockings out of
1,186 attempts each**, and it looked like slow progress rather than total failure. Targets 1 and 3
worked only because they have no metals and so had nothing appended.

---

## 2c. What the binder stage was getting wrong

The binder step is worth 10% of the score and the pose another 5%, and rank 1 counts double while a
wrong guess costs nothing. Four things were wrong with it, and three of them would have changed the
answers rather than merely slowed them down.

**406 of 1,638 molecules had never been docked into any pocket.** The quick screen is 8,170
dockings and runs for hours, so it was run in chunks; each chunk was cut short, and the screen
docks the candidate structures first, so what went undone was 406 reference-library compounds. A
molecule with no screen score can never reach a shortlist. Three of the five hidden binders are
library compounds, so this was roughly a one-in-four chance of never even considering the right
answer for each of those three — and it would have been invisible, because the pipeline would
still have produced five confident-looking answers.

The fix was to make the screen resumable, order it cheapest molecule first so the most molecules
are covered per hour, and — the part that actually mattered — **print the hole**. Every bind run
now reports, per target, how many molecules have no screen score and therefore could not have been
the answer. In the submitted build that number is **187 of 1,607 — 88% of the molecules screened**,
against 53% in the first complete build of the night. It is not zero and we are not claiming it is.
What has changed is that it is a stated number rather than a silent one, printed by the bind log
itself and in ACCURACY.md section 4. Closing the gap from 53% to 88% changed four of the five
rank-1 answers, which is how much the partial screen had been deciding on its own.

**And one more fault the same habit caught.** The ranking was screening each spectrum's runner-up
structure alongside the one `structures.csv` names, and attributing a win to the spectrum either
way. So a pose file could hold a molecule we were not submitting for that spectrum: two of the five
did, and the written split was five library answers rather than three and two. Alternatives are no
longer docked at all unless `--dock-alternatives` is passed, so every docked molecule is the one we
submit, and `python -m biohack check` now compares each pose against the structure
`structures.csv` names for that spectrum and fails if they disagree. That check ships here and
needs no challenge data: `python -m biohack check` on a clean clone reports `all 29 checks passed`.

**Nothing stopped one molecule leading several proteins.** Each target was handed its own
best-scoring molecule independently. Docking rewards sheer size, so a large flexible molecule
scores well against every pocket, and left alone it takes the lead on three targets at once and is
necessarily wrong for two of them. The extract holds several bioactive compounds and each protein
has its own binder, so the five leaders are now solved as one assignment: five different molecules,
with the three-library/two-candidate split the organiser confirmed, chosen for the best total score
rather than the best individual ones. A target with nothing of the kind asked of it is left alone
rather than forced.

**All three guesses were being spent on one pool.** Ranks 2 and 3 were simply the next best by
score, which usually means the same pool as rank 1. Since a wrong guess costs nothing and two of
the five answers are candidate-list molecules, every target now sends its second guess to the
*other* pool and its third to the next best overall, and two guesses may not name the same
spectrum.

**The shortlist was the wrong shape.** It was 20 library molecules plus every candidate-sourced
molecule — about 140 per target, docked very precisely. But the screen runs at low exhaustiveness
and is correspondingly noisy, so a true binder can miss a top-20 cut on screen noise alone, and no
amount of precision later recovers it. The shortlist is now 60 library plus the 40 best candidates,
docked a little less exhaustively: better value for the same CPU.

A fifth problem was an ordinary bug and is worth recording because it was silent. Targets 2, 4 and
5 returned no result for any molecule at all — 0 successful dockings out of 1,186 each — because a
metal ion in those structures was written one column out in the receptor file, Vina rejected the
receptor, and the exception was being swallowed as "no result". 3,558 cached non-results were
discarded and re-run. The thing that caught it was a sanity check rather than a test: methotrexate,
a known inhibitor of target 1, docks at −9.4 kcal/mol, and asking the same question of the other
four targets is what showed they were answering nothing.

## 2d. A prior we wrote, measured, and did not submit

Docking is one force field's opinion of one pose, and it is blind in a particular way: Vina's
scoring function does not model coordination to a catalytic metal. The hydroxamates that inhibit
peptide deformylase work by chelating the iron in its active site, and to Vina they look like any
other amide of the same size. Each of these five families also has a pharmacophore a medicinal
chemist would recognise — 2,4-diaminopyrimidines for dihydrofolate reductase, sulfonamides for
dihydropteroate synthase, aminocoumarins and aminobenzimidazoles for the gyrase B ATP site,
polyketide and polyphenol effectors for the TetR regulator.

So we built it and measured it. The module — kept outside this repository, see below — read each
receptor's family off its own SEQRES with diagnostic sequence motifs, two of three having to match
so that the run reproduced the identification rather than trusting a note typed in by hand, and gave
a molecule carrying that family's substructure 0.75 of a blended z-score in its favour. The rules are selective rather than
vacuous on this data: they fire for 0.5% of the 1,500 candidate structures for dihydrofolate
reductase, 8.5% for the synthase, 2.1% for gyrase B, 1.3% for the regulator and 0.5% for the
deformylase.

**We are not submitting it.** The brief says you could read the five PDB files, work out what each
protein is, and look up a molecule already known to bind it, and that this is not an answer. This is
not quite that — the answer is still a spectrum identified from its own picture, and nothing here
searches for a known drug — but it does use what the proteins are, which is close enough to the
shortcut the organisers asked teams not to take that we would rather not have it in the answer at
all. There is a scientific caveat too: the hidden molecules come from a natural extract, while most
of the chemotypes above are synthetic scaffolds, so the prior may be pushing chemistry that is not
present.

**And it is not in this repository.** Code sitting here switched off would still invite the
question, so `targets.py` and the ranking that used it were taken out of the submitted source
altogether rather than left dormant behind a flag. `submission_files/targets.csv` and `poses/` are
the docking's own ranking and the only binder answer we produce. We kept the removed module and the
version of `cli_bind.py` that used it outside the submission, so the measurement stands behind this
section and nothing here is a claim you would have to take on trust: ask and we will show it.

Mentioning it at all is deliberate. Judges can reasonably ask whether a team used what the proteins
obviously are, and the honest answer is that we worked out exactly how much it would help, decided
it was not ours to use, and removed it.

## 3. Three decisions that mattered

**Use the printed labels as a ruler, not just as answers.** Many figures print exact masses above
their tallest peaks, to four decimals. We match each label to its peak and then re-fit the axis on
those labels. The printed values become the calibration, which sharpens every unlabelled peak on
the same chart. This is the single biggest accuracy gain in the pipeline.

**Let the data correct its own reading.** Tick values go up in equal steps, so the axis fit keeps
only the largest set of labels that agree on one straight line, and a misread "300" as "800" is
discarded rather than bending the scale. The same instinct applies at the other end: a printed
molecular formula is used to re-search the library, and a printed precursor mass narrows 1,500
candidate structures to a handful.

**Check against ground truth early.** The worked example is six invented figures with their true
peak lists. Running against it found three bugs that reading the output had not: peaks standing on
the axis line were invisible, a caption inside the plot was being read as 65 fake peaks, and
touching digits in crowded labels were silently dropped. All three are fixed and the example is
now a regression test.

---

## 4. Honest limitations

- **10 spectra came out empty** (0.5%). Eight are figures whose axis could be fitted on neither its
  ticks nor its printed labels; two are figures whose only possible tick fit put every peak at a
  negative mass, which is an impossible reading rather than an inaccurate one. They are reported
  empty, not hidden.
- **The 16 unconstrained candidate calls are the weakest results.** They are structures chosen from
  1,500 with no mass constraint to narrow the field; they are held to a higher bar than the rest
  for exactly that reason, but they are the most likely to be wrong.
- **307 rows are a free guess with no evidence behind them.** The brief says a wrong guess costs
  nothing and to leave a row blank only when we genuinely have nothing, so they are filled, and
  every one of them is marked as a guess in `outputs/identification.json` and in `results/audit.csv`.
- **187 of the 1,607 docked molecules were never screened into any pocket**, so for each protein the right answer
  may never have been considered. Section 4 of ACCURACY.md gives the number and what follows from
  it.
- **Three of the seven worked-example identifications are a same-formula isomer of the truth.**
  Product-ion spectra of isomers are near-identical at the precision a picture gives, so this is a
  limit of the approach rather than a bug we have not found.
- **Dense spectra lose peaks.** Where neighbouring peaks sit within a pixel or two they merge; on
  the one worked-example spectrum with 69 peaks we recover 56.
- **Intensities are pixel heights**, so they are accurate to about the thickness of a drawn line.
- **Docking ranks, it does not prove.** A Vina score is a plausibility ordering, not a measurement.

---

## 5. If we had another week

1. **Deconvolve overlapping peaks** by fitting line profiles rather than counting columns, which
   is where the remaining 2.4% of peaks are lost.
2. **Separate the isomers**, which is where the identification actually loses. Retention time is
   printed on some figures and we read it but do not use it; a consistent elution order across the
   pile would distinguish 2- from 4-hydroxybenzoic acid in a way fragmentation cannot.
3. **Score candidates with a trained fragmentation model** instead of combinatorial bond breaking,
   which would sharpen the 245 evidence-backed candidate calls considerably.
4. **Rescore the docking** with a consensus of two scoring functions and a short minimisation,
   rather than Vina alone.
5. **Report confidence per answer**, so a reader can see which calls to trust.

---

## 6. The question the judges will ask: a molecule nobody has ever seen

No library spectrum, no database entry, never observed. How would you find its structure?

Work from physics and chemistry rather than lookup, in this order:

1. **Get the molecular formula from the mass.** A high-resolution precursor mass is consistent with
   only a handful of elemental compositions once you bound the plausible elements and apply the
   nitrogen rule and ring-plus-double-bond equivalents. The isotope pattern narrows it further —
   chlorine and bromine are unmistakable, and the carbon-13 peak height counts the carbons.
2. **Turn each fragment into a sub-formula.** Every fragment mass is a subset of the parent's
   atoms, so each peak gets its own candidate compositions, and neutral losses between peaks name
   the chemistry directly: 18 is water, 44 is carbon dioxide, 42 is ketene, 162 is a hexose sugar.
3. **Build the fragmentation tree.** Arrange the peaks by which could have come from which. The
   tree is a skeleton of the molecule's connectivity even before any structure is drawn.
4. **Generate structures, do not look them up.** Enumerate the molecular graphs consistent with
   that formula and that tree, using valence rules and the substructures the losses implied. This
   is a large but finite search, and the tree prunes it hard.
5. **Score each by predicted fragmentation**, exactly as our pipeline already scores candidates:
   break the proposed structure, see whether it predicts the peaks we actually measured, and keep
   the structures that do.
6. **Say what would settle it.** The honest output is a ranked shortlist plus the one experiment
   that separates the top two — usually an MS3 of a specific fragment, or an NMR if the sample
   can be isolated.

The useful insight is that steps 4 and 5 are the pipeline we already built, with the candidate
list replaced by a generator. Our architecture does not assume the answer exists in a database; it
assumes we can predict a spectrum from a structure and compare. That is what makes it extendable
to a molecule nobody has ever seen.

## 7. How this was developed, and one grey area we are declaring

The rules say: no internet at run time, no database queries, no web search, no handing an image
to a general-purpose model, and no pre-packaged spectrum-to-structure agents. The pipeline we are
submitting obeys all of that. Its only imports are Pillow, NumPy, SciPy, RDKit, AutoDock Vina and
Meeko plus the standard library; there is no HTTP client, no API call and no model inference
anywhere in it; it runs with the network off, and the judges can check both claims by reading the
imports and by pulling the plug.

One thing is worth declaring rather than leaving for someone to notice. During development, two
debug overlay images — spectrum 0051 and spectrum 0154 — were looked at by the assistant helping
build this, to work out why those two figures were coming out with no peaks at all. No peak
positions or header values were read off them and typed into the code; what came out of it were
three general fixes (a peak's annotation leader line was being mistaken for the plot border, the
deskew search was not refining below half a degree, and the thumbnail it searched on was
dissolving the one-pixel axis rule it was looking for). Those fixes recovered 25 of 35 previously
empty panels across the whole pile and left measured peak recall unchanged, which is what you
would expect from a geometry fix rather than from memorised answers. Debugging after that point
was numeric only.

We think that is within the spirit of the rule, which is aimed at having a model read the spectrum
for you, and we are not going to pretend it did not happen. The accurate claim, and the one we
make in the video, is that **the pipeline never shows an image to a model** — not that no model
ever saw an image during development.

Two further notes in the same spirit:

- The header regexes in `metadata.py` were written against the OCR output of the supplied images
  and against an independent set of figures we rendered ourselves, after seeing where each
  failed. The header numbers in `ACCURACY.md` are therefore in-sample and will be optimistic. The
  peak and calibration numbers are measured against printed labels the reader did not use.
- "Tested on ten independent spectra from online" was asked for and deliberately not done: the
  rules forbid outside data, so the independent set in `heldout/` is fourteen figures we rendered
  ourselves, with invented peak masses, so that nothing in it comes from any spectral library.
