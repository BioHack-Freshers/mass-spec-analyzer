# How the pipeline works

Imperial BioHack × Anthropic — Novogaia track, "Needles in a Haystack".

Written to be read aloud. No code, no jargon that is not explained.

---

## The problem in one paragraph

A collaborator ran mass spectrometry on a natural extract and sent back the results as
**pictures** — 1,545 printed charts, no numbers. Somewhere in that pile are five molecules, each
of which binds one of five proteins. We have to turn the pictures back into data, work out which
molecule each picture shows, and then say which picture holds the binder of each protein.

Three jobs, in order: **read the pictures**, **name the molecules**, **find the binders**.

---

## Job 1 — reading the pictures

A mass spectrum chart is a row of vertical lines standing on a horizontal axis. Each line is a
fragment of the molecule: how far along the axis it sits is its mass, and how tall it is says how
much of it there was. So reading the chart means measuring where every line is and how tall it is,
and that means first working out what the axis means.

The figures come in about six different house styles — different fonts, colours, frames, some with
several charts stacked on one page, some printed slightly crooked. So the reader does not look for
any particular layout. It works outwards from what every chart must have.

**Find the frame.** Scan for rows of pixels that run almost the whole width of the page. Those are
the axis lines and the box edges. A row counts as a *baseline* when several thin vertical marks are
standing on it, which is what tells an axis apart from a border.

**Find the floor the peaks stand on.** Sometimes that is the bottom of the box, sometimes it is a
zero line drawn part way up. We look for thin, tall marks that stop on the same row, and take the
lowest such row, because nothing in a spectrum sits below the baseline. This matters more than it
sounds: one style prints a caption *inside* the chart, and the bottoms of its letters line up just
like a row of peaks. An earlier version read that caption as sixty-five fake peaks.

**Read the axis numbers.** The small numbers printed under the tick marks are read with our own
character recogniser (below), and turned into a straight-line rule: this many pixels across means
this much mass. Tick values always go up in equal steps, so we keep only the largest set of numbers
that agree on one straight line and throw away any that were misread. A single "300" misread as
"800" is discarded automatically instead of bending the whole scale.

**Measure the peaks.** Every column of pixels that reaches the baseline is a peak. Its height is
its intensity; its position, run through the axis rule, is its mass. The faint grey leader lines
that some figures draw from a label down to its peak are lighter than real ink, so they are
ignored by the same threshold that keeps the real peaks.

**Use the printed labels.** Many figures print the exact mass above the tallest peaks, to four
decimal places. That is far more precise than anything we can measure off pixels. So we read those
labels, match each one to the peak it belongs to, and then **re-fit the axis on them**. The printed
labels become the ruler, which sharpens every unlabelled peak on the same chart. This is the single
biggest accuracy trick in the pipeline.

There is a trap in it, and we fell into it for an afternoon. Most figures label only the two or
three tallest peaks, which sit close together. A straight line through two nearby points is
accurate between them and increasingly wrong away from them, so refitting the *slope* on a pair of
labels forty pixels apart moved the low end of the axis by a third of a mass unit and lost peaks we
had previously read correctly. So the slope is now taken from the labels only when they span at
least 40% of the chart and there are at least three of them. Otherwise the tick marks keep the
slope and the labels correct the offset alone, which cannot distort the scale.

**Read the header.** Whatever the figure states — precursor mass, polarity, collision energy,
molecular formula, retention time, scan number, source file — is parsed and recorded.

"At the top" turned out to be wrong, and finding that out was worth more than any regex. Four of
the eight worked-example spectra appeared to print no header at all, until we stopped searching
only inside the chart: 0002 prints its precursor in the **left margin, two thirds of the way down
the page**, and 0003 prints its formula and precursor out there too. The header region is now the
strip above the trace *plus the full height of both margins*, and the keep-or-drop decision is made
per line of text rather than per column, because a caption in the margin runs back underneath the
frame and cutting it by column leaves half a number. A bare number counts as a precursor only when
its line of text reaches outside the frame — inside the chart, a bare number is a peak label and
must never be mistaken for one.

The text itself arrives badly damaged, and the parser is built around that rather than against it.
`MS_20230126_691.d: +MS2(275.0485), 40.0eV, 2.48min #763` comes off the page as
`lH1OHS. MS20230126691d+MS2I27S048Sl.40O6V.248BlM#763`. Every decimal point, underscore and dot is
gone; O and 0, S and 5, l and 1 and a bracket are the same shape at twelve pixels. So each pattern
spells its numeric positions with a fuzzy digit class and translates only what it captures, which
is how "MS2" keeps its S while "27S048S" becomes 275.0485. The word "min" is matched by its
*shape*, not its letters, because it arrives as BlM, DIH, m-ID, HIH or M1H.

Two glyph ambiguities cannot be settled from pixels at all, so they are settled by chemistry. A
capital O in a printed formula is routinely read as a zero, which turns C12H18N2O into the
perfectly plausible C12H18N20. We enumerate every reading of those characters, weigh each against
the printed precursor, and where no precursor is printed keep the one that could be a molecule at
all: one carbon cannot carry twelve hydrogens, and twelve carbons do not carry twenty nitrogens.

**What is read, and what is worked out.** The brief asks for the fields the picture printed, and
`extract --printed-only` does exactly that and nothing more. By default the reader also fills in a
short list of fields that *follow* from what was printed, and records which ones it did:

- the **precursor**, where none is stated, from the heaviest peak — on the worked example the
  heaviest peak we read is the stated precursor to four decimal places in seven of eight spectra;
- the **adduct**, from the polarity — the organisers' own reference file records [M+H]+ for every
  positive spectrum and [M-H]- for every negative one;
- the **polarity**, where a formula and a precursor are both printed but no sign is, because a
  protonated molecule is 1.0073 heavier than the neutral and a deprotonated one 1.0073 lighter;
- the **collision energy, ionisation and source file** of a stacked figure's other panels, since
  they are one acquisition. Polarity and precursor are deliberately *not* shared this way: example
  0004 prints a positive and a negative panel in the same figure.

On the worked example every one of those additions is correct. They are listed in the report under
`derived_fields` so that nothing presents an inference as a reading.

### Our own character recogniser

The brief rules out handing the images to a general-purpose model, and rewards building your own
extractor. We did not use an off-the-shelf OCR engine either.

These figures are computer-drawn, so every character is a clean glyph from one of a handful of
standard fonts. We render each candidate character from those same fonts, at the exact size of the
mark on the page, and score how well the two line up. It needs no trained model, no downloads, and
nothing on the internet — and it is more accurate on twelve-pixel digits than a general OCR engine,
because it knows the fonts in advance.

Two things it has to handle. At that size a capital **O** and a zero are the same shape, and so are
**S** and 5, and a bracket and a lowercase L. So every pattern that looks for a number says which
positions are numeric, and only those get rewritten — which is why `MS2` keeps its S while
`27S048S` becomes 275.0485. And neighbouring digits often touch and arrive as one blob; since
digits are all the same width, a blob much wider than its neighbours is cut into that many pieces.

### Two sanity checks the physics gives us for free

A reader that cannot be checked against an answer key can still be checked against chemistry, and
two facts are strong enough to find real faults in 1,995 spectra.

**A parent ion has to be a mass.** Nothing in this pile is a product ion of anything above a few
thousand daltons. So a header that parses to 40,511,801 Da is not a misread mass, it is two numbers
printed with no gap between them and one surviving decimal point. These figures print four decimal
places, so the run of digits is cut so that the part before the cut ends four digits after its own
point, and the result is kept only if it is a mass at all. The same range test refuses to *infer* a
parent ion from the heaviest labelled peak when that peak is tens of thousands of daltons, because
the axis behind it is plainly wrong and writing the number down would be worse than writing nothing.

**A fragment cannot outweigh the parent it came from.** So where the figure *prints* a precursor and
the axis we fitted puts peaks well above it, the axis is wrong, not the chemistry. The axis is
refitted on the printed labels alone and the new fit is kept only if the contradiction disappears.
Note the asymmetry, which is deliberate: this test throws away an axis we fitted, never a candidate
answer. A spectrum we still cannot fit keeps its peaks and is simply more likely to be called
ambiguous.

---

## Job 2 — naming the molecules

We are given a reference library of **156,514 spectra** whose structures are known. If a spectrum
in the pile fragments the same way as one in the library, it is the same molecule.

Comparing one spectrum against 156,514 is slow if done one at a time, so the whole library is
flattened into a single list of peaks sorted by mass. Looking up one of our peaks is then a binary
search, and a whole spectrum is matched against the entire library in about **twenty
milliseconds**. The best few hundred are then scored properly, pairing up peaks one-to-one and
measuring how similar the two patterns are.

**Two shortlists, because one of them is blind.** The obvious similarity measure is an
intensity-weighted cosine, and on its own it is badly misleading on these spectra. Most figures are
dominated by a single base peak, so any library entry that shares that one peak scores about 0.99
and everything else in the spectrum stops mattering. Spectrum 0001 is the case that showed it: it
has four peaks, and the cosine ranked an entry sharing two of them at 0.969, while one entry of the
156,514 explains **all four to within 0.0002 m/z** and was never looked at. So a second shortlist
runs alongside the first, counting — unweighted, so a weak diagnostic peak counts as much as the
base peak — how many of our peaks a library entry explains to within 0.01 m/z. An entry that
explains the whole spectrum tightly earns a bonus of up to half the final score, which is enough to
beat a broad approximate match but not enough to promote something the cosine rejects outright.
0001 now comes out as the entry that explains it. This is on by default; `--no-precise` restores the
cosine-only behaviour, and the two can be compared on any spectrum.

Acceptance and ranking are deliberately separate. A match is *accepted* on the cosine, so the
coverage channel can never introduce an answer the spectra do not support; it only reorders answers
already on the table. And because the same molecule often has several library entries, candidates
are grouped by the first 14 characters of their InChIKey — the skeleton the submission is scored on
— before the margin to the runner-up is measured, so two entries for the same compound are not
mistaken for a close contest.

**The parent ion, which turns out to be the strongest single thing we read.** Where a figure prints
no precursor mass, the heaviest *labelled* peak is usually the surviving parent, and the library
records a precursor for most of its entries. We used to treat a precursor we worked out as a weak
hint, on the grounds that it carries the axis error — and the axis error is real, 0.15 m/z at the
median. But when a mass we read agrees with a library entry's own recorded parent to **four decimal
places**, the axis error did not happen, and that is a different kind of evidence. So the agreement
is graded: within 0.02, a worked-out precursor is worth nearly as much as a printed one; out to 0.4
it is worth a quarter of that; beyond that, nothing either way.

This is what the parent ion can and cannot do. It cannot separate isomers, because isomers share a
parent — caffeine and isocaffeine both sit at 195.0877 and the fragmentation has to decide. What it
can do is throw out an explanation that is not physically possible: a library entry whose parent is
474 or 625 cannot be a spectrum of a molecule whose heaviest observed ion is 181 or 271, however
well its fragments happen to line up. On the worked example that one change took the identification
from 2 of 7 correct to 4 of 7, and it is also why a library entry recording exactly the parent we
read is now accepted even on a middling cosine, rather than losing to a candidate structure that
needed an unusual adduct to reach the same mass.

**A precursor the figure printed, and whether we can corroborate it.** Nothing read off a picture is
allowed to exclude a library entry — a header field our recogniser misread would otherwise throw the
right answer away silently, which is exactly what an earlier build of this did. There is one
exception, and it is narrow. Where a *second, independent* reading of the page agrees with the
printed precursor — a peak drawn inside the plot at that same mass, meaning the precursor ion
survived the collision cell, or the printed molecular formula whose own mass fits the printed
precursor under a common adduct — then two separate marks on the page agree, and for both readings
to be wrong in the same way takes a coincidence rather than a misread. On that subset the precursor
excludes: a molecule that cannot produce that mass is not an explanation of the spectrum. Where it
leaves nothing, the call falls through to the candidate structures as a weak library match does, so
the row is still filled. On every other printed precursor the header is the only witness and it only
ranks. Measured: our calls that contradict a doubly-confirmed printed precursor went from 28 to 5.

Aspirin and 3-hydroxybenzoic acid are the same story in miniature: they share their small fragments
and differ only in the parent they came from.

**The molecules that are not in the library.** The brief says some compounds only match structures
we have no spectra for, and it provides 1,500 such candidate structures. We checked: not one of
them appears in the reference library, so they are a genuinely separate pool.

For those we predict the spectrum instead of looking it up. Break the molecule along its single
bonds the way a collision cell would, in every combination of one or two breaks; work out what each
piece weighs, allowing for the hydrogen atoms that shuffle during fragmentation; and ask which
candidate structure explains most of what we actually measured. The candidate's own mass has to
match the parent ion too, which narrows 1,500 structures down to a handful before any of that runs.

---

## Job 2b — the fields the identification implies

A separate stage, `biohack refine`, and a short one. The figures print a precursor far more often
than they print a polarity, but once a spectrum has a structure the polarity stops being a guess
and becomes arithmetic: the match's neutral mass against the printed precursor gives the adduct,
and the adduct gives the sign. It only acts where the identification scored 0.70 or better and
where exactly one single-charge adduct reconciles the two masses, and it is a stage of its own so
that `extract` can still be said to write only what it read.

## Job 3 — finding the binders

Five proteins, five binders hidden in the pile. From their sequences the five are the classic
antibacterial targets — dihydrofolate reductase, dihydropteroate synthase, DNA gyrase B, a
TetR-family regulator, and peptide deformylase — but that only tells us the answers are plausible;
it does not tell us which picture they came from, which is what is actually being asked.

Every molecule we identified is docked into all five binding pockets with AutoDock Vina: the
software tries thousands of orientations of the molecule inside the pocket and scores how well it
fits. A quick pass covers all of them, then the best few are re-docked slowly and carefully.

Two refinements. Raw docking scores reward sheer size — a big floppy molecule fills a pocket and
scores well without binding anything in real life — so the ranking blends the score with **ligand
efficiency**, the score per atom. And because the candidate structures are, by construction, the
molecules the organisers hid where no library spectrum could find them, every candidate match gets
the careful second pass regardless of what the quick screen made of it.

Three guesses are allowed per protein and a wrong one costs nothing, so the second guess goes to
whichever pool — reference library or candidate list — the first guess did not come from, and no two
ranks name the same spectrum. Rank 1 is worth double, so the five leaders are not chosen one target
at a time: they are solved as a single assignment, five *different* molecules with three from the
library and two from the candidates, which is the split the organisers described. Choosing target by
target instead lets one promiscuous molecule lead three proteins and be wrong for two of them.

The best-scoring molecule for each protein is written out as a 3-D pose, in the protein's own
coordinate frame.

We also built and measured a prior that favours each family's known pharmacophore, and then took
it out of this repository rather than ship it switched off. REPORT.md section 2d says why, and what
it was worth.

---

## What the pipeline never does

- It never goes on the internet. Not during the run, not to fetch a model, not to look anything up.
- It never shows an image to a language model.
- It never writes down a header field the picture did not print, unless the field is listed in the
  report as derived (`--printed-only` turns even those off).
- Nothing read off a picture ever *excludes* a candidate answer. A precursor, a polarity or a
  formula can move an answer up or down the ranking; none of them can remove it. That rule was
  learned the hard way: using them as filters cost 38 percentage points of identification accuracy
  in one run.
- A run that is killed does not start over: `extract --cache` keeps one file of results per image,
  so the pipeline resumes at the image it was reading.

Everything it knows, it measured.
