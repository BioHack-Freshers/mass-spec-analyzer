# What would you do without the library?

## 1. A spectrum of a completely novel molecule

A library search can only return something it already holds, so for a genuinely new
molecule the answer has to be built rather than looked up. We would work outwards from
what the figure states to what it merely implies, and stop where the evidence stops.

**What the figure gives you for nothing.** The precursor m/z, the polarity and, on many of
these figures, the molecular formula, printed in the header. Our reader already extracts
all of them. The formula is the single most valuable line on the page: it fixes the atom
count, and with it the degree of unsaturation (rings plus double bonds). Where no formula
is printed, the precursor mass plus the isotope spacing constrains it: at 0.01 m/z
accuracy only a handful of CHNOPS compositions fit a given mass, and the integer part of
the mass defect rules out most of those. That step needs no database at all.

**What the fragments give you.** Every neutral loss is a substructure leaving the
molecule, and the common ones are diagnostic rather than ambiguous: 18.011 water, 17.027
ammonia, 27.995 carbon monoxide, 46.005 formic acid, 42.011 ketene (an acetyl group),
79.957 sulfate, 162.053 a hexose, 176.032 a glucuronide, 146.058 a deoxyhexose. A ladder
of 162.053 losses is a sugar chain; a 14.016 series is a methylene homologue, which is how
you recognise a lipid tail. We already do the forward version of this: our candidate route
breaks every bond of a proposed structure in silico, applies those same neutral losses,
and scores how much of the observed intensity it explains. Run in reverse it is structure
elucidation: enumerate the formulas consistent with each fragment, keep the ones whose
differences are real neutral losses, and assemble the pieces that must be bonded because
a fragment contains both.

**What stays uncertain, and we would say so.** This route gets you a scaffold and a
composition. It does not get you stereochemistry — no MS experiment distinguishes
enantiomers without a chiral separation — and it is weak on where a substituent sits on a
ring, because the isomers fragment almost identically. We would report a structure to the
level the data supports: "a flavone glycoside with a hexose on the 7-position or the
3-position" is an honest answer, and "compound X" would not be.

**What we would ask for next.** MS3 of the two or three largest fragments, to tell which
part of the molecule each loss came from; a high-resolution isotope pattern, which settles
chlorine, bromine and sulfur outright; and if there is any material left, a 1D proton NMR,
which answers the substitution question that MS cannot.

## 2. How would you know you were right?

A proposal is worth as much as the test you are willing to fail it on. Ours are:

**Mass balance.** The proposed formula must match the printed precursor to within the
instrument's accuracy, for a sensible adduct. Our identification step already enforces
this, and since this build a library match whose formula contradicts the printed one needs
a cosine of 0.80 rather than 0.60 before we will call it. This is the cheapest test and it
kills most wrong answers.

**Forward prediction of the whole spectrum, not the peaks you chose.** It is easy to
explain the three largest peaks of anything. We score a candidate on the fraction of total
observed intensity its in-silico fragments account for, so a structure that explains the
base peak and nothing else fails. An unexplained peak carrying 20% of the intensity is a
refutation, not a rounding error.

**An orthogonal measurement.** Retention time is the useful one here and costs nothing: a
polar molecule cannot elute late on a reverse-phase column. Our reader now extracts the
retention time from the header, so a proposed structure whose predicted logP disagrees
with where it actually eluted is suspect even when the fragments fit.

**Independent agreement, deliberately not from the same method.** For the binder step we
rank with AutoDock Vina and then rescore the shortlist with Vinardo, a different scoring
function. Where the two disagree on a molecule we trust neither. The same principle
applies to a structure proposal: if the only evidence is one cosine from one search, it is
one measurement, not a confirmation.

**What would make us abandon a proposal.** A neutral loss the structure cannot produce. A
fragment heavier than the proposed molecule. A formula that needs more hydrogens than its
carbon skeleton can carry — we use exactly that test to decide whether a printed character
is the element oxygen or the digit zero. And a second, equally good candidate: if two
structures explain the data equally well, the honest output is both, or neither, and in
this pipeline a blank and a wrong answer score the same while only one of them is true.
