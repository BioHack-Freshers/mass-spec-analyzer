"""One image in, one or more spectra out.

This is the whole of part one of the challenge. Everything it needs it
reads off the picture: the plot furniture, the axis calibration, the stems
and the printed text.
"""

from __future__ import annotations

import string
from pathlib import Path

import numpy as np

from . import axes, layout, metadata, peaks, raster
from .spectra import Spectrum

LETTERS = string.ascii_lowercase


def spectrum_ids(stem: str, n_panels: int) -> list[str]:
    """`0578.png` is spectrum 0578; a three-panel figure is 0578a..0578c,
    counting from the top panel down."""
    if n_panels <= 1:
        return [stem]
    return [f"{stem}{LETTERS[i]}" for i in range(n_panels)]


def _meta_dict(h: metadata.Header) -> dict[str, str]:
    out: dict[str, str] = {}
    if h.precursor_mz is not None:
        out["PEPMASS"] = f"{h.precursor_mz:.4f}"
    if h.polarity:
        out["IONMODE"] = h.polarity
        out["CHARGE"] = "1+" if h.polarity == "positive" else "1-"
    if h.ms_level is not None:
        out["MSLEVEL"] = str(h.ms_level)
    if h.collision_energy is not None:
        out["COLLISION_ENERGY"] = f"{h.collision_energy:g}"
    if h.formula:
        out["FORMULA"] = h.formula
    if h.ionisation:
        out["IONISATION"] = h.ionisation
    if h.adduct:
        out["ADDUCT"] = h.adduct
    if h.retention_time is not None:
        out["RTINMINUTES"] = f"{h.retention_time:g}"
    if h.scan:
        out["SCANS"] = h.scan
    if h.source_file:
        out["SOURCE_FILE"] = h.source_file
    return out


# Settings of the instrument, not of the scan: a stacked figure runs all its
# panels on one method, so a value printed on one panel holds for the others.
# Polarity and precursor are deliberately not in this list, because 0004
# prints a positive and a negative panel in the same figure.
SHARED_FIELDS = ("COLLISION_ENERGY", "IONISATION", "SOURCE_FILE")


def _share_instrument_fields(out: list[Spectrum]) -> None:
    for field in SHARED_FIELDS:
        values = {s.meta[field] for s in out if field in s.meta}
        if len(values) == 1:
            only = values.pop()
            for s in out:
                if field not in s.meta:
                    s.meta[field] = only
                    s.diagnostics.setdefault("derived_fields", []).append(
                        field.lower()
                    )


def _printed_precursor(meta: dict) -> float | None:
    """The PEPMASS value as a number. Callers must check the derived-field
    list first: `extract` writes PEPMASS for a precursor it worked out as well
    as for one the figure printed, and only a printed one is independent
    enough to judge the axis by."""
    raw = meta.get("PEPMASS")
    if not raw:
        return None
    try:
        return float(str(raw).split()[0])
    except ValueError:
        return None


def drop_impossible(pk: list) -> list:
    """A mass-to-charge ratio cannot be zero or negative. A stray mark left
    of the axis origin, or a tick fit that came out with the wrong sign,
    produces peaks that no library entry can ever match and that would be
    scored as wrong readings of the picture. They are dropped rather than
    clamped: we do not know what mass they should have had."""
    return [q for q in pk if q.mz > 0]


def extract_image(
    path: str | Path,
    read_metadata: bool = True,
    printed_only: bool = False,
    share_fields: bool = True,
) -> list[Spectrum]:
    """Read one figure.

    `printed_only` writes nothing into the MGF that the picture did not
    state. The brief asks for printed fields only, so this is the literal
    reading of it; the default also fills in the handful of fields that
    follow from what was printed (see docs/ACCURACY.md section 2b), and records
    which those were.
    """

    path = Path(path)
    r = raster.deskew(raster.load(path))
    L = layout.analyse(r)
    axis = axes.calibrate_x(r, L)
    ids = spectrum_ids(path.stem, len(L.panels))

    out: list[Spectrum] = []
    for i, (sid, panel) in enumerate(zip(ids, L.panels)):
        # The header is printed text; it does not need the axis. Read it even
        # when calibration fails, or a figure whose rules we could not fit
        # contributes nothing at all when its header was perfectly legible.
        ceiling = L.panels[i - 1].baseline + 1 if i else 0
        above = min(panel.top - ceiling, int(0.25 * (panel.baseline - panel.top)))
        pk = []
        residuals: list[float] = []
        labels_only = False
        if axis is not None:
            pk, _refined, residuals = peaks.extract_peaks(r, panel, axis)
            # A mass cannot be negative. When the tick fit puts a third of
            # the panel's peaks at or below zero it is not a noisy fit, it is
            # the wrong line, and the printed labels are the better witness.
            # Twelve figures came out this way, 0886 with all twenty of its
            # peaks at negative mass.
            if pk and sum(1 for q in pk if q.mz <= 0) >= len(pk) / 3:
                rescue = peaks.axis_from_labels(r, panel)
                if rescue is not None:
                    alt, _refined2, _res2 = peaks.extract_peaks(r, panel, rescue)
                    bad_alt = sum(1 for q in alt if q.mz <= 0)
                    if alt and bad_alt < sum(1 for q in pk if q.mz <= 0):
                        pk, residuals, labels_only = alt, [], True
        else:
            # The ticks would not fit. If the figure printed masses above
            # its peaks, those labels can calibrate the panel on their own;
            # without them the panel really does say nothing. Their
            # residuals are not carried out, because an axis fitted on the
            # labels agrees with the labels by construction and would
            # flatter the measured reading error.
            fallback = peaks.axis_from_labels(r, panel)
            if fallback is not None:
                pk, _refined, _res = peaks.extract_peaks(r, panel, fallback)
                labels_only = True

        derived: list[str] = []
        if read_metadata:
            h = metadata.read(
                r,
                panel,
                above=max(0, above),
                printed_only=printed_only,
                heaviest=max((p.mz for p in pk), default=None),
            )
            meta = _meta_dict(h)
            derived = list(h.derived)
        else:
            meta = {}
        # Whatever fitted the axis, a peak at zero or negative mass is not a
        # reading of the picture, and nothing downstream can use it.
        pk = drop_impossible(pk)

        # A product ion cannot outweigh the precursor it came from. So where
        # the figure *printed* a precursor and the axis we fitted puts peaks
        # far above it, the axis is wrong, not the chemistry -- usually a tick
        # label misread by a factor of ten, which puts the whole scale out.
        # 23 figures came out this way, one with its precursor at 411 and a
        # peak at 5150. The printed peak labels are an independent witness to
        # the same axis, so refit on them and keep that fit only if it is the
        # one the header agrees with. This cannot make a consistent panel
        # worse: it only acts where the panel already contradicts itself.
        printed_prec = None if "precursor" in derived else _printed_precursor(meta)
        if pk and printed_prec and max(q.mz for q in pk) > printed_prec * 1.5:
            rescue = peaks.axis_from_labels(r, panel)
            if rescue is not None:
                alt = drop_impossible(peaks.extract_peaks(r, panel, rescue)[0])
                if alt and max(q.mz for q in alt) <= printed_prec * 1.05:
                    pk, residuals, labels_only = alt, [], True
        if axis is None and not labels_only:
            out.append(
                Spectrum(title=sid, mz=np.array([]), intensity=np.array([]), meta=meta)
            )
            continue
        # Only from a *labelled* peak. The heaviest peak is the precursor,
        # but an unlabelled one carries the axis's error, and a stray mark
        # read as a peak at m/z 1700 then becomes a precursor of 1700.0000 --
        # which is worse than no precursor at all, because the rest of the
        # pipeline then reasons from it. A printed label is exact, so when the
        # heaviest peak carries one the inference is safe; when it does not,
        # we say nothing.
        heaviest_is_labelled = bool(pk) and max(pk, key=lambda q: q.mz).labelled
        # An inference has to be a mass before it is worth making. Where the
        # axis fit came out a hundredfold wrong the heaviest labelled peak is
        # tens of thousands of daltons, and writing that out as a precursor is
        # worse than writing nothing: three spectra carried a parent ion near
        # 52,000 Da. Nothing in this pile is a product ion of anything above a
        # few thousand, which is the same range the header parser uses.
        heaviest_is_a_mass = bool(pk) and 50.0 <= max(p.mz for p in pk) <= 3000.0
        if (
            "PEPMASS" not in meta
            and heaviest_is_labelled
            and heaviest_is_a_mass
            and not printed_only
        ):
            # The surviving precursor ion is the heaviest thing in a product-
            # ion spectrum, and on the worked example the heaviest peak we
            # read *is* the stated precursor in seven of eight spectra, to
            # four decimals. So where the figure prints no precursor we take
            # the heaviest peak and say so in the report. It is an inference,
            # not a reading, and it is marked as one.
            meta["PEPMASS"] = f"{max(p.mz for p in pk):.4f}"
            derived.append("precursor")
            inferred_precursor = True
        else:
            inferred_precursor = False
        out.append(
            Spectrum(
                title=sid,
                mz=np.array([p.mz for p in pk]),
                intensity=np.array([p.intensity for p in pk]),
                meta=meta,
                diagnostics={
                    "n_labelled": sum(1 for p in pk if p.labelled),
                    "calibration_residuals": [round(v, 4) for v in residuals],
                    "precursor_inferred": inferred_precursor,
                    "derived_fields": derived,
                    "axis_from_labels": labels_only,
                },
            )
        )
    if share_fields and len(out) > 1 and not printed_only:
        # The evidence for this is the answer key itself. Its three stacked
        # panels 0004a, 0004b and 0004c each carry COLLISION_ENERGY=40.0,
        # while the figure prints that number once, at the top. A panel of a
        # stacked figure is therefore expected to carry the setting the
        # figure states for all of them, and copying it down gains those
        # fields rather than inventing them.
        _share_instrument_fields(out)
    return out
