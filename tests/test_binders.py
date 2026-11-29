"""Which molecule leads each target is the highest-value decision the
pipeline makes: rank 1 is worth double and a wrong guess costs nothing.
These tests cover the assignment, which has no ground truth to check
against and so is easy to get quietly wrong.
"""

from __future__ import annotations

import numpy as np
import pytest

# As in test_identify.py: the binder stage imports RDKit, which the
# reader-only install deliberately omits. Skip there instead of breaking
# collection for the tests that do run without it.
pytest.importorskip("rdkit", reason="chemistry stack not installed (see requirements.txt)")

from biohack.cli_bind import Molecule, _choose_leaders, _z  # noqa: E402


def _mol(source: str, spectrum_id: str) -> Molecule:
    return Molecule(
        key=spectrum_id,
        smiles=spectrum_id,
        spectrum_ids=[spectrum_id],
        source=source,
        score=1.0,
    )


def _ranked(rows: list[tuple[str, str, float]]) -> list:
    """rows are (source, spectrum_id, blend); a lower blend ranks better."""
    return [((_mol(s, i), -9.0, None), b, {}) for s, i, b in rows]


def _leaders(ranked: dict, n: int) -> dict[str, tuple[str, str]]:
    out = {}
    for tid, i in _choose_leaders(ranked, n).items():
        mol = ranked[tid][i][0][0]
        out[tid] = (mol.spectrum_ids[0], mol.source)
    return out


FIVE = {
    "1": _ranked([("library", "A", -3.0), ("candidate", "B", -2.0)]),
    "2": _ranked([("library", "C", -2.9), ("candidate", "D", -2.8)]),
    "3": _ranked([("library", "E", -3.1), ("candidate", "F", -1.0)]),
    "4": _ranked([("candidate", "G", -2.5), ("library", "H", -2.4)]),
    "5": _ranked([("candidate", "I", -2.7), ("library", "J", -2.6)]),
}


def test_without_a_constraint_every_target_keeps_its_best():
    assert _leaders(FIVE, -1) == {
        "1": ("A", "library"),
        "2": ("C", "library"),
        "3": ("E", "library"),
        "4": ("G", "candidate"),
        "5": ("I", "candidate"),
    }


def test_the_requested_number_of_candidates_is_met():
    chosen = _leaders(FIVE, 2)
    n = sum(1 for _sid, src in chosen.values() if src.startswith("candidate"))
    assert n == 2


def test_the_constraint_is_paid_for_where_it_costs_least():
    """Targets 4 and 5 already prefer a candidate, so meeting the quota
    should cost nothing. Target 3, whose candidate is far worse, must keep
    its library answer."""
    chosen = _leaders(FIVE, 2)
    assert chosen["3"] == ("E", "library")
    assert chosen["4"][1].startswith("candidate")
    assert chosen["5"][1].startswith("candidate")


def test_a_target_with_no_candidate_is_not_forced():
    ranked = dict(FIVE)
    ranked["4"] = _ranked([("library", "H", -2.4)])
    ranked["5"] = _ranked([("library", "J", -2.6)])
    chosen = _leaders(ranked, 2)
    assert chosen["4"] == ("H", "library")
    assert chosen["5"] == ("J", "library")


def test_unconstrained_candidates_count_as_candidates():
    """`candidate-unconstrained` calls are still answers the library could
    not reach, which is the distinction the quota is about."""
    ranked = {
        "1": _ranked([("library", "A", -3.0)]),
        "2": _ranked([("candidate-unconstrained", "B", -2.0)]),
    }
    chosen = _leaders(ranked, 1)
    assert chosen["2"][1].startswith("candidate")


def test_z_scores_survive_a_constant_column():
    """Every molecule scoring the same must not produce NaNs and wipe out
    the ranking."""
    out = _z(np.array([-7.0, -7.0, -7.0]))
    assert np.all(np.isfinite(out))
    assert np.allclose(out, 0.0)


def _entries(rows: list[tuple[str, str, float]]) -> list:
    return _ranked(rows)


def test_the_three_guesses_hedge_across_the_two_pools():
    """Three guesses are allowed and a wrong one costs nothing, so all three
    must not be spent on the same pool: three of the five hidden binders are
    library compounds and two are only in the candidate list."""
    from biohack.cli_bind import _three_guesses

    entries = _entries([
        ("library", "A", -3.0),
        ("library", "B", -2.9),
        ("library", "C", -2.8),
        ("candidate", "D", -2.0),
    ])
    picked = _three_guesses(entries)
    sids = [e[0][0].spectrum_ids[0] for e in picked]
    assert sids == ["A", "D", "B"]


def test_the_same_spectrum_is_never_guessed_twice():
    from biohack.cli_bind import _three_guesses

    entries = _entries([("library", "A", -3.0), ("library", "A", -2.9),
                        ("library", "B", -2.8)])
    sids = [e[0][0].spectrum_ids[0] for e in _three_guesses(entries)]
    assert sids == ["A", "B"]


def test_one_pool_alone_still_yields_three_guesses():
    from biohack.cli_bind import _three_guesses

    entries = _entries([("library", "A", -3.0), ("library", "B", -2.9),
                        ("library", "C", -2.8), ("library", "D", -2.7)])
    sids = [e[0][0].spectrum_ids[0] for e in _three_guesses(entries)]
    assert sids == ["A", "B", "C"]


def test_one_molecule_cannot_lead_two_proteins():
    """Each protein has its own binder, and docking rewards sheer size, so
    left alone a big flexible molecule leads several targets at once and is
    wrong for all but one of them."""
    promiscuous = [
        ("library", "BIG", -9.0),
        ("library", "A", -3.0),
        ("library", "B", -2.0),
    ]
    ranked = {
        "1": _ranked(promiscuous),
        "2": _ranked([("library", "BIG", -8.9), ("library", "C", -2.5)]),
        "3": _ranked([("library", "BIG", -8.8), ("library", "D", -2.4)]),
    }
    chosen = _leaders(ranked, -1)
    sids = [sid for sid, _src in chosen.values()]
    assert len(set(sids)) == 3  # three proteins, three different answers
    assert sids.count("BIG") == 1  # it may lead one of them, not all three
    # and the target it keeps is chosen to cost the set as little as
    # possible overall, not simply the target where BIG scores best: giving
    # BIG to target 2 and target 1 its own A beats giving BIG to target 1.
    assert chosen["2"] == ("BIG", "library")
    assert chosen["1"] == ("A", "library")


def test_the_split_and_distinctness_hold_together():
    chosen = _leaders(FIVE, 2)
    sids = [sid for sid, _src in chosen.values()]
    assert len(set(sids)) == 5
    assert sum(1 for _s, src in chosen.values() if src.startswith("candidate")) == 2

