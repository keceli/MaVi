from pathlib import Path

import numpy as np
import pytest
from mavi import ForceField, Operator, selected_vci, vci


def test_multiroot_caps_and_pt2():
    h = Operator.harmonic_basis(
        ForceField.read(Path(__file__).parents[1] / "test/001.hs")
    )
    caps = {"total": 8, "active": 2, "max_quanta": 6}
    full = h.project(**caps)
    states = list(map(tuple, full.states()))
    # Small explicit reference in the original product ordering.
    matrix = np.column_stack([full.matvec(x) for x in np.eye(len(full))])
    exact = np.linalg.eigvalsh(matrix)[:4]
    r = selected_vci(h, **caps, roots=4, threshold=1e-4)
    assert r.dimensions[0] == 4 and r.dimensions[-1] < len(full)
    assert all(b > a for a, b in zip(r.dimensions, r.dimensions[1:]))
    inside = [states.index(tuple(s)) for s in r.space.states()]
    outside = np.setdiff1d(np.arange(len(full)), inside)
    coupling = matrix[np.ix_(outside, inside)] @ r.spectrum.vectors
    gap = r.spectrum.energies[None, :] - np.diag(matrix)[outside, None]
    np.testing.assert_allclose(
        r.correction, (coupling**2 / gap).sum(axis=0), atol=1e-15
    )
    assert np.all(r.spectrum.energies >= exact - 1e-12)
    assert np.all(abs(r.corrected_energies - exact) < abs(r.spectrum.energies - exact))
    complete = selected_vci(h, **caps, roots=4, threshold=0)
    np.testing.assert_allclose(complete.spectrum.energies, exact, atol=1e-12, rtol=0)
    np.testing.assert_allclose(complete.correction, 0, atol=1e-14)


def test_sum_before_selection_and_intruder():
    # Two terms cancel for 0->1. The remaining 0->2 coupling is resonant.
    op = Operator(
        (3,),
        [
            (1.0, {0: np.array([[0.0, 1.0, 0.1], [1.0, 1.0, 0.0], [0.1, 0.0, 0.0]])}),
            (-1.0, {0: np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])}),
        ],
    )
    opts = {"total": 2, "seed_total": 0, "threshold": 0.2}
    r = selected_vci(op, **opts)
    assert r.dimensions == (1, 2)
    assert r.space.states() == [[0], [2]]
    assert r.spectrum.energies[0] == pytest.approx(-0.1)
    no_pt = selected_vci(op, **opts, pt2=False)
    assert no_pt.dimensions == (1,) and no_pt.correction is None
    with pytest.raises(ValueError, match="max_states"):
        selected_vci(op, **opts, max_states=1)
    with pytest.raises(RuntimeError, match="converge"):
        selected_vci(op, **opts, maxiter=1)


def test_modal_selection():
    p = ForceField(2, {(0, 0): 0.5, (1, 1): 1.2, (0, 1): 0.1, (0, 0, 1, 1): 0.03})
    h = Operator.harmonic_basis(p, (5, 4))
    modal = h.rotate(h.vscf()[1])
    r = selected_vci(modal, total=5, roots=2, threshold=1e-12)
    np.testing.assert_allclose(
        r.spectrum.energies, vci(modal.project(5), 2).energies, atol=1e-11
    )
    with pytest.raises(ValueError, match="seed_total"):
        selected_vci(modal, total=5, roots=4, threshold=0)


def test_seed_guard():
    # Guard construction before materializing this 2**40 seed.
    h = Operator.harmonic_basis(ForceField(40, {(i, i): 0.5 for i in range(40)}), 2)
    with pytest.raises(ValueError, match="seed exceeds"):
        selected_vci(h, total=40, seed_total=40, threshold=0.1, max_states=20)
