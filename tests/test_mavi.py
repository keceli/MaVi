from itertools import product
from pathlib import Path

import numpy as np
import pytest
from mavi import CM, ForceField, Operator, vci, vmp2, vpt2, xvscf
from scipy.linalg import eigvalsh

HS = Path(__file__).parents[1] / "test" / "001.hs"


def test_legacy():
    p = ForceField.read(HS)
    assert p.reference == pytest.approx(-76.3289924006)
    h = Operator.harmonic_basis(p, 8)
    e, u = h.vscf()
    m = h.rotate(u)
    np.testing.assert_allclose(
        CM * np.array([xvscf(p)[0], e, vmp2(m)]),
        [4710.861274, 4649.748248, 4633.640281],
        atol=0.001,
        rtol=0,
    )
    for op, expected in [(h, 4634.065567), (m, 4634.018703)]:
        space = op.project(8, 2, 6)
        assert len(space) == 97
        r = vci(space)
        assert max(r.residuals) < 1e-10
        assert abs(r.energies[0] * CM - expected) < 0.001
        if op is h:
            np.testing.assert_allclose(
                r.transitions[[0, 2, 3]],
                [1574.670644, 3676.925735, 3787.631135],
                atol=0.001,
                rtol=0,
            )
    with pytest.raises(ValueError, match="gradient"):
        vpt2(p)


def test_independent_dense():
    p = ForceField(2, {(0, 0): 0.5, (1, 1): 2.0, (0, 1): 0.13, (0, 0, 1, 1): 0.02})

    def coordinate(w):
        return np.array([[0, 1, 0], [1, 0, np.sqrt(2)], [0, np.sqrt(2), 0]]) / np.sqrt(
            2 * w
        )

    q, r = coordinate(1), coordinate(2)
    ref = (
        np.diag([1.5, 3.5, 2.5, 4.5])
        + 0.13 * np.kron(q[:2, :2], r[:2, :2])
        + 0.02 * np.kron((q @ q)[:2, :2], (r @ r)[:2, :2])
    )
    h = Operator.harmonic_basis(p, 2)
    for cap in [0, 1, 2]:
        s = h.project(cap)
        idx = [2 * i + j for i, j in product(range(2), repeat=2) if i + j <= cap]
        a = ref[np.ix_(idx, idx)]
        np.testing.assert_allclose(vci(s, len(s)).energies, eigvalsh(a))
        x = np.arange(len(s), dtype=float)
        np.testing.assert_allclose(s.matvec(x), a @ x)
    with pytest.raises(ValueError):
        h.project(1).matvec(np.zeros(5))


def test_parallel_harmonic():
    p = ForceField(12, {(i, i): 0.5 for i in range(12)})
    space = Operator.harmonic_basis(p, 2).project(12)
    assert len(space) == 4096
    x = np.arange(len(space), dtype=float)
    np.testing.assert_allclose(
        space.matvec(x), x * (6 + np.sum(space.states(), axis=1))
    )


def test_vpt():
    p = ForceField(1, {(0, 0): 0.5, (0, 0, 0): 0.1, (0, 0, 0, 0): 0.02})
    assert vpt2(p) == pytest.approx(0.5 + 0.02 * 3 / 4 - 0.1**2 * 11 / 8)
    p = ForceField(2, {(0, 0): 0.5, (1, 1): 2.0, (0, 0, 1): 0.1})
    with pytest.raises(ValueError, match="resonant"):
        vpt2(p, (0, 1))


def test_campaign(tmp_path):
    import pyarrow.parquet as pq
    from ase import Atoms
    from ase.calculators.emt import EMT
    from mavi.campaign import EV, Campaign, cut_grid

    atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]])
    modes = np.array([[[0, 0, -1], [0, 0, 1]]]) / np.sqrt(2 * atoms.get_masses()[0])
    c = Campaign(atoms, modes, cut_grid(1, [-2, -1, 1, 2], 1), "EMT-test")
    energies = c.evaluate(EMT())
    c.export(tmp_path / "points.parquet")
    data = pq.read_table(tmp_path / "points.parquet").to_pylist()
    rows = [
        {"unique_name_base": r["point_id"], "energy_eV": e * EV}
        for r, e in zip(data, energies)
    ]
    np.testing.assert_allclose(c.collect(rows[::-1]), energies)
    with pytest.raises(ValueError, match="missing"):
        c.collect(rows[1:] + [{"parsl_retries_exhausted": True}])
    p = c.fit(energies, [(0,) * k for k in range(1, 5)])
    np.testing.assert_allclose(p(c.q) + p.reference, energies)
    assert energies[0] != energies[1]


def test_cc_reference():
    from mavi.reference import vcc_reference

    p = ForceField(2, {(0, 0): 0.5, (1, 1): 2.0, (0, 1): 0.15, (0, 0, 1, 1): 0.02})
    h = Operator.harmonic_basis(p, 4)
    e, u = h.vscf()
    modal = h.rotate(u)
    assert vcc_reference(modal, 1) == pytest.approx(e, abs=1e-10)
    assert vcc_reference(modal, 2) == pytest.approx(
        vci(h.project(6), 1).energies[0], abs=1e-10
    )


def test_dvr():
    from mavi.reference import pair_dvr

    p = ForceField(2, {(0, 0): 0.5, (1, 1): 2.0, (0, 1): 0.1, (0, 0, 1, 1): 0.005})
    a = Operator.harmonic_basis(p, 12)
    b = pair_dvr(p, p.frequencies, 12)
    np.testing.assert_allclose(
        vci(a.project(22)).energies, vci(b.project(22)).energies, rtol=1e-8
    )
