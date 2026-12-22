"""Ground-state XVSCF, modal MP2 and vibrational-only nonresonant VPT2."""

from collections import defaultdict
from itertools import product
from math import prod

import numpy as np

from .solver import Operator


def xvscf(pes, tol=1e-12, maxiter=100):
    """Legacy paired-quartic XVSCF in the input coordinate frame."""
    w0 = pes.frequencies
    pairs = np.zeros((pes.modes, pes.modes))
    for key, c in pes.terms.items():
        if len(key) == 4 and key[0] == key[1] != key[2] == key[3]:
            pairs[key[0], key[2]] = pairs[key[2], key[0]] = c
    w = w0
    for _ in range(maxiter):
        curv = w0**2 + pairs @ (1 / w)
        if np.any(curv <= 0):
            raise ValueError("unstable XVSCF curvature")
        new = np.sqrt(curv)
        if np.max(abs(w - new)) < tol:
            return new.sum() / 2 - (1 / new) @ pairs @ (1 / new) / 8, new
        w = new
    raise RuntimeError("XVSCF did not converge")


def _column(terms, state):
    # Sparse excitation keys combine contributions before squaring.
    h = defaultdict(float)
    for c, ops in terms:
        choices = [np.flatnonzero(a[:, state[i]]) for i, a in ops.items()]
        for indices in product(*choices):
            dest = tuple((i, j) for i, j in zip(ops, indices) if j != state[i])
            h[dest] += c * prod(ops[i][j, state[i]] for i, j in zip(ops, indices))
    return h


def vmp2(modal):
    """Ground energy in converged VSCF modals with a mean-field partition."""
    zero = (0,) * len(modal.sizes)
    column = _column(modal.terms, zero)
    gaps = [np.zeros(n) for n in modal.sizes]
    for c, ops in modal.terms:
        for i, a in ops.items():
            gaps[i] += (
                c
                * (np.diag(a) - a[0, 0])
                * prod(b[0, 0] for j, b in ops.items() if i != j)
            )
    energy = column.pop(())
    for dest, h in column.items():
        if len(dest) == 1:
            if abs(h) > 1e-9:
                raise ValueError("VMP2 requires stationary VSCF modals")
            continue
        gap = sum(gaps[i][j] for i, j in dest)
        if gap <= 1e-12:
            raise ValueError("nonpositive or near-zero modal denominator")
        energy -= h * h / gap
    return energy


def vpt2(pes, state=None, threshold=1e-10):
    """Vibrational VPT2 at a stationary point in normal coordinates (hartree)."""
    if any(
        c and (len(k) == 1 or (len(k) == 2 and k[0] != k[1]))
        for k, c in pes.terms.items()
    ):
        raise ValueError("VPT2 requires zero gradient and diagonal harmonic Hessian")
    state = (0,) * pes.modes if state is None else tuple(state)
    if len(state) != pes.modes or any(
        n < 0 or not isinstance(n, (int, np.integer)) for n in state
    ):
        raise ValueError("invalid occupations")
    w = pes.frequencies
    op = Operator.harmonic_basis(pes, [n + 4 for n in state])
    # Even total degree alone does not imply a diagonal contribution.
    # Cubic terms change parity, quartics can contribute on the diagonal.
    energy = 0.0
    cubic = []
    for c, ops in op.terms:
        energy += c * prod(a[state[i], state[i]] for i, a in ops.items())
    for key, c in pes.terms.items():
        if len(key) > 4 and c:
            raise ValueError("pass a QFF truncated at fourth order")
    # Identify degrees alongside polynomial terms, skipping the harmonic blocks.
    keys = [k for k, c in pes.terms.items() if c and not (len(k) == 2 and k[0] == k[1])]
    for k, term in zip(keys, op.terms[pes.modes :], strict=True):
        if len(k) == 3:
            cubic.append(term)
    for dest, h in _column(cubic, state).items():
        if not h:
            continue
        denom = sum(w[i] * (state[i] - j) for i, j in dest)
        if abs(denom) <= threshold:
            raise ValueError(f"resonant VPT2 denominator for {dest}")
        energy += h * h / denom
    return energy
