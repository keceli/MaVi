"""Small-system validation methods for modal coupled cluster and grid potentials."""

from itertools import combinations
from math import prod

import numpy as np
from scipy.linalg import eigh_tridiagonal, svd
from scipy.optimize import root
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from .solver import Operator


def vcc_reference(operator, order=2, tol=1e-10):
    """Ground-state VCC through given mode rank, using the full product space.

    Intended only for testing future factorized residual kernels. The nonlinear
    solver follows the root accessible from the zero-amplitude reference.
    """
    n = prod(operator.sizes)
    if n > 512 or order < 1:
        raise ValueError("reference VCC needs a positive rank and <=512 products")
    space = operator.project(sum(operator.sizes))
    states = np.array(space.states())
    excited = np.flatnonzero((states != 0).sum(axis=1) <= order)[1:]
    ref = np.zeros(n)
    ref[0] = 1.0
    if not len(excited):
        return space.matvec(ref)[0]
    rows, cols, labels = [], [], []
    for k, dest in enumerate(excited):
        # Each modal excitation |a><0| acts only on unoccupied modes.
        support = states[dest] != 0
        sources = np.flatnonzero(~states[:, support].any(axis=1))
        rows.extend(sources + dest)
        cols.extend(sources)
        labels.extend([k] * len(sources))

    def transformed(t):
        cluster = coo_matrix((t[labels], (rows, cols)), shape=(n, n)).tocsr()
        psi = expm_multiply(cluster, ref)
        return expm_multiply(-cluster, space.matvec(psi))

    solution = root(lambda t: transformed(t)[excited], np.zeros(len(excited)), tol=tol)
    result = transformed(solution.x)
    if not np.max(abs(result[excited])) <= tol:
        raise RuntimeError(f"VCC residual did not converge: {solution.message}")
    return result[0]


def pair_dvr(potential, frequencies, size=9):
    """Harmonic DVR, anchored singles and pairs, exact SVD of each pair grid.

    potential takes a single vector in mass-weighted atomic units and returns
    a scalar in hartree. The output energy origin is potential(0).
    """
    w = np.asarray(frequencies, float)
    if w.ndim != 1 or not w.size or not np.all(np.isfinite(w) & (w > 0)) or size < 2:
        raise ValueError("positive frequencies and at least two nodes required")
    q = np.zeros(len(w))
    origin = potential(q)
    nodes, singles, terms = [], [], []
    for i, omega in enumerate(w):
        grid, u = eigh_tridiagonal(
            np.zeros(size), np.sqrt(np.arange(1, size) / (2 * omega))
        )
        nodes.append(grid)
        v = np.empty(size)
        for k, x in enumerate(grid):
            q[i] = x
            v[k] = potential(q) - origin
        q[i] = 0.0
        singles.append(v)
        # Transform projected kinetic energy, including the last-level boundary.
        off = np.sqrt(np.arange(1, size + 1) / (2 * omega))
        coord = np.diag(off, 1) + np.diag(off, -1)
        kinetic = (
            np.diag(omega * (np.arange(size) + 0.5))
            - 0.5 * omega**2 * (coord @ coord)[:size, :size]
        )
        terms.append((1.0, {i: u.T @ kinetic @ u + np.diag(v)}))
    for i, j in combinations(range(len(w)), 2):
        cut = np.empty((size, size))
        for a, x in enumerate(nodes[i]):
            q[i] = x
            for b, y in enumerate(nodes[j]):
                q[j] = y
                cut[a, b] = potential(q) - origin - singles[i][a] - singles[j][b]
        q[i] = q[j] = 0.0
        left, s, right = svd(cut, full_matrices=False)
        for k, c in enumerate(s):
            if c:
                terms.append((c, {i: np.diag(left[:, k]), j: np.diag(right[k])}))
    return Operator((size,) * len(w), terms)
