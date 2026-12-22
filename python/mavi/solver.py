"""Harmonic primitives, product-state mean fields and projected VCI."""

from collections import Counter
from dataclasses import dataclass
from math import prod

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

from ._core import ProductSpace
from .pes import CM


@dataclass
class Operator:
    sizes: tuple
    terms: list

    @classmethod
    def harmonic_basis(cls, pes, size=8):
        sizes = (size,) * pes.modes if isinstance(size, int) else tuple(size)
        if len(sizes) != pes.modes or min(sizes) < 1:
            raise ValueError("one positive basis size per mode required")
        terms = []
        powers = {}
        for i, (w, n) in enumerate(zip(pes.frequencies, sizes)):
            terms.append((w, {i: np.diag(np.arange(n) + 0.5)}))
            degrees = {
                key.count(i)
                for key, c in pes.terms.items()
                if c and i in key and key != (i, i)
            }
            if degrees:
                off = np.sqrt(np.arange(1, n + max(degrees)) / (2 * w))
                q = np.diag(off, 1) + np.diag(off, -1)
                for d in degrees:
                    a = np.linalg.matrix_power(q, d)[:n, :n]
                    powers[i, d] = (a + a.T) / 2
        for key, c in pes.terms.items():
            if c and not (len(key) == 2 and key[0] == key[1]):
                terms.append((c, {i: powers[i, d] for i, d in Counter(key).items()}))
        return cls(sizes, terms)

    def rotate(self, modals):
        return Operator(
            self.sizes,
            [
                (c, {i: modals[i].T @ a @ modals[i] for i, a in ops.items()})
                for c, ops in self.terms
            ],
        )

    def vscf(self, tol=1e-10, maxiter=100):
        """Ground-state VSCF. Return energy and the optimized modal basis."""
        u = [np.eye(n) for n in self.sizes]
        active = [
            [(c, ops) for c, ops in self.terms if i in ops] for i in range(len(u))
        ]

        def expectation(i, a):
            return u[i][:, 0] @ a @ u[i][:, 0]

        previous = np.inf
        for _ in range(maxiter):
            change = 0.0
            for i, terms in enumerate(active):
                f = sum(
                    c
                    * ops[i]
                    * prod(expectation(j, a) for j, a in ops.items() if j != i)
                    for c, ops in terms
                )
                _, v = eigh(f)
                old, new = u[i][:, 0], v[:, 0]
                change = max(change, np.linalg.norm(new - np.dot(old, new) * old))
                u[i] = v
            energy = sum(
                c * prod(expectation(i, a) for i, a in ops.items())
                for c, ops in self.terms
            )
            if abs(previous - energy) < tol and change < tol:
                return energy, u
            previous = energy
        raise RuntimeError("VSCF did not converge")

    def project(self, total, active=None, max_quanta=None, *, max_states=None):
        """Cap total quanta, excited modes and individual occupations separately."""
        if max_quanta is not None and max_quanta < 0:
            raise ValueError("negative occupation limit")
        sizes = (
            self.sizes
            if max_quanta is None
            else tuple(min(n, max_quanta + 1) for n in self.sizes)
        )
        raw = [
            (
                c,
                [
                    (i, a[: sizes[i], : sizes[i]].tolist())
                    for i, a in sorted(ops.items())
                ],
            )
            for c, ops in self.terms
        ]
        return ProductSpace(
            sizes, total, len(self.sizes) if active is None else active, raw, max_states
        )


@dataclass
class Spectrum:
    energies: np.ndarray
    vectors: np.ndarray
    residuals: np.ndarray

    @property
    def transitions(self):
        return (self.energies[1:] - self.energies[0]) * CM


def vci(space, roots=5, tol=1e-11):
    """Lowest roots in hartree. Full diagonalization only for tiny full spectra."""
    n = len(space)
    if not 1 <= roots <= n:
        raise ValueError("roots must be within the projected space")
    h = LinearOperator((n, n), matvec=lambda x: space.matvec(x.ravel()), dtype=float)
    if roots == n:
        if n > 512:
            raise ValueError("request fewer roots for large spaces")
        e, v = eigh(h @ np.eye(n))
    else:
        e, v = eigsh(
            h, k=roots, which="SA", tol=tol, v0=np.random.default_rng(0).normal(size=n)
        )
    return Spectrum(e, v, np.linalg.norm(h @ v - v * e, axis=0))
