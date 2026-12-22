"""Multiroot heat-bath selection with optional Epstein–Nesbet PT2."""

from dataclasses import dataclass

import numpy as np

from ._core import ProductSpace
from .solver import Spectrum, vci


@dataclass
class SelectedVCI:
    space: ProductSpace
    spectrum: Spectrum
    correction: np.ndarray | None
    dimensions: tuple[int, ...]
    external_count: int

    @property
    def corrected_energies(self):
        if self.correction is None:
            raise ValueError("PT2 was disabled")
        return self.spectrum.energies + self.correction


def selected_vci(
    operator,
    *,
    total,
    threshold,
    roots=1,
    seed_total=1,
    active=None,
    max_quanta=None,
    pt2=True,
    denominator_tol=1e-10,
    max_states=100_000,
    maxiter=30,
    tol=1e-11,
):
    """Grow a capped space from low-quanta products and return converged roots.

    Add a product a if any parent i and root r has |H_ai C_ir| > threshold.
    All thresholds and energy corrections use hartree. The optional second-order
    correction covers excluded products inside the caps. Choose seed_total high
    enough to include all desired symmetry sectors.
    """
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError("threshold must be finite and nonnegative")
    if not np.isfinite(denominator_tol) or denominator_tol < 0:
        raise ValueError("invalid denominator tolerance")
    if min(total, seed_total) < 0 or maxiter < 1 or max_states < 1:
        raise ValueError("invalid selection limits")
    active = len(operator.sizes) if active is None else active
    space = operator.project(
        min(total, seed_total), active, max_quanta, max_states=max_states
    )
    if roots > len(space):
        raise ValueError("increase seed_total to include enough initial states")
    dimensions = []
    for _ in range(maxiter):
        dimensions.append(len(space))
        result = vci(space, roots, tol)
        added, count, correction = space._select(
            result.vectors,
            result.energies.tolist(),
            total,
            active,
            threshold,
            max_states,
            pt2,
            denominator_tol,
        )
        if added == 0:
            return SelectedVCI(
                space,
                result,
                np.asarray(correction) if pt2 else None,
                tuple(dimensions),
                count,
            )
    raise RuntimeError(f"selection did not converge after {maxiter} solves")
