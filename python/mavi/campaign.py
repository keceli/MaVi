"""Small single-method energy campaigns. Optional ASE and PyArrow dependencies."""

from hashlib import sha256
from itertools import combinations, product
from math import prod

import numpy as np
from scipy.constants import physical_constants
from scipy.linalg import lstsq

from .pes import Q_UNIT, ForceField

EV = physical_constants["Hartree energy in eV"][0]


def cut_grid(modes, nodes, order=2):
    """Unique anchored cuts. Nodes are shared across modes, in atomic units."""
    nodes = np.unique(np.asarray(nodes, float))
    nodes = nodes[nodes != 0]
    if not 1 <= order <= modes or not len(nodes) or not np.isfinite(nodes).all():
        raise ValueError("invalid cut order or grid")
    yield np.zeros(modes)
    for degree in range(1, order + 1):
        for subset in combinations(range(modes), degree):
            for point in product(nodes, repeat=degree):
                q = np.zeros(modes)
                q[list(subset)] = point
                yield q


class Campaign:
    """One immutable displacement set for a caller-specified calculator profile."""

    def __init__(self, atoms, modes, points, profile):
        self.atoms = atoms.copy()
        self.modes = np.array(modes, float)
        self.q = np.array(list(points), float)
        if (
            not profile
            or np.any(atoms.pbc)
            or self.modes.shape != (len(self.modes), len(atoms), 3)
            or self.q.ndim != 2
            or self.q.shape[1] != len(self.modes)
            or not np.isfinite(self.q).all()
            or not np.isfinite(self.modes).all()
        ):
            raise ValueError(
                "expected finite molecular modes, displacements and a method profile"
            )
        self.profile = profile
        self.xyz = {}
        for q in self.q:
            geom = self.geometry(q)
            lines = [
                f"{s} " + " ".join(format(v, ".17g") for v in r)
                for s, r in zip(geom.get_chemical_symbols(), geom.positions)
            ]
            xyz = f"{len(geom)}\nMaVi\n" + "\n".join(lines) + "\n"
            uid = sha256((profile + "\0" + xyz).encode()).hexdigest()
            if uid in self.xyz:
                raise ValueError("repeated geometry")
            self.xyz[uid] = xyz

    def geometry(self, q):
        geom = self.atoms.copy()
        geom.set_positions(
            geom.positions + Q_UNIT * np.einsum("i,iaj->aj", q, self.modes),
            apply_constraint=False,
        )
        return geom

    def evaluate(self, calculator):
        """Reuse an ASE calculator serially. Return absolute energies in hartree."""
        values = []
        for q in self.q:
            atoms = self.geometry(q)
            atoms.calc = calculator
            values.append(atoms.get_potential_energy(apply_constraint=False) / EV)
        return np.asarray(values)

    def export(self, path):
        import pyarrow as pa
        import pyarrow.parquet as pq

        pq.write_table(
            pa.table(
                {
                    "point_id": list(self.xyz),
                    "geometry": list(self.xyz.values()),
                    "q": self.q.tolist(),
                    "profile": [self.profile] * len(self.q),
                }
            ),
            path,
        )

    def collect(self, rows):
        """Join one matching IQC run by stable IDs, never by completion order."""
        done = {}
        for row in rows:
            if (
                row.get("error")
                or row.get("single_error")
                or row.get("parsl_retries_exhausted")
            ):
                continue
            uid = row["unique_name_base"]
            energy = float(row["energy_eV"]) / EV
            if (
                uid not in self.xyz
                or not np.isfinite(energy)
                or done.setdefault(uid, energy) != energy
            ):
                raise ValueError(f"unexpected or conflicting result {uid}")
        missing = self.xyz.keys() - done.keys()
        if missing:
            raise ValueError(f"{len(missing)} missing successful evaluations")
        return np.array([done[k] for k in self.xyz])

    def fit(self, energies, keys):
        """Fit a user-specified Taylor expansion via scaled least squares."""
        y = np.asarray(energies, float)
        keys = list(keys)
        if y.shape != (len(self.q),) or not np.isfinite(y).all() or not keys:
            raise ValueError("expected finite energies and polynomial terms")
        scale = np.max(abs(self.q), axis=0)
        scale[scale == 0] = 1
        x = self.q / scale
        design = np.column_stack(
            [np.ones(len(x))] + [x[:, key].prod(axis=1) for key in keys]
        )
        coef, _, rank, _ = lstsq(design, y - y[0])
        if rank != design.shape[1]:
            raise ValueError("grid does not determine requested polynomial")
        return ForceField(
            x.shape[1],
            {key: c / prod(scale[i] for i in key) for key, c in zip(keys, coef[1:])},
            coef[0] + y[0],
        )
