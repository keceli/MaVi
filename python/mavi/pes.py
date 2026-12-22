"""Sparse Taylor polynomials in mass-weighted atomic units."""

import re
from collections import Counter
from dataclasses import dataclass
from math import factorial, prod

import numpy as np
from scipy.constants import physical_constants

CM = physical_constants["hartree-inverse meter relationship"][0] / 100
BOHR = physical_constants["Bohr radius"][0] * 1e10
AMU = (
    physical_constants["atomic mass constant"][0]
    / physical_constants["electron mass"][0]
)
Q_UNIT = BOHR / np.sqrt(AMU)  # Angstrom sqrt(amu) per atomic unit


@dataclass
class ForceField:
    """Keys are sorted, repeated zero-based mode indices. Values include factorials."""

    modes: int
    terms: dict[tuple[int, ...], float]
    reference: float = 0.0

    def __post_init__(self):
        if self.modes < 1 or not np.isfinite(self.reference):
            raise ValueError("invalid mode count or energy")
        for key, value in self.terms.items():
            if (
                not key
                or tuple(sorted(key)) != key
                or key[0] < 0
                or key[-1] >= self.modes
                or not np.isfinite(value)
            ):
                raise ValueError(f"invalid polynomial term {key}")

    @property
    def frequencies(self):
        k = np.array([2 * self.terms.get((i, i), 0.0) for i in range(self.modes)])
        if np.any(k <= 0):
            raise ValueError("positive diagonal quadratic derivatives required")
        return np.sqrt(k)

    def __call__(self, q):
        """Relative PES, excluding the electronic reference."""
        q = np.asarray(q, dtype=float)
        if q.shape[-1] != self.modes:
            raise ValueError("wrong displacement dimension")
        return sum(c * q[..., key].prod(axis=-1) for key, c in self.terms.items())

    @classmethod
    def read(cls, path):
        """Read MaVi .hs energy derivatives in hartree, Angstrom and amu."""
        terms = {}
        energy = modes = section = None
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("#"):
                    section = line[1:].split("/")[0].strip()
                    if re.fullmatch(r"\d+MR", section):
                        continue
                    if section == "Geometry":
                        units = "Angs amu1/2"
                    elif section == "Energy":
                        units = "hartree"
                    else:
                        match = re.fullmatch(
                            r"(Gradient|Hessian|Cubic|Quartic)(?:\(([ijkl,]+)\))?",
                            section,
                        )
                        if not match:
                            raise ValueError(f"unknown section {line}")
                        labels = (match[2] or "i").split(",")
                        order = ["Gradient", "Hessian", "Cubic", "Quartic"].index(
                            match[1]
                        ) + 1
                        if len(labels) != order:
                            raise ValueError(f"wrong derivative order {line}")
                        units = (
                            "hartree Angs^-"
                            + str(order)
                            + " amu^-"
                            + ["1/2", "1", "3/2", "2"][order - 1]
                        )
                    if " ".join(line.partition("/")[2].split()) != units:
                        raise ValueError(f"unsupported units {line}")
                    continue
                fields = line.replace("D", "E").replace("d", "e").split()
                if section == "Energy":
                    (energy,) = map(float, fields)
                elif section == "Geometry":
                    if np.any(np.array(fields, float) != 0):
                        raise ValueError("only zero expansion coordinates supported")
                    modes = len(fields)
                else:
                    if (
                        not section
                        or section.endswith("MR")
                        or len(fields) != len(set(labels)) + 1
                    ):
                        raise ValueError(f"unexpected row {line}")
                    indices = dict(
                        zip(dict.fromkeys(labels), map(int, fields[:-1]), strict=True)
                    )
                    if len(set(indices.values())) != len(indices):
                        raise ValueError("duplicate mode in derivative row")
                    key = tuple(sorted(indices[lbl] - 1 for lbl in labels))
                    if key in terms:
                        raise ValueError(f"duplicate derivative {key}")
                    denom = prod(factorial(n) for n in Counter(key).values())
                    terms[key] = float(fields[-1]) * Q_UNIT ** len(key) / denom
        if modes is None or energy is None:
            raise ValueError("missing geometry or reference energy")
        return cls(modes, terms, energy)
