"""Export H2 points or compare an IQC JSONL result against ASE."""

import json
import sys
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.emt import EMT
from mavi.campaign import Campaign, cut_grid

atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]])
modes = [[[0, 0, -0.7], [0, 0, 0.7]]]
campaign = Campaign(atoms, modes, cut_grid(1, [-2, -1, 1, 2], order=1), "EMT")
if len(sys.argv) == 1:
    campaign.export("points.parquet")
else:
    for path in sys.argv[1:]:
        with Path(path).open() as data:
            energies = campaign.collect(map(json.loads, data))
        local = campaign.evaluate(EMT())
        np.testing.assert_allclose(local, energies, rtol=0, atol=1e-10)
        print(path, "max difference (hartree)", max(abs(local - energies)))
        fit = campaign.fit(energies, [(0,) * k for k in range(1, 5)])
        print("Taylor coefficients (a.u.)", fit.terms)
