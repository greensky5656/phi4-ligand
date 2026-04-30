from unittest.mock import patch
import unittest

from psi4_ligands import binding
from psi4_ligands.binding import AtomCoord


class BindingEnergySolventTests(unittest.TestCase):
    def test_binding_energy_preserves_explicit_gas_phase(self):
        solvents = []

        def fake_xtb_energy(coords, method, charge, multiplicity, threads, solvent, solvent_state):
            solvents.append(solvent)
            return float(len(coords))

        with patch.object(binding, "_run_xtb_energy", fake_xtb_energy):
            binding.binding_energy(
                [AtomCoord("C", 0.0, 0.0, 0.0)],
                [AtomCoord("H", 0.0, 0.0, 1.0)],
                method="gfn2-xtb",
                basis="",
                xtb_alpb_solvent=None,
            )

        self.assertEqual(solvents, [None, None, None])

    def test_binding_energy_uses_default_water_when_omitted(self):
        solvents = []

        def fake_xtb_energy(coords, method, charge, multiplicity, threads, solvent, solvent_state):
            solvents.append(solvent)
            return float(len(coords))

        with patch.object(binding, "_run_xtb_energy", fake_xtb_energy):
            binding.binding_energy(
                [AtomCoord("C", 0.0, 0.0, 0.0)],
                [AtomCoord("H", 0.0, 0.0, 1.0)],
                method="gfn2-xtb",
                basis="",
            )

        self.assertEqual(solvents, ["water", "water", "water"])
