from unittest.mock import patch
import unittest
import tempfile
from pathlib import Path

from psi4_ligands import binding
from psi4_ligands.binding import AtomCoord, BoxBounds


PDB_TEXT = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       0.500   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       1.000   0.000   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.200   0.000   0.000  1.00 20.00           O
ATOM      5  N   GLY A   2      10.000   0.000   0.000  1.00 20.00           N
ATOM      6  CA  GLY A   2      10.500   0.000   0.000  1.00 20.00           C
ATOM      7  C   GLY A   2      11.000   0.000   0.000  1.00 20.00           C
ATOM      8  O   GLY A   2      11.200   0.000   0.000  1.00 20.00           O
END
"""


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


class ProteinSelectionTests(unittest.TestCase):
    def test_select_protein_box_bounds_uses_explicit_bounds(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pdb_path = Path(tmpdir) / "protein.pdb"
            pdb_path.write_text(PDB_TEXT)

            box = binding.select_protein_box_bounds(
                str(pdb_path),
                BoxBounds(
                    x_min=-1.0,
                    x_max=2.0,
                    y_min=-1.0,
                    y_max=1.0,
                    z_min=-1.0,
                    z_max=1.0,
                ),
                cap_residues=False,
            )

        self.assertEqual([residue.resseq for residue in box.residues], [1])
        self.assertEqual(len(box.cap_atoms), 0)

    def test_select_protein_contact_shell_uses_distance_cutoff(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pdb_path = Path(tmpdir) / "protein.pdb"
            pdb_path.write_text(PDB_TEXT)

            box = binding.select_protein_contact_shell(
                str(pdb_path),
                [AtomCoord("C", 10.6, 0.0, 0.0)],
                cutoff_angstroms=0.75,
                cap_residues=False,
            )

        self.assertEqual([residue.resseq for residue in box.residues], [2])
