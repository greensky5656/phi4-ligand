"""Binding energy utilities using Psi4 and xTB."""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

from Bio.PDB import PDBParser
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors


HARTREE_TO_KCAL_MOL = 627.509474
DEFAULT_XTB_ALPB_SOLVENT = "water"


def _guess_element(name: str) -> str:
    name = name.strip()
    if not name:
        return "X"
    if len(name) >= 2 and name[:2].isalpha():
        candidate = name[:2].title()
        if candidate in {
            "Cl",
            "Br",
            "Na",
            "Mg",
            "Al",
            "Si",
            "Ca",
            "Li",
            "Zn",
            "Fe",
            "Cu",
            "Mn",
            "Co",
            "Ni",
        }:
            return candidate
    return name[0].upper()


@dataclass(frozen=True)
class AtomCoord:
    element: str
    x: float
    y: float
    z: float


@dataclass(frozen=True)
class ResidueRef:
    chain_id: str
    hetflag: str
    resseq: int
    icode: str
    resname: str


@dataclass(frozen=True)
class BoxSelection:
    residues: tuple[ResidueRef, ...]
    atoms: tuple[AtomCoord, ...]
    cap_atoms: tuple[AtomCoord, ...]


@dataclass(frozen=True)
class BoxBounds:
    x_min: float
    x_max: float
    y_min: float
    y_max: float
    z_min: float
    z_max: float


@dataclass(frozen=True)
class BindingEnergyBreakdown:
    e_complex_hartree: float
    e_protein_hartree: float
    e_ligand_hartree: float
    dE_bind_hartree: float
    gas_dE_bind_hartree: float
    solvent_correction_hartree: float
    ligand_strain_hartree: float
    entropy_penalty_kcal_mol: float
    interaction_scale: float
    solvent_correction_scale: float
    ligand_strain_scale: float
    calibration_slope: float
    calibration_offset_kcal_mol: float
    dG_uncalibrated_hartree: float
    dG_bind_hartree: float

    @property
    def dG_uncalibrated_kcal_mol(self) -> float:
        return self.dG_uncalibrated_hartree * HARTREE_TO_KCAL_MOL

    @property
    def dG_bind_kcal_mol(self) -> float:
        return self.dG_bind_hartree * HARTREE_TO_KCAL_MOL


def _atom_sort_key(atom) -> tuple:
    chain_id = atom.get_parent().get_parent().id
    residue = atom.get_parent()
    hetflag = residue.get_id()[0]
    resseq = residue.get_id()[1]
    icode = residue.get_id()[2]
    serial = getattr(atom, "serial_number", 0)
    return (chain_id, hetflag, resseq, icode, atom.get_name(), atom.get_altloc(), serial)


def _residue_sort_key(residue) -> tuple:
    chain_id = residue.get_parent().id
    hetflag, resseq, icode = residue.get_id()
    return (chain_id, hetflag, resseq, icode, residue.resname)


def _residue_ref_from_biopython(residue) -> ResidueRef:
    hetflag, resseq, icode = residue.get_id()
    return ResidueRef(
        chain_id=residue.get_parent().id,
        hetflag=hetflag,
        resseq=resseq,
        icode=icode,
        resname=residue.resname,
    )


def _atomcoord_from_biopython(atom) -> AtomCoord:
    element = atom.element.strip() if atom.element else ""
    if not element:
        element = _guess_element(atom.get_name())
    x, y, z = atom.get_coord()
    return AtomCoord(element, float(x), float(y), float(z))


def _find_atom(residue, atom_name: str):
    for atom in residue.get_atoms():
        if atom.get_name().strip() == atom_name:
            return atom
    return None


def _normalized(vector: np.ndarray) -> np.ndarray | None:
    norm = float(np.linalg.norm(vector))
    if norm < 1.0e-8:
        return None
    return vector / norm


def _orthonormal_basis(axis: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.array([1.0, 0.0, 0.0])
    if abs(float(np.dot(axis, reference))) > 0.8:
        reference = np.array([0.0, 1.0, 0.0])
    first = np.cross(axis, reference)
    first = first / np.linalg.norm(first)
    second = np.cross(axis, first)
    second = second / np.linalg.norm(second)
    return first, second


def _tetrahedral_methyl_hydrogens(
    carbon_position: np.ndarray,
    bonded_position: np.ndarray,
    bond_length: float = 1.09,
) -> list[AtomCoord]:
    axis = _normalized(bonded_position - carbon_position)
    if axis is None:
        return []
    first, second = _orthonormal_basis(axis)
    lateral = (2.0 * np.sqrt(2.0)) / 3.0
    hydrogen_positions: list[AtomCoord] = []
    for angle_deg in (0.0, 120.0, 240.0):
        angle = np.deg2rad(angle_deg)
        direction = (
            (-1.0 / 3.0) * axis
            + lateral * (np.cos(angle) * first + np.sin(angle) * second)
        )
        position = carbon_position + direction * bond_length
        hydrogen_positions.append(
            AtomCoord("H", float(position[0]), float(position[1]), float(position[2]))
        )
    return hydrogen_positions


def _amide_hydrogen(
    nitrogen_position: np.ndarray,
    carbonyl_carbon_position: np.ndarray,
    methyl_carbon_position: np.ndarray,
    bond_length: float = 1.01,
) -> list[AtomCoord]:
    direction = _normalized(
        2.0 * nitrogen_position - carbonyl_carbon_position - methyl_carbon_position
    )
    if direction is None:
        return []
    position = nitrogen_position + direction * bond_length
    return [AtomCoord("H", float(position[0]), float(position[1]), float(position[2]))]


def _ace_cap(residue, previous_residue) -> list[AtomCoord]:
    previous_carbon = _find_atom(previous_residue, "C")
    previous_oxygen = _find_atom(previous_residue, "O")
    previous_alpha = _find_atom(previous_residue, "CA")
    if previous_carbon is None or previous_oxygen is None or previous_alpha is None:
        return []

    carbon_position = previous_carbon.get_coord()
    oxygen_position = previous_oxygen.get_coord()
    methyl_position = previous_alpha.get_coord()
    cap_atoms = [
        AtomCoord(
            "C", float(carbon_position[0]), float(carbon_position[1]), float(carbon_position[2])
        ),
        AtomCoord(
            "O", float(oxygen_position[0]), float(oxygen_position[1]), float(oxygen_position[2])
        ),
        AtomCoord(
            "C", float(methyl_position[0]), float(methyl_position[1]), float(methyl_position[2])
        ),
    ]
    cap_atoms.extend(_tetrahedral_methyl_hydrogens(methyl_position, carbon_position))
    return cap_atoms


def _nme_cap(residue, next_residue) -> list[AtomCoord]:
    carbonyl_carbon = _find_atom(residue, "C")
    next_nitrogen = _find_atom(next_residue, "N")
    next_alpha = _find_atom(next_residue, "CA")
    if carbonyl_carbon is None or next_nitrogen is None or next_alpha is None:
        return []

    nitrogen_position = next_nitrogen.get_coord()
    methyl_position = next_alpha.get_coord()
    carbonyl_position = carbonyl_carbon.get_coord()

    cap_atoms = [
        AtomCoord(
            "N", float(nitrogen_position[0]), float(nitrogen_position[1]), float(nitrogen_position[2])
        ),
        AtomCoord(
            "C", float(methyl_position[0]), float(methyl_position[1]), float(methyl_position[2])
        ),
    ]
    cap_atoms.extend(_amide_hydrogen(nitrogen_position, carbonyl_position, methyl_position))
    cap_atoms.extend(_tetrahedral_methyl_hydrogens(methyl_position, nitrogen_position))
    return cap_atoms


def infer_protein_fragment_charge(
    residues: Sequence[ResidueRef],
    capped: bool = True,
) -> int:
    charged_residues = {
        "ARG": 1,
        "ASP": -1,
        "GLU": -1,
        "HIP": 1,
        "HIPH": 1,
        "HSP": 1,
        "LYS": 1,
    }
    charge = sum(charged_residues.get(residue.resname.upper(), 0) for residue in residues)

    if not capped and residues:
        chains = {residue.chain_id for residue in residues}
        charge += len(chains)
        charge -= len(chains)
    return charge


def infer_ligand_formal_charge(sdf_path: str) -> int:
    supplier = Chem.SDMolSupplier(sdf_path, sanitize=True, removeHs=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        raise ValueError(f"No valid molecule found in {sdf_path}")
    return int(Chem.GetFormalCharge(mol))


def infer_ligand_rotatable_bonds(sdf_path: str) -> int:
    supplier = Chem.SDMolSupplier(sdf_path, sanitize=True, removeHs=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        raise ValueError(f"No valid molecule found in {sdf_path}")
    return int(rdMolDescriptors.CalcNumRotatableBonds(mol))


def load_protein_coords(pdb_path: str) -> List[AtomCoord]:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    coords_with_keys = []
    for atom in sorted(structure.get_atoms(), key=_atom_sort_key):
        element = atom.element.strip() if atom.element else ""
        if not element:
            element = _guess_element(atom.get_name())
        x, y, z = atom.get_coord()
        coords_with_keys.append(AtomCoord(element, float(x), float(y), float(z)))
    return coords_with_keys


def _ordered_residues(pdb_path: str):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    return [
        residue
        for residue in sorted(structure.get_residues(), key=_residue_sort_key)
        if list(residue.get_atoms())
    ]


def _box_bounds_from_ligand(
    ligand_coords: Sequence[AtomCoord],
    padding_angstroms: float,
) -> BoxBounds:
    if padding_angstroms < 0:
        raise ValueError("Box padding must be non-negative")
    if not ligand_coords:
        raise ValueError("Ligand coordinates are required for box selection")

    xs = [atom.x for atom in ligand_coords]
    ys = [atom.y for atom in ligand_coords]
    zs = [atom.z for atom in ligand_coords]
    return BoxBounds(
        x_min=min(xs) - padding_angstroms,
        x_max=max(xs) + padding_angstroms,
        y_min=min(ys) - padding_angstroms,
        y_max=max(ys) + padding_angstroms,
        z_min=min(zs) - padding_angstroms,
        z_max=max(zs) + padding_angstroms,
    )


def _complete_selection_from_indices(
    ordered_residues,
    selected_indices: set[int],
    cap_residues: bool,
    description: str,
) -> BoxSelection:
    bridged_indices = set(selected_indices)
    for index in sorted(selected_indices):
        if index + 2 in selected_indices:
            bridged_indices.add(index + 1)
    selected_indices = bridged_indices

    selected_residues = []
    selected_atoms: list[AtomCoord] = []
    cap_atoms: list[AtomCoord] = []
    for index, residue in enumerate(ordered_residues):
        if index not in selected_indices:
            continue

        previous_selected = index - 1 in selected_indices
        next_selected = index + 1 in selected_indices

        if cap_residues and index > 0 and not previous_selected:
            new_cap_atoms = _ace_cap(residue, ordered_residues[index - 1])
            cap_atoms.extend(new_cap_atoms)
            selected_atoms.extend(new_cap_atoms)

        atoms = sorted(residue.get_atoms(), key=_atom_sort_key)
        selected_atoms.extend(_atomcoord_from_biopython(atom) for atom in atoms)

        if cap_residues and index + 1 < len(ordered_residues) and not next_selected:
            new_cap_atoms = _nme_cap(residue, ordered_residues[index + 1])
            cap_atoms.extend(new_cap_atoms)
            selected_atoms.extend(new_cap_atoms)

        selected_residues.append(_residue_ref_from_biopython(residue))

    if not selected_atoms:
        raise ValueError(f"No protein residues found for {description}")

    return BoxSelection(
        residues=tuple(selected_residues),
        atoms=tuple(selected_atoms),
        cap_atoms=tuple(cap_atoms),
    )


def select_protein_box_bounds(
    pdb_path: str,
    bounds: BoxBounds,
    cap_residues: bool = True,
) -> BoxSelection:
    ordered_residues = _ordered_residues(pdb_path)

    selected_indices: set[int] = set()
    for index, residue in enumerate(ordered_residues):
        for atom in residue.get_atoms():
            x, y, z = atom.get_coord()
            if (
                bounds.x_min <= float(x) <= bounds.x_max
                and bounds.y_min <= float(y) <= bounds.y_max
                and bounds.z_min <= float(z) <= bounds.z_max
            ):
                selected_indices.add(index)
                break

    return _complete_selection_from_indices(
        ordered_residues,
        selected_indices,
        cap_residues,
        "configured box bounds",
    )


def select_protein_box(
    pdb_path: str,
    ligand_coords: Sequence[AtomCoord],
    padding_angstroms: float,
    cap_residues: bool = True,
) -> BoxSelection:
    bounds = _box_bounds_from_ligand(ligand_coords, padding_angstroms)
    try:
        return select_protein_box_bounds(pdb_path, bounds, cap_residues=cap_residues)
    except ValueError as exc:
        raise ValueError(
            f"No protein residues found within a {padding_angstroms:.3f} A box around the ligand"
        ) from exc


def select_protein_contact_shell(
    pdb_path: str,
    ligand_coords: Sequence[AtomCoord],
    cutoff_angstroms: float,
    cap_residues: bool = True,
) -> BoxSelection:
    if cutoff_angstroms < 0:
        raise ValueError("Contact shell cutoff must be non-negative")
    if not ligand_coords:
        raise ValueError("Ligand coordinates are required for contact-shell selection")

    ordered_residues = _ordered_residues(pdb_path)
    ligand_points = np.array([[atom.x, atom.y, atom.z] for atom in ligand_coords])
    cutoff_squared = cutoff_angstroms * cutoff_angstroms

    selected_indices: set[int] = set()
    for index, residue in enumerate(ordered_residues):
        for atom in residue.get_atoms():
            atom_point = np.array(atom.get_coord(), dtype=float)
            deltas = ligand_points - atom_point
            if bool(np.any(np.sum(deltas * deltas, axis=1) <= cutoff_squared)):
                selected_indices.add(index)
                break

    return _complete_selection_from_indices(
        ordered_residues,
        selected_indices,
        cap_residues,
        f"{cutoff_angstroms:.3f} A contact shell around the ligand",
    )


def psi4_refined_interaction_energy(
    pdb_path: str,
    ligand_coords: Sequence[AtomCoord],
    method: str = "b3lyp",
    basis: str = "6-31g*",
    cutoff_angstroms: float = 3.5,
    cap_residues: bool = True,
    ligand_charge: int = 0,
    multiplicity: int = 1,
    threads: int = 1,
) -> tuple[float, BoxSelection, int]:
    shell = select_protein_contact_shell(
        pdb_path,
        ligand_coords,
        cutoff_angstroms,
        cap_residues=cap_residues,
    )
    protein_charge = infer_protein_fragment_charge(shell.residues, capped=cap_residues)
    complex_charge = protein_charge + ligand_charge
    _e_complex, _e_protein, _e_ligand, delta = binding_energy(
        shell.atoms,
        ligand_coords,
        method=method,
        basis=basis,
        protein_charge=protein_charge,
        ligand_charge=ligand_charge,
        complex_charge=complex_charge,
        multiplicity=multiplicity,
        threads=threads,
        xtb_alpb_solvent=None,
        xtb_alpb_state=None,
    )
    return delta, shell, protein_charge


def load_ligand_coords(sdf_path: str) -> List[AtomCoord]:
    supplier = Chem.SDMolSupplier(sdf_path, sanitize=True, removeHs=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        raise ValueError(f"No valid molecule found in {sdf_path}")
    if mol.GetNumConformers() == 0:
        raise ValueError(f"Ligand in {sdf_path} has no conformers")
    conformer = mol.GetConformer()
    coords: List[AtomCoord] = []
    for atom in mol.GetAtoms():
        pos = conformer.GetAtomPosition(atom.GetIdx())
        coords.append(AtomCoord(atom.GetSymbol(), pos.x, pos.y, pos.z))
    return coords


def _ligand_conformer_coords(
    sdf_path: str,
    max_conformers: int,
    random_seed: int = 61453,
) -> list[list[AtomCoord]]:
    if max_conformers <= 0:
        return []

    supplier = Chem.SDMolSupplier(sdf_path, sanitize=True, removeHs=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        raise ValueError(f"No valid molecule found in {sdf_path}")

    work_mol = Chem.Mol(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    params.pruneRmsThresh = 0.5
    params.numThreads = 0
    conformer_ids = list(AllChem.EmbedMultipleConfs(work_mol, max_conformers, params))
    if not conformer_ids:
        return []

    properties = AllChem.MMFFGetMoleculeProperties(work_mol)
    for conformer_id in conformer_ids:
        if properties is not None:
            AllChem.MMFFOptimizeMolecule(
                work_mol,
                mmffVariant="MMFF94s",
                confId=conformer_id,
                maxIters=200,
            )
        else:
            AllChem.UFFOptimizeMolecule(work_mol, confId=conformer_id, maxIters=200)

    conformers: list[list[AtomCoord]] = []
    for conformer_id in conformer_ids:
        conformer = work_mol.GetConformer(conformer_id)
        coords: list[AtomCoord] = []
        for atom in work_mol.GetAtoms():
            pos = conformer.GetAtomPosition(atom.GetIdx())
            coords.append(AtomCoord(atom.GetSymbol(), pos.x, pos.y, pos.z))
        conformers.append(coords)
    return conformers


def estimate_ligand_strain_energy(
    ligand_sdf_path: str,
    bound_ligand_energy_hartree: float,
    method: str,
    ligand_charge: int,
    multiplicity: int,
    threads: int,
    max_conformers: int = 0,
) -> float:
    if max_conformers <= 0:
        return 0.0

    method_normalized = method.strip().lower()
    if not (method_normalized.endswith("-xtb") or method_normalized == "xtb"):
        raise ValueError("Ligand strain conformer scoring is currently supported for xTB methods")

    conformers = _ligand_conformer_coords(ligand_sdf_path, max_conformers=max_conformers)
    if not conformers:
        return 0.0

    free_ligand_energy = min(
        _run_xtb_energy(
            coords,
            method=method,
            charge=ligand_charge,
            multiplicity=multiplicity,
            threads=threads,
            solvent=None,
            solvent_state=None,
        )
        for coords in conformers
    )
    return max(0.0, bound_ligand_energy_hartree - free_ligand_energy)


def _coords_to_psi4_geometry(coords: Iterable[AtomCoord], charge: int, multiplicity: int) -> str:
    lines = [f"{charge} {multiplicity}"]
    for atom in coords:
        lines.append(f"{atom.element} {atom.x:.8f} {atom.y:.8f} {atom.z:.8f}")
    return "\n".join(lines)


def _coords_to_tblite_inputs(
    coords: Sequence[AtomCoord],
) -> tuple[np.ndarray, np.ndarray]:
    angstrom_to_bohr = 1.8897259886
    numbers = np.asarray(
        [_element_to_atomic_number(atom.element) for atom in coords],
        dtype=np.int32,
    )
    positions = np.asarray(
        [[atom.x, atom.y, atom.z] for atom in coords],
        dtype=float,
    )
    return numbers, positions * angstrom_to_bohr


def _element_to_atomic_number(symbol: str) -> int:
    symbol = symbol.strip().title()
    periodic_table = {
        "H": 1,
        "He": 2,
        "Li": 3,
        "Be": 4,
        "B": 5,
        "C": 6,
        "N": 7,
        "O": 8,
        "F": 9,
        "Ne": 10,
        "Na": 11,
        "Mg": 12,
        "Al": 13,
        "Si": 14,
        "P": 15,
        "S": 16,
        "Cl": 17,
        "Ar": 18,
        "K": 19,
        "Ca": 20,
        "Sc": 21,
        "Ti": 22,
        "V": 23,
        "Cr": 24,
        "Mn": 25,
        "Fe": 26,
        "Co": 27,
        "Ni": 28,
        "Cu": 29,
        "Zn": 30,
        "Ga": 31,
        "Ge": 32,
        "As": 33,
        "Se": 34,
        "Br": 35,
        "Kr": 36,
        "Rb": 37,
        "Sr": 38,
        "Y": 39,
        "Zr": 40,
        "Nb": 41,
        "Mo": 42,
        "Tc": 43,
        "Ru": 44,
        "Rh": 45,
        "Pd": 46,
        "Ag": 47,
        "Cd": 48,
        "In": 49,
        "Sn": 50,
        "Sb": 51,
        "Te": 52,
        "I": 53,
        "Xe": 54,
        "Cs": 55,
        "Ba": 56,
        "La": 57,
        "Ce": 58,
        "Pr": 59,
        "Nd": 60,
        "Pm": 61,
        "Sm": 62,
        "Eu": 63,
        "Gd": 64,
        "Tb": 65,
        "Dy": 66,
        "Ho": 67,
        "Er": 68,
        "Tm": 69,
        "Yb": 70,
        "Lu": 71,
        "Hf": 72,
        "Ta": 73,
        "W": 74,
        "Re": 75,
        "Os": 76,
        "Ir": 77,
        "Pt": 78,
        "Au": 79,
        "Hg": 80,
        "Tl": 81,
        "Pb": 82,
        "Bi": 83,
        "Po": 84,
        "At": 85,
        "Rn": 86,
    }
    if symbol not in periodic_table:
        raise ValueError(f"Unsupported element for xTB: {symbol}")
    return periodic_table[symbol]


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _candidate_psi4_paths() -> list[Path]:
    env_path = os.environ.get("PSI4_PYTHONPATH")
    candidates: list[Path] = []
    if env_path:
        candidates.extend(Path(part) for part in env_path.split(os.pathsep) if part)

    root = _repo_root()
    candidates.extend(
        [
            root / "local" / "psi4" / "lib",
            root / "build" / "psi4" / "stage" / "lib",
        ]
    )
    return candidates


def _ensure_psi4_importable() -> None:
    attempted: list[str] = []
    for candidate in _candidate_psi4_paths():
        if not candidate.exists():
            continue
        candidate_str = str(candidate)
        attempted.append(candidate_str)
        if candidate_str not in sys.path:
            sys.path.insert(0, candidate_str)
        try:
            __import__("psi4")
            return
        except ImportError:
            continue

    attempted_paths = ", ".join(attempted) if attempted else "no local Psi4 paths found"
    raise ImportError(
        "Psi4 is not importable. Build the vendored Psi4 with "
        "`./scripts/bootstrap.sh` or set PSI4_PYTHONPATH. "
        f"Searched: {attempted_paths}"
    )


def _run_xtb_energy(
    coords: Sequence[AtomCoord],
    method: str,
    charge: int,
    multiplicity: int,
    threads: int,
    solvent: str | None = None,
    solvent_state: str | None = None,
) -> float:
    os.environ["OMP_NUM_THREADS"] = str(threads)
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

    try:
        from tblite.interface import Calculator
    except ImportError as exc:
        raise ImportError(
            "GFN-xTB support requires the `tblite` package in the repo venv. "
            "Install prerequisites with `brew install libomp pkgconf`, then install "
            "`tblite` into `.venv311`."
        ) from exc

    method_lookup = {
        "xtb": "GFN2-xTB",
        "gfn1-xtb": "GFN1-xTB",
        "gfn2-xtb": "GFN2-xTB",
        "ipea1-xtb": "IPEA1-xTB",
    }
    method_key = method.strip().lower()
    if method_key not in method_lookup:
        raise ValueError(f"Unsupported xTB method: {method}")

    numbers, positions = _coords_to_tblite_inputs(coords)
    calc = Calculator(
        method_lookup[method_key],
        numbers,
        positions,
        charge=float(charge),
        uhf=max(multiplicity - 1, 0),
    )
    calc.set("verbosity", 0)
    calc.set("max-iter", 1000)
    if solvent is not None:
        if solvent_state is None:
            calc.add("alpb-solvation", solvent)
        else:
            calc.add("alpb-solvation", solvent, solvent_state)
    result = calc.singlepoint()
    return float(result.get("energy"))


def normalize_xtb_alpb_solvent(solvent: str | None) -> str | None:
    if solvent is None:
        return DEFAULT_XTB_ALPB_SOLVENT
    normalized = solvent.strip()
    if not normalized:
        return DEFAULT_XTB_ALPB_SOLVENT
    if normalized.lower() in {"none", "off", "vacuum", "gas"}:
        return None
    return normalized


def binding_energy(
    protein_coords: Iterable[AtomCoord],
    ligand_coords: Iterable[AtomCoord],
    method: str,
    basis: str,
    protein_charge: int = 0,
    ligand_charge: int = 0,
    complex_charge: int | None = None,
    multiplicity: int = 1,
    threads: int = 1,
    xtb_alpb_solvent: str | None = DEFAULT_XTB_ALPB_SOLVENT,
    xtb_alpb_state: str | None = None,
) -> Tuple[float, float, float, float]:
    protein_list = list(protein_coords)
    ligand_list = list(ligand_coords)
    method_normalized = method.strip().lower()
    if complex_charge is None:
        complex_charge = protein_charge + ligand_charge
    xtb_alpb_solvent = (
        normalize_xtb_alpb_solvent(xtb_alpb_solvent)
        if xtb_alpb_solvent is not None
        else None
    )

    if method_normalized.endswith("-xtb") or method_normalized == "xtb":
        e_protein = _run_xtb_energy(
            protein_list,
            method=method,
            charge=protein_charge,
            multiplicity=multiplicity,
            threads=threads,
            solvent=xtb_alpb_solvent,
            solvent_state=xtb_alpb_state,
        )
        e_ligand = _run_xtb_energy(
            ligand_list,
            method=method,
            charge=ligand_charge,
            multiplicity=multiplicity,
            threads=threads,
            solvent=xtb_alpb_solvent,
            solvent_state=xtb_alpb_state,
        )
        e_complex = _run_xtb_energy(
            protein_list + ligand_list,
            method=method,
            charge=complex_charge,
            multiplicity=multiplicity,
            threads=threads,
            solvent=xtb_alpb_solvent,
            solvent_state=xtb_alpb_state,
        )
    else:
        _ensure_psi4_importable()
        import psi4

        protein_geom = _coords_to_psi4_geometry(
            protein_list, protein_charge, multiplicity
        )
        ligand_geom = _coords_to_psi4_geometry(
            ligand_list, ligand_charge, multiplicity
        )
        complex_geom = _coords_to_psi4_geometry(
            protein_list + ligand_list, complex_charge, multiplicity
        )

        level = method if "/" in method else f"{method}/{basis}"

        psi4.set_num_threads(threads)

        protein_mol = psi4.geometry(protein_geom)
        ligand_mol = psi4.geometry(ligand_geom)
        complex_mol = psi4.geometry(complex_geom)

        e_protein = psi4.energy(level, molecule=protein_mol)
        e_ligand = psi4.energy(level, molecule=ligand_mol)
        e_complex = psi4.energy(level, molecule=complex_mol)

    delta = e_complex - (e_protein + e_ligand)
    return e_complex, e_protein, e_ligand, delta


def estimate_binding_free_energy(
    interaction_energy_hartree: float,
    interaction_scale: float = 0.33,
    entropy_penalty_kcal_mol: float = 10.0,
) -> float:
    if interaction_scale < 0:
        raise ValueError("Interaction scale must be non-negative")
    return (
        interaction_energy_hartree * interaction_scale
        + entropy_penalty_kcal_mol / HARTREE_TO_KCAL_MOL
    )


def estimate_binding_free_energy_terms(
    protein_coords: Iterable[AtomCoord],
    ligand_coords: Iterable[AtomCoord],
    method: str,
    basis: str,
    protein_charge: int = 0,
    ligand_charge: int = 0,
    complex_charge: int | None = None,
    multiplicity: int = 1,
    threads: int = 1,
    xtb_alpb_solvent: str | None = DEFAULT_XTB_ALPB_SOLVENT,
    xtb_alpb_state: str | None = None,
    interaction_scale: float = 0.33,
    solvent_correction_scale: float = 0.33,
    ligand_strain_scale: float = 1.0,
    entropy_penalty_kcal_mol: float = 10.0,
    ligand_sdf_path: str | None = None,
    ligand_conformers: int = 0,
    calibration_slope: float = 1.0,
    calibration_offset_kcal_mol: float = 0.0,
) -> BindingEnergyBreakdown:
    if interaction_scale < 0:
        raise ValueError("Interaction scale must be non-negative")
    if solvent_correction_scale < 0:
        raise ValueError("Solvent correction scale must be non-negative")
    if ligand_strain_scale < 0:
        raise ValueError("Ligand strain scale must be non-negative")

    protein_list = list(protein_coords)
    ligand_list = list(ligand_coords)
    solvent = (
        normalize_xtb_alpb_solvent(xtb_alpb_solvent)
        if xtb_alpb_solvent is not None
        else None
    )

    e_complex, e_protein, e_ligand, solvated_delta = binding_energy(
        protein_list,
        ligand_list,
        method=method,
        basis=basis,
        protein_charge=protein_charge,
        ligand_charge=ligand_charge,
        complex_charge=complex_charge,
        multiplicity=multiplicity,
        threads=threads,
        xtb_alpb_solvent=solvent,
        xtb_alpb_state=xtb_alpb_state,
    )

    if solvent is None:
        gas_delta = solvated_delta
        gas_ligand_energy = e_ligand
    else:
        _gas_complex, _gas_protein, gas_ligand_energy, gas_delta = binding_energy(
            protein_list,
            ligand_list,
            method=method,
            basis=basis,
            protein_charge=protein_charge,
            ligand_charge=ligand_charge,
            complex_charge=complex_charge,
            multiplicity=multiplicity,
            threads=threads,
            xtb_alpb_solvent=None,
            xtb_alpb_state=None,
        )

    solvent_correction = solvated_delta - gas_delta
    ligand_strain = 0.0
    if ligand_conformers > 0:
        if ligand_sdf_path is None:
            raise ValueError("ligand_sdf_path is required when ligand_conformers > 0")
        ligand_strain = estimate_ligand_strain_energy(
            ligand_sdf_path,
            bound_ligand_energy_hartree=gas_ligand_energy,
            method=method,
            ligand_charge=ligand_charge,
            multiplicity=multiplicity,
            threads=threads,
            max_conformers=ligand_conformers,
        )

    dG_uncalibrated = (
        interaction_scale * gas_delta
        + solvent_correction_scale * solvent_correction
        + ligand_strain_scale * ligand_strain
        + entropy_penalty_kcal_mol / HARTREE_TO_KCAL_MOL
    )
    dG_bind = (
        calibration_slope * dG_uncalibrated
        + calibration_offset_kcal_mol / HARTREE_TO_KCAL_MOL
    )

    return BindingEnergyBreakdown(
        e_complex_hartree=e_complex,
        e_protein_hartree=e_protein,
        e_ligand_hartree=e_ligand,
        dE_bind_hartree=solvated_delta,
        gas_dE_bind_hartree=gas_delta,
        solvent_correction_hartree=solvent_correction,
        ligand_strain_hartree=ligand_strain,
        entropy_penalty_kcal_mol=entropy_penalty_kcal_mol,
        interaction_scale=interaction_scale,
        solvent_correction_scale=solvent_correction_scale,
        ligand_strain_scale=ligand_strain_scale,
        calibration_slope=calibration_slope,
        calibration_offset_kcal_mol=calibration_offset_kcal_mol,
        dG_uncalibrated_hartree=dG_uncalibrated,
        dG_bind_hartree=dG_bind,
    )


def estimate_entropy_penalty_kcal_mol(
    ligand_rotatable_bonds: int,
    base_penalty_kcal_mol: float = 6.0,
    per_rotor_penalty_kcal_mol: float = 0.8,
) -> float:
    if ligand_rotatable_bonds < 0:
        raise ValueError("Rotatable bond count must be non-negative")
    return base_penalty_kcal_mol + per_rotor_penalty_kcal_mol * ligand_rotatable_bonds
