"""CLI for protein/ligand binding energy calculations."""

from __future__ import annotations

import argparse
import sys

from .binding import (
    DEFAULT_XTB_ALPB_SOLVENT,
    HARTREE_TO_KCAL_MOL,
    estimate_binding_free_energy_terms,
    estimate_entropy_penalty_kcal_mol,
    infer_ligand_formal_charge,
    infer_ligand_rotatable_bonds,
    infer_protein_fragment_charge,
    load_ligand_coords,
    load_protein_coords,
    normalize_xtb_alpb_solvent,
    psi4_refined_interaction_energy,
    select_protein_box,
)


def _parse_charge_argument(value: str) -> str | int:
    lowered = value.strip().lower()
    if lowered == "auto":
        return "auto"
    return int(value)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compute binding energy from protein PDB and ligand SDF."
    )
    parser.add_argument("--protein-pdb", required=True, help="Path to protein PDB")
    parser.add_argument("--ligand-sdf", required=True, help="Path to ligand SDF")
    parser.add_argument("--method", default="b3lyp", help="QM method (default: b3lyp)")
    parser.add_argument(
        "--basis", default="6-31g*", help="Basis set (default: 6-31g*)"
    )
    parser.add_argument(
        "--protein-charge",
        type=_parse_charge_argument,
        default="auto",
        help="Protein fragment charge or auto (default: auto)",
    )
    parser.add_argument(
        "--ligand-charge",
        type=_parse_charge_argument,
        default="auto",
        help="Ligand fragment charge or auto (default: auto)",
    )
    parser.add_argument(
        "--complex-charge",
        type=_parse_charge_argument,
        help="Complex charge or auto (default: protein-charge + ligand-charge)",
    )
    parser.add_argument(
        "--multiplicity", type=int, default=1, help="Spin multiplicity (default: 1)"
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Backend threads (default: 1 for reproducibility)",
    )
    parser.add_argument(
        "--psi4-refine",
        action="store_true",
        help="Also compute a gas-phase Psi4 interaction energy on a ligand-contact shell",
    )
    parser.add_argument(
        "--psi4-refine-cutoff-angstroms",
        type=float,
        default=3.5,
        help="Ligand-contact shell cutoff for Psi4 refinement (default: 3.5)",
    )
    parser.add_argument(
        "--psi4-method",
        default="b3lyp",
        help="Psi4 method for refinement (default: b3lyp)",
    )
    parser.add_argument(
        "--psi4-basis",
        default="6-31g*",
        help="Psi4 basis for refinement (default: 6-31g*)",
    )
    parser.add_argument(
        "--box-padding-angstroms",
        type=float,
        help="Select complete protein residues with any atom inside a ligand-centered axis-aligned box padded by this many angstroms",
    )
    parser.add_argument(
        "--cap-box-residues",
        dest="cap_box_residues",
        action="store_true",
        default=True,
        help="Cap cut peptide bonds in boxed protein selections (default: enabled)",
    )
    parser.add_argument(
        "--no-cap-box-residues",
        dest="cap_box_residues",
        action="store_false",
        help="Do not cap cut peptide bonds in boxed protein selections",
    )
    parser.add_argument(
        "--xtb-alpb-solvent",
        default=DEFAULT_XTB_ALPB_SOLVENT,
        help="ALPB solvent for xTB methods (default: water; use 'none' to disable)",
    )
    parser.add_argument(
        "--xtb-alpb-state",
        help="Optional ALPB solution state for xTB methods, for example bar1mol or reference",
    )
    parser.add_argument(
        "--interaction-scale",
        type=float,
        default=0.33,
        help="Scale factor that compresses the raw interaction energy before dG estimation (default: 0.33)",
    )
    parser.add_argument(
        "--solvent-correction-scale",
        type=float,
        default=0.33,
        help="Scale factor for the ALPB solvent correction term (default: 0.33)",
    )
    parser.add_argument(
        "--ligand-strain-scale",
        type=float,
        default=1.0,
        help="Scale factor for ligand conformational strain (default: 1.0)",
    )
    parser.add_argument(
        "--ligand-conformers",
        type=int,
        default=0,
        help="Generate this many free-ligand conformers for a strain correction (default: 0/off)",
    )
    parser.add_argument(
        "--calibration-slope",
        type=float,
        default=1.0,
        help="Linear calibration slope applied to the uncalibrated dG estimate (default: 1.0)",
    )
    parser.add_argument(
        "--calibration-offset-kcal-mol",
        type=float,
        default=0.0,
        help="Linear calibration offset applied after the slope in kcal/mol (default: 0.0)",
    )
    parser.add_argument(
        "--entropy-penalty-kcal-mol",
        type=float,
        help="Override the entropy penalty used in the dG estimate in kcal/mol (default: auto from ligand rotatable bonds)",
    )
    parser.add_argument(
        "--entropy-base-kcal-mol",
        type=float,
        default=6.0,
        help="Base entropy penalty used when --entropy-penalty-kcal-mol is not set (default: 6.0)",
    )
    parser.add_argument(
        "--entropy-per-rotor-kcal-mol",
        type=float,
        default=0.8,
        help="Additional entropy penalty per ligand rotatable bond when --entropy-penalty-kcal-mol is not set (default: 0.8)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    xtb_alpb_solvent = normalize_xtb_alpb_solvent(args.xtb_alpb_solvent)

    ligand_coords = load_ligand_coords(args.ligand_sdf)
    if args.box_padding_angstroms is None:
        protein_coords = load_protein_coords(args.protein_pdb)
        selected_residues = None
        cap_atoms = ()
    else:
        box = select_protein_box(
            args.protein_pdb,
            ligand_coords,
            args.box_padding_angstroms,
            cap_residues=args.cap_box_residues,
        )
        protein_coords = list(box.atoms)
        selected_residues = box.residues
        cap_atoms = box.cap_atoms

    if args.protein_charge == "auto":
        if selected_residues is not None:
            protein_charge = infer_protein_fragment_charge(
                selected_residues,
                capped=args.cap_box_residues,
            )
        else:
            protein_charge = 0
    else:
        protein_charge = args.protein_charge

    if args.ligand_charge == "auto":
        ligand_charge = infer_ligand_formal_charge(args.ligand_sdf)
    else:
        ligand_charge = args.ligand_charge

    ligand_rotatable_bonds = infer_ligand_rotatable_bonds(args.ligand_sdf)

    if args.complex_charge in (None, "auto"):
        complex_charge = protein_charge + ligand_charge
    else:
        complex_charge = args.complex_charge

    if args.entropy_penalty_kcal_mol is None:
        entropy_penalty_kcal_mol = estimate_entropy_penalty_kcal_mol(
            ligand_rotatable_bonds,
            base_penalty_kcal_mol=args.entropy_base_kcal_mol,
            per_rotor_penalty_kcal_mol=args.entropy_per_rotor_kcal_mol,
        )
    else:
        entropy_penalty_kcal_mol = args.entropy_penalty_kcal_mol

    terms = estimate_binding_free_energy_terms(
        protein_coords,
        ligand_coords,
        method=args.method,
        basis=args.basis,
        protein_charge=protein_charge,
        ligand_charge=ligand_charge,
        complex_charge=complex_charge,
        multiplicity=args.multiplicity,
        threads=args.threads,
        xtb_alpb_solvent=xtb_alpb_solvent,
        xtb_alpb_state=args.xtb_alpb_state,
        interaction_scale=args.interaction_scale,
        solvent_correction_scale=args.solvent_correction_scale,
        ligand_strain_scale=args.ligand_strain_scale,
        entropy_penalty_kcal_mol=entropy_penalty_kcal_mol,
        ligand_sdf_path=args.ligand_sdf,
        ligand_conformers=args.ligand_conformers,
        calibration_slope=args.calibration_slope,
        calibration_offset_kcal_mol=args.calibration_offset_kcal_mol,
    )

    psi4_refine_delta = None
    psi4_refine_shell = None
    psi4_refine_protein_charge = None
    if args.psi4_refine:
        psi4_refine_delta, psi4_refine_shell, psi4_refine_protein_charge = (
            psi4_refined_interaction_energy(
                args.protein_pdb,
                ligand_coords,
                method=args.psi4_method,
                basis=args.psi4_basis,
                cutoff_angstroms=args.psi4_refine_cutoff_angstroms,
                cap_residues=args.cap_box_residues,
                ligand_charge=ligand_charge,
                multiplicity=args.multiplicity,
                threads=args.threads,
            )
        )

    if selected_residues is not None:
        print(f"Selected residues: {len(selected_residues)}")
        print(f"Selected atoms   : {len(protein_coords)}")
        print(f"Cap atoms        : {len(cap_atoms)}")
        print(f"Capping         : {'on' if args.cap_box_residues else 'off'}")
    print(
        f"Charges        : protein={protein_charge}, ligand={ligand_charge}, "
        f"complex={complex_charge}"
    )
    print(f"Ligand rotors  : {ligand_rotatable_bonds}")
    if xtb_alpb_solvent:
        print(
            f"xTB solvent    : ALPB {xtb_alpb_solvent}"
            + (f" ({args.xtb_alpb_state})" if args.xtb_alpb_state else "")
        )
    elif args.method.strip().lower().endswith("-xtb") or args.method.strip().lower() == "xtb":
        print("xTB solvent    : none")
    print("Model note     : heuristic dG_bind estimate with gas, solvent, strain, entropy, and calibration terms")
    print(f"E_complex: {terms.e_complex_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"E_protein: {terms.e_protein_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"E_ligand : {terms.e_ligand_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"dE_bind  : {terms.dE_bind_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"dE_gas   : {terms.gas_dE_bind_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"dG_solv  : {terms.solvent_correction_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    if psi4_refine_delta is not None and psi4_refine_shell is not None:
        print(
            "Psi4 refine: "
            f"{args.psi4_method}/{args.psi4_basis}, gas phase, "
            f"{args.psi4_refine_cutoff_angstroms:.2f} A shell"
        )
        print(f"Psi4 residues: {len(psi4_refine_shell.residues)}")
        print(f"Psi4 atoms   : {len(psi4_refine_shell.atoms)}")
        print(f"Psi4 caps    : {len(psi4_refine_shell.cap_atoms)}")
        print(f"Psi4 charge  : protein={psi4_refine_protein_charge}, ligand={ligand_charge}")
        print(f"Psi4 dE_bind : {psi4_refine_delta * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(f"strain   : {terms.ligand_strain_hartree * HARTREE_TO_KCAL_MOL:.2f} kcal/mol")
    print(
        "dG terms : "
        f"interaction_scale={args.interaction_scale:.3f}, "
        f"solvent_scale={args.solvent_correction_scale:.3f}, "
        f"strain_scale={args.ligand_strain_scale:.3f}, "
        f"entropy={entropy_penalty_kcal_mol:.2f} kcal/mol, "
        f"calibration={args.calibration_slope:.3f}x + {args.calibration_offset_kcal_mol:.2f} kcal/mol"
    )
    print(f"dG_raw   : {terms.dG_uncalibrated_kcal_mol:.2f} kcal/mol")
    print(f"dG_bind  : {terms.dG_bind_kcal_mol:.2f} kcal/mol")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
