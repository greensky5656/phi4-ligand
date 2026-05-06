#!/usr/bin/env python3
"""Run all benchmark protein/ligand pairs and write a report."""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass, replace
from pathlib import Path

from psi4_ligands.binding import (
    BoxBounds,
    DEFAULT_XTB_ALPB_SOLVENT,
    HARTREE_TO_KCAL_MOL,
    estimate_binding_free_energy_terms,
    estimate_entropy_penalty_kcal_mol,
    infer_ligand_formal_charge,
    infer_ligand_rotatable_bonds,
    infer_protein_fragment_charge,
    load_ligand_coords,
    normalize_xtb_alpb_solvent,
    psi4_refined_interaction_energy,
    select_protein_box,
    select_protein_box_bounds,
)


@dataclass(frozen=True)
class BenchmarkResult:
    run: str
    selected_residues: int
    selected_atoms: int
    cap_atoms: int
    selection_mode: str
    protein_charge: int
    ligand_charge: int
    complex_charge: int
    ligand_rotors: int
    psi4_refine_residues: int | None
    psi4_refine_atoms: int | None
    psi4_refine_cap_atoms: int | None
    psi4_refine_protein_charge: int | None
    psi4_refine_dE_bind_kcal_mol: float | None
    docking_affinity_kcal_mol: float | None
    experimental_binding_kcal_mol: float | None
    e_complex_kcal_mol: float
    e_protein_kcal_mol: float
    e_ligand_kcal_mol: float
    dE_bind_kcal_mol: float
    gas_dE_bind_kcal_mol: float
    solvent_correction_kcal_mol: float
    ligand_strain_kcal_mol: float
    entropy_penalty_kcal_mol: float
    interaction_scale: float
    solvent_correction_scale: float
    ligand_strain_scale: float
    dG_uncalibrated_kcal_mol: float
    calibration_slope: float
    calibration_offset_kcal_mol: float
    dG_bind_kcal_mol: float
    ddG_bind_kcal_mol: float | None = None
    experimental_ddG_kcal_mol: float | None = None


def _parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Run all benchmark receptor/ligand pairs and write a report."
    )
    parser.add_argument(
        "--benchmarks-dir",
        default=str(root / "samples" / "benchmarks"),
        help="Directory containing benchmark subfolders and selection_manifest.tsv",
    )
    parser.add_argument("--method", default="gfn2-xtb", help="Method to use")
    parser.add_argument("--basis", default="6-31g*", help="Basis for non-xTB methods")
    parser.add_argument(
        "--box-padding-angstroms",
        type=float,
        default=4.0,
        help="Ligand-centered box padding in angstroms",
    )
    parser.add_argument(
        "--common-box-config",
        help=(
            "JSON file with common box bounds. Use a top-level 'bounds' object, "
            "or 'runs'/'prefixes' maps to assign bounds by run name or prefix."
        ),
    )
    parser.add_argument(
        "--cap-box-residues",
        dest="cap_box_residues",
        action="store_true",
        default=True,
        help="Cap cut peptide bonds in boxed selections",
    )
    parser.add_argument(
        "--no-cap-box-residues",
        dest="cap_box_residues",
        action="store_false",
        help="Disable capping for boxed selections",
    )
    parser.add_argument("--threads", type=int, default=1, help="Backend threads")
    parser.add_argument(
        "--psi4-refine",
        action="store_true",
        help="Compute an additional gas-phase Psi4 interaction energy on a ligand-contact shell",
    )
    parser.add_argument(
        "--psi4-refine-cutoff-angstroms",
        type=float,
        default=3.5,
        help="Ligand-contact shell cutoff for Psi4 refinement",
    )
    parser.add_argument(
        "--psi4-method",
        default="b3lyp",
        help="Psi4 method for refinement",
    )
    parser.add_argument(
        "--psi4-basis",
        default="6-31g*",
        help="Psi4 basis for refinement",
    )
    parser.add_argument(
        "--xtb-alpb-solvent",
        default=DEFAULT_XTB_ALPB_SOLVENT,
        help="ALPB solvent for xTB methods (default: water; use 'none' to disable)",
    )
    parser.add_argument(
        "--xtb-alpb-state",
        help="Optional ALPB solution state for xTB methods",
    )
    parser.add_argument(
        "--interaction-scale",
        type=float,
        default=0.33,
        help="Compression factor for heuristic dG_bind estimation",
    )
    parser.add_argument(
        "--solvent-correction-scale",
        type=float,
        default=0.33,
        help="Scale factor for the ALPB solvent correction term",
    )
    parser.add_argument(
        "--ligand-strain-scale",
        type=float,
        default=1.0,
        help="Scale factor for ligand conformational strain",
    )
    parser.add_argument(
        "--ligand-conformers",
        type=int,
        default=0,
        help="Generate this many free-ligand conformers for strain correction",
    )
    parser.add_argument(
        "--calibration-slope",
        type=float,
        default=1.0,
        help="Linear calibration slope applied to the uncalibrated dG estimate",
    )
    parser.add_argument(
        "--calibration-offset-kcal-mol",
        type=float,
        default=0.0,
        help="Linear calibration offset applied after the slope in kcal/mol",
    )
    parser.add_argument(
        "--fit-calibration-column",
        help="Manifest column containing experimental binding energies for fitting slope/offset",
    )
    parser.add_argument(
        "--reference-run",
        help="Run name to use as the ddG reference (default: first completed run)",
    )
    parser.add_argument(
        "--entropy-penalty-kcal-mol",
        type=float,
        help="Explicit entropy penalty in kcal/mol",
    )
    parser.add_argument(
        "--entropy-base-kcal-mol",
        type=float,
        default=6.0,
        help="Base entropy penalty when auto mode is used",
    )
    parser.add_argument(
        "--entropy-per-rotor-kcal-mol",
        type=float,
        default=0.8,
        help="Additional entropy penalty per rotatable bond in auto mode",
    )
    parser.add_argument(
        "--report-prefix",
        default="benchmark_report",
        help="Output filename prefix inside the benchmarks directory",
    )
    parser.add_argument(
        "--runs",
        nargs="+",
        help="Optional subset of benchmark folder names to run",
    )
    return parser.parse_args()


def _load_manifest(manifest_path: Path) -> dict[str, dict[str, str]]:
    if not manifest_path.exists():
        return {}
    with manifest_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["run"]: row for row in reader}


def _kcal_mol(energy_hartree: float) -> float:
    return energy_hartree * HARTREE_TO_KCAL_MOL


def _bounds_from_mapping(mapping: dict[str, object]) -> BoxBounds:
    try:
        return BoxBounds(
            x_min=float(mapping["x_min"]),
            x_max=float(mapping["x_max"]),
            y_min=float(mapping["y_min"]),
            y_max=float(mapping["y_max"]),
            z_min=float(mapping["z_min"]),
            z_max=float(mapping["z_max"]),
        )
    except KeyError as exc:
        raise ValueError(f"Common box bounds missing key: {exc.args[0]}") from exc


def _load_common_box_config(config_path: str | None) -> dict[str, object] | None:
    if config_path is None:
        return None
    with Path(config_path).open() as handle:
        config = json.load(handle)
    if not isinstance(config, dict):
        raise ValueError("Common box config must be a JSON object")
    return config


def _common_bounds_for_run(
    run_name: str,
    common_box_config: dict[str, object] | None,
) -> BoxBounds | None:
    if common_box_config is None:
        return None

    runs = common_box_config.get("runs", {})
    if isinstance(runs, dict) and run_name in runs:
        run_bounds = runs[run_name]
        if not isinstance(run_bounds, dict):
            raise ValueError(f"Common box bounds for run {run_name} must be an object")
        return _bounds_from_mapping(run_bounds)

    prefixes = common_box_config.get("prefixes", {})
    if isinstance(prefixes, dict):
        for prefix, prefix_bounds in prefixes.items():
            if run_name.startswith(prefix):
                if not isinstance(prefix_bounds, dict):
                    raise ValueError(f"Common box bounds for prefix {prefix} must be an object")
                return _bounds_from_mapping(prefix_bounds)

    bounds = common_box_config.get("bounds")
    if bounds is not None:
        if not isinstance(bounds, dict):
            raise ValueError("Top-level common box bounds must be an object")
        return _bounds_from_mapping(bounds)

    raise ValueError(
        f"No common box bounds found for {run_name}; add top-level bounds, runs, or prefixes"
    )


def _run_one(
    run_dir: Path,
    manifest_row: dict[str, str] | None,
    args: argparse.Namespace,
    common_box_config: dict[str, object] | None,
) -> BenchmarkResult:
    xtb_alpb_solvent = normalize_xtb_alpb_solvent(args.xtb_alpb_solvent)
    ligand_path = run_dir / "ligand.sdf"
    receptor_path = run_dir / "receptor.pdb"

    ligand_coords = load_ligand_coords(str(ligand_path))
    common_bounds = _common_bounds_for_run(run_dir.name, common_box_config)
    if common_bounds is None:
        box = select_protein_box(
            str(receptor_path),
            ligand_coords,
            args.box_padding_angstroms,
            cap_residues=args.cap_box_residues,
        )
        selection_mode = "ligand_box"
    else:
        box = select_protein_box_bounds(
            str(receptor_path),
            common_bounds,
            cap_residues=args.cap_box_residues,
        )
        selection_mode = "common_box"
    protein_coords = list(box.atoms)

    protein_charge = infer_protein_fragment_charge(
        box.residues,
        capped=args.cap_box_residues,
    )
    ligand_charge = infer_ligand_formal_charge(str(ligand_path))
    ligand_rotors = infer_ligand_rotatable_bonds(str(ligand_path))
    complex_charge = protein_charge + ligand_charge

    if args.entropy_penalty_kcal_mol is None:
        entropy_penalty = estimate_entropy_penalty_kcal_mol(
            ligand_rotors,
            base_penalty_kcal_mol=args.entropy_base_kcal_mol,
            per_rotor_penalty_kcal_mol=args.entropy_per_rotor_kcal_mol,
        )
    else:
        entropy_penalty = args.entropy_penalty_kcal_mol

    terms = estimate_binding_free_energy_terms(
        protein_coords,
        ligand_coords,
        method=args.method,
        basis=args.basis,
        protein_charge=protein_charge,
        ligand_charge=ligand_charge,
        complex_charge=complex_charge,
        threads=args.threads,
        xtb_alpb_solvent=xtb_alpb_solvent,
        xtb_alpb_state=args.xtb_alpb_state,
        interaction_scale=args.interaction_scale,
        solvent_correction_scale=args.solvent_correction_scale,
        ligand_strain_scale=args.ligand_strain_scale,
        entropy_penalty_kcal_mol=entropy_penalty,
        ligand_sdf_path=str(ligand_path),
        ligand_conformers=args.ligand_conformers,
        calibration_slope=args.calibration_slope,
        calibration_offset_kcal_mol=args.calibration_offset_kcal_mol,
    )

    psi4_refine_residues = None
    psi4_refine_atoms = None
    psi4_refine_cap_atoms = None
    psi4_refine_protein_charge = None
    psi4_refine_dE_bind = None
    if args.psi4_refine:
        psi4_refine_delta, psi4_shell, psi4_refine_protein_charge = (
            psi4_refined_interaction_energy(
                str(receptor_path),
                ligand_coords,
                method=args.psi4_method,
                basis=args.psi4_basis,
                cutoff_angstroms=args.psi4_refine_cutoff_angstroms,
                cap_residues=args.cap_box_residues,
                ligand_charge=ligand_charge,
                threads=args.threads,
            )
        )
        psi4_refine_residues = len(psi4_shell.residues)
        psi4_refine_atoms = len(psi4_shell.atoms)
        psi4_refine_cap_atoms = len(psi4_shell.cap_atoms)
        psi4_refine_dE_bind = _kcal_mol(psi4_refine_delta)

    docking_affinity = None
    experimental_binding = None
    if manifest_row is not None:
        raw_value = manifest_row.get("score_only_affinity_kcal_per_mol", "").strip()
        if raw_value:
            docking_affinity = float(raw_value)
        if args.fit_calibration_column:
            raw_experimental = manifest_row.get(args.fit_calibration_column, "").strip()
            if raw_experimental:
                experimental_binding = float(raw_experimental)

    return BenchmarkResult(
        run=run_dir.name,
        selected_residues=len(box.residues),
        selected_atoms=len(protein_coords),
        cap_atoms=len(box.cap_atoms),
        selection_mode=selection_mode,
        protein_charge=protein_charge,
        ligand_charge=ligand_charge,
        complex_charge=complex_charge,
        ligand_rotors=ligand_rotors,
        psi4_refine_residues=psi4_refine_residues,
        psi4_refine_atoms=psi4_refine_atoms,
        psi4_refine_cap_atoms=psi4_refine_cap_atoms,
        psi4_refine_protein_charge=psi4_refine_protein_charge,
        psi4_refine_dE_bind_kcal_mol=psi4_refine_dE_bind,
        docking_affinity_kcal_mol=docking_affinity,
        experimental_binding_kcal_mol=experimental_binding,
        e_complex_kcal_mol=_kcal_mol(terms.e_complex_hartree),
        e_protein_kcal_mol=_kcal_mol(terms.e_protein_hartree),
        e_ligand_kcal_mol=_kcal_mol(terms.e_ligand_hartree),
        dE_bind_kcal_mol=_kcal_mol(terms.dE_bind_hartree),
        gas_dE_bind_kcal_mol=_kcal_mol(terms.gas_dE_bind_hartree),
        solvent_correction_kcal_mol=_kcal_mol(terms.solvent_correction_hartree),
        ligand_strain_kcal_mol=_kcal_mol(terms.ligand_strain_hartree),
        entropy_penalty_kcal_mol=entropy_penalty,
        interaction_scale=args.interaction_scale,
        solvent_correction_scale=args.solvent_correction_scale,
        ligand_strain_scale=args.ligand_strain_scale,
        dG_uncalibrated_kcal_mol=terms.dG_uncalibrated_kcal_mol,
        calibration_slope=args.calibration_slope,
        calibration_offset_kcal_mol=args.calibration_offset_kcal_mol,
        dG_bind_kcal_mol=terms.dG_bind_kcal_mol,
    )


def _fit_linear_calibration(results: list[BenchmarkResult]) -> tuple[float, float] | None:
    pairs = [
        (row.dG_uncalibrated_kcal_mol, row.experimental_binding_kcal_mol)
        for row in results
        if row.experimental_binding_kcal_mol is not None
    ]
    if len(pairs) < 2:
        return None
    xs = [pair[0] for pair in pairs]
    ys = [pair[1] for pair in pairs]
    x_mean = sum(xs) / len(xs)
    y_mean = sum(ys) / len(ys)
    variance = sum((x - x_mean) ** 2 for x in xs)
    if variance == 0:
        return None
    slope = sum((x - x_mean) * (y - y_mean) for x, y in pairs) / variance
    offset = y_mean - slope * x_mean
    return slope, offset


def _apply_report_calculations(
    results: list[BenchmarkResult],
    args: argparse.Namespace,
) -> list[BenchmarkResult]:
    calibration = _fit_linear_calibration(results) if args.fit_calibration_column else None
    if calibration is not None:
        slope, offset = calibration
        results = [
            replace(
                row,
                calibration_slope=slope,
                calibration_offset_kcal_mol=offset,
                dG_bind_kcal_mol=slope * row.dG_uncalibrated_kcal_mol + offset,
            )
            for row in results
        ]

    if not results:
        return results
    reference_name = args.reference_run or results[0].run
    reference = next((row for row in results if row.run == reference_name), results[0])
    reference_experimental = reference.experimental_binding_kcal_mol
    return [
        replace(
            row,
            ddG_bind_kcal_mol=row.dG_bind_kcal_mol - reference.dG_bind_kcal_mol,
            experimental_ddG_kcal_mol=(
                row.experimental_binding_kcal_mol - reference_experimental
                if row.experimental_binding_kcal_mol is not None
                and reference_experimental is not None
                else None
            ),
        )
        for row in results
    ]


def _write_tsv(results: list[BenchmarkResult], output_path: Path) -> None:
    fieldnames = [
        "run",
        "selected_residues",
        "selected_atoms",
        "cap_atoms",
        "selection_mode",
        "protein_charge",
        "ligand_charge",
        "complex_charge",
        "ligand_rotors",
        "psi4_refine_residues",
        "psi4_refine_atoms",
        "psi4_refine_cap_atoms",
        "psi4_refine_protein_charge",
        "psi4_refine_dE_bind_kcal_mol",
        "docking_affinity_kcal_mol",
        "experimental_binding_kcal_mol",
        "e_complex_kcal_mol",
        "e_protein_kcal_mol",
        "e_ligand_kcal_mol",
        "dE_bind_kcal_mol",
        "gas_dE_bind_kcal_mol",
        "solvent_correction_kcal_mol",
        "ligand_strain_kcal_mol",
        "entropy_penalty_kcal_mol",
        "interaction_scale",
        "solvent_correction_scale",
        "ligand_strain_scale",
        "dG_uncalibrated_kcal_mol",
        "calibration_slope",
        "calibration_offset_kcal_mol",
        "dG_bind_kcal_mol",
        "ddG_bind_kcal_mol",
        "experimental_ddG_kcal_mol",
    ]
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in results:
            writer.writerow(row.__dict__)


def _fmt(value: float | None, digits: int = 2) -> str:
    if value is None:
        return ""
    return f"{value:.{digits}f}"


def _write_markdown(
    results: list[BenchmarkResult],
    output_path: Path,
    args: argparse.Namespace,
) -> None:
    lines = [
        "# Benchmark Report",
        "",
        f"Method: `{args.method}`",
        f"Selection: `{'common box config' if args.common_box_config else f'ligand box, {args.box_padding_angstroms} A padding'}`",
        f"Capping: `{'on' if args.cap_box_residues else 'off'}`",
        f"xTB solvent: `{normalize_xtb_alpb_solvent(args.xtb_alpb_solvent) or 'none'}`",
        f"Psi4 refinement: `{'on' if args.psi4_refine else 'off'}`",
        f"Psi4 refinement model: `{args.psi4_method}/{args.psi4_basis}`, gas phase, `{args.psi4_refine_cutoff_angstroms}` A contact shell",
        f"dG model: `dG_raw = interaction_scale * dE_gas + solvent_scale * dG_solv + strain_scale * strain + entropy`; `dG_bind = calibration_slope * dG_raw + calibration_offset`",
        f"Ligand conformers: `{args.ligand_conformers}`",
        f"Reference run: `{args.reference_run or (results[0].run if results else '')}`",
        "",
        "| run | selection | docking_affinity | experimental | dE_gas | dG_solv | psi4_refine_dE | strain | entropy | dG_raw | dG_bind | ddG_bind | experimental_ddG |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in results:
        lines.append(
            f"| {row.run} | {row.selection_mode} | {_fmt(row.docking_affinity_kcal_mol, 3)} | "
            f"{_fmt(row.experimental_binding_kcal_mol)} | "
            f"{_fmt(row.gas_dE_bind_kcal_mol)} | {_fmt(row.solvent_correction_kcal_mol)} | "
            f"{_fmt(row.psi4_refine_dE_bind_kcal_mol)} | "
            f"{_fmt(row.ligand_strain_kcal_mol)} | {_fmt(row.entropy_penalty_kcal_mol)} | "
            f"{_fmt(row.dG_uncalibrated_kcal_mol)} | {_fmt(row.dG_bind_kcal_mol)} | "
            f"{_fmt(row.ddG_bind_kcal_mol)} | {_fmt(row.experimental_ddG_kcal_mol)} |"
        )
    output_path.write_text("\n".join(lines) + "\n")


def main() -> int:
    args = _parse_args()
    benchmarks_dir = Path(args.benchmarks_dir).resolve()
    manifest = _load_manifest(benchmarks_dir / "selection_manifest.tsv")
    common_box_config = _load_common_box_config(args.common_box_config)
    run_dirs = sorted(path for path in benchmarks_dir.iterdir() if path.is_dir())
    if args.runs:
        requested = set(args.runs)
        run_dirs = [path for path in run_dirs if path.name in requested]

    results: list[BenchmarkResult] = []
    for run_dir in run_dirs:
        result = _run_one(run_dir, manifest.get(run_dir.name), args, common_box_config)
        results.append(result)
        report_tsv = benchmarks_dir / f"{args.report_prefix}.tsv"
        report_md = benchmarks_dir / f"{args.report_prefix}.md"
        report_results = _apply_report_calculations(results, args)
        _write_tsv(report_results, report_tsv)
        _write_markdown(report_results, report_md, args)
        print(
            f"{result.run}: docking={_fmt(result.docking_affinity_kcal_mol, 3)} "
            f"dE_bind={result.dE_bind_kcal_mol:.2f} dG_bind={result.dG_bind_kcal_mol:.2f}"
            + (
                f" psi4_refine_dE={result.psi4_refine_dE_bind_kcal_mol:.2f}"
                if result.psi4_refine_dE_bind_kcal_mol is not None
                else ""
            ),
            flush=True,
        )

    print(f"Wrote {report_tsv}")
    print(f"Wrote {report_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
