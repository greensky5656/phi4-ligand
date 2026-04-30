#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-$ROOT/.venv311/bin/python}"

usage() {
  cat <<EOF
Usage:
  $(basename "$0") --protein-pdb FILE --ligand-sdf FILE [options]

Required:
  --protein-pdb FILE              Protein PDB path
  --ligand-sdf FILE               Ligand SDF path

Options:
  --cutoff FLOAT                  Ligand-centered box padding in angstroms (default: 4.0)
  --method NAME                   Method to use (default: gfn2-xtb)
  --threads INT                   Threads (default: 1)
  --protein-charge INT|auto       Protein fragment charge (default: auto)
  --ligand-charge INT|auto        Ligand charge (default: auto)
  --complex-charge INT|auto       Complex charge (default: auto)
  --multiplicity INT              Spin multiplicity (default: 1)
  --solvent NAME                  xTB ALPB solvent, e.g. water (default: water)
  --solvent-state NAME            Optional ALPB state, e.g. bar1mol
  --cap                           Cap boxed residue cuts (default: on)
  --no-cap                        Disable capping for boxed residue cuts
  --basis NAME                    Basis for non-xTB methods (default: 6-31g*)
  --interaction-scale FLOAT       Compression factor for the dG estimate (default: 0.33)
  --solvent-correction-scale FLOAT
                                  Scale for the ALPB solvent correction term (default: 0.33)
  --ligand-strain-scale FLOAT     Scale for ligand strain correction (default: 1.0)
  --ligand-conformers INT         Free-ligand conformers for strain correction (default: 0)
  --calibration-slope FLOAT       Linear calibration slope (default: 1.0)
  --calibration-offset FLOAT      Linear calibration offset in kcal/mol (default: 0.0)
  --entropy-penalty FLOAT         Explicit entropy penalty in kcal/mol
  --entropy-base FLOAT            Base entropy penalty for auto mode (default: 6.0)
  --entropy-per-rotor FLOAT       Added entropy penalty per rotatable bond (default: 0.8)
  --python-bin FILE               Python interpreter to use (default: .venv311/bin/python)
  -h, --help                      Show this help

Example:
  $(basename "$0") \\
    --protein-pdb "$ROOT/samples/B49_receptor.pdb" \\
    --ligand-sdf "$ROOT/samples/B49_ligandl.sdf"
EOF
}

protein_pdb=""
ligand_sdf=""
cutoff="4.0"
method="gfn2-xtb"
threads="1"
protein_charge="auto"
ligand_charge="auto"
complex_charge="auto"
multiplicity="1"
solvent="water"
solvent_state=""
cap_mode="on"
basis="6-31g*"
interaction_scale="0.33"
solvent_correction_scale="0.33"
ligand_strain_scale="1.0"
ligand_conformers="0"
calibration_slope="1.0"
calibration_offset="0.0"
entropy_penalty=""
entropy_base="6.0"
entropy_per_rotor="0.8"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --protein-pdb)
      protein_pdb="$2"
      shift 2
      ;;
    --ligand-sdf)
      ligand_sdf="$2"
      shift 2
      ;;
    --cutoff)
      cutoff="$2"
      shift 2
      ;;
    --method)
      method="$2"
      shift 2
      ;;
    --threads)
      threads="$2"
      shift 2
      ;;
    --protein-charge)
      protein_charge="$2"
      shift 2
      ;;
    --ligand-charge)
      ligand_charge="$2"
      shift 2
      ;;
    --complex-charge)
      complex_charge="$2"
      shift 2
      ;;
    --multiplicity)
      multiplicity="$2"
      shift 2
      ;;
    --solvent)
      solvent="$2"
      shift 2
      ;;
    --solvent-state)
      solvent_state="$2"
      shift 2
      ;;
    --cap)
      cap_mode="on"
      shift
      ;;
    --no-cap)
      cap_mode="off"
      shift
      ;;
    --basis)
      basis="$2"
      shift 2
      ;;
    --interaction-scale)
      interaction_scale="$2"
      shift 2
      ;;
    --solvent-correction-scale)
      solvent_correction_scale="$2"
      shift 2
      ;;
    --ligand-strain-scale)
      ligand_strain_scale="$2"
      shift 2
      ;;
    --ligand-conformers)
      ligand_conformers="$2"
      shift 2
      ;;
    --calibration-slope)
      calibration_slope="$2"
      shift 2
      ;;
    --calibration-offset)
      calibration_offset="$2"
      shift 2
      ;;
    --entropy-penalty)
      entropy_penalty="$2"
      shift 2
      ;;
    --entropy-base)
      entropy_base="$2"
      shift 2
      ;;
    --entropy-per-rotor)
      entropy_per_rotor="$2"
      shift 2
      ;;
    --python-bin)
      PYTHON_BIN="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "$protein_pdb" || -z "$ligand_sdf" ]]; then
  usage >&2
  exit 1
fi

cli_args=(
  -m psi4_ligands.cli
  --protein-pdb "$protein_pdb"
  --ligand-sdf "$ligand_sdf"
  --method "$method"
  --basis "$basis"
  --box-padding-angstroms "$cutoff"
  --threads "$threads"
  --protein-charge "$protein_charge"
  --ligand-charge "$ligand_charge"
  --complex-charge "$complex_charge"
  --multiplicity "$multiplicity"
  --interaction-scale "$interaction_scale"
  --solvent-correction-scale "$solvent_correction_scale"
  --ligand-strain-scale "$ligand_strain_scale"
  --ligand-conformers "$ligand_conformers"
  --calibration-slope "$calibration_slope"
  --calibration-offset-kcal-mol "$calibration_offset"
  --entropy-base-kcal-mol "$entropy_base"
  --entropy-per-rotor-kcal-mol "$entropy_per_rotor"
)

if [[ "$cap_mode" == "on" ]]; then
  cli_args+=(--cap-box-residues)
else
  cli_args+=(--no-cap-box-residues)
fi

if [[ -n "$solvent" ]]; then
  cli_args+=(--xtb-alpb-solvent "$solvent")
fi

if [[ -n "$solvent_state" ]]; then
  cli_args+=(--xtb-alpb-state "$solvent_state")
fi

if [[ -n "$entropy_penalty" ]]; then
  cli_args+=(--entropy-penalty-kcal-mol "$entropy_penalty")
fi

exec "$PYTHON_BIN" "${cli_args[@]}"
