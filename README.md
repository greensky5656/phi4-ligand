# psi4-ligands

Local setup for protein/ligand binding energy calculations using Psi4.

Install instructions are in [INSTALL.md](/Users/jasondeckman/Code/affinra/psi4-ligands/INSTALL.md).

Quick install on macOS with Homebrew:

```bash
brew install python@3.11 cmake gcc libomp pkgconf
git clone <repo-url>
cd psi4-ligands
./scripts/bootstrap.sh
```

## CLI

Example:

```bash
.venv311/bin/python -m psi4_ligands.cli \
  --protein-pdb path/to/protein.pdb \
  --ligand-sdf path/to/ligand.sdf
```

GFN2-xTB example with a ligand-centered `4 A` protein box:

```bash
.venv311/bin/python -m psi4_ligands.cli \
  --protein-pdb samples/B49_receptor.pdb \
  --ligand-sdf samples/B49_ligandl.sdf \
  --method gfn2-xtb \
  --box-padding-angstroms 4 \
  --xtb-alpb-solvent water \
  --threads 1
```

Example with explicit `dG_bind` tuning:

```bash
.venv311/bin/python -m psi4_ligands.cli \
  --protein-pdb samples/B49_receptor.pdb \
  --ligand-sdf samples/B49_ligandl.sdf \
  --method gfn2-xtb \
  --box-padding-angstroms 4 \
  --xtb-alpb-solvent water \
  --interaction-scale 0.33 \
  --solvent-correction-scale 0.33 \
  --entropy-base-kcal-mol 6.0 \
  --entropy-per-rotor-kcal-mol 0.8
```

Example with a small free-ligand conformer ensemble for a ligand strain term:

```bash
.venv311/bin/python -m psi4_ligands.cli \
  --protein-pdb samples/B49_receptor.pdb \
  --ligand-sdf samples/B49_ligandl.sdf \
  --method gfn2-xtb \
  --box-padding-angstroms 4 \
  --xtb-alpb-solvent water \
  --ligand-conformers 8
```

Equivalent wrapper script:

```bash
./scripts/run_score.sh \
  --protein-pdb samples/B49_receptor.pdb \
  --ligand-sdf samples/B49_ligandl.sdf
```

Benchmark batch run:

```bash
.venv311/bin/python scripts/run_benchmarks.py
```

This writes `samples/benchmarks/benchmark_report.tsv` and `samples/benchmarks/benchmark_report.md`.

Benchmark run with common pocket boxes and a Psi4 gas-phase contact-shell refinement:

```bash
.venv311/bin/python scripts/run_benchmarks.py \
  --common-box-config samples/benchmarks/common_box_config.example.json \
  --psi4-refine \
  --psi4-method b3lyp \
  --psi4-basis "6-31g*" \
  --psi4-refine-cutoff-angstroms 3.5 \
  --report-prefix benchmark_psi4_refine
```

## Notes

- Psi4 is vendored in this repo under `vendor/psi4`.
- Installation is source-based and local to this repo.
- The supported bootstrap path builds Psi4 into `local/psi4` and uses a repo-local Python 3.11 venv at `.venv311`.
- `rdkit-pypi` in this setup requires `numpy<2`.

Reproducibility:
- Protein atoms are sorted deterministically by chain/residue/atom identifiers.
- Boxed protein selection includes whole residues in deterministic chain/residue order.
- Single-residue gaps are bridged before capping to avoid overlapping cap construction.
- Psi4 threads default to 1 (override with `--threads`).
- CLI energies are reported in `kcal/mol`.

GFN-xTB support:
- The repo uses `tblite` for `gfn1-xtb`, `gfn2-xtb`, and `ipea1-xtb`.
- On Homebrew-based macOS installs, `tblite` needs `libomp` and `pkgconf` available during installation.
- `./scripts/bootstrap.sh` installs `tblite` automatically when `libomp` is present.
- xTB runs use `ALPB water` by default; disable it with `--xtb-alpb-solvent none`.
- Psi4 refinement runs are gas-phase single-point interaction energies on a smaller ligand-contact shell.
- `--common-box-config` accepts JSON `bounds`, `runs`, or `prefixes` entries so benchmark groups can use the same pocket box instead of ligand-specific boxes.
- Boxed protein fragments are capped by default with backbone-based ACE/NME-style caps.
- Capping can be disabled with `--no-cap-box-residues` or `./scripts/run_score.sh --no-cap`.
- Protein and ligand charges default to `auto` for CLI runs.
- `dE_bind` is the raw local interaction energy with the selected solvent model.
- `dE_gas` is the raw gas-phase local interaction energy.
- `dG_solv` is the ALPB solvent correction, computed as `dE_bind - dE_gas`.
- `strain` is an optional ligand conformational strain correction from generated free-ligand conformers.
- `dG_bind` uses the favorable-binding-is-negative convention and is estimated as `interaction_scale * dE_gas + solvent_correction_scale * dG_solv + ligand_strain_scale * strain + entropy_penalty`, followed by optional linear calibration.
- The default interaction and solvent correction scales are both `0.33`; using a full solvent correction can overcompensate local fragment scores and flip the sign.
- The default entropy penalty is `6.0 + 0.8 * N_rotatable_bonds` kcal/mol, but it can be overridden from the CLI.
