# Diamond with VASP: Lattice Constant, Relaxation and Hessian Matrix

A minimal record of DFT calculations on diamond (carbon) with VASP 4.6.36, run on the Sharif University of
Technology HPC cluster in 2016–2017. The aim was to compute the **Hessian (force-constant) matrix** of diamond
and see how it depends on supercell size: 2, 8, 16, 54, 64 and 128 atoms.

This folder keeps one representative input set per type of calculation, together with the key results.
The full working folder (about 11 GB, mostly `WAVECAR`/`CHGCAR`) was not kept.

## Calculations

| Folder | Calculation | Cell | Key result |
|---|---|---|---|
| `01_lattice_constant_scan` | Single-point energies for a = 3.3–3.7 Å (`runfor.sh` writes each POSCAR, runs VASP and appends E(a) to `SUMMARY`) | 2-atom primitive | E(a) curve |
| `02_cell_relaxation_54atoms` | Full relaxation of ions, cell shape and volume (`ISIF = 3`) | 54 atoms (3×3×3 primitive) | relaxed a ≈ 3.52 Å (`CONTCAR`) |
| `03_phonons_finite_differences_16atoms` | Hessian by finite differences (`IBRION = 5`, ±0.015 Å), then Γ-point phonons | 16 atoms (2×2×2 primitive) | 48 modes, max 34.9 THz (`frequencies_Gamma_THz.txt`) |
| `04_displacement_series_128atoms` | Single-point energies with one atom displaced by ±0.015 Å, for a hand-built Hessian | 128 atoms | `energies.txt` |

`03_.../Hessian_Matrix.xlsx` collects the force-constant matrices extracted from `OUTCAR` for the 2-, 8-, 16-,
54- and 64-atom cells (one sheet each).

## VASP options used

| Tag | Values used | Meaning |
|---|---|---|
| `PREC` | Accurate (Normal, High in tests) | precision; sets FFT grids and default cutoff |
| `ENCUT` | 310 eV (580 eV for the relaxation) | plane-wave cutoff |
| `EDIFF` | 1e-5; 1e-6 in the 128-atom series; 1e-8 in the relaxation | electronic convergence (eV) |
| `EDIFFG` | −1e-4 | ionic convergence: forces below 1e-4 eV/Å |
| `IBRION` | 2 (conjugate-gradient relaxation), 1 (quasi-Newton), 5 (finite-difference Hessian), −1 (single point) | ionic algorithm |
| `ISIF` | 2 (ions only), 3 (ions + cell shape + volume) | what is relaxed and whether stress is computed |
| `NSW` | 1 (single step / finite differences), 80–100 (relaxations) | maximum number of ionic steps |
| `POTIM` | 0.015 | displacement step for `IBRION = 5` (Å) |
| `NFREE` | 2 | central differences: ± displacement of every atom in every direction |
| `ISYM` | 0 | symmetry switched off for the finite-difference runs |
| `ISMEAR` / `SIGMA` | 1 / 0.2 (Methfessel–Paxton); −5 (tetrahedron) for the relaxation | Brillouin-zone integration |
| `ALGO` / `IALGO` | Fast / 38 (Davidson) | electronic minimization |
| `NELMIN`, `NELMDL` | 6, −4 | minimum and initial non-self-consistent electronic steps |
| `LREAL` | Auto, then .FALSE. for the 128-atom series | real-space projection; .FALSE. is more accurate |
| `NGX/NGY/NGZ`, `ADDGRID` | 46 or 69; True | explicit FFT grid and extra grid for augmentation charges |
| `GGA` | PS | requested PBEsol |
| `KPOINTS` | Monkhorst–Pack 4×4×4 to 12×12×12 | k-point sampling (9×9×9 for the 54-atom relaxation) |

Pseudopotential: ultrasoft carbon from the VASP library (`TITEL = US C`).
**`POTCAR` files are not included**: VASP's license does not allow them to be redistributed.

## Notes for the record

- The finite-difference runs (03) used a = 3.7 Å, about 5 % larger than the relaxed value (3.52 Å) and the
  experimental value (3.567 Å). This is why the highest Γ-point frequency, 34.9 THz, is below the experimental
  Raman frequency of diamond (≈ 39.9 THz, 1332 cm⁻¹).
- The INCAR of the lattice-constant scan still has the title of the VASP tutorial it was copied from
  (`O atom in a box`), and it sets only `ISMEAR`, so all other tags take their defaults.
- `scripts/run_vasp_pbs.sh` is the PBS job script, with the cluster email and paths removed.

## Layout

```
01_lattice_constant_scan/          INCAR, KPOINTS, runfor.sh
02_cell_relaxation_54atoms/        INCAR, KPOINTS, POSCAR, CONTCAR (relaxed)
03_phonons_finite_differences_16atoms/
                                   INCAR, KPOINTS, POSCAR, frequencies_Gamma_THz.txt, Hessian_Matrix.xlsx
04_displacement_series_128atoms/   INCAR, KPOINTS, POSCAR_step1, energies.txt
scripts/                           run_vasp_pbs.sh
```
