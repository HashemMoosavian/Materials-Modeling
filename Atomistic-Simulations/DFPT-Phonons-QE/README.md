# Phonons of Elemental Crystals with Quantum ESPRESSO (DFPT)

Phonon dispersions and densities of states of Si, Ag, Al and W, computed with density-functional perturbation
theory (DFPT) in Quantum ESPRESSO 5.3.0. The calculations ran on the Sharif University of Technology HPC cluster
in December 2017.

Each numbered folder is one complete example: the inputs and the key results are at the top, and the raw
output (logs and dynamical matrices) is in `raw/`.

![Phonon dispersions](figures/phonon_dispersions.png)

## Examples

| Folder | Material | XC / pseudopotential | Status | Key result |
|---|---|---|---|---|
| `01_Si_diamond_PBE` | Si, diamond | PBE, `Si.pbe-rrkj.UPF` | ✅ complete | optical Γ 15.25 THz (exp. ≈ 15.5) |
| `02_Ag_fcc_PBE` | Ag, FCC | PBE, `Ag.pbe-d-rrkjus.UPF` | ✅ complete | LA(X) 4.72 THz (exp. ≈ 5.0) |
| `03_Al_fcc_PBE` | Al, FCC | PBE, `Al.pbe-rrkj.UPF` | ✅ complete | LA(X) 9.46 THz (exp. ≈ 9.7) |
| `04_Al_fcc_LDA` | Al, FCC | LDA, `Al.pz-vbc.UPF` | ✅ complete | LA(X) 9.93 THz; stiffer than PBE, as expected |
| `05_W_bcc_PBE` | W, BCC | PBE, `W.pbe-nsp-van.UPF` | ⏸ force constants done; dispersion step crashed | `W.fc` |

Frequencies are in `figures/summary.csv`. Experimental values are approximate (inelastic neutron scattering).

## Workflow in every folder

| Step | Program | Input → output |
|---|---|---|
| 1. Ground state (SCF) | `pw.x` | `<El>.scf.in` → `raw/<El>.scf.out` |
| 2. Phonons on a q-grid (DFPT) | `ph.x` | `<El>.ph.in` → `raw/<El>.ph.out`, `raw/dyn/<El>.dyn*` |
| 3. Real-space force constants | `q2r.x` | `q2r.in` → `<El>.fc` |
| 4. Dispersion along Γ–X–W–X–Γ–L | `matdyn.x` | `matdyn.in` → `<El>.freq`, `<El>.freq.gp` |
| 5. Phonon density of states | `matdyn.x` | `phdos.in` → `<El>.phdos` |
| 6. Plot | `plotband.x` | `plotband.in` → `freq.plot`, `freq.ps` |

`Hessian.nb` (Mathematica) imports the force constants (`<El>.fc`) for further analysis of the Hessian.
`scripts/run_phonons_diamond.sh` is the PBS job script, adapted from the QE example, that all runs were built from.

## Quantum ESPRESSO options used

**`pw.x` (SCF)**

| Option | Values used | Meaning |
|---|---|---|
| `calculation` | 'scf' | self-consistent ground state |
| `ibrav`, `celldm(1)` | 2 (FCC lattice; also used for diamond Si), 3 (BCC, W); a = 10.35 (Si), 7.856 (Ag), 7.67 (Al PBE), 7.48 (Al LDA), 6.02 (W) bohr | Bravais lattice and lattice constant |
| `nat`, `ntyp` | 2 atoms (Si), 1 atom (metals); 1 species | atoms in the primitive cell |
| `ecutwfc` | 40 Ry (Si, Al), 55 Ry (Ag), 30 Ry (W) | plane-wave cutoff for wavefunctions |
| `ecutrho` | 400 Ry (Si); default 4 × ecutwfc otherwise | cutoff for the charge density |
| `occupations`, `smearing`, `degauss` | metals: 'smearing'; 'mp' (Methfessel–Paxton, Ag) or 'marzari-vanderbilt' (Al, W); 0.05–0.06 Ry | Brillouin-zone integration for metals |
| `conv_thr` | 1e-9 Ry | SCF convergence |
| `mixing_beta` | 0.7 (0.2 for W) | charge-density mixing |
| `diagonalization` | 'cg' (Ag, Al); default Davidson otherwise | eigensolver |
| `tstress`, `tprnfor` | .true. | print stress and forces |
| `K_POINTS automatic` | 8×8×8 (Si, W), 12×12×12 (Ag, Al) | Monkhorst–Pack k-grid |

**`ph.x` (DFPT)**

| Option | Values used | Meaning |
|---|---|---|
| `ldisp` | .true. | phonons on a uniform grid of q-points |
| `nq1, nq2, nq3` | 8×8×8 (Si, W), 12×12×12 (Ag, Al) | q-grid (29 or 72 irreducible q-points) |
| `tr2_ph` | 1e-12 | self-consistency threshold for the phonon response |
| `amass(1)` | atomic mass (u) | mass used for the dynamical matrix |
| `fildyn` | `raw/dyn/<El>.dyn` | output dynamical matrices |

**`q2r.x` and `matdyn.x` (post-processing)**

| Option | Values used | Meaning |
|---|---|---|
| `zasr` / `asr` | 'simple' | acoustic sum rule (zero acoustic frequencies at Γ) |
| `flfrc` | `<El>.fc` | real-space force constants |
| `q_in_band_form` | .true. | path given by high-symmetry points: Γ(40) X(20) W(20) X(40) Γ(40) L |
| `dos`, `nk1..3` | .true., 6×6×6 | phonon density of states and its q-grid |

Pseudopotentials were read from the cluster library (`/share/apps/QE/upf_files/`) and are **not included**.
The file names are listed above, and most are in the Quantum ESPRESSO pseudopotential library.

## Notes for the record

- **File names.** All runs were copied from the QE diamond example, so every file was originally called `C.*`
  (`C888.fc`, `c.phdos`). In 2026 they were renamed to the element, and the names inside the inputs and notebooks
  were updated to match. The logs in `raw/` are the originals and still show the old names. Some `ph.in`
  titles also still say "phonons of Al" or "of Diamond".
- **W:** `matdyn.x` stopped with `Letter not recognized X` (`raw/CRASH.txt`). The q-path uses FCC points, but W is
  BCC (Γ–H–N–Γ–P–H). `W.fc` is fine, so only the dispersion step needs to be rerun. This run was originally
  stored in an `FCC/` folder.
- **The phonon DOS** used a coarse 6³ q-grid, so the DOS curves are not smooth.
- **Paths:** `pseudo_dir` and `outdir` in the inputs point to the original cluster directories. Change them before rerunning.
- `raw/matdyn.freq*` and `raw/matdyn.modes` are from an earlier, coarser dispersion run (16 points).

## Open items

- [ ] Fix the W q-path to BCC points and rerun `matdyn.x`.
- [ ] Recompute every DOS on a dense grid (≥ 20³).
- [ ] Add convergence tests (ecutwfc, k-grid, q-grid) and overlay experimental dispersion data.

## Layout

```
0X_<material>/            inputs (*.in), force constants (<El>.fc), dispersion (<El>.freq, <El>.freq.gp),
                          DOS (<El>.phdos), plot (freq.ps), Hessian.nb
0X_<material>/raw/        logs (*.out), dynamical matrices (dyn/), earlier matdyn files
scripts/                  run_phonons_diamond.sh (PBS job script), plot_phonons.py
figures/                  phonon_dispersions.png, summary.csv
```

Regenerate the figure with `python3 scripts/plot_phonons.py` (Python 3 with numpy and matplotlib).
