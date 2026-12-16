# Edge Dislocation Motion in BCC Tantalum — Molecular Dynamics (LAMMPS + MATLAB)

Molecular dynamics simulation of a single edge dislocation in BCC tantalum driven by shear stress
(150–750 MPa) at 100, 300 and 500 K. The dislocation is tracked with the centro-symmetry parameter, and its
steady velocity gives the **drag coefficient B(T)**.

Course project, *Plasticity in Crystalline Materials*, Sharif University of Technology, December 2015.

| | What it is |
|---|---|
| **Original work (2015)** | LAMMPS inputs, MATLAB scripts, the result plots in `results/plots/`, and the report (`docs/Report_EN.pdf`, an English translation of the original Persian report) |
| **[`review_2026/`](review_2026/REVIEW.md)** | A later AI-assisted review of this work, done in December 2026: setup issues, a re-analysis, and new figures, plus what to do next. The full write-up is [`Review_2026.pdf`](review_2026/Review_2026.pdf). It is kept separate and changes none of the original results. |

## Method

| Item | Setting |
|---|---|
| Code | LAMMPS (15 May 2015), MATLAB, VMD 1.9.1 |
| Material | Ta, BCC, a₀ = 3.3058 Å |
| Potential | EAM, Ravelo et al. 2013 (`potential/Ta1_Ravelo_2013.eam.alloy`, `pair_style eam/fs`) |
| Orientation | x = [111] (glide), y = [-101] (slip-plane normal), z = [1-21] (line) |
| Burgers vector | b = a₀√3/2 = 2.86 Å |
| Dislocation | half-plane of atoms removed for y < 0, then CG minimization |
| Boxes | 100.2 × 72.5 × 54.0 Å (≈21,100 atoms) and 71.6 × 35.1 × 54.0 Å (7,258 atoms), periodic |
| Loading | equal and opposite `fix addforce` on the top and bottom layers, F = σ·Lx·Lz |
| Thermostat | Nosé–Hoover NVT, time step 1 fs |
| Tracking | centro-symmetry 4 < P < 6 Å² on the slip plane; X_c = mean x of the core atoms |

## Results (original, 2015)

![Dislocation position vs time, σ = 500 MPa, T = 100 K](results/plots/position_sigma500_T100K.jpg)

All twelve stress–temperature combinations are in `results/plots/`. From the steady velocity against stress:

| T (K) | B (Pa·s) |
|---|---|
| 100 | 2.37 × 10⁻⁴ |
| 300 | 2.92 × 10⁻⁴ |
| 500 | 3.67 × 10⁻⁴ |

B rises with temperature, as expected for phonon drag. The full write-up is [`docs/Report_EN.pdf`](docs/Report_EN.pdf).

> **Caveat (from the 2026 review).** The setup has boundary-condition and box-size problems that change the
> stress the dislocation actually feels. The trend is meaningful, but the values above should not be quoted
> as tantalum's drag coefficient. See [`review_2026/REVIEW.md`](review_2026/REVIEW.md).

## Repository layout

```
potential/                  EAM potential for Ta (Ravelo 2013)
1_relaxation/               build crystal, insert the edge dislocation, minimize
  in.relax_large-box          -> restart_large-box.equil
  in.relax_small-box          -> restart_small-box.equil
2_loading/                  apply shear stress at temperature T
  in.load_template
  sigma150_T300K/ sigma500_T300K/ sigma750_T300K/ sigma750_T300K_large-box/   inputs + logs
  early_trials/
3_velocity_extraction/      MATLAB: track_dislocation.m, PLOT.m, PLOT2.m
results/plots/              original position-vs-time plots (σ, T in the file name)
visualization/vmd/          VMD session + relaxed-dislocation snapshot (PDB)
screw_dislocation_wip/      unfinished screw-dislocation setup
docs/Report_EN.pdf          report (English translation); LaTeX source in docs/report_en/
review_2026/                2026 review: Review_2026.pdf, REVIEW.md, analysis scripts, figures, data
```

## How to run

```bash
cd 1_relaxation && lmp -in in.relax_small-box               # relaxed structure
cd ../2_loading/sigma750_T300K && lmp -in in.load            # writes dumpperfect1.xyz
# MATLAB, in the folder with dumpperfect1.xyz:
track_dislocation
```

`track_dislocation.m` expects dumps written as `id x y z c_cdf` for the slip-plane group `pl`
(`sigma150_T300K` and `sigma750_T300K_large-box` write this format). Set the number of frames (`notim`) in the script.
Notes that begin with `# ---- Notes added in 2026` at the top of an input file are not part of the original input.

## Data

The raw trajectories (about 6 GB of `.xyz` dumps) are not included. The repository keeps the inputs, logs,
relaxed structures, plots and the VMD snapshot: about 17 MB in total, with the largest file at 5.4 MB.

## Open items (to check later)

- [ ] Rerun with corrected boundaries and box sizes (list in `review_2026/REVIEW.md`) to get usable velocities and B.
- [ ] Recreate the inputs of the 100 K and 500 K runs (not saved) and of the large-box 750 MPa run (its relaxed structure, 21,128 atoms, was not kept).
- [ ] Check the lattice constant against the potential's equilibrium value at each temperature (pressure is not in the logs).
- [ ] Compare B with published MD values for Ta edge dislocations.
- [ ] Make the dump format of all loading inputs match `track_dislocation.m`.
- [ ] Finish the screw-dislocation setup (`screw_dislocation_wip/`).

## Credits

Course project, *Plasticity in Crystalline Materials*, Department of Civil Engineering, Sharif University of
Technology, December 2015. Instructor: Dr. Davoudi. Group: Mahmoud Esmaeili, Seyed Mostafa Alavi, Hashem Moosavian.

Potential: R. Ravelo, T. C. Germann, O. Guerrero, Q. An, B. L. Holian, *Phys. Rev. B* 88, 134101 (2013).
