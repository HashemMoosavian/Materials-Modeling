# Review of the 2015 work (December 2026)

Full write-up: [`Review_2026.pdf`](Review_2026.pdf). It covers what was checked, what was improved and what is left to do.

> **What this folder is.** An AI-assisted review (Claude, December 2026) of the original 2015 project.
> It is **not part of the original coursework**, and none of the original results were changed.
> The original work is everything outside this folder: the LAMMPS inputs, the MATLAB scripts, the plots in
> `results/plots/`, and the English translation of the report in `docs/Report_EN.pdf`.
>
> The raw trajectories (about 6 GB) were not kept. The re-analysis here therefore uses dislocation positions
> **digitized from the original plot images** (about ±0.5 Å, one point every 0.1 ps), together with the saved
> relaxed structures and `log.lammps` files.

## Verdict

The qualitative picture holds: the edge dislocation glides on its slip plane, its speed rises with stress
and stays well below the shear-wave speed of Ta (≈ 20 Å/ps), and the drag coefficient rises with temperature.
**The quantitative results (velocities and B) should not be quoted as values for tantalum.** The boundary
conditions and box sizes change the stress that actually acts on the dislocation, and the
velocity–stress chart in the report cannot be reproduced from the runs.

## Original vs re-analysis at a glance

| | Original report (2015) | Re-analysis (2026, this folder) |
|---|---|---|
| Stresses on the velocity chart | 150, 240, 350, 440, 450, 500, 650, 700, 710, 750 MPa | 150, 300, 500, 750 MPa (the stresses actually simulated) |
| B at 100 K | 2.37 × 10⁻⁴ Pa·s | (1.8 ± 0.3) × 10⁻⁴ Pa·s |
| B at 300 K | 2.92 × 10⁻⁴ Pa·s | (3.5 ± 1.9) × 10⁻⁴ Pa·s |
| B at 500 K | 3.67 × 10⁻⁴ Pa·s | (4.5 ± 1.1) × 10⁻⁴ Pa·s |
| Trend of B with T | increases | increases |

The re-analysis fits a robust straight line to the second half of each position curve to get the velocity,
then fits σ against v at each temperature to get B = b·dσ/dv (`data/velocities.csv`, `data/drag_coefficient.csv`).
Both columns share the problems listed below. The right-hand column is a consistency check, not a corrected result.

## Findings

### Simulation setup

1. **The load is applied across a periodic boundary.** The box is periodic in all directions (`boundary p p p`).
   The top and bottom layers that receive the opposing forces are neighbours across the y boundary
   (1.4 Å apart in y), so most of the load shears that interface instead of the crystal that holds the
   dislocation. The usual setup is periodic in x and z, with free surfaces or rigid blocks in y
   (Osetsky & Bacon, *MSMSE* 11, 427, 2003).
2. **There is an odd number of (110) layers in y** (31 in the large box, 15 in the small one). The ABAB stacking
   breaks at the periodic boundary, leaving a faulted interface where the load is applied ([Fig. 1](figures/fig1_relaxed_structure.png) a, c).
3. **L_z is not a whole number of lattice periods** (54.0 Å = 6.67 × a₀√6). This leaves a fault plane that crosses the
   dislocation line, and about 50 % of the atoms beside it are defective (Fig. 1b).
4. **The cut left by the removed half-plane did not close.** A band of defective atoms runs from the core to the
   bottom of the box (Fig. 1a).
5. **The saved σ = 500 MPa run was not at 300 K.** Its thermostat damping was 100 ps (0.1 ps elsewhere), and the log shows
   150–200 K ([Fig. 5](figures/fig5_temperature_from_logs.png)). Every run also starts near 150 K, because the
   velocities were assigned before minimization.
6. **The saved inputs do not match the plotted runs.** The plotted dislocations travel past 72 Å, which is longer
   than the small box. The plotted runs therefore used the large box with the half-plane at x ≈ 10 Å; only
   `2_loading/sigma150_T300K` matches. No inputs were kept for the 100 K and 500 K runs.

![Relaxed structure](figures/fig1_relaxed_structure.png)

### Results and analysis

7. **The velocity–stress chart does not match the simulated stresses or the position plots** ([Fig. 3](figures/fig3_velocity_vs_stress.png)).
   B itself was computed correctly from the chart: refitting the chart's own points gives 2.34, 3.05 and 4.17 × 10⁻⁴ Pa·s.
8. **Several runs had not reached a steady state** (150 MPa at 300 K and 500 K; 300 MPa at 100 K), so their velocities are lower bounds.
9. **At low stress the hotter runs are faster.** At 150 MPa the speed is 0.24, 3.5 and 3.4 Å/ps at 100, 300 and 500 K.
   Pure phonon drag would make hotter runs *slower*. Faster-when-hotter points to thermally activated
   motion past obstacles (probably the planar faults in items 2–3). So at low stress the runs measure
   pinning, not drag, and a single B fitted over all stresses mixes the two regimes.
10. **The magnitude of B is about 10× higher than typical MD values** for metals near room temperature (≈ 10⁻⁵ Pa·s),
    which is consistent with the dislocation feeling less than the applied stress. A Ta-specific literature value was not checked.

![Position vs time](figures/fig2_position_vs_time.png)
![Velocity vs stress](figures/fig3_velocity_vs_stress.png)
![Drag coefficient](figures/fig4_drag_coefficient.png)

### Theory text of the original report

The English translation corrects these:
- the potential section described only Lennard-Jones (EAM was used);
- the Euler velocity update;
- the truncation orders in the backward Taylor and central-difference formulas;
- the probability-density symbol;
- the angular-momentum expression.

## Recommendations for a rerun

- `boundary p s p` (or `p f p`), with rigid top and bottom blocks loaded by force or displacement.
- An even number of (110) layers in y and a whole number of a₀√6 periods in z.
- Build the dislocation from its displacement field, or remove the half-plane and rescale the two halves by ±b/2.
- Use the potential's own lattice constant at each temperature, and check the pressure after equilibration.
- Assign velocities after minimization; use Tdamp ≈ 0.1 ps.
- Run until X_c(t) is linear for at least 10 ps; dump unwrapped coordinates (`xu`).
- Fit B only in the linear, drag-controlled regime (high stress).
- Keep the input, the log and a reduced trajectory for every run.

## Contents of this folder

```
Review_2026.pdf             this review as a PDF (LaTeX source in report/)
analysis/mdtools.py         read LAMMPS data/log files; centro-symmetry parameter
analysis/digitize_plots.py  recover (t, Xc) points from results/plots/*.jpg
analysis/make_figures.py    figures/ and data/
figures/                    fig1–fig5
data/                       digitized_positions.csv, velocities.csv, drag_coefficient.csv
```

Reproduce everything from the repository root (Python 3 with numpy, scipy, matplotlib and pillow):

```bash
python3 review_2026/analysis/digitize_plots.py
python3 review_2026/analysis/make_figures.py
```
