"""Plot phonon dispersions and densities of states from the Quantum ESPRESSO (matdyn.x) output.

Reads <material>/<El>.freq.gp (dispersion along G-X-W-X'-G-L, cm^-1) and <material>/<El>.phdos (DOS),
writes figures/phonon_dispersions.png and figures/summary.csv.

Run from the repository root:  python3 scripts/plot_phonons.py
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
CM_TO_THZ = 1 / 33.35641
# q-path written in every matdyn.in: G(40) X(20) W(20) X'(40) G(40) L(1)  -> label positions by row index
LABELS = [(0, "Γ"), (40, "X"), (60, "W"), (80, "X"), (120, "Γ"), (160, "L")]
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"

PANELS = [  # title, [(folder, element, label, colour)]
    ("Si (diamond), PBE", [("01_Si_diamond_PBE", "Si", None, BLUE)]),
    ("Ag (FCC), PBE", [("02_Ag_fcc_PBE", "Ag", None, BLUE)]),
    ("Al (FCC): PBE vs LDA", [("03_Al_fcc_PBE", "Al", "PBE", BLUE), ("04_Al_fcc_LDA", "Al", "LDA", ORANGE)]),
]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#9c9c9c",
    "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 200, "savefig.bbox": "tight",
})


def load(folder, el):
    d = np.loadtxt(os.path.join(ROOT, folder, f"{el}.freq.gp"))
    dos = np.loadtxt(os.path.join(ROOT, folder, f"{el}.phdos"))
    return d[:, 0], d[:, 1:] * CM_TO_THZ, dos[:, 0] * CM_TO_THZ, dos[:, 1]


def main():
    fig = plt.figure(figsize=(14, 3.9))
    outer = fig.add_gridspec(1, 3, wspace=0.22)
    rows = []
    for k, (title, runs) in enumerate(PANELS):
        sub = outer[k].subgridspec(1, 2, width_ratios=[4, 1], wspace=0.05)
        ax, axd = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
        top = 0
        for folder, el, lab, col in runs:
            x, f, fd, g = load(folder, el)
            for j in range(f.shape[1]):
                ax.plot(x, f[:, j], color=col, lw=1.6, label=lab if j == 0 else None)
            axd.plot(g / g.max(), fd, color=col, lw=1.4)
            top = max(top, f.max())
            rows.append([folder, f"{f.max():.2f}", f"{f[40].max():.2f}", f"{f[160].max():.2f}"])
        for i, name in LABELS:
            ax.axvline(x[i], color=GRID, lw=0.8, zorder=0)
        ax.set_xticks([x[i] for i, _ in LABELS], [n for _, n in LABELS])
        ax.set_xlim(x[0], x[-1]); ax.set_ylim(0, top * 1.08)
        ax.set_ylabel("frequency (THz)")
        ax.set_title(title, loc="left", fontsize=10, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.6)
        if len(runs) > 1:
            ax.legend(loc="lower right", fontsize=8)
        axd.set_ylim(ax.get_ylim()); axd.set_yticks([]); axd.set_xticks([])
        axd.set_xlabel("DOS", color=INK2)
        axd.spines["left"].set_visible(False)
    fig.suptitle("Phonon dispersions and densities of states (Quantum ESPRESSO, DFPT)", x=0.07, ha="left",
                 fontsize=11, color=INK, y=1.04)
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    fig.savefig(os.path.join(ROOT, "figures", "phonon_dispersions.png"))
    with open(os.path.join(ROOT, "figures", "summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["run", "max_freq_THz", "max_freq_at_X_THz", "max_freq_at_L_THz"])
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
