"""Build every figure in review_2026/figures/ and the tables in review_2026/data/.

Inputs (all inside the repository):
  review_2026/data/digitized_positions.csv   from digitize_plots.py
  2_loading/sigma150_T300K/restart.equil  relaxed large-box structure (half-plane at x ~ 10 A)
  2_loading/*/log.lammps                  thermo output of the saved runs

Run:  python3 review_2026/analysis/digitize_plots.py && python3 review_2026/analysis/make_figures.py
"""
import csv, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import theilslopes, linregress

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, HERE)
from mdtools import read_data, csp, read_log  # noqa: E402

FIG = os.path.join(HERE, "..", "figures")
DATA = os.path.join(HERE, "..", "data")
os.makedirs(FIG, exist_ok=True)

A0 = 3.3058                      # lattice constant, A
B_VEC = A0 * math.sqrt(3) / 2    # Burgers vector, A (2.863)

# palette (validated): categorical slots 1-3 for temperature, ordinal blue ramp for stress
T_COL = {100: "#257de0", 300: "#f47230", 500: "#00b894"}
S_COL = {150: "#84b9f3", 300: "#338ced", 500: "#1b64be", 750: "#0e3d7e"}
INK, INK2, GRID, GREY = "#191919", "#666666", "#e6e6e6", "#9c9c9c"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GREY,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight",
})

# Values read off the velocity-stress chart of the original (Persian) report, page 21.
REPORT_CHART = {
    100: [(0.39, 150), (1.84, 240), (5.15, 500), (7.22, 710)],
    300: [(0.68, 150), (4.02, 450), (5.73, 650), (6.02, 750)],
    500: [(1.96, 150), (3.90, 350), (4.42, 440), (5.64, 700)],
}
REPORT_B = {100: 2.37e-4, 300: 2.92e-4, 500: 3.67e-4}   # Pa s, as printed in the report


# ---------------------------------------------------------------- data
def load_positions():
    runs = {}
    with open(os.path.join(DATA, "digitized_positions.csv")) as f:
        for r in csv.DictReader(f):
            runs.setdefault((int(r["sigma_MPa"]), int(r["T_K"]), r["plot"]), []).append(
                (float(r["t_ps"]), float(r["Xc_A"])))
    return {k: np.array(v) for k, v in runs.items()}


def fit_velocities(runs):
    """Steady-state velocity = robust (Theil-Sen) slope over the second half of each run.
    The 750 MPa / 300 K run is cut at 8.6 ps, where the core crosses the periodic x boundary."""
    out = {}
    for (s, T, p), d in runs.items():
        t, X = d[:, 0], d[:, 1]
        m = t < 8.6 if "linear-fit" in p else t >= 0.5 * t.max()
        v, icpt, lo, hi = theilslopes(X[m], t[m])
        out[(s, T)] = dict(v=v, lo=lo, hi=hi, icpt=icpt, t_fit=(t[m].min(), t[m].max()),
                           v_all=theilslopes(X, t)[0], t_end=t.max(), plot=p)
    return out


def drag_from(vel_by_T):
    """B = b * d(sigma)/dv from a straight-line fit of sigma (Pa) against v (m/s)."""
    res = {}
    for T, pts in vel_by_T.items():
        v = np.array([p[0] for p in pts]) * 100.0      # A/ps -> m/s
        s = np.array([p[1] for p in pts]) * 1e6        # MPa -> Pa
        lr = linregress(v, s)
        res[T] = dict(B=lr.slope * B_VEC * 1e-10, dB=lr.stderr * B_VEC * 1e-10,
                      sigma0=lr.intercept / 1e6, r2=lr.rvalue ** 2)
    return res


# ---------------------------------------------------------------- figures
def fig_structure():
    d = read_data(os.path.join(ROOT, "2_loading", "sigma150_T300K", "restart.equil"))
    p, box = d["pos"], d["box"]
    cache = os.path.join(DATA, "csp_sigma150_restart.npy")
    if os.path.exists(cache) and len(np.load(cache)) == len(p):
        c = np.load(cache)
    else:
        c = csp(p, box)
        np.save(cache, c)
    L = box[:, 1] - box[:, 0]
    period_z = A0 * math.sqrt(6)
    cmap = LinearSegmentedColormap.from_list("csp", ["#efefef", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"])

    fig = plt.figure(figsize=(10, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[2.2, 1, 1], wspace=0.42)
    ax = fig.add_subplot(gs[0])
    zc = 0.5 * (box[2, 0] + box[2, 1])
    m = np.abs(p[:, 2] - zc) < 6.0
    o = np.argsort(c[m])
    sc = ax.scatter(p[m, 0][o], p[m, 1][o], c=np.clip(c[m][o], 0, 12), cmap=cmap, s=9, lw=0)
    ax.set_aspect("equal")
    ax.set_xlim(box[0]); ax.set_ylim(box[1])
    ax.set_xlabel("x = [111]  (Å)"); ax.set_ylabel("y = [-101]  (Å)")
    ax.set_title("(a) Relaxed structure, central 12 Å slab", loc="left", fontsize=10, color=INK)
    ax.grid(False)
    ax.annotate("edge dislocation core", xy=(10, 0), xytext=(28, 14), color=INK, fontsize=8,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.annotate("faulted layer at the\nperiodic y boundary", xy=(60, box[1, 1] - 1), xytext=(52, 22),
                color=INK, fontsize=8, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.annotate("band below the core along\nthe removed half-plane", xy=(10, -22), xytext=(28, -22), color=INK,
                fontsize=8, va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.16, aspect=40)
    cb.set_label("centro-symmetry P (Å²), clipped at 12", color=INK2); cb.outline.set_visible(False)

    hi = c > 2.0
    ax2 = fig.add_subplot(gs[1])
    bins = np.linspace(box[2, 0], box[2, 1], 21)
    h_all, _ = np.histogram(p[:, 2], bins)
    h_hi, _ = np.histogram(p[hi, 2], bins)
    zc_ = 0.5 * (bins[1:] + bins[:-1])
    ax2.barh(zc_, 100 * h_hi / h_all, height=np.diff(bins) - 0.4, color="#338ced")
    ax2.set_xlabel("defective atoms (%)"); ax2.set_ylabel("z = [1-21]  (Å)")
    ax2.set_title("(b) along the line", loc="left", fontsize=10, color=INK)
    ax2.set_ylim(box[2])
    ax2.text(0.97, 0.5, f"L_z = {L[2]:.1f} Å\n= {L[2] / period_z:.2f} periods\n(not an integer)",
             transform=ax2.transAxes, ha="right", va="center", fontsize=8, color=INK)

    ax3 = fig.add_subplot(gs[2])
    bins = np.linspace(box[1, 0], box[1, 1], 25)
    h_all, _ = np.histogram(p[:, 1], bins)
    h_hi, _ = np.histogram(p[hi, 1], bins)
    yc_ = 0.5 * (bins[1:] + bins[:-1])
    ax3.barh(yc_, 100 * h_hi / np.maximum(h_all, 1), height=np.diff(bins) - 0.4, color="#338ced")
    ax3.set_xlabel("defective atoms (%)"); ax3.set_ylabel("y = [-101]  (Å)")
    ax3.set_title("(c) across the slip plane", loc="left", fontsize=10, color=INK)
    ax3.set_ylim(box[1])
    nlay = L[1] / (A0 * math.sqrt(2) / 2)
    ax3.text(0.97, 0.75, f"{nlay:.0f} (110) layers\n(odd: AB stacking\nbreaks at boundary)",
             transform=ax3.transAxes, ha="right", va="center", fontsize=8, color=INK)
    fig.suptitle("Edge dislocation in BCC Ta after relaxation (atoms coloured by centro-symmetry; P > 2 Å² = defective)",
                 x=0.06, ha="left", fontsize=10.5, color=INK, y=1.02)
    fig.savefig(os.path.join(FIG, "fig1_relaxed_structure.png"))
    plt.close(fig)
    return dict(N=len(p), Lz_periods=L[2] / period_z, y_layers=nlay,
                gap_y=(p[:, 1].min() + L[1]) - p[:, 1].max())


def fig_positions(runs, vel):
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, T in zip(axs, (100, 300, 500)):
        for s in (150, 300, 500, 750):
            key = [k for k in runs if k[0] == s and k[1] == T][0]
            d = runs[key]
            ax.plot(d[:, 0], d[:, 1], "o", ms=2.6, color=S_COL[s], mec="none")
            f = vel[(s, T)]
            tt = np.array(f["t_fit"])
            ax.plot(tt, f["icpt"] + f["v"] * tt, "-", lw=2, color=S_COL[s])
            ax.text(d[-1, 0] + 0.3, f["icpt"] + f["v"] * tt[1], f"{s} MPa", fontsize=7.5,
                    color=INK2, va="center")
        ax.set_title(f"T = {T} K", loc="left", fontsize=10, color=INK)
        ax.set_xlabel("time (ps)")
        ax.set_xlim(0, 24)
    axs[0].set_ylabel("dislocation position Xc (Å)")
    fig.suptitle("Dislocation position vs time (points digitised from the original plots; lines = fit over the second half)",
                 x=0.06, ha="left", fontsize=10.5, color=INK, y=1.03)
    fig.savefig(os.path.join(FIG, "fig2_position_vs_time.png"))
    plt.close(fig)


def fig_velocity(vel):
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    for ax, T in zip(axs, (100, 300, 500)):
        S = np.array([150, 300, 500, 750])
        V = np.array([vel[(s, T)]["v"] for s in S])
        lo = np.array([vel[(s, T)]["lo"] for s in S]); hi = np.array([vel[(s, T)]["hi"] for s in S])
        ax.errorbar(S, V, yerr=[V - lo, hi - V], fmt="o-", color=T_COL[T], ms=6, lw=2, capsize=3,
                    label="re-analysis of the runs")
        rc = np.array(REPORT_CHART[T])
        ax.plot(rc[:, 1], rc[:, 0], "s--", color=GREY, mfc="white", ms=6, lw=1.4, label="original report chart")
        ax.set_title(f"T = {T} K", loc="left", fontsize=10, color=INK)
        ax.set_xlabel("applied shear stress σ (MPa)")
        ax.set_xticks([150, 300, 500, 750])
    axs[0].set_ylabel("steady velocity v (Å/ps)")
    axs[0].legend(loc="upper left", fontsize=8)
    fig.suptitle("Dislocation velocity vs applied stress: the report's chart does not match the simulated stresses",
                 x=0.06, ha="left", fontsize=10.5, color=INK, y=1.04)
    fig.savefig(os.path.join(FIG, "fig3_velocity_vs_stress.png"))
    plt.close(fig)


def fig_drag(Bnew, Bchart):
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    T = np.array([100, 300, 500])
    ax.plot(T, [REPORT_B[t] * 1e4 for t in T], "s--", color=GREY, mfc="white", ms=7, lw=1.4)
    ax.errorbar(T, [Bnew[t]["B"] * 1e4 for t in T], yerr=[Bnew[t]["dB"] * 1e4 for t in T],
                fmt="o-", color="#257de0", ms=7, lw=2, capsize=3)
    ax.text(505, REPORT_B[500] * 1e4, " original report", color=INK2, fontsize=8, va="center")
    ax.text(505, Bnew[500]["B"] * 1e4, " re-analysis", color=INK2, fontsize=8, va="center")
    ax.set_xlim(50, 620); ax.set_ylim(0, None)
    ax.set_xlabel("temperature T (K)"); ax.set_ylabel("drag coefficient B (10⁻⁴ Pa·s)")
    ax.set_title("Drag coefficient B = b · dσ/dv", loc="left", fontsize=10.5, color=INK)
    fig.savefig(os.path.join(FIG, "fig4_drag_coefficient.png"))
    plt.close(fig)


def fig_thermo():
    runs = [("2_loading/sigma500_T300K/log.lammps", "σ = 500 MPa, small box, Tdamp = 100 ps", "#257de0"),
            ("2_loading/sigma750_T300K/log.lammps", "σ = 750 MPa, small box, Tdamp = 0.1 ps", "#f47230"),
            ("2_loading/sigma750_T300K_large-box/log.lammps", "σ = 750 MPa, large box, Tdamp = 0.1 ps", "#00b894")]
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    for path, lab, col in runs:
        head, a = read_log(os.path.join(ROOT, path))
        t = a[:, head.index("Step")] * 0.001
        T = a[:, head.index("Temp")]
        k = 20
        Ts = np.convolve(T, np.ones(k) / k, mode="valid")
        ax.plot(t[k - 1:], Ts, lw=2, color=col)
        ly = {"#257de0": Ts[-1], "#f47230": 262, "#00b894": 322}[col]
        ax.annotate(lab, xy=(t[-1], Ts[-1]), xytext=(t[-1] + 1.0, ly), fontsize=7.5, color=INK2, va="center",
                    arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6))
    ax.axhline(300, color=INK2, lw=0.8, ls=":")
    ax.text(44, 288, "target 300 K", fontsize=7.5, color=INK2)
    ax.set_xlim(0, 66); ax.set_ylim(0, 345)
    ax.set_xlabel("time (ps)"); ax.set_ylabel("temperature (K, 0.2 ps running mean)")
    ax.set_title("Temperature in the saved loading runs (from log.lammps)", loc="left", fontsize=10.5, color=INK)
    fig.savefig(os.path.join(FIG, "fig5_temperature_from_logs.png"))
    plt.close(fig)


def main():
    runs = load_positions()
    vel = fit_velocities(runs)
    with open(os.path.join(DATA, "velocities.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sigma_MPa", "T_K", "v_A_per_ps", "v_low", "v_high", "fit_from_ps", "fit_to_ps",
                    "v_whole_run", "run_length_ps"])
        for (s, T), r in sorted(vel.items(), key=lambda k: (k[0][1], k[0][0])):
            w.writerow([s, T, f"{r['v']:.2f}", f"{r['lo']:.2f}", f"{r['hi']:.2f}", f"{r['t_fit'][0]:.1f}",
                        f"{r['t_fit'][1]:.1f}", f"{r['v_all']:.2f}", f"{r['t_end']:.1f}"])
    Bnew = drag_from({T: [(vel[(s, T)]["v"], s) for s in (150, 300, 500, 750)] for T in (100, 300, 500)})
    Bchart = drag_from(REPORT_CHART)
    with open(os.path.join(DATA, "drag_coefficient.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["T_K", "B_report_Pa_s", "B_from_report_chart_Pa_s", "B_reanalysis_Pa_s", "B_reanalysis_stderr",
                    "sigma0_reanalysis_MPa", "r2_reanalysis"])
        for T in (100, 300, 500):
            w.writerow([T, f"{REPORT_B[T]:.2e}", f"{Bchart[T]['B']:.2e}", f"{Bnew[T]['B']:.2e}",
                        f"{Bnew[T]['dB']:.1e}", f"{Bnew[T]['sigma0']:.0f}", f"{Bnew[T]['r2']:.2f}"])
    info = fig_structure()
    fig_positions(runs, vel)
    fig_velocity(vel)
    fig_drag(Bnew, Bchart)
    fig_thermo()
    print("structure:", {k: round(v, 3) for k, v in info.items()})
    for T in (100, 300, 500):
        print(T, {k: (f"{v:.2e}" if abs(v) < 1e-2 else round(v, 2)) for k, v in Bnew[T].items()},
              "chart-fit B=%.2e" % Bchart[T]["B"])


if __name__ == "__main__":
    main()
