"""Recover (t, Xc) data points from the original MATLAB position-vs-time JPGs.

The raw LAMMPS trajectories were not kept, so the only record of the dislocation
position is the set of plots in results/plots/.  This script finds the axes frame,
detects the circle markers, and maps them back to data coordinates using the axis
limits read from each plot.  Output: review_2026/data/digitized_positions.csv
"""
import csv, os
import numpy as np
from PIL import Image
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
PLOTS = os.path.join(HERE, "..", "..", "results", "plots")
OUT = os.path.join(HERE, "..", "data")

# file stem: (sigma MPa, T K, t_min, t_max, X_min, X_max, marker colour)
AXES = {
    "position_sigma150_T100K":            (150, 100, 0, 5,  9, 17,  "blue"),
    "position_sigma150_T300K":            (150, 300, 0, 20, 0, 60,  "blue"),
    "position_sigma150_T500K":            (150, 500, 0, 20, 0, 70,  "blue"),
    "position_sigma300_T100K":            (300, 100, 0, 10, 5, 30,  "blue"),
    "position_sigma300_T300K":            (300, 300, 0, 20, 0, 90,  "blue"),
    "position_sigma300_T500K":            (300, 500, 0, 20, 0, 100, "blue"),
    "position_sigma500_T100K":            (500, 100, 0, 15, 0, 90,  "blue"),
    "position_sigma500_T300K":            (500, 300, 0, 15, 0, 100, "blue"),
    "position_sigma500_T500K":            (500, 500, 0, 12, 0, 70,  "blue"),
    "position_sigma750_T100K":            (750, 100, 0, 12, 0, 100, "blue"),
    "position_sigma750_T300K_linear-fit": (750, 300, 0, 9,  30, 90, "black"),  # frame above the caption box
    "position_sigma750_T500K":            (750, 500, 0, 12, 0, 90,  "blue"),
}


def frame(img, ymax=None):
    """Pixel box (x0, x1, y0, y1) of the axes rectangle (the long dark grey/black lines)."""
    a = np.asarray(img.convert("RGB")).astype(int)
    dark = (a.max(-1) < 120) & (np.abs(a[..., 2] - a[..., 0]) < 40)
    if ymax:
        dark[ymax:] = False
    rows = dark.sum(1)
    r = np.where(rows > 0.5 * rows.max())[0]
    y0, y1 = r.min(), r.max()
    cols = dark[y0:y1 + 1].sum(0)
    c = np.where(cols > 0.85 * (y1 - y0))[0]
    x0, x1 = c.min(), c.max()
    return x0, x1, y0, y1


def ring(radius):
    n = int(np.ceil(radius)) + 2
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    rr = np.hypot(xx, yy)
    return np.where(np.abs(rr - radius) < 0.8, 1.0, 0.0)


def marker_mask(img, colour):
    a = np.asarray(img.convert("RGB")).astype(int)
    R, G, B = a[..., 0], a[..., 1], a[..., 2]
    if colour == "blue":
        return (B > 55) & (B - R > 40) & (B - G > 40)
    return (a.max(-1) < 100) & (np.abs(B - R) < 30)   # black circles (fitted line is blue)


def markers(img, colour, box, t0, t1, dt=0.1, radius=3.3):
    """One marker per sample time.

    MATLAB plotted every 10th dump frame, i.e. one point every 0.1 ps, so the
    marker centres sit on known columns.  For each column we take the row that
    best matches a ring of the marker radius (robust to overlapping circles)."""
    m = marker_mask(img, colour).astype(float)
    x0, x1, y0, y1 = box
    inside = np.zeros_like(m)
    inside[y0 + 3:y1 - 2, x0 + 3:x1 - 2] = 1
    m *= inside
    score = ndimage.correlate(m, ring(radius), mode="constant")
    best = np.abs(np.hypot(*np.mgrid[-6:7, -6:7]) - radius) < 0.8
    full = best.sum()
    pts = []
    for t in np.arange(dt, t1 - t0 + 1e-9, dt):
        xc = x0 + t / (t1 - t0) * (x1 - x0)
        lo, hi = int(np.floor(xc - 1)), int(np.ceil(xc + 1)) + 1
        band = score[:, lo:hi]
        if band.size == 0:
            continue
        j = np.unravel_index(np.argmax(band), band.shape)
        if band[j] < 0.3 * full:
            continue
        pts.append((lo + j[1], j[0]))
    return np.array(pts, dtype=float)


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for stem, (sig, T, t0, t1, X0, X1, col) in AXES.items():
        img = Image.open(os.path.join(PLOTS, stem + ".jpg"))
        x0, x1, y0, y1 = frame(img, ymax=340 if "linear-fit" in stem else None)
        p = markers(img, col, (x0, x1, y0, y1), t0, t1)
        t = t0 + (p[:, 0] - x0) / (x1 - x0) * (t1 - t0)
        X = X0 + (y1 - p[:, 1]) / (y1 - y0) * (X1 - X0)
        o = np.argsort(t)
        for ti, Xi in zip(t[o], X[o]):
            rows.append((stem, sig, T, round(ti, 3), round(Xi, 3)))
        print(f"{stem:38s} frame=({x0},{x1},{y0},{y1})  points={len(p)}")
    with open(os.path.join(OUT, "digitized_positions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["plot", "sigma_MPa", "T_K", "t_ps", "Xc_A"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
