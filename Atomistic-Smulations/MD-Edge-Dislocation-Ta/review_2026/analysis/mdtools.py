"""Small helpers to read LAMMPS data/log files and compute the centro-symmetry parameter (CSP)."""
import re
import numpy as np
from scipy.spatial import cKDTree


def read_data(path):
    """Read a LAMMPS data file (atomic style). Returns dict with box (3x2), ids, pos (N,3), vel (N,3) or None."""
    lines = open(path, encoding="latin-1").read().replace("\r", "").split("\n")
    box = np.zeros((3, 2))
    natoms = 0
    sections = {}
    i = 0
    while i < len(lines):
        l = lines[i].strip()
        if l.endswith("atoms") and natoms == 0:
            natoms = int(l.split()[0])
        for k, ax in (("xlo xhi", 0), ("ylo yhi", 1), ("zlo zhi", 2)):
            if l.endswith(k):
                box[ax] = [float(v) for v in l.split()[:2]]
        head = l.split("#")[0].strip()
        if head in ("Atoms", "Velocities"):
            rows = []
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            while j < len(lines) and lines[j].strip():
                rows.append(lines[j].split())
                j += 1
            sections[head] = rows
            i = j
            continue
        i += 1
    a = sections["Atoms"]
    ids = np.array([int(r[0]) for r in a])
    pos = np.array([[float(r[2]), float(r[3]), float(r[4])] for r in a])
    if len(a[0]) >= 8:  # image flags -> wrap is fine, keep wrapped coordinates
        pass
    order = np.argsort(ids)
    ids, pos = ids[order], pos[order]
    vel = None
    if "Velocities" in sections:
        v = sections["Velocities"]
        vid = np.array([int(r[0]) for r in v])
        vv = np.array([[float(r[1]), float(r[2]), float(r[3])] for r in v])
        vel = vv[np.argsort(vid)]
    assert len(ids) == natoms, (len(ids), natoms)
    return {"box": box, "ids": ids, "pos": pos, "vel": vel}


def csp(pos, box, nn=8):
    """Centro-symmetry parameter (Kelchner et al. 1998) with periodic boundaries.
    nn = 8 for BCC (4 opposite pairs), 12 for FCC."""
    L = box[:, 1] - box[:, 0]
    p = (pos - box[:, 0]) % L
    tree = cKDTree(p, boxsize=L)
    _, idx = tree.query(p, k=nn + 1)
    out = np.empty(len(p))
    for i in range(len(p)):
        d = p[idx[i, 1:]] - p[i]
        d -= L * np.round(d / L)                  # minimum image
        s = d[:, None, :] + d[None, :, :]         # all pair sums
        w = (s ** 2).sum(-1)
        np.fill_diagonal(w, np.inf)
        # greedy pairing: smallest |ri + rj|^2 first (standard LAMMPS approach)
        tot, used = 0.0, set()
        for k in np.argsort(w, axis=None):
            a, b = divmod(k, nn)
            if a in used or b in used or a == b:
                continue
            tot += w[a, b]
            used.update((a, b))
            if len(used) == nn:
                break
        out[i] = tot
    return out


def read_log(path):
    """Return the longest thermo block of a LAMMPS log as (header list, ndarray)."""
    lines = open(path, encoding="latin-1").read().replace("\r", "").split("\n")
    blocks, cur, head = [], None, None
    for l in lines:
        if l.startswith("Step"):
            head = l.split()
            cur = []
            blocks.append((head, cur))
            continue
        if cur is not None:
            p = l.split()
            if head and len(p) == len(head) and re.match(r"^-?\d", p[0]):
                try:
                    cur.append([float(x) for x in p])
                    continue
                except ValueError:
                    pass
            if l.startswith("Loop"):
                cur = None
    head, rows = max(blocks, key=lambda b: len(b[1]))
    return head, np.array(rows)
