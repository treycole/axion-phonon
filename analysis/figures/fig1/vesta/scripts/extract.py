"""Extract equilibrium sites, QE moments and signed pattern directions for Fig. 1.

Adapted from the original overview notebook. The [001] projection selects
the same eight Y neighbors regardless of the camera used for rendering.
"""

import re
from pathlib import Path

import numpy as np

ROOT = next(
    p
    for p in Path(__file__).resolve().parents
    if (p / "analysis/production.py").is_file()
)
DATA = ROOT / "data"
Q = 0.01  # Å, amplitude of the displaced inputs below
YIO_BASE = (
    DATA / "Y2Ir2O7/dft/base/scf/out/Y2Ir2O7.scf.in"
)  # positions (Å), AIAO angles; SCF 213998
YIO_PATTERNS = {
    "Y": DATA
    / "Y2Ir2O7/dft/GM2-_p1_Q0.01/scf/out/Y2Ir2O7.scf.in",  # pattern i moves this orbit
    "Ir": DATA / "Y2Ir2O7/dft/GM2-_p2_Q0.01/scf/out/Y2Ir2O7.scf.in",
    "O": DATA / "Y2Ir2O7/dft/GM2-_p3_Q0.01/scf/out/Y2Ir2O7.scf.in",
}  # O(48f)
YIO_Z = {
    "Y": -0.0025,
    "Ir": +0.0079,
    "O": +0.0053,
}  # z_kappa (rad/Ang), paper Table yio-charges (Q -> 0, nk 10)

MBT_BASE = (
    DATA / "MnBi2Te4/dft/base/scf/out/MnBi2Te4.scf.in"
)  # positions (Ang), Mn1 up / Mn2 down; SCF 214290
MBT_PATTERNS = {
    "Mn": DATA / "MnBi2Te4/dft/T2-_p1_Q0.01/scf/out/MnBi2Te4.scf.in",
    "Bi": DATA / "MnBi2Te4/dft/T2-_p2_Q0.01/scf/out/MnBi2Te4.scf.in",
    "Te1": DATA
    / "MnBi2Te4/dft/T2-_p3_Q0.01/scf/out/MnBi2Te4.scf.in",  # outer Te (van der Waals gap)
    "Te2": DATA / "MnBi2Te4/dft/T2-_p4_Q0.01/scf/out/MnBi2Te4.scf.in",
}  # inner Te (bonded to Mn)
MBT_Z = {
    "Mn": -0.98,
    "Bi": +0.95,
    "Te1": +1.60,
    "Te2": -1.14,
}  # z_kappa (rad/Ang), paper Table mbt-charges

# Notebook projection for selecting the eight surrounding Y sites
SELECTION_VIEW, SELECTION_UP = (
    (0, 0, 1),
    (0, 1, 0),
)  # YIO: selection along [001] (the cluster's -4 axis), screen up along [010]
YIO_Y = "ring"  # "ring": the 8 Y around the square | "all": also the 4 that project onto the Ir | "none"
ARROW_MBT = 1.25  # Ang of arrow per rad/Ang (MBT Z^theta)
MOMENT_LEN = {"YIO": 1.5, "MBT": 2.0}  # Ang drawn length of a magnetic moment
SCALE_BAR = {"YIO": 0.005, "MBT": 1.0}  # rad/Ang
MBT_PERIODS = 4  # in-plane periods shown in the side view
ZLO, ZHI = -6.6, 20.3  # Ang from Mn1, MBT window (as Fig. 7)


# ---- read the structures: positions, magnetic moments, and Z^theta_kappa = z_kappa * (unit pattern displacement)
def read_pw_input(path):
    """cell (rows, Å), atom labels, positions (Å), {species: (angle1, angle2)} of the magnetic species, from a pw.x
    input with CELL_PARAMETERS and ATOMIC_POSITIONS in angstrom."""
    text = Path(path).read_text()
    lines = text.splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("CELL_PARAMETERS"))
    assert "angstrom" in lines[i].lower(), lines[i]
    cell = np.array([[float(x) for x in lines[i + j].split()[:3]] for j in (1, 2, 3)])
    i = next(k for k, l in enumerate(lines) if l.startswith("ATOMIC_POSITIONS"))
    assert "angstrom" in lines[i].lower(), lines[i]
    labels, pos = [], []
    for line in lines[i + 1 :]:
        s = line.split()
        if len(s) < 4 or not re.match(r"[A-Z][a-z]?\d*$", s[0]):
            break
        labels.append(s[0])
        pos.append([float(x) for x in s[1:4]])
    i = next(k for k, l in enumerate(lines) if l.startswith("ATOMIC_SPECIES"))
    species = []
    for line in lines[i + 1 :]:
        s = line.split()
        if not s or not re.match(r"[A-Z][a-z]?\d*$", s[0]):
            break
        species.append(s[0])
    angles = {}
    for n, sp in enumerate(species, 1):
        m = re.search(rf"starting_magnetization\({n}\)\s*=\s*([-\d.]+)", text)
        if m and float(m.group(1)) != 0:
            a1 = re.search(rf"angle1\({n}\)\s*=\s*([-\d.]+)", text)
            a2 = re.search(rf"angle2\({n}\)\s*=\s*([-\d.]+)", text)
            angles[sp] = (
                float(a1.group(1)) if a1 else 0.0,
                float(a2.group(1)) if a2 else 0.0,
            )
    return cell, labels, np.array(pos), angles


def element(label):
    return re.match(r"[A-Z][a-z]?", label).group(0)


def unit_from_angles(a1, a2):  # QE: angle1 from z, angle2 azimuth (degrees)
    t, p = np.radians(a1), np.radians(a2)
    return np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])


def pattern_directions(base, patterns):
    """{atom index: (pattern name, unit displacement)} from (displaced - base) / Q; the patterns move disjoint atoms."""
    _, _, p0, _ = read_pw_input(base)
    out = {}
    for name, path in patterns.items():
        _, _, p, _ = read_pw_input(path)
        d = (p - p0) / Q
        for i in np.flatnonzero(np.linalg.norm(d, axis=1) > 1e-6):
            assert i not in out, f"atom {i} moved by two patterns"
            out[i] = (name, d[i] / np.linalg.norm(d[i]))
    return out


def screen(view, up):
    """rows: screen x, screen y, towards the viewer."""
    v = np.asarray(view, float)
    v /= np.linalg.norm(v)
    u = np.asarray(up, float)
    u = u - (u @ v) * v
    u /= np.linalg.norm(u)
    return np.array([np.cross(u, v), u, v])


# ---- Y2Ir2O7: one Ir4 tetrahedron, the six O(48f) on its edges, the Y around it
cell, labels, pos, angles = read_pw_input(YIO_BASE)
dirs = pattern_directions(YIO_BASE, YIO_PATTERNS)
a_cub = np.linalg.norm(cell[0]) * np.sqrt(
    2
)  # cubic lattice constant (fcc primitive rows)
centre = pos[labels.index("Ir1")] + np.full(
    3, a_cub / 8
)  # centre of the Ir4 tetrahedron with Ir1 at a corner
R_yio = screen(SELECTION_VIEW, SELECTION_UP)
shifts = np.array(np.meshgrid(*[range(-2, 3)] * 3)).reshape(3, -1).T @ cell
yio = []
for i, (lab, x) in enumerate(zip(labels, pos)):
    el = element(lab)
    for s in shifts:
        r = x + s - centre
        d = np.linalg.norm(r)
        if (el in ("Ir", "O") and d < 2.3) or (
            el == "Y" and YIO_Y != "none" and d < 4.3
        ):
            name, v = dirs.get(i, (None, None))
            yio.append(
                dict(
                    site=el,
                    r=r,
                    moment=unit_from_angles(*angles[lab]) if lab in angles else None,
                    Z=YIO_Z[name] * v if name else None,
                )
            )
if YIO_Y == "ring":  # drop the Y that sit in front of / behind an Ir on screen
    ir_xy = [(R_yio @ t["r"])[:2] for t in yio if t["site"] == "Ir"]
    yio = [
        t
        for t in yio
        if t["site"] != "Y"
        or min(np.linalg.norm((R_yio @ t["r"])[:2] - p) for p in ir_xy) > 0.5
    ]
# ---- MnBi2Te4: two septuple layers (vdW gap to vdW gap) seen along x, one in-plane period in depth
cell_m, labels_m, pos_m, angles_m = read_pw_input(MBT_BASE)
dirs_m = pattern_directions(MBT_BASE, MBT_PATTERNS)
mn1 = pos_m[labels_m.index("Mn1")]
a_in = np.linalg.norm(
    cell_m[0] - cell_m[2]
)  # in-plane lattice constant (rows 0 and 2 differ along x)
period = a_in * np.sqrt(3) / 2  # repeat along the screen axis y
basis = []
for i, (lab, x) in enumerate(zip(labels_m, pos_m)):
    name, v = dirs_m.get(i, (None, None))
    assert name, (
        f"atom {i} ({lab}) is in no pattern"
    )  # every MnBi2Te4 atom carries a T2- component
    basis.append(
        dict(
            site=name,
            r=x - mn1,
            moment=unit_from_angles(*angles_m[lab]) if lab in angles_m else None,
            Z=MBT_Z[name] * v,
        )
    )
n = np.array(np.meshgrid(*[range(-4, 5)] * 3, indexing="ij")).reshape(3, -1).T @ cell_m
mbt_all = [dict(t, r=t["r"] + s) for s in n for t in basis]
mbt_all = [
    t
    for t in mbt_all
    if ZLO - 4 < t["r"][2] < ZHI + 4
    and -5 < t["r"][1] < MBT_PERIODS * period + 5
    and -4.5 < t["r"][0] < a_in + 4.5
]
mbt = [
    t
    for t in mbt_all
    if -0.01 <= t["r"][0] < a_in - 0.01
    and -0.6 < t["r"][1] < MBT_PERIODS * period + 0.6
    and ZLO - 0.6 < t["r"][2] < ZHI + 0.6
]
