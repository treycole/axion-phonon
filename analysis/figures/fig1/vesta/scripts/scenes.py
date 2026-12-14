"""Generate finite P1 display clusters, in angstrom, with native site vectors."""

import json
from collections import Counter
from pathlib import Path

import extract as nb
import numpy as np

OUT = Path(__file__).resolve().parents[1]
VIOLET = (121, 40, 215)
BLACK = (10, 10, 12)
PALETTE = dict(
    Ir=(25, 155, 137),
    Mn=(25, 155, 137),
    Y=(66, 141, 210),
    Bi=(66, 141, 210),
    O=(246, 140, 49),
    Te1=(246, 140, 49),
    Te2=(246, 202, 63),
)
RADII = dict(Ir=0.35, Y=0.24, O=0.225, Mn=0.48, Bi=0.44, Te1=0.43, Te2=0.43)
SCALES = dict(YIO=160 * nb.ARROW_MBT, MBT=nb.ARROW_MBT)
NAMES = dict(YIO="Y2Ir2O7", MBT="MnBi2Te4")


def fields(v):
    return " ".join(str(i) for i in v)


def floats(v):
    return " ".join(f"{i:.10f}" for i in v)


def verify():
    assert Counter(t["site"] for t in nb.yio) == dict(Ir=4, Y=8, O=6)
    assert SCALES["YIO"] / SCALES["MBT"] == 160
    for base, patterns in [
        (nb.YIO_BASE, nb.YIO_PATTERNS),
        (nb.MBT_BASE, nb.MBT_PATTERNS),
    ]:
        cell, labels, p, angles = nb.read_pw_input(base)
        for path in patterns.values():
            c, l, x, a = nb.read_pw_input(path)
            assert np.allclose(c, cell) and l == labels and a == angles
            assert np.any(np.linalg.norm(x - p, axis=1) > 1e-6), path
    for t in nb.yio + nb.mbt:
        m, z, r = t["moment"], t["Z"], t["r"]
        assert np.isclose(np.linalg.norm(z), abs((nb.YIO_Z | nb.MBT_Z)[t["site"]]))
        if m is not None:
            assert np.isclose(m @ z, -np.linalg.norm(z))
            if t["site"] == "Ir":
                assert np.isclose(m @ r, np.linalg.norm(r))
        if t["site"] in nb.MBT_Z:
            assert np.allclose(z[:2], 0)
    for i, j in zip(nb.basis[::2], nb.basis[1::2]):
        assert i["site"] == j["site"] and np.allclose(i["Z"], -j["Z"])
        if i["moment"] is not None:
            assert np.allclose(i["moment"], -j["moment"])


def make(key, view, up, atoms, dest):
    dest.mkdir(parents=True, exist_ok=True)
    yio = key == "YIO"
    rot = nb.screen(view, up)
    assert np.isclose(np.linalg.det(rot), 1)
    xyz = np.array([rot @ t["r"] for t in atoms])
    offset = (xyz.min(0) + xyz.max(0)) / 2
    xyz -= offset
    box = np.ptp(xyz, axis=0) + 10
    formula = NAMES[key]
    pieces = [
        "#VESTA_FORMAT_VERSION 3.5.0",
        "",
        "CRYSTAL",
        "",
        "TITLE",
        formula,
        "GROUP",
        "1 1 P 1",
        "SYMOP",
        "0 0 0 1 0 0 0 1 0 0 0 1 1",
        "-1 -1 -1 0 0 0 0 0 0 0 0 0",
        "CELLP",
        floats(box) + " 90 90 90",
        "0 0 0 0 0 0",
        "STRUC",
    ]
    sites = ["SITET"]
    vectors = ["VECTR"]
    props = ["VECTT"]
    data = []
    k = 0
    for j, (t, p) in enumerate(zip(atoms, xyz), 1):
        site = t["site"]
        el = nb.element(site)
        label = f"{site}_{j}"
        pieces.extend([f"{j} {el} {label} 1.0 " + floats(0.5 + p / box), "0 0 0 0 0"])
        color = fields(PALETTE[site])
        sites.append(f"{j} {label} {RADII[site] / 0.4:.5f} {color} {color} 80 0")
        record = dict(
            site=site,
            label=label,
            xyz=p.tolist(),
            reference=t["r"].tolist(),
            charge=t["Z"].tolist(),
        )
        for name, v, color, width in [
            ("Z", t["Z"], VIOLET, 0.10 if yio else 0.235),
            ("moment", t["moment"], BLACK, 0.12 if yio else 0.27),
        ]:
            if v is None:
                continue
            k += 1
            arrow = rot @ v * (SCALES[key] if name == "Z" else nb.MOMENT_LEN[key])
            if site == "Y":
                width = 0.078
            vectors.extend(
                [f"{k} " + floats(arrow) + " 0", f"{j} 0 0 0 0", "0 0 0 0 0"]
            )
            props.append(f"{k} {width:.5f} {fields(color)} 0")
            record[name] = arrow.tolist()
        data.append(record)
    if yio:
        # The virtual site defines an Ir4 polyhedron in VESTA. Exclude it
        # from the physical site table, vector list and charge calculations.
        ir = xyz[[t["site"] == "Ir" for t in atoms]]
        center = ir.mean(axis=0)
        radius = np.linalg.norm(ir - center, axis=1)
        assert len(ir) == 4 and np.all((2.19 < radius) & (radius < 2.23))
        index = len(atoms) + 1
        pieces.extend(
            [f"{index} X Center 1.0 " + floats(0.5 + center / box), "0 0 0 0 0"]
        )
        sites.append(f"{index} Center 0.0001 92 165 179 64 155 165 38 0")
    pieces += ["0 0 0 0 0", "BOUND", "0 1 0 1 0 1", "0 0 0 0 0", "SBOND"]
    if yio:
        pieces.append("1 X Ir 2.19 2.23 0 1 1 0 0 0.0001 1.0 150 150 150")
    else:
        for idx, site in enumerate(("Bi", "Mn"), 1):
            pieces.append(f"{idx} {site} Te 0.1 3.5 0 0 1 0 0 0.12 2.0 176 187 200")
    pieces += (
        ["0 0 0 0"]
        + sites
        + ["0 0 0 0 0 0"]
        + vectors
        + ["0 0 0 0 0"]
        + props
        + ["0 0 0 0 0"]
    )
    model = 2 if yio else 0
    poly = "\nPOLYS 2\nPOLYP\n38 1 1.20 68 118 125" if yio else ""
    pieces += [
        f"""SCENE
1 0 0 0
0 1 0 0
0 0 1 0
0 0 0 1
0 0
0
1
STYLE
DISPF 37753794
MODEL {model} 1 0
ATOMS 0 0 1
BONDS 1{poly}
VECTS 1.0
ATOMP
32 32 0 50 2.0 0
BONDP
1 24 0.250 2.000 155 165 176
UCOLP
0 0 1.0 0 0 0
PROJT 0 0.962
BKGRC
255 255 255
DPTHQ 0 -0.5 3.5
LIGHT0 1
1 0 0 0
0 1 0 0
0 0 1 0
0 0 0 1
-7 10 20 0
0 0 -1
70 70 70 255
153 153 153 255
85 85 85 255
ATOMM
105 105 105 255
23
BONDM
15 15 15 255
32
"""
    ]
    (dest / (formula + ".vesta")).write_text("\n".join(pieces))
    # A second VESTA pass supplies an identical structural plate for PDF arrows.
    plate = dest / "plates"
    plate.mkdir(exist_ok=True)
    i = pieces.index("VECTR")
    (plate / (formula + ".vesta")).write_text("\n".join(pieces[:i] + pieces[-1:]))
    meta = dict(
        formula=formula,
        rotation=rot.tolist(),
        offset=offset.tolist(),
        factor=SCALES[key],
        bar=nb.SCALE_BAR[key],
        atoms=data,
    )
    (dest / (formula + ".json")).write_text(json.dumps(meta, indent=2) + "\n")


def generate():
    """Write the publication views, with screen up along [3 3 -1] and c."""
    make("YIO", (1, 0, 3), (3, 3, -1), nb.yio, OUT / "scenes")
    make("MBT", (1, 0, 0), (0, 0, 1), nb.mbt, OUT / "scenes")


if __name__ == "__main__":
    verify()
    generate()
