"""Cross-check native records, DFT extraction, rendered centers and arrow tips."""

import json

import extract as nb
import numpy as np
from PIL import Image
from render import WIDTH

from scenes import BLACK, NAMES, OUT, PALETTE, SCALES, VIOLET, verify


def check(key, atoms):
    formula = NAMES[key]
    lines = (OUT / "scenes" / (formula + ".vesta")).read_text().splitlines()
    info = json.loads((OUT / "scenes" / (formula + ".json")).read_text())
    rot = np.asarray(info["rotation"])
    offset = np.asarray(info["offset"])
    assert np.allclose(rot @ rot.T, np.eye(3))
    assert len(info["atoms"]) == len(atoms)
    assert info["factor"] == SCALES[key] and info["bar"] == nb.SCALE_BAR[key]
    # Undo the display transform and identify an equilibrium periodic image.
    yio = key == "YIO"
    cell, labels, reference, _ = nb.read_pw_input(nb.YIO_BASE if yio else nb.MBT_BASE)
    inverse = np.linalg.inv(cell)
    origin = nb.centre if yio else nb.mn1
    box = np.fromstring(lines[lines.index("CELLP") + 1], sep=" ")[:3]
    si = lines.index("STRUC") + 1
    if key == "YIO":
        center = lines[si + len(atoms) * 2].split()
        assert center[1:3] == ["X", "Center"]
        xyz = (np.array(center[4:7], float) - 0.5) * box
        ir = np.array([a["xyz"] for a in info["atoms"] if a["site"] == "Ir"])
        assert np.allclose(xyz, ir.mean(axis=0), atol=1e-7)
    vi = lines.index("VECTR") + 1
    ti = lines.index("VECTT") + 1
    full = Image.open(OUT / "renders" / (formula + ".png"))
    plate = Image.open(OUT / "renders" / (formula + "_plate.png"))
    assert full.size == plate.size
    ppa = full.width / WIDTH[formula]
    mid = np.array(full.size) / 2
    count = 0
    for j, (t, a) in enumerate(zip(atoms, info["atoms"])):
        row = lines[si + j * 2].split()
        assert row[2] == a["label"] and row[1] == nb.element(t["site"])
        p = (np.array(row[4:7], float) - 0.5) * box
        assert np.allclose(p, rot @ t["r"] - offset, atol=1e-7)
        assert np.allclose(p, a["xyz"], atol=1e-7)
        fractional = ((p + offset) @ rot + origin - reference) @ inverse
        distances = np.linalg.norm((fractional - np.rint(fractional)) @ cell, axis=1)
        nearest = distances.argmin()
        assert distances[nearest] < 1e-7 and nb.element(labels[nearest]) == row[1]
        px = mid + ppa * p[:2] * [1, -1]
        col = plate.getpixel(tuple(px.astype(int)))
        expected = np.array(PALETTE[t["site"]])
        colors = [expected]
        if key == "YIO" and t["site"] == "O" and p[2] < 0:
            # A rear oxygen can be seen through the translucent Ir4 faces.
            colors.append(0.62 * expected + 0.38 * np.array([64, 155, 165]))
        assert min(np.linalg.norm(col - c) for c in colors) < 60, (row, col)
        for field, vec, factor, color in [
            ("Z", t["Z"], SCALES[key], VIOLET),
            ("moment", t["moment"], nb.MOMENT_LEN[key], BLACK),
        ]:
            if vec is None:
                continue
            v = lines[vi + 3 * count].split()
            idx = lines[vi + 3 * count + 1].split()
            spec = lines[ti + count].split()
            count += 1
            assert int(v[0]) == int(spec[0]) == count and int(idx[0]) == j + 1
            assert tuple(map(int, spec[2:5])) == color and int(spec[-1]) == 0
            arrow = np.array(v[1:4], float)
            assert np.allclose(arrow, rot @ vec * factor, atol=1e-8)
            assert np.allclose(arrow, a[field], atol=1e-8)
            # Inspect a small area just inside each native arrowhead.
            x, y = np.rint(px + 0.94 * ppa * arrow[:2] * [1, -1]).astype(int)
            patch = np.asarray(full.crop((x - 4, y - 4, x + 5, y + 5)), int)
            r, g, b = patch.transpose(2, 0, 1)
            ok = (
                ((b - g > 40) & (b - r > 12))
                if field == "Z"
                else (patch.max(axis=2) < 95)
            )
            assert ok.any(), (row[2], field, x, y)
    assert lines[vi + 3 * count].startswith("0 ") and lines[ti + count].startswith("0 ")
    print(
        f"{formula}: {len(atoms)} centers, {count} vector records and arrowhead regions verified"
    )


if __name__ == "__main__":
    verify()
    check("YIO", nb.yio)
    check("MBT", nb.mbt)
