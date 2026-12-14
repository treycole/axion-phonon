"""Render with the installed VESTA CLI in an active desktop OpenGL session."""

import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from PIL import Image

root = Path(__file__).resolve().parents[1]
binary = os.environ.get("VESTA", "/Applications/VESTA.app/Contents/MacOS/VESTA")
# Angstrom, full OpenGL viewport. Assembly reads these same values.
WIDTH = {"Y2Ir2O7": 47, "MnBi2Te4": 141}


def export(scale=4):
    (root / "renders").mkdir(exist_ok=True)
    # Use separate filenames to avoid cached tabs and close only our own copies.
    args = [binary]
    with tempfile.TemporaryDirectory(dir=root / "renders") as tmp:
        outputs = []
        for plate in (False, True):
            for name, width in WIDTH.items():
                src = root / "scenes" / ("plates" if plate else "") / (name + ".vesta")
                stem = name + ("_plate" if plate else "")
                scene = Path(tmp) / (stem + ".vesta")
                out = scene.with_suffix(".png")
                shutil.copyfile(src, scene)
                args.extend(
                    [
                        "-open",
                        str(scene),
                        "-scale_width_to",
                        str(width),
                        "-flush",
                        "-export_img",
                        f"scale={scale}",
                        str(out),
                        "-close",
                        str(scene),
                    ]
                )
                outputs.append(out)
        # VESTA can either forward commands to a running instance or stay open.
        proc = subprocess.Popen(
            args,
            start_new_session=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        for out in outputs:
            for _ in range(600):
                if proc.poll() not in (None, 0):
                    raise RuntimeError("VESTA export failed")
                if out.exists():
                    with out.open("rb") as stream:
                        if stream.seek(0, 2) > 12:
                            stream.seek(-12, 2)
                            if stream.read(8).endswith(b"IEND"):
                                with Image.open(out) as im:
                                    im.verify()
                                break
                time.sleep(0.25)
            else:
                raise RuntimeError(f"Missing or incomplete VESTA export {out.name}")
        for out in outputs:
            out.replace(root / "renders" / out.name)


if __name__ == "__main__":
    export(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
