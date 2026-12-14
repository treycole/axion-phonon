"""Read the selected local production runs. Energies in eV, lengths in Å."""
from pathlib import Path
from types import SimpleNamespace
import re
import tomllib

ROOT = Path(__file__).resolve().parents[1]


def load_material(formula):
    if formula not in ("MnBi2Te4", "Y2Ir2O7"):
        raise ValueError(f"Unknown material {formula}")
    path = ROOT / "config" / f"{formula}.toml"
    with path.open("rb") as handle:
        raw = tomllib.load(handle)
    cfg = SimpleNamespace(**{key: SimpleNamespace(**section) for key, section in raw.items()})
    cfg.path = path
    cfg.data_dir = ROOT / "data" / formula
    cfg.production_dir = cfg.data_dir / "windows" / cfg.wannier.window_id
    if cfg.material.formula != formula or len(cfg.displacements.patterns) != len(cfg.displacements.response_amplitudes):
        raise ValueError(f"Inconsistent settings in {path}")
    return cfg


def validate_inputs(cfg):
    """Check the declared production window, orbitals, band counts, mesh and U."""
    from .io.wannier90 import read_win
    formula = cfg.material.formula
    win = cfg.production_dir / "base/out" / f"{formula}.win"
    text = win.read_text()
    parsed = read_win(win)
    w = cfg.wannier
    for name in ("num_bands", "num_wann", "num_iter", "dis_num_iter"):
        match = re.search(rf"(?im)^\s*{name}\s*=\s*(\d+)", text)
        if not match or int(match[1]) != getattr(w, name, 0):
            raise ValueError(f"{win}: {name} mismatch")
    if list(parsed["mp_grid"]) != w.mesh:
        raise ValueError(f"{win}: mesh mismatch")
    for key, expected in (("dis_froz", w.frozen_window), ("dis_win", w.outer_window)):
        if [parsed["windows"][key + suffix] for suffix in ("_min", "_max")] != expected:
            raise ValueError(f"{win}: {key} mismatch")
    block = re.search(r"(?is)begin\s+projections(.*?)end\s+projections", text)[1]
    actual = [(re.sub(r"\d+$", "", name.strip()), shells.strip().split(";"))
              for name, shells in (line.split(":", 1) for line in block.splitlines() if ":" in line)]
    if set(dict(actual)) != set(w.projections) or any(w.projections[a] != s for a, s in actual):
        raise ValueError(f"{win}: projection mismatch")
    scf = cfg.data_dir / "dft/base/scf/out" / f"{formula}.scf.in"
    u = re.findall(r"(?im)^\s*U\s+\S+\s+([\d.]+)", scf.read_text())
    if {float(x) for x in u} != {cfg.material.U}:
        raise ValueError(f"{scf}: Hubbard U mismatch")
    alias = cfg.data_dir / "production"
    if alias.is_symlink() and alias.resolve() != cfg.production_dir.resolve():
        raise ValueError(f"Stale production alias {alias}")
