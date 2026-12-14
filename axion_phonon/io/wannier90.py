"""Compatibility adapters for PythTB checkpoint readers and the PAW .amn writer."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from pythtb.io import w90

BOHR = 0.529177210903  # Angstrom, retained for the QE overlap workflow


def _seed(path, suffix):
    path = Path(path)
    name = path.name.removesuffix(".gz")
    if not name.endswith(suffix):
        raise ValueError(f"Expected a {suffix} file, got {path}")
    return path.parent, name.removesuffix(suffix)


def read_chk(path: str | Path, m_matrix: bool = False) -> dict:
    """Return the historical checkpoint keys used by the overlap workflow."""
    chk = w90.read_chk(*_seed(path, ".chk"), include_m_matrix=m_matrix)
    out = dict(num_bands=chk.num_bands, num_wann=chk.num_wan, num_kpts=chk.num_kpts,
               nntot=chk.nntot, mp_grid=chk.mp_grid, kpt_red=chk.kpts_red,
               real_lattice=chk.lat_cart, recip_lattice=chk.recip_cart,
               v_matrix=chk.v_matrix, wannier_centres=chk.centres_xyz,
               wannier_spreads=chk.spreads)
    if m_matrix:
        out["m_matrix"] = chk.m_matrix
    return out


def read_eig(path: str | Path, num_kpts: int) -> np.ndarray:
    return w90.read_eig(*_seed(path, ".eig"), num_kpts)


def read_win(path: str | Path) -> dict:
    lines = w90.read_win(*_seed(path, ".win"))
    symbols, atoms = w90.parse_atoms(lines)
    bounds = w90.read_disentanglement_windows(lines)
    return dict(lattice=w90.parse_unit_cell_cart(lines), atoms=atoms, symbols=symbols,
                mp_grid=w90.parse_mp_grid(lines),
                windows={k: v for k, v in bounds.items()
                         if k.endswith(("_min", "_max")) and v is not None})


def read_nnkp_neighbours(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    return w90.read_nnkp(*_seed(path, ".nnkp"))


def read_run(folder: str | Path, prefix: str, overlaps: bool = True) -> dict:
    """Everything step 6 needs from one Wannier90 run: the .chk (with m_matrix), .eig, .nnkp neighbours and .win.

    Keys: ``lattice`` (rows a_i, A), ``reciprocal`` (rows b_i, 1/A), ``mp_grid``, ``kpts`` (nk, 3) reduced,
    ``V`` (nk, num_bands, J), ``energies`` (nk, num_bands), ``M`` (nk, nntot, J, J), ``neighbours`` (nk, nntot),
    ``G`` (nk, nntot, 3), ``centres`` (J, 3) Cartesian, ``atoms`` (nat, 3) Cartesian, ``symbols``.
    ``overlaps=False`` skips M, neighbours and G (and the .nnkp): enough for H(R), e.g. band structures.
    """
    data = w90.load_w90_checkpoint(folder, prefix, include_m_matrix=overlaps)
    chk = data.checkpoint
    run = dict(lattice=chk.lat_cart, reciprocal=chk.recip_cart, mp_grid=chk.mp_grid,
               kpts=chk.kpts_red, V=chk.v_matrix, energies=data.energies,
               centres=chk.centres_xyz, atoms=data.atoms_xyz, symbols=data.atom_symbols)
    if overlaps:
        run.update(M=chk.m_matrix, neighbours=data.neighbours, G=data.G)
    return run


def write_amn(path: str | Path, A: np.ndarray, header: str) -> None:
    """``.amn`` from A (nk, num_bands, num_wann)."""
    nk, nb, nw = A.shape
    k, n, m = np.meshgrid(np.arange(nk), np.arange(nw), np.arange(nb), indexing="ij")
    rows = np.column_stack([m.ravel() + 1, n.ravel() + 1, k.ravel() + 1, A[k, m, n].real.ravel(),
                            A[k, m, n].imag.ravel()])
    with open(path, "w") as f:
        f.write(header + "\n" + f"{nb:12d}{nk:12d}{nw:12d}\n")
        np.savetxt(f, rows, fmt="%5d%5d%5d%18.12f%18.12f")
