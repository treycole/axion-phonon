"""Choose the shared embedding of a base/displaced Wannier90 pair.

PythTB reads the checkpoint and implements H(R), transl_inv_full A(R),
image folding and model construction. The low-level names are re-exported
for the explicit tutorial and the Hamiltonian-only diagnostics.
"""
from __future__ import annotations

import itertools
import numpy as np

from pythtb import TBModel
from pythtb.w90 import (
    model_from_blocks,
    ORIGIN, WS_TOLERANCE, as_blocks, class_representatives, finite_difference_weights,
    fold, hamiltonian_R, position_matrix_R,
)


__all__ = [
    "WS_TOLERANCE", "class_representatives", "finite_difference_weights", "fold",
    "hamiltonian_R", "position_matrix_R", "pin_to_atoms", "tb_model", "pair_models", "run_model",
]


def pin_to_atoms(centres, atoms, lattice, max_offset: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Each Wannier centre replaced by its nearest atom image; returns (positions, distance of each centre to it)."""
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3))) @ lattice
    candidates = (atoms[:, None, :] + shifts[None]).reshape(-1, 3)
    dist = np.linalg.norm(centres[:, None, :] - candidates[None], axis=2)
    nearest = dist.argmin(axis=1)
    offsets = dist[np.arange(len(nearest)), nearest]
    if offsets.max() > max_offset:
        raise ValueError(f"Wannier function {offsets.argmax()} is {offsets.max():.3f} A from every atom")
    return candidates[nearest], offsets


def tb_model(lattice, tau, H_R, A_R):
    """Build a PythTB model with reduced embedding tau and weighted matrix blocks."""
    blocks = as_blocks(H_R, A_R)
    return model_from_blocks(lattice, tau, blocks.R, blocks.ham, blocks.pos, blocks.index(ORIGIN))


def pair_models(base: dict, mode: dict, log=print) -> tuple[TBModel, TBModel]:
    """The base and displaced-structure models, both folded on the base centres' nearest atoms, which are also
    their one embedding tau (A3, A3'). ``base`` and ``mode`` are ``read_run`` dicts; their M is used and freed."""
    lattice, grid = base["lattice"], tuple(base["mp_grid"])
    if not np.array_equal(lattice, mode["lattice"]) or grid != tuple(mode["mp_grid"]):
        raise ValueError("base and mode differ in lattice or k mesh")
    if base["V"].shape[2] != mode["V"].shape[2]:
        raise ValueError("base and mode differ in number of Wannier functions")
    positions, offsets = pin_to_atoms(base["centres"], base["atoms"], lattice)
    log(f"pinned to atoms: centre offsets max {offsets.max():.3e} A, median {np.median(offsets):.3e} A")
    reps = class_representatives(grid, lattice)
    tau = positions @ np.linalg.inv(lattice)
    models = []
    for label, run in (("base", base), ("mode", mode)):
        H = fold(hamiltonian_R(run["V"], run["energies"], run["kpts"], reps), lattice, positions, grid)
        A = position_matrix_R(run["M"], run["kpts"], run["neighbours"], run["G"], run["reciprocal"], lattice, grid,
                              run["centres"], positions)
        run.pop("M")
        log(f"{label}: H(R) on {len(H)} R, A(R) on {len(A)} R")
        models.append(tb_model(lattice, tau, H, A))
    return models[0], models[1]


def run_model(run: dict, pin: bool = True, position_matrix: bool = False) -> TBModel:
    """The model of one Wannier run alone (band structures, parities): H(R) folded on the run's own positions, the
    centres' nearest atoms (``pin``) or the centres themselves; with A(R) if ``position_matrix`` (needs ``run["M"]``).
    For dtheta use ``pair_models``: both ends must share one set of positions."""
    lattice, grid = run["lattice"], tuple(run["mp_grid"])
    positions = pin_to_atoms(run["centres"], run["atoms"], lattice)[0] if pin else run["centres"]
    H = fold(hamiltonian_R(run["V"], run["energies"], run["kpts"], class_representatives(grid, lattice)), lattice,
             positions, grid)
    A = None
    if position_matrix:
        A = position_matrix_R(run["M"], run["kpts"], run["neighbours"], run["G"], run["reciprocal"], lattice, grid,
                              run["centres"], positions)
    return tb_model(lattice, positions @ np.linalg.inv(lattice), H, A)
