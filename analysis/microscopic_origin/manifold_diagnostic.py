"""Analysis helpers for internal_manifold.ipynb; no production defaults change.

Restrict the full-model cross-gap connection, then form its non-Abelian
curvature using the production routines. This is a diagnostic contraction,
not the curvature of a separately downfolded effective Hamiltonian.
"""
from types import SimpleNamespace
import time

import numpy as np

from axion_phonon import axion, curvature, wannier
from axion_phonon.io import wannier90


def hamiltonian_pair(base_folder, mode_folder, prefix):
    """H-only version of pair_models, using its existing building blocks.

    Both structures use the BASE pinned positions and WS folding. Omitting
    A(R) is intentional: this diagnostic computes internal curvature only.
    """
    base = wannier90.read_run(base_folder, prefix, overlaps=False)
    positions, offsets = wannier.pin_to_atoms(base['centres'], base['atoms'], base['lattice'])
    lattice, grid = base['lattice'], base['mp_grid']
    reps = wannier.class_representatives(grid, lattice)
    tau = positions @ np.linalg.inv(lattice)

    def build(run):
        assert np.array_equal(run['lattice'], lattice)
        assert tuple(run['mp_grid']) == tuple(grid)
        assert run['V'].shape[-1] == len(tau)
        hr = wannier.fold(wannier.hamiltonian_R(run['V'], run['energies'], run['kpts'], reps),
                          lattice, positions, grid)
        return wannier.tb_model(lattice, tau, hr, None)

    mb = build(base)
    # Labels are Wannier-centre atom assignments, NOT atomic-orbital projections.
    relative = (positions[:, None] - base['atoms'][None]) @ np.linalg.inv(lattice)
    distances = np.linalg.norm((relative - np.rint(relative)) @ lattice, axis=-1)
    atom_index = distances.argmin(1)
    assert distances[np.arange(len(tau)), atom_index].max() < 1e-8
    atom_symbols = np.array(base['symbols'])
    labels = atom_symbols[atom_index]
    del base
    mode = wannier90.read_run(mode_folder, prefix, overlaps=False)
    mm = build(mode)
    print(f'H-only pair: {len(tau)} WFs; base centre offset max {offsets.max():.3g} A', flush=True)
    return mb, mm, labels


def internal_connection(mb, mm, k, n_occ, amplitude):
    """Use production beta_terms and connection in complex128, with A=0."""
    h = mb.hamiltonian(k, flatten_spin_axis=True)
    hq = mm.hamiltonian(k, flatten_spin_axis=True)
    dh = mb.velocity(k, flatten_spin_axis=True)
    zero = np.zeros_like(dh)
    fb = curvature.Fields(h, dh, zero, zero)
    fm = curvature.Fields(hq, dh, zero, zero)
    beta = axion.beta_terms(fb, fm, amplitude)
    return curvature.connection(fb, n_occ, beta), h, beta.dH


def complete_counts(energies, n_occ, nv, nc, tolerance):
    """Expand either boundary until it no longer cuts a numerical multiplet."""
    counts = []
    for e in energies:
        lo, hi = n_occ - nv, n_occ + nc
        while lo > 0 and e[lo] - e[lo - 1] < tolerance:
            lo -= 1
        while hi < len(e) and e[hi] - e[hi - 1] < tolerance:
            hi += 1
        counts.append((n_occ - lo, hi - n_occ))
    return np.array(counts)


def restricted_density(c, nv, nc, tolerance):
    counts = complete_counts(c.E, c.n_occ, nv, nc, tolerance)
    density = np.empty(len(c.E))
    imaginary = 0.0
    for v, u in np.unique(counts, axis=0):
        select = np.all(counts == (v, u), axis=1)
        d = c.d[:, select, :u, -v:]
        z = axion.c2_density(curvature.omega_internal(SimpleNamespace(d=d)))
        density[select] = z.real
        imaginary = max(imaginary, float(abs(z.imag).max()))
    return density, counts, imaginary


def algebra_checks(c, tolerance):
    """A cut doublet is allowed ONLY for the labelled 1+1 algebra control."""
    one = SimpleNamespace(d=c.d[:, :, :1, -1:])
    residual = abs(axion.c2_density(curvature.omega_internal(one))).max()
    scale = max(1.0, abs(c.d[:, :, :1, -1:]).max() ** 4)
    assert residual / scale < 1e-12, (residual, scale)
    # Arbitrary U(2) rotations of the complete edge multiplets must preserve c2.
    rng = np.random.default_rng(19)
    uv = np.linalg.qr(rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))[0]
    uc = np.linalg.qr(rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))[0]
    d = c.d[:, :, :2, -2:]
    rotated = uc.conj().T @ d @ uv
    f = lambda x: axion.c2_density(curvature.omega_internal(SimpleNamespace(d=x)))
    rotation_error = abs(f(d) - f(rotated)).max()
    assert rotation_error < 1e-10 * max(1.0, abs(f(d)).max())
    assert np.all(complete_counts(c.E, c.n_occ, 2, 2, tolerance) == (2, 2)), 'edge needs a larger multiplet'
    return float(residual), float(rotation_error)


def evaluate(mb, mm, k, n_occ, amplitude, selections, tolerance, batch=16, progress=None):
    nk, ns = len(k), len(selections)
    density = np.empty((nk, ns))
    counts = np.empty((nk, ns, 2), int)
    energies = np.empty((nk, mb.norb))
    g_sv = np.empty((nk, 2))
    max_imaginary = 0.0
    start = time.monotonic()
    for first in range(0, nk, batch):
        stop = min(first + batch, nk)
        c, _, _ = internal_connection(mb, mm, k[first:stop], n_occ, amplitude)
        energies[first:stop] = c.E
        gaps = c.E[:, None, n_occ-2:n_occ] - c.E[:, n_occ:n_occ+2, None]
        g_sv[first:stop] = np.linalg.svd(c.d[3, :, :2, -2:] * gaps, compute_uv=False)
        for s, (nv, nc) in enumerate(selections):
            d, actual, imag = restricted_density(c, nv, nc, tolerance)
            density[first:stop, s], counts[first:stop, s] = d, actual
            max_imaginary = max(max_imaginary, imag)
        if progress is not None and (first == 0 or stop == nk or stop % (batch*20) == 0):
            progress(f'{stop}/{nk} k points, {time.monotonic()-start:.1f} s')
    return dict(c2=density, counts=counts, energies=energies, g_edge_singular_values=g_sv,
                max_imaginary=np.array(max_imaginary))
