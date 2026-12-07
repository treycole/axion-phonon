"""Reject corrupted/misassociated saved density data before reporting a number."""
import numpy as np
import pytest

from analysis.reproduce_numbers import integrate_run, load_density
from axion_phonon import tube


@pytest.fixture
def saved_run(tmp_path):
    kl = tube.klist(4, 1, -1, 4)
    c2 = np.column_stack([kl["k"].sum(1), np.ones(len(kl["k"]))]).astype(complex)
    np.savez(tmp_path / "klist.npz", **kl)
    np.savez(tmp_path / "c2.npz", **{k: kl[k] for k in ("k", "level", "plane")}, c2=c2)
    levels, planes, table = tube.integrate(c2, kl)
    np.savez(tmp_path / "dtheta.npz", levels=levels, n3=planes, dtheta=table)
    chunks = tmp_path / "c2/chunks"
    chunks.mkdir(parents=True)
    np.savez(chunks / "chunk_0000.npz", idx=np.arange(len(c2)), c2=c2)
    return tmp_path, kl, c2


def test_aggregate_and_chunk_integrals_agree(saved_run):
    folder, _, _ = saved_run
    a, _ = integrate_run(folder, "aggregate")
    b, _ = integrate_run(folder, "chunks")
    assert a["base"] == b["base"] == pytest.approx(1.125)
    assert a["displaced"] == b["displaced"] == pytest.approx(1)


def test_reordered_aggregate_is_rejected(saved_run):
    folder, kl, c2 = saved_run
    np.savez(folder / "c2.npz", k=kl["k"][::-1], level=kl["level"], plane=kl["plane"], c2=c2)
    with pytest.raises(ValueError, match="does not match"):
        load_density(folder)


@pytest.mark.parametrize("defect", ["duplicate", "missing", "outside", "noninteger", "imaginary_nan", "shape"])
def test_bad_chunk_is_rejected(saved_run, defect):
    folder, _, c2 = saved_run
    idx = np.arange(len(c2))
    if defect == "duplicate":
        idx[-1] = idx[0]
    elif defect == "missing":
        idx, c2 = idx[:-1], c2[:-1]
    elif defect == "outside":
        idx[-1] = len(c2)
    elif defect == "noninteger":
        idx = idx.astype(float)
    elif defect == "imaginary_nan":
        c2[0, 1] = complex(0, np.nan)
    elif defect == "shape":
        c2 = c2[:, :1]
    np.savez(folder / "c2/chunks/chunk_0000.npz", idx=idx, c2=c2)
    with pytest.raises(ValueError):
        load_density(folder, "chunks")


def test_duplicate_between_chunks_is_rejected(saved_run):
    folder, _, c2 = saved_run
    np.savez(folder / "c2/chunks/chunk_0001.npz", idx=[0], c2=c2[:1])
    with pytest.raises(ValueError, match="duplicate"):
        load_density(folder, "chunks")


def test_missing_selected_source_does_not_fall_back(saved_run):
    folder, _, _ = saved_run
    (folder / "c2.npz").unlink()
    with pytest.raises(FileNotFoundError):
        load_density(folder, "aggregate")


def test_saved_table_disagreement_is_rejected(saved_run):
    folder, _, _ = saved_run
    with np.load(folder / "dtheta.npz") as archive:
        saved = dict(archive)
    saved["dtheta"][0, 0, 0] += .1
    np.savez(folder / "dtheta.npz", **saved)
    with pytest.raises(ValueError, match="saved dtheta disagrees"):
        integrate_run(folder)
