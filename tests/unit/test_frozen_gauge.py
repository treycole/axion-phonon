import numpy as np
import pytest

from pythtb import Lattice, TBModel
from axion_phonon.curvature import frozen_gauge_curvature


def test_mixed_basis_curl():
    model = TBModel(Lattice(np.eye(3), np.zeros((2, 3)), periodic_dirs=[0, 1, 2]))
    model.set_onsite([-1., 1.])
    model.set_position_matrix_r(np.zeros((1, 3), int), np.zeros((1, 3, 2, 2), complex))
    k = np.array([[0., 0., 0.], [.1, .2, .3]])
    dh = np.zeros((2, 2, 2), complex)
    dx = np.zeros((3, 2, 2, 2), complex)
    dx[:, :, 0, 0] = np.arange(6).reshape(3, 2)
    kwargs = dict(occ_idxs=[0], d_ham=dh, d_connection=dx)
    parts = frozen_gauge_curvature(model, k, parts=True, **kwargs)
    np.testing.assert_allclose(parts["internal"], 0)
    np.testing.assert_allclose(parts["cross"], 0)
    expected = np.zeros((4, 4, 2))
    expected[:3, 3] = -dx[:, :, 0, 0].real
    expected[3, :3] = -expected[:3, 3]
    np.testing.assert_allclose(parts["external"][..., 0, 0], expected)
    np.testing.assert_allclose(frozen_gauge_curvature(model, k, non_abelian=False, **kwargs), expected)
    with pytest.raises(ValueError, match="shape"):
        frozen_gauge_curvature(model, k, occ_idxs=[0], d_ham=dh, d_connection=dx[0])
