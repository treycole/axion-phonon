"""Shared production settings for the walkthroughs and saved-density audit."""
from axion_phonon.config import ROOT as REPO, load_material

DATA = REPO / "data"
MBT, YIO = load_material("MnBi2Te4"), load_material("Y2Ir2O7")
MATERIALS = (MBT, YIO)
WINDOWS = {m.material.formula: m.wannier.window_id for m in MATERIALS}
KLIST_SETTINGS = {m.material.formula: tuple(m.integration.grid) for m in MATERIALS}
MBT_WINDOW, YIO_WINDOW = (m.production_dir for m in MATERIALS)
MBT_PATTERNS, YIO_PATTERNS = (dict(enumerate(m.displacements.patterns, 1)) for m in MATERIALS)
MBT_Q = dict(enumerate(MBT.displacements.response_amplitudes, 1))
YIO_Q = YIO.displacements.response_amplitudes[0]
if any(q != YIO_Q for q in YIO.displacements.response_amplitudes):
    raise ValueError("The YIO fit requires the same Q series for every pattern")
