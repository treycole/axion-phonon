# Paper figures

Each numbered directory contains the generator and its working files. Open the notebook in the `axion` environment and run its cells in order. The settings near the top select the data and output. The notebooks locate the repository root from the current directory, so they work from the checkout root or their own folder.

- [Fig. 1](fig1/fig1.ipynb) writes its [PDF](fig1/fig1.pdf) and [PNG](fig1/fig1.png) beside the notebook. It uses the saved [VESTA exports](fig1/vesta/renders/) by default. Set `RERENDER = True` in a graphical session to rebuild the [editable scenes](fig1/vesta/scenes/) and export fresh images.
- Other finished numbered notebooks write the PDF to [paper/figures](../../paper/figures/) and the PNG preview beside the notebook. Running one replaces the corresponding manuscript PDF. Set `SAVE_FIG = None` in the relevant settings cell for a preview without saving.
- The unnumbered c₂ distribution keeps both exports in its own directory. See the [reproduction guide](../../docs/REPRODUCE.md) for the DFT inputs used by each plot.

For a submission based on `paper/main.tex`, exclude the local `paper/draft/` working tree and include only the figures referenced by the submission source. The working draft has different figure references.

| notebook | label | status |
|---|---|---|
| [fig1](fig1/fig1.ipynb) | `fig:overview` | Shaded Ir₄ tetrahedron viewed along [103], two bracketed MnBi₂Te₄ septuple layers and schematic θ(Q). Black arrows indicate magnetic moments and violet arrows show axion charges. |
| [fig2](fig2/fig2.ipynb) | `fig:selection` | stub (schematic); waits for the selection-rule section to settle |
| [fig3](fig3/fig3.ipynb) | `fig:bands` | **done**: DFT vs Wannier bands with a PDOS column per material (projwfc.x 220778 YIO, 219776 MBT) |
| [fig4](fig4/fig4.ipynb) | `fig:workflow` | **done** (schematic): each stage, its condition, and what violating it did |
| [fig5](fig5/fig5.ipynb) | `fig:thetaQ` | **done** (one column, 11-03): (a) YIO θ(Q) from the 3-form against the four-curvature slope, (b) each estimate over its Q → 0 limit: YIO 3-form chord and undistorted-end four-curvature, MBT pattern 3 undistorted end |
| [fig6](fig6/fig6.ipynb) | `fig:yio` | **done**: (a) nk sweep (2026-11-03), (b) symmetry residuals per operation (pattern 1), (c) the three modes on the tetrahedron, (d) c₂ on the plane ⊥ [110] (12³) |
| [fig7](fig7/fig7.ipynb) | `fig:mbt` | **done**: (a) the four T₂⁻ modes with couplings, (b) k-density convergence (dense tube), (c) c₂ maps of two modes on the k_z = 0 and Z planes |
| [fig8](fig8/fig8.ipynb) | `fig:detection` | stub (schematic + estimates); waits for the detection section |
| [fig9](fig9/fig9.ipynb) | `fig:harmonic` | **done** (appendix, 11-03): ΔE(Q) against −½Qv·ΔF along every basis pattern, YIO (a) and MBT (b) (the panels a, d of the earlier Fig. 5) |
| [c2_distribution](c2_distribution/c2_distribution.ipynb) | (draft, not placed) | c₂ in Cartesian k on the densest data: MBT pattern 3 on the dense tube (16, 16, 5, 32), YIO 12³; concentration curves. Every mode: `../axion_response/mbt_curvature_distribution.ipynb`, `../axion_response/yio_curvature_distribution.ipynb` |

**Colors in the other notebooks** magnetic ion (Ir, Mn) `#7b3294`, other cation (Y, Bi) `#2b6cb0`, anion (O, Te1) `#d9821e`, Te2
`#f7dc6f` (lines `#d4ac0d`); arrows `#c0392b`. Fig. 3's PDOS uses the element colour, solid for the main valence
orbital and dashed for the second.
