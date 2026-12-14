# Saved-density reproduction audit

All 17 production datasets were re-integrated; every saved dtheta table agrees within 1e-12 rad/Å.

**The YIO draft's Q→0 numbers match the mean of the endpoint fits. Its stated undistorted-end convention fails at the printed precision for patterns 1 and 2.** Both fits are shown below; this audit does not choose a replacement convention.

This verifies saved c₂ → integral → extrapolation → atomic charge. It does not rerun DFT, Wannier construction, curvature, or normal-mode force calculations. It uses `paper/draft/main_draft.tex`; `paper/main.tex` is an older copy with different numbers.

## Pattern derivatives (rad/Å)

| Material | Pattern | Q (Å) | Base end | Displaced end | k points | Saved-table max difference |
|---|---:|---:|---:|---:|---:|---:|
| MnBi2Te4 | 1 | 0.01 | -1.95890110 | -1.95500165 | 7928 | 0.0e+00 |
| MnBi2Te4 | 2 | 0.01 | +3.81958656 | +3.87149315 | 7928 | 0.0e+00 |
| MnBi2Te4 | 3 | 0.01 | +6.38694905 | +6.53961311 | 7928 | 0.0e+00 |
| MnBi2Te4 | 3 | 0.03 | +6.36436073 | +7.82703073 | 7928 | 0.0e+00 |
| MnBi2Te4 | 4 | 0.01 | -4.54478904 | -4.53670125 | 7928 | 0.0e+00 |
| Y2Ir2O7 | 1 | 0.01 | -0.01711414 | -0.01721013 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 1 | 0.02 | -0.01709256 | -0.01747589 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 1 | 0.03 | -0.01705817 | -0.01792707 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 1 | 0.05 | -0.01690635 | -0.01938918 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 2 | 0.01 | +0.05502068 | +0.05459643 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 2 | 0.02 | +0.05498414 | +0.05337601 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 2 | 0.03 | +0.05491522 | +0.05162580 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 2 | 0.05 | +0.05478219 | +0.04853274 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 3 | 0.01 | +0.06386661 | +0.06382994 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 3 | 0.02 | +0.06375701 | +0.06361028 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 3 | 0.03 | +0.06367956 | +0.06334462 | 1000 | 0.0e+00 |
| Y2Ir2O7 | 3 | 0.05 | +0.06341996 | +0.06245422 | 1000 | 0.0e+00 |

## YIO Q→0: a + bQ² + cQ⁴

| Pattern | Base fit | Displaced fit | Mean fit | Draft | Relative endpoint spread |
|---|---:|---:|---:|---:|---:|
| 1 | -0.017119444 | -0.017120468 | -0.017119956 | -0.017120 | 5.98e-05 |
| 2 | +0.055037817 | +0.055036207 | +0.055037012 | +0.055037 | 2.93e-05 |
| 3 | +0.063880341 | +0.063880309 | +0.063880325 | +0.063880 | 4.94e-07 |

The first two relative endpoint spreads exceed the draft's claim of 2×10⁻⁶ of the value. Their absolute differences are below 2×10⁻⁶ rad/Å; absolute and relative agreement must be distinguished.

MBT pattern 3, a+bQ² through Q=0.01 and 0.03: base 6.38977259, displaced 6.37868591, mean 6.38422925 rad/Å. The draft uses Q=0.01 base values for MBT charges, not this extrapolation.

## Atomic charges (rad/Å)

Divide each pattern derivative by the number of moved atoms times the length of its per-atom pattern vector. YIO uses 4√3, 4√3, 12; MBT uses 2, 4, 4, 4.

| Material | Atom | Convention | Computed charge | Draft | Rounding match |
|---|---|---|---:|---:|---|
| Y2Ir2O7 | Y | base fit | -0.00247098 | -0.0025 | True |
| Y2Ir2O7 | Y | mean fit | -0.00247105 | -0.0025 | True |
| Y2Ir2O7 | Ir | base fit | +0.00794402 | +0.0079 | True |
| Y2Ir2O7 | Ir | mean fit | +0.00794391 | +0.0079 | True |
| Y2Ir2O7 | O(48f) | base fit | +0.00532336 | +0.0053 | True |
| Y2Ir2O7 | O(48f) | mean fit | +0.00532336 | +0.0053 | True |
| MnBi2Te4 | Mn | base Q=0.01 | -0.97945055 | -0.98 | True |
| MnBi2Te4 | Bi | base Q=0.01 | +0.95489664 | +0.95 | True |
| MnBi2Te4 | Te1 | base Q=0.01 | +1.59673726 | +1.60 | True |
| MnBi2Te4 | Te2 | base Q=0.01 | -1.13619726 | -1.14 | True |

## Printed-number discrepancies

Tolerance is half the last displayed decimal place, not an uncertainty estimate. Tiny rounding differences and convention differences are listed explicitly.

| Comparison | Recomputed | Draft | Difference | Rounding tolerance |
|---|---:|---:|---:|---:|
| MnBi2Te4 p3, Q=0.01, base | +6.386949049 | +6.3870 | -5.10e-05 | 5.0e-05 |
| Y2Ir2O7 p1, Q→0, base | -0.017119444 | -0.017120 | +5.56e-07 | 5.0e-07 |
| Y2Ir2O7 p2, Q→0, base | +0.055037817 | +0.055037 | +8.17e-07 | 5.0e-07 |

## Provenance and limits

The companion `reproducibility_manifest.json` records each actual input path, SHA-256 digest, runtime version, selected source, grid, full precision values, and comparison. No files in data/ are moved or rewritten.

Aggregates must carry coordinates in exactly the k-list order. The full declared grid, array shapes, finite real and imaginary components, weights, and saved integration table are checked. Explicit chunk mode rejects duplicate, missing, noninteger, and out-of-range indices; chunks encode only indices, so their upstream k-list association cannot be independently proved.

The local_inventory section lists window folders, aggregate archives, SCF outputs and U-scan directories. Presence alone does not establish completeness. The manifest checks local input presence without hashing large Wannier files. All saved densities above can be integrated. Rebuilding the models also requires the inputs missing below.

| Local run folder | Missing inputs |
|---|---|
| `data/MnBi2Te4/windows/f10.962_w12.810_k8/T2-_p3_Q0.03/out` | .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p1_Q0.01/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p1_Q0.02/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p1_Q0.03/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p1_Q0.05/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p2_Q0.01/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p2_Q0.02/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p2_Q0.03/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p2_Q0.05/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p3_Q0.01/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p3_Q0.02/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p3_Q0.03/out` | .eig, .nnkp, .win, .chk or .chk.gz |
| `data/Y2Ir2O7/windows/f12.422_w22.644_k8/GM2-_p3_Q0.05/out` | .eig, .nnkp, .win, .chk or .chk.gz |

Normal-mode numbers are a separate stage: YIO `analysis/phonons/yio_mode_couplings.py` currently hardcodes rounded derivatives; MBT `analysis/figures/fig7/fig7.ipynb` reads the saved pattern derivatives and SCF forces. This audit has not validated either force-constant calculation.
