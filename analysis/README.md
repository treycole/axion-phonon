# Following the axion–phonon calculation

Start with [the saved pattern responses](axion_response/pattern_couplings.ipynb) to see both materials in seconds. Then follow [the explicit Te1 example](tutorials/01_dtheta_explicit.ipynb) from two Wannier90 runs to the six curvature products. Use the `axion` environment and launch from this checkout. Both notebooks default to reading saved densities. The explicit example still builds the two real-space models and evaluates one demonstration point, which takes several GB.

## What is production?

Both calculations use LDA+U with SOC, an 8³ Wannier mesh, spinors and projection only (`num_iter = dis_num_iter = 0`). The window energies below are absolute eV in the respective QE calculations. The 8³ grid determines the interpolant. The last row determines the response integral.

| Setting | MnBi₂Te₄ (MBT) | Y₂Ir₂O₇ (YIO) |
|---|---|---|
| Magnetic order and Hubbard U | A-type AFM, Mn 3d 4 eV | All-in-all-out, Ir 5d 3 eV |
| Base trial orbitals | Bi s,p · Te s,p · Mn d | Y p · Ir d · O s,p |
| DFT bands / Wannier functions / occupied WFs | 240 / 116 / 82 | 300 / 176 / 156 |
| Frozen window | −7 to 10.962 | −14 to 12.422 |
| Outer window | −7 to 12.810 | −14 to 22.644 |
| NSCF VBM / frozen headroom | 7.268 / 3.694 eV | 10.4437 / 1.9783 eV |
| Base input, local | [MnBi2Te4.win](../data/MnBi2Te4/windows/f10.962_w12.810_k8/base/out/MnBi2Te4.win) | [Y2Ir2O7.win](../data/Y2Ir2O7/windows/f12.422_w22.644_k8/base/out/Y2Ir2O7.win) |
| Production window directory | `f10.962_w12.810_k8` | `f12.422_w22.644_k8` |
| Response grid / sampled minimum direct gap | tube (16,4,3,8), 7,928 points / 0.19569 eV | uniform 10³ / 0.95485 eV |

For a displaced structure the trial functions are the **base Wannier functions**, projected using PAW cross-structure overlaps. Both models use the same base atom positions for the orbital phases and Wigner–Seitz folding. The physical displacement enters through changes in H and A. The two endpoints share the same finite difference in Q and use different spatial fields.

## Follow one calculation from structure to mode

1. Choose a [symmetry pattern](symmetry/) and create structures with positions `R₀ + Q vᵢ`. For MBT Te1, `T2-_p3_Q0.01` moves four atoms by 0.01 Å each. Keep the raw SMODES vectors through the force calculation.
2. Run [SCF, NSCF and pw2wannier](../workflow/README.md) for the base and displaced structures. Save forces from the SCF. The electronic calculation needs energies, neighbor overlaps and the base trial projections.
3. Use the PAW cross-structure metric and [mode_amn.py](../workflow/mode_amn.py) to project the base Wannier functions onto the displaced Bloch states. Run Wannier90 with the chosen windows. Independent choices of basis would contaminate a finite difference with arbitrary basis rotations.
4. [Build the pair](../axion_phonon/wannier.py) in a common embedding. Fourier interpolation provides H and the basis connection X. Evaluate ∂Q H ≈ (H₁ − H₀)/Q and ∂Q X ≈ (X₁ − X₀)/Q. At each endpoint the occupied-to-empty mixing for direction μ contains $\langle c|\partial_\mu H|v\rangle/(E_v-E_c)$.
5. Assemble the occupied-space curvature B in four coordinates. Its internal, cross and external pieces generate six distinct products. In reduced coordinates the integrand is $\mathrm{Tr}(B_{yz}B_{xQ}+B_{zx}B_{yQ}+B_{xy}B_{zQ})/(2\pi)$. Form matrix products before tracing. A small trace of an individual matrix does not imply a small product.
6. [Integrate](../axion_phonon/tube.py) each endpoint with the actual volume weights. The MBT tube refines the region near the axis. YIO uses equal weights. Select the endpoint and amplitude convention documented below.
7. Project the force differences onto the same vectors, Φᵢⱼ = −vᵢ · [F(Qvⱼ) − F(0)]/Q. With Mᵢⱼ = Σₐ mₐ vᵢₐ · vⱼₐ, solve Φc = ω²Mc. For a mode with coefficients c, divide Σᵢ cᵢ ∂θ/∂Qᵢ by ‖Σᵢ cᵢ vᵢ‖. Reversing an eigenvector flips the sign. Compare magnitudes across materials.

## Which number am I looking at?

| Pattern order | Raw pattern derivatives at Q = 0.01 Å, base endpoint (rad/Å) | Values used downstream |
|---|---|---|
| MBT T₂⁻, Mn / Bi / Te1 / Te2 | −1.958901 / +3.819587 / +6.386949 / −4.544789 | Same base estimates. The Te1 0.03 Å pair checks amplitude dependence. |
| YIO Γ₂⁻, Y / Ir / O(48f) | −0.017114 / +0.055021 / +0.063867 | The draft and mode script use −0.017120 / +0.055037 / +0.063880 at Q → 0. |

**Rounding and endpoint convention remain open.** YIO fits each endpoint to a + bQ² + cQ⁴. The base intercepts round to −0.017119 / +0.055038 / +0.063880. Averaging the two intercepts reproduces the printed values. MBT Te1 rounds directly to 6.3869 at four decimals, whereas the draft prints 6.3870. See [the audit](reproducibility_report.md) for full precision, endpoint spreads and all 17 comparisons. The manuscript is unchanged.

For Te1, follow [the pair directory](../data/MnBi2Te4/windows/f10.962_w12.810_k8/dtheta_T2-_p3_Q0.01/). The first column of `c2.npz`’s `c2` array is the base density. Integrate using `klist.npz` and [tube.integrate](../axion_phonon/tube.py), then read the finest in-plane level and all planes from `dtheta.npz` at `dtheta[-1,0,0]`. This gives 6.386949 rad/Å. The separate explicit cache under `dtheta_explicit_T2-_p3_Q0.01/parts.npz` contains six products at both endpoints in double precision. Its internal–internal term gives 6.367096. Adding all six gives 6.386944. The [band restriction study](microscopic_origin/band_manifolds.ipynb) is a separate diagnostic.

A pattern amplitude multiplies a raw SMODES vector. Divide the derivative by the sum of moved-atom vector lengths for an atomic charge. For a normal mode combine pattern derivatives with its force-constant eigenvector, then divide by the Euclidean norm of the total displacement. The strongest magnitudes are **3.63** at 128.7 cm⁻¹ for MBT and **0.024** at 228.6 cm⁻¹ for YIO, in rad/Å of total displacement. [MBT Fig. 7](figures/fig7/fig7.ipynb) reads the pattern integrals and Q = 0.03 Å forces. [YIO mode couplings](phonons/yio_mode_couplings.py) uses rounded intercepts and Q = 0.01 Å forces.

## What can be reused?

| Data | Saved response or available check | Local rebuild status |
|---|---|---|
| MBT U = 4 | All four patterns at 0.01 Å, plus Te1 at 0.03 Å | Base and all four 0.01 Å Wannier pairs available. Te1 0.03 Å lacks its checkpoint. |
| MBT force series | All four patterns at 0.01, 0.02, 0.03, 0.05 Å and rigid motion at 0.03, 0.05 Å | [Structure inventory](../data/MnBi2Te4/README.md). Extra SCFs support phonons and harmonic checks. Only the five pairs above have production responses. |
| YIO U = 3 | All three patterns at 0.01, 0.02, 0.03, 0.05 Å, with Chern–Simons checks | All 12 saved densities and base checkpoint available. Retrieve displaced Wannier runs for new matrix elements. |
| YIO oxygen at 0.01 Å | U = 3, 2.75, 2.50 eV give +0.063867, +0.06100, +0.05490 rad/Å and sampled direct gaps 0.955, 0.846, 0.732 eV | [U-scan record](../data/Y2Ir2O7/studies/u_scan/README.md). The two lower-U responses are documented here without local density archives. U = 2.25 stopped before curvature. U = 2.00 has inputs only. |
| Integration checks | MBT dense tube and Te1 uniform grids, YIO 4³, 6³, 8³, 12³ | Look for `dtheta_dense_*`, `dtheta_uniform*_*`, `dtheta_nk*_*` inside the production windows. Some runs have indexed chunks only. |
| Wannier sensitivity | MBT Te1 15 windows on 8³ and selected 10³ checks. YIO earlier six-window study and two enlarged Y d trials (216 WFs) | [Results and limitations](../RESULTS.md). The earlier YIO window study predates the production PAW metric. The MBT 220-function probe measures projectability only. |

## What belongs in PythTB?

[The second tutorial](tutorials/02_dtheta_pythtb.ipynb) evaluates the largest absolute Te1 base contribution with the local PythTB external branch. It then integrates the archived production density. Set `LIVE = False` to skip rebuilding the models.

| Stage | Historical production | New walkthrough |
|---|---|---|
| Pair construction | [Workflow](../workflow/README.md), [Wannier readers](../axion_phonon/io/wannier90.py) and [model builder](../axion_phonon/wannier.py) | PythTB reads the checkpoint, builds H(R) and reconstructs A(R) with `transl_inv_full`. This project chooses the shared atomic sites. |
| Spatial and mixed curvature | PythTB supplies H and velocity. [Project code](../axion_phonon/curvature.py) assembles the position terms and curvature. | [pair_curvature](../axion_phonon/curvature.py) takes the two secants and supplies the frozen-gauge Q terms. `pythtb.geometry` returns all six planes in one occupied frame. |
| Trace products, endpoints and integration | [axion.py](../axion_phonon/axion.py) and [tube.py](../axion_phonon/tube.py) | Same functions and conventions |

Use `W90.from_checkpoint(folder, prefix, ws_positions=sites)` with Cartesian sites in Å. Then call `.model(orb_vecs=sites @ np.linalg.inv(lattice))` with reduced coordinates. The centre phases and onsite diagonal use each run’s own physical centres. The shortest-image ties use a 0.005 Å tolerance. For a bands-only run use `position_scheme=None`. The ordinary `W90(folder, prefix)` constructor still reads real-space exports.

With the production sites, the local port reproduced every H(R) and A(R) block of both base structures byte for byte, comparing sorted numerical blocks against the previous implementation (941 MBT and 1,097 YIO).

The axion-phonon adapter assumes a vanishing basis connection along Q, so the mixed basis curl is −ΔX/ΔQ. General parameter sweeps with a nonzero basis connection need additional terms. [The comparison](../tests/curvature/test_vs_pythtb.py) tests trace products at both endpoints on three MBT momenta. The cluster scripts still target the [historical production revision](../docs/REPRODUCE.md). A full-grid comparison and memory benchmark remain before switching those jobs.

## Directory map

- [Material TOMLs](../config/) and [their loader](production.py) select windows, response grids, pattern labels and available Q values for both notebooks and the [audit](reproduce_numbers.py). Run `python analysis/reproduce_numbers.py` from the root to refresh the report and [input hashes](reproducibility_manifest.json).
- [Electronic structure](electronic_structure/), [phonons](phonons/), [symmetry](symmetry/) and [convergence](convergence/) group both materials by question. [Figures](figures/README.md) maps plots to notebooks.
- Under `data/<material>/`, use `dft/<structure>/` for structure-dependent work, `windows/<window>/<structure>/out/` for Wannier files, `windows/<window>/dtheta_<structure>/` for responses, and `studies/` for variants. These large local directories are ignored by Git.
