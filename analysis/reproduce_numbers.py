"""Re-integrate saved c2 densities; audit the working draft, without rerunning DFT.

Run with the axion environment: python analysis/reproduce_numbers.py
Only the two report files below are written. Missing/corrupt inputs stop the run;
disagreements with manuscript rounding are recorded, never fitted away.
"""
from pathlib import Path
import hashlib
import json
import platform
import re
import sys

import numpy as np

# ---- settings: explicit production data and manuscript, no run detection
REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data"
DRAFT = REPO / "paper/draft/main_draft.tex"
REPORT = REPO / "analysis/reproducibility_report.md"
MANIFEST = REPO / "analysis/reproducibility_manifest.json"
sys.path.insert(0, str(REPO))
from analysis.production import MATERIALS, YIO_Q, KLIST_SETTINGS
from axion_phonon.config import validate_inputs
SOURCES = {"Y2Ir2O7": "aggregate", "MnBi2Te4": "aggregate"}  # aggregate or chunks
SAVE_TOLERANCE = 1e-12  # numerical agreement with the saved integration, rad/angstrom
# ----
from axion_phonon import tube


def load_npz(path):
    """Copy numeric arrays and close the archive. Never enable pickle loading."""
    with np.load(path, allow_pickle=False) as archive:
        return {key: archive[key] for key in archive.files}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def density_array(values, count, label):
    require(values.shape == (count, 2), f"{label}: expected c2 shape {(count, 2)}, got {values.shape}")
    require(np.isfinite(values).all(), f"{label}: nonfinite c2, including imaginary part")


def load_density(folder, source="aggregate"):
    """Validate c2 against its k list; explicitly choose aggregate or indexed chunks.

    Chunk files contain indices, not coordinates. Their association with this
    folder's k list is a pipeline convention, not independently encoded evidence.
    """
    paths = [folder / "klist.npz"]
    kl = load_npz(paths[0])
    parameters = [int(kl[name]) for name in ("nk", "M", "half", "n3")]
    nk, m, half, n3 = parameters
    require(nk > 0 and m > 0 and m & (m - 1) == 0 and n3 >= 2,
            f"{folder}: invalid k-list parameters")
    expected = tube.klist(nk, m, half, n3)
    for name in ("k", "level", "plane", "cell"):
        require(name in kl and np.array_equal(kl[name], expected[name]),
                f"{folder}: k-list {name} differs from the declared grid/order")
    count = len(kl["k"])
    if source == "aggregate":
        paths.append(folder / "c2.npz")
        data = load_npz(paths[-1])
        for name in ("k", "level", "plane"):
            require(name in data and np.array_equal(data[name], kl[name]),
                    f"{paths[-1]}: {name} does not match klist.npz in order")
        c2 = data["c2"]
        density_array(c2, count, paths[-1])
    elif source == "chunks":
        chunks = sorted(folder.glob("c2/*/chunks/chunk_*.npz")) + sorted(folder.glob("c2/chunks/chunk_*.npz"))
        require(bool(chunks), f"{folder}: no chunk files")
        c2 = np.empty((count, 2), complex)
        seen = np.zeros(count, bool)
        for path in chunks:
            data = load_npz(path)
            idx = data["idx"]
            require(idx.ndim == 1 and np.issubdtype(idx.dtype, np.integer), f"{path}: invalid indices")
            require(np.all((idx >= 0) & (idx < count)), f"{path}: index out of range")
            require(len(np.unique(idx)) == len(idx) and not seen[idx].any(), f"{path}: duplicate k indices")
            density_array(data["c2"], len(idx), path)
            c2[idx], seen[idx] = data["c2"], True
        require(seen.all(), f"{folder}: missing {np.count_nonzero(~seen)} of {count} k points")
        paths.extend(chunks)
    else:
        raise ValueError(f"Unknown source {source!r}; choose aggregate or chunks")
    return kl, c2, paths


def integrate_run(folder, source="aggregate"):
    kl, c2, paths = load_density(folder, source)
    levels, planes, table = tube.integrate(c2, kl)
    # Independent finest-grid sum: each point represents an area / plane count.
    h, m, n3 = 1 / int(kl["nk"]), int(kl["M"]), int(kl["n3"])
    weights = np.where(kl["level"] == 0, h**2, (h / m)**2) / n3
    require(abs(weights.sum() - 1) < 1e-12, f"{folder}: weights do not tile the zone")
    direct = weights @ c2.real
    require(np.max(abs(direct - table[-1, 0])) < SAVE_TOLERANCE, f"{folder}: direct weighted sum disagrees")
    paths.append(folder / "dtheta.npz")
    saved = load_npz(paths[-1])
    require(np.array_equal(saved["levels"], levels) and np.array_equal(saved["n3"], planes),
            f"{folder}: saved integration settings differ")
    require(saved["dtheta"].shape == table.shape and np.isfinite(saved["dtheta"]).all(),
            f"{folder}: invalid saved dtheta table")
    difference = float(np.max(abs(saved["dtheta"] - table)))
    require(difference <= SAVE_TOLERANCE, f"{folder}: saved dtheta disagrees by {difference:g}")
    return dict(base=float(table[-1, 0, 0]), displaced=float(table[-1, 0, 1]),
                k_count=len(c2), grid=[int(kl[k]) for k in ("nk", "M", "half", "n3")],
                saved_max_difference=difference, direct_sum_max_difference=float(np.max(abs(direct-table[-1, 0]))),
                imaginary_density_ratio=float(np.max(abs(c2.imag)) / max(np.max(abs(c2)), 1e-300))), paths


def table_rows(manuscript, label):
    """Read simple numeric cells from the named LaTeX table, retaining printed precision."""
    section = manuscript.split(r"\label{tab:" + label + "}", 1)[1]
    body = section.split(r"\hline", 1)[1].split(r"\end{tabular}", 1)[0]
    return [[cell.strip() for cell in row.split("&")] for row in body.split(r"\\") if "&" in row]


def number(cell):
    match = re.search(r"[+-]?\d+\.\d+", cell)
    require(match is not None, f"No decimal target in {cell!r}")
    return match.group()


def comparison(value, printed):
    tolerance = 0.5 * 10 ** -len(printed.split(".")[1])
    return dict(computed=float(value), draft=printed, difference=float(value-float(printed)),
                rounding_tolerance=tolerance, matches=bool(abs(value-float(printed)) <= tolerance + 1e-14))


def inventory(window, material, structures):
    """Presence only: large Wannier inputs are not read or hashed by this audit."""
    return {str((window / structure / "out").relative_to(REPO)): {
        suffix: (window / structure / "out" / (material + suffix)).is_file()
        for suffix in (".chk", ".chk.gz", ".eig", ".nnkp", ".win")}
        for structure in ["base", *structures]}


def main():
    manuscript = DRAFT.read_text()
    inputs = {DRAFT, Path(__file__).resolve(), REPO / "axion_phonon/tube.py", REPO / "analysis/production.py"}
    rows, availability = [], {}
    local = {}
    for cfg in MATERIALS:
        validate_inputs(cfg)
        material, window = cfg.material.formula, cfg.production_dir
        inputs.update([cfg.path, REPO / "axion_phonon/config.py",
                       window / "base/out" / f"{material}.win",
                       cfg.data_dir / "dft/base/scf/out" / f"{material}.scf.in"])
        local[material] = {
            "windows": {w.name: {d.name: [f.name for f in sorted(d.glob("*.npz"))]
                                 for d in sorted(w.glob("dtheta_*")) if d.is_dir()}
                        for w in sorted((cfg.data_dir / "windows").iterdir()) if w.is_dir()},
            "scf_outputs": [p.parents[2].name for p in sorted(cfg.data_dir.glob(f"dft/*/scf/out/{material}.scf.out"))],
            "u_scan_folders": [p.name for p in sorted(cfg.data_dir.glob("studies/u_scan/U*")) if p.is_dir()],
        }
        prefix = cfg.displacements.irrep
        structures = []
        for pattern, amplitudes in enumerate(cfg.displacements.response_amplitudes, 1):
            for q in amplitudes:
                structure = f"{prefix}_p{pattern}_Q{q:.2f}"
                structures.append(structure)
                folder = window / f"dtheta_{structure}"
                result, paths = integrate_run(folder, SOURCES[material])
                require(result["grid"] == list(KLIST_SETTINGS[material]), f"{folder}: not the selected production grid")
                inputs.update(paths)
                rows.append(dict(material=material, pattern=pattern, Q=q, folder=str(folder.relative_to(REPO)),
                                 source=SOURCES[material], inputs=[str(p.relative_to(REPO)) for p in paths], **result))
        availability.update(inventory(window, material, structures))

    pattern_targets = {"Y2Ir2O7": table_rows(manuscript, "patterns"),
                       "MnBi2Te4": table_rows(manuscript, "patterns-mbt")}
    checks = []
    for row in rows:
        target = next(t for t in pattern_targets[row["material"]] if t[0] == str(row["pattern"]))
        if row["Q"] == 0.01:
            checks.append(dict(item=f'{row["material"]} p{row["pattern"]}, Q=0.01, base',
                               **comparison(row["base"], number(target[2]))))
    yio_fits = []
    for pattern in (1, 2, 3):
        chosen = [r for r in rows if r["material"] == "Y2Ir2O7" and r["pattern"] == pattern]
        q = np.array([r["Q"] for r in chosen])
        ends = np.array([[r["base"], r["displaced"]] for r in chosen])
        # Fit a + b Q^2 + c Q^4; the intercept a is the Q -> 0 estimate.
        intercepts = np.polynomial.polynomial.polyfit(q*q, ends, 2)[0]
        target = number(pattern_targets["Y2Ir2O7"][pattern-1][3])
        fit = dict(pattern=pattern, base=float(intercepts[0]), displaced=float(intercepts[1]),
                   mean=float(np.mean(intercepts)), relative_end_spread=float(abs(np.diff(intercepts)[0]/np.mean(intercepts))),
                   draft=target)
        yio_fits.append(fit)
        for convention in ("base", "mean"):
            checks.append(dict(item=f"Y2Ir2O7 p{pattern}, Q→0, {convention}", **comparison(fit[convention], target)))
    mbt3 = [r for r in rows if r["material"] == "MnBi2Te4" and r["pattern"] == 3]
    mbt_limit = (9*np.array([mbt3[0]["base"], mbt3[0]["displaced"]])
                 - np.array([mbt3[1]["base"], mbt3[1]["displaced"]])) / 8

    charges = []
    for material, labels, divisors in (("Y2Ir2O7", ["Y", "Ir", "O(48f)"], [4*np.sqrt(3), 4*np.sqrt(3), 12]),
                                      ("MnBi2Te4", ["Mn", "Bi", "Te1", "Te2"], [2, 4, 4, 4])):
        targets = table_rows(manuscript, "yio-charges" if material == "Y2Ir2O7" else "mbt-charges")
        for p, (label, divisor, target) in enumerate(zip(labels, divisors, targets), 1):
            values = {"base fit": yio_fits[p-1]["base"], "mean fit": yio_fits[p-1]["mean"]} if material == "Y2Ir2O7" else {
                "base Q=0.01": next(r["base"] for r in rows if r["material"] == material and r["pattern"] == p and r["Q"] == .01)}
            for convention, derivative in values.items():
                check = comparison(derivative/divisor, number(target[-1]))
                charges.append(dict(material=material, atom=label, divisor=float(divisor), convention=convention, **check))
                checks.append(dict(item=f"{material} {label} charge ({convention})", **check))

    manifest = dict(scope="Saved c2 integration and manuscript comparison; no new DFT, Wannier models, or normal-mode calculation",
                    manuscript=str(DRAFT.relative_to(REPO)), runtime=dict(python=platform.python_version(), numpy=np.__version__,
                    executable=sys.executable, platform=platform.platform()), runs=rows, yio_fits=yio_fits,
                    mbt_pattern3_limit=mbt_limit.tolist(), charges=charges, comparisons=checks, wannier_input_presence=availability,
                    local_inventory=local,
                    files=[dict(path=str(p.relative_to(REPO)), bytes=p.stat().st_size,
                                sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(inputs)])
    failed = [c for c in checks if not c["matches"]]
    missing = []
    for folder, files in availability.items():
        absent = [ext for ext in (".eig", ".nnkp", ".win") if not files[ext]]
        if not (files[".chk"] or files[".chk.gz"]):
            absent.append(".chk or .chk.gz")
        if absent:
            missing.append(f"| `{folder}` | {', '.join(absent)} |")
    lines = ["# Saved-density reproduction audit", "", f"All {len(rows)} production datasets were re-integrated; every saved dtheta table agrees within {SAVE_TOLERANCE:g} rad/Å.",
             "", "**The YIO draft's Q→0 numbers match the mean of the endpoint fits. Its stated undistorted-end convention fails at the printed precision for patterns 1 and 2.** Both fits are shown below; this audit does not choose a replacement convention.",
             "", "This verifies saved c₂ → integral → extrapolation → atomic charge. It does not rerun DFT, Wannier construction, curvature, or normal-mode force calculations. It uses `paper/draft/main_draft.tex`; `paper/main.tex` is an older copy with different numbers.",
             "", "## Pattern derivatives (rad/Å)", "", "| Material | Pattern | Q (Å) | Base end | Displaced end | k points | Saved-table max difference |", "|---|---:|---:|---:|---:|---:|---:|"]
    lines += [f'| {r["material"]} | {r["pattern"]} | {r["Q"]:.2f} | {r["base"]:+.8f} | {r["displaced"]:+.8f} | {r["k_count"]} | {r["saved_max_difference"]:.1e} |' for r in rows]
    lines += ["", "## YIO Q→0: a + bQ² + cQ⁴", "", "| Pattern | Base fit | Displaced fit | Mean fit | Draft | Relative endpoint spread |", "|---|---:|---:|---:|---:|---:|"]
    lines += [f'| {f["pattern"]} | {f["base"]:+.9f} | {f["displaced"]:+.9f} | {f["mean"]:+.9f} | {f["draft"]} | {f["relative_end_spread"]:.2e} |' for f in yio_fits]
    lines += ["", "The first two relative endpoint spreads exceed the draft's claim of 2×10⁻⁶ of the value. Their absolute differences are below 2×10⁻⁶ rad/Å; absolute and relative agreement must be distinguished.",
              "", f"MBT pattern 3, a+bQ² through Q=0.01 and 0.03: base {mbt_limit[0]:.8f}, displaced {mbt_limit[1]:.8f}, mean {mbt_limit.mean():.8f} rad/Å. The draft uses Q=0.01 base values for MBT charges, not this extrapolation.",
              "", "## Atomic charges (rad/Å)", "", "Divide each pattern derivative by the number of moved atoms times the length of its per-atom pattern vector. YIO uses 4√3, 4√3, 12; MBT uses 2, 4, 4, 4.", "", "| Material | Atom | Convention | Computed charge | Draft | Rounding match |", "|---|---|---|---:|---:|---|"]
    lines += [f'| {c["material"]} | {c["atom"]} | {c["convention"]} | {c["computed"]:+.8f} | {c["draft"]} | {c["matches"]} |' for c in charges]
    lines += ["", "## Printed-number discrepancies", "", "Tolerance is half the last displayed decimal place, not an uncertainty estimate. Tiny rounding differences and convention differences are listed explicitly.", "", "| Comparison | Recomputed | Draft | Difference | Rounding tolerance |", "|---|---:|---:|---:|---:|"]
    lines += [f'| {c["item"]} | {c["computed"]:+.9f} | {c["draft"]} | {c["difference"]:+.2e} | {c["rounding_tolerance"]:.1e} |' for c in failed]
    lines += ["", "## Provenance and limits", "", "The companion `reproducibility_manifest.json` records each actual input path, SHA-256 digest, runtime version, selected source, grid, full precision values, and comparison. No files in data/ are moved or rewritten.",
              "", "Aggregates must carry coordinates in exactly the k-list order. The full declared grid, array shapes, finite real and imaginary components, weights, and saved integration table are checked. Explicit chunk mode rejects duplicate, missing, noninteger, and out-of-range indices; chunks encode only indices, so their upstream k-list association cannot be independently proved.",
              "", "The local_inventory section lists window folders, aggregate archives, SCF outputs and U-scan directories. Presence alone does not establish completeness. The manifest checks local input presence without hashing large Wannier files. All saved densities above can be integrated. Rebuilding the models also requires the inputs missing below.", "",
              "| Local run folder | Missing inputs |", "|---|---|", *missing,
              "", "Normal-mode numbers are a separate stage: YIO `analysis/phonons/yio_mode_couplings.py` currently hardcodes rounded derivatives; MBT `analysis/figures/fig7/fig7.ipynb` reads the saved pattern derivatives and SCF forces. This audit has not validated either force-constant calculation.", ""]
    REPORT.write_text("\n".join(lines))
    MANIFEST.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(f"Re-integrated {len(rows)} datasets; {len(failed)} printed-number/convention discrepancies recorded.")
    print(REPORT)
    print(MANIFEST)


if __name__ == "__main__":
    main()
