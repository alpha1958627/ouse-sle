#!/usr/bin/env python3
"""2026-09-09: ensemble validation for the Level-9 2-D OU-SE pilot."""
import argparse
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np


MODES = ("WHITE_FINE", "LINEAR_L6", "OU_SE")
COLORS = {"WHITE_FINE": "#000000", "LINEAR_L6": "#D62728", "OU_SE": "#1F77B4"}
STYLES = {"WHITE_FINE": "-", "LINEAR_L6": "--", "OU_SE": "-."}
PAIR_RE = re.compile(r"([A-Za-z0-9_]+)=([^\s]+)")
SUMMARY_RE = re.compile(
    r"TCW_SOLVER_SUMMARY calls=(\d+) failures=(\d+) max_picard=(\d+) "
    r"max_mg_cycles=(\d+) max_picard_update=([^\s]+) max_mg_residual=([^\s]+)"
)


def assignments(path: Path) -> Dict[str, str]:
    if not path.exists():
        return {}
    return dict(PAIR_RE.findall(path.read_text(errors="replace")))


def load_grid(path: Path) -> np.ndarray:
    with path.open("rb") as handle:
        size = np.fromfile(handle, dtype=np.int32, count=1)
        if size.size != 1:
            raise ValueError(f"missing grid size: {path}")
        values = np.fromfile(handle, dtype=np.float64)
    n = int(size[0])
    if values.size != n * n:
        raise ValueError(f"bad grid payload: {path}")
    return values.reshape(n, n)


def mean_ci95(values: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, float)
    mean = np.nanmean(values, axis=0)
    if values.shape[0] < 2:
        return mean, np.full_like(mean, np.nan)
    return mean, 1.96 * np.nanstd(values, axis=0, ddof=1) / math.sqrt(values.shape[0])


def acf(values: np.ndarray, max_lag: int) -> np.ndarray:
    values = np.asarray(values, float)
    n = values.size
    variance = float(np.mean(values * values))
    return np.asarray([
        float(np.mean(values[: n - lag] * values[lag:]) / variance)
        for lag in range(max_lag + 1)
    ])


def radial_index(n: int) -> np.ndarray:
    index = np.minimum(np.arange(n), n - np.arange(n))
    xx, yy = np.meshgrid(index, index)
    return np.rint(np.sqrt(xx * xx + yy * yy)).astype(int)


def radial_average(values: np.ndarray, index: np.ndarray) -> np.ndarray:
    count = np.bincount(index.ravel())
    total = np.bincount(index.ravel(), weights=values.ravel())
    return total / np.maximum(count, 1)


def spatial_acf(field: np.ndarray) -> np.ndarray:
    field = field - field.mean()
    transform = np.fft.fft2(field)
    corr = np.fft.ifft2(transform * np.conjugate(transform)).real
    corr /= corr[0, 0]
    return radial_average(corr, radial_index(field.shape[0]))


def radial_psd(field: np.ndarray) -> np.ndarray:
    field = field - field.mean()
    transform = np.fft.fft2(field)
    power = np.abs(transform) ** 2 / field.size**2
    return radial_average(power, radial_index(field.shape[0]))


def mass_and_roughness(path: Path, max_step: int = 0) -> Tuple[float, float, float]:
    rows = []
    if path.exists():
        for line in path.read_text(errors="replace").splitlines():
            fields = line.split()
            if len(fields) != 9:
                continue
            try:
                row = [float(value) for value in fields]
                if max_step <= 0 or row[0] <= max_step:
                    rows.append(row)
            except ValueError:
                pass
    if not rows:
        return math.nan, math.nan, math.nan
    volume0 = rows[0][6]
    drift = max(abs(row[6] / volume0 - 1.0) for row in rows)
    return drift, rows[-1][2], rows[-1][8]


def window_solver_metrics(path: Path, end_step: int) -> Tuple[int, int, int, int]:
    selected = None
    if path.exists():
        for line in path.read_text(errors="replace").splitlines()[1:]:
            fields = line.split()
            if len(fields) != 7:
                continue
            try:
                values = [int(fields[i]) for i in range(5)]
            except ValueError:
                continue
            if values[0] < end_step:
                selected = values
    if selected is None:
        return -1, -1, -1, -1
    return selected[1], selected[2], selected[3], selected[4]


def parse_run(run: Path, burnin: int, film_end: int = 0) -> Dict[str, object]:
    meta = assignments(run / "run_meta.txt")
    done_path = run / "PILOT_DONE"
    if not done_path.exists():
        done_path = run / "OU24_DONE"
    done = assignments(done_path)
    stderr = (run / "run.stderr").read_text(errors="replace") if (run / "run.stderr").exists() else ""
    summary = SUMMARY_RE.search(stderr)
    steps = int(meta.get("steps", "0"))
    drift, hmin, roughness = mass_and_roughness(run / "log_restart", film_end)
    if film_end > 0:
        solver_calls, solver_failures, max_picard, max_mg = window_solver_metrics(
            run / "solver_convergence.log", film_end
        )
    else:
        solver_calls = int(summary.group(1)) if summary else -1
        solver_failures = int(summary.group(2)) if summary else -1
        max_picard = int(summary.group(3)) if summary else -1
        max_mg = int(summary.group(4)) if summary else -1
    result = {
        "run": run,
        "mode": meta.get("name", run.parent.name),
        "realization": int(meta.get("realization", "0")),
        "seed": int(meta.get("seed", "0")),
        "steps": steps,
        "rc": int(done.get("rc", "-1")),
        "solver_calls": solver_calls,
        "solver_failures": solver_failures,
        "max_picard": max_picard,
        "max_mg": max_mg,
        "mass_drift": drift,
        "final_hmin": hmin,
        "final_roughness": roughness,
    }
    guard_steps = [int(value) for value in re.findall(r"NUMERIC_GUARD[^\n]* i=(\d+)", stderr)]
    guard_in_window = any(step <= film_end for step in guard_steps) if film_end > 0 else bool(guard_steps)
    expected_calls = film_end if film_end > 0 else steps
    numeric_ok = (
        (film_end > 0 or result["rc"] == 0)
        and result["solver_calls"] == expected_calls
        and result["solver_failures"] == 0
        and math.isfinite(drift)
        and drift <= 1e-10
        and math.isfinite(hmin)
        and hmin > 0
        and not guard_in_window
        and not re.search(r"nan|inf", stderr, re.I)
    )
    result["numeric_status"] = ("PASS_WINDOW" if film_end > 0 else "PASS") if numeric_ok else "FAIL"

    probe_path = run / "noise_probe.csv"
    result["probe_acf"] = None
    result["probe_cross"] = math.nan
    if probe_path.exists():
        probe = np.genfromtxt(probe_path, delimiter=",", names=True)
        probe = np.atleast_1d(probe)
        probe = probe[np.asarray(probe["step"], int) >= burnin]
        names = ("xface0", "yface0", "xface_mid", "yface_mid")
        if probe.size >= 100 and all(name in probe.dtype.names for name in names):
            curves = [acf(np.asarray(probe[name], float), 40) for name in names]
            result["probe_acf"] = np.mean(curves, axis=0)
            cross = []
            for xname, yname in (("xface0", "yface0"), ("xface_mid", "yface_mid")):
                x = np.asarray(probe[xname], float)
                y = np.asarray(probe[yname], float)
                cross.append(float(np.corrcoef(x, y)[0, 1]))
            result["probe_cross"] = float(np.mean(cross))

    surface = []
    for path in sorted(run.glob("tcw_t*.hfield")):
        step = int(re.search(r"(\d+)", path.stem).group(1))
        if step >= burnin and (film_end <= 0 or step <= film_end):
            surface.append(radial_psd(load_grid(path)))
    result["surface_psd"] = np.mean(surface, axis=0) if surface else None

    noise_acf, noise_psd = [], []
    for component in ("x", "y"):
        for path in sorted((run / "noise").glob(f"noise_face_{component}_*.bin")):
            step = int(re.search(r"(\d+)", path.stem).group(1))
            if step >= burnin:
                field = load_grid(path)
                noise_acf.append(spatial_acf(field))
                noise_psd.append(radial_psd(field))
    result["space_acf"] = np.mean(noise_acf, axis=0) if noise_acf else None
    result["noise_psd"] = np.mean(noise_psd, axis=0) if noise_psd else None
    return result


def write_csv(path: Path, header: List[str], rows: List[List[object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def normalized(curve: np.ndarray, start: int = 1) -> np.ndarray:
    curve = np.asarray(curve, float)
    anchor = curve[start]
    return curve / anchor if anchor > 0 else np.full_like(curve, np.nan)


def metric_error(measured: np.ndarray, target: np.ndarray, mask: np.ndarray) -> float:
    return float(np.nanmax(np.abs(measured[mask] / target[mask] - 1.0)))


def relative_error(measured: float, target: float) -> float:
    return abs(measured / target - 1.0) if target > 1e-300 else math.nan


def configure_plotting():
    skill_scripts = Path.home() / ".codex" / "skills" / "matplotlib-academic-figures" / "scripts"
    sys.path.insert(0, str(skill_scripts))
    from academic_style import apply_academic_style

    apply_academic_style()
    import matplotlib.pyplot as plt

    return plt


def save_figure(fig, out: Path, stem: str) -> None:
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(out / f"{stem}.png", dpi=600, bbox_inches="tight")


def analyze(root: Path, out: Path, burnin: int, film_end: int, ou_extra_root: Path,
            length: float, sigma: float, tau: float, dt: float) -> int:
    out.mkdir(parents=True, exist_ok=True)
    runs = []
    for mode in MODES:
        runs.extend(parse_run(path, burnin, film_end) for path in sorted((root / "runs" / mode).glob("run_*")))
    if ou_extra_root:
        runs.extend(
            parse_run(path, burnin, 0)
            for path in sorted((ou_extra_root / "runs" / "OU_SE").glob("run_*"))
        )

    run_rows = []
    for run in runs:
        run_rows.append([
            run["mode"], run["realization"], run["seed"], run["numeric_status"],
            run["solver_calls"], run["solver_failures"], run["max_picard"], run["max_mg"],
            run["mass_drift"], run["final_hmin"], run["final_roughness"], run["probe_cross"],
        ])
    write_csv(
        out / "pilot6_run_status.csv",
        ["mode", "realization", "seed", "numeric_status", "solver_calls", "solver_failures",
         "max_picard", "max_mg", "mass_drift", "final_hmin", "final_roughness", "xy_cross_corr"],
        run_rows,
    )

    valid = {mode: [run for run in runs if run["mode"] == mode and str(run["numeric_status"]).startswith("PASS")] for mode in MODES}
    ou = valid["OU_SE"]
    metrics = {}

    time_curves = np.asarray([run["probe_acf"] for run in ou if run["probe_acf"] is not None])
    time_mean, time_ci = mean_ci95(time_curves)
    lag_time = np.arange(time_mean.size) * dt
    time_target = np.exp(-lag_time / tau)
    time_mask = (time_target > 0.1) & (lag_time > 0)
    metrics["time_acf_error"] = metric_error(time_mean, time_target, time_mask)
    metrics["time_ci_coverage"] = float(np.mean(np.abs(time_mean[time_mask] - time_target[time_mask]) <= time_ci[time_mask]))
    write_csv(out / "pilot6_time_acf.csv", ["lag", "time", "mean", "ci95", "target", "relative_error"], [
        [i, lag_time[i], time_mean[i], time_ci[i], time_target[i], abs(time_mean[i] / time_target[i] - 1.0)]
        for i in range(time_mean.size)
    ])

    space_curves = np.asarray([run["space_acf"] for run in ou if run["space_acf"] is not None])
    ngrid = 1 << 9
    dx = length / ngrid
    nspace = min(curve.size for curve in space_curves)
    space_mean, space_ci = mean_ci95(space_curves[:, :nspace])
    radius = np.arange(nspace) * dx
    pixel = np.minimum(np.arange(ngrid), ngrid - np.arange(ngrid))
    xx, yy = np.meshgrid(pixel * dx, pixel * dx)
    space_target = radial_average(
        np.exp(-(xx * xx + yy * yy) / (sigma * sigma)), radial_index(ngrid)
    )[:nspace]
    space_mask = (space_target > 0.1) & (radius > 0)
    metrics["space_acf_error"] = metric_error(space_mean, space_target, space_mask)
    metrics["space_ci_coverage"] = float(np.mean(np.abs(space_mean[space_mask] - space_target[space_mask]) <= space_ci[space_mask]))
    write_csv(out / "pilot6_space_acf.csv", ["radius", "mean", "ci95", "target", "relative_error"], [
        [radius[i], space_mean[i], space_ci[i], space_target[i], relative_error(space_mean[i], space_target[i])]
        for i in range(nspace)
    ])

    noise_curves = np.asarray([normalized(run["noise_psd"]) for run in ou if run["noise_psd"] is not None])
    nnoise = min(curve.size for curve in noise_curves)
    noise_mean, noise_ci = mean_ci95(noise_curves[:, :nnoise])
    wave = np.arange(nnoise) * 2.0 * math.pi / length
    frequency = 2.0 * math.pi * np.fft.fftfreq(ngrid, d=length / ngrid)
    kx, ky = np.meshgrid(frequency, frequency)
    target_power = np.exp(-sigma * sigma * (kx * kx + ky * ky) / 4.0)
    target_power[0, 0] = 0.0
    noise_target = radial_average(target_power, radial_index(ngrid))[:nnoise]
    noise_target /= noise_target[1]
    noise_mask = (noise_target > 0.1) & (np.arange(nnoise) > 0)
    metrics["noise_psd_error"] = metric_error(noise_mean, noise_target, noise_mask)
    metrics["noise_ci_coverage"] = float(np.mean(np.abs(noise_mean[noise_mask] - noise_target[noise_mask]) <= noise_ci[noise_mask]))
    write_csv(out / "pilot6_noise_psd.csv", ["wavenumber", "mean", "ci95", "target", "relative_error"], [
        [wave[i], noise_mean[i], noise_ci[i], noise_target[i], relative_error(noise_mean[i], noise_target[i])]
        for i in range(1, nnoise)
    ])

    surface_stats = {}
    for mode in MODES:
        curves = np.asarray([run["surface_psd"] for run in valid[mode] if run["surface_psd"] is not None])
        n = min(curve.size for curve in curves)
        mean, ci = mean_ci95(curves[:, :n])
        surface_stats[mode] = (mean, ci)
    nsurface = min(stats[0].size for stats in surface_stats.values())
    surface_rows = []
    for mode in MODES:
        mean, ci = surface_stats[mode]
        for i in range(1, nsurface):
            surface_rows.append([mode, i * 2.0 * math.pi / length, mean[i], ci[i], len(valid[mode])])
    write_csv(out / "pilot6_surface_psd.csv", ["mode", "wavenumber", "mean", "ci95", "n_runs"], surface_rows)

    ratio_rows = []
    white = surface_stats["WHITE_FINE"][0]
    for mode in ("LINEAR_L6", "OU_SE"):
        ratio = surface_stats[mode][0][:nsurface] / white[:nsurface]
        for i in range(1, nsurface):
            ratio_rows.append([mode, i * 2.0 * math.pi / length, ratio[i], sigma * i * 2.0 * math.pi / length])
    write_csv(out / "pilot6_surface_ratio.csv", ["mode_over_white", "wavenumber", "ratio", "k_sigma"], ratio_rows)

    status_rows = []
    for mode in MODES:
        mode_runs = valid[mode]
        status_rows.append([
            mode, len(mode_runs),
            float(np.mean([run["mass_drift"] for run in mode_runs])) if mode_runs else math.nan,
            float(np.max(np.abs([run["probe_cross"] for run in mode_runs]))) if mode_runs else math.nan,
            float(np.mean([run["final_roughness"] for run in mode_runs])) if mode_runs else math.nan,
        ])
    write_csv(out / "pilot6_mode_summary.csv", ["mode", "valid_runs", "mean_mass_drift", "max_abs_xy_cross", "mean_final_roughness"], status_rows)

    numeric_pass = all(len(valid[mode]) >= 6 for mode in MODES)
    fig4_pass = metrics["time_acf_error"] <= 0.05 and metrics["space_acf_error"] <= 0.05
    noise_psd_pass = metrics["noise_psd_error"] <= 0.10

    lines = [
        "# Level-9 2-D OU-SE pilot6 summary", "",
        f"- root: `{root}`", f"- burn-in: `{burnin}` steps",
        f"- film endpoint: `{film_end if film_end > 0 else 'full run'}` steps.",
        "- uncertainty: 95% CI across realization-level averages.", "",
        "## Acceptance", "",
        "|gate|value|target|status|", "|---|---:|---:|:---:|",
        f"|valid runs per mode|{min(len(valid[m]) for m in MODES)}|6|{'PASS' if numeric_pass else 'FAIL'}|",
        f"|OU temporal realizations|{len(time_curves)}|30 target|{'PASS' if len(time_curves) >= 6 else 'FAIL'}|",
        f"|OU temporal ACF max relative error|{metrics['time_acf_error']:.4%}|5%|{'PASS' if metrics['time_acf_error'] <= .05 else 'FAIL'}|",
        f"|OU spatial ACF max relative error|{metrics['space_acf_error']:.4%}|5%|{'PASS' if metrics['space_acf_error'] <= .05 else 'FAIL'}|",
        f"|OU noise PSD max relative error|{metrics['noise_psd_error']:.4%}|10%|{'PASS' if noise_psd_pass else 'FAIL'}|", "",
        "## CI diagnostics", "",
        f"- Temporal ACF target coverage: `{metrics['time_ci_coverage']:.1%}`.",
        f"- Spatial ACF target coverage: `{metrics['space_ci_coverage']:.1%}`.",
        f"- Noise PSD target coverage: `{metrics['noise_ci_coverage']:.1%}`.", "",
        "The pilot is ready for 30 realizations only when all numerical runs pass and the ACF/PSD error gates pass.",
        "The nonlinear film spectrum is a model-comparison diagnostic, not an exact identity with the paper's linear spectrum.",
    ]
    (out / "pilot6_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    plt = configure_plotting()
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(lag_time / tau, time_target, color="#000000", linestyle="--", label="OU target")
    ax.plot(lag_time / tau, time_mean, color="#1F77B4", marker="o", markevery=4, label="OU-SE")
    ax.fill_between(lag_time / tau, time_mean - time_ci, time_mean + time_ci, color="#1F77B4", alpha=0.2, label="95\% CI")
    ax.set(xlabel=r"Lag $\Delta t/\tau$", ylabel="Normalized temporal ACF", xlim=(0, 4))
    ax.grid(False, which="both"); ax.legend()
    save_figure(fig, out, "pilot6_fig4_temporal_acf"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(radius / sigma, space_target, color="#000000", linestyle="--", label="SE target")
    ax.plot(radius / sigma, space_mean, color="#D62728", marker="s", markevery=2, label="OU-SE")
    ax.fill_between(radius / sigma, space_mean - space_ci, space_mean + space_ci, color="#D62728", alpha=0.2, label="95\% CI")
    ax.set(xlabel=r"Separation $r/\sigma$", ylabel="Normalized spatial ACF", xlim=(0, 3))
    ax.grid(False, which="both"); ax.legend()
    save_figure(fig, out, "pilot6_fig4_spatial_acf"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6))
    keep = (np.arange(nnoise) > 0) & (noise_target > 1e-3)
    ax.semilogy(wave[keep] * sigma, noise_target[keep], color="#000000", linestyle="--", label="SE target")
    ax.semilogy(wave[keep] * sigma, noise_mean[keep], color="#1F77B4", marker="o", markevery=5, label="OU-SE")
    ax.fill_between(wave[keep] * sigma, np.maximum(noise_mean[keep] - noise_ci[keep], 1e-12), noise_mean[keep] + noise_ci[keep], color="#1F77B4", alpha=0.2, label="95\% CI")
    ax.set(xlabel=r"Wavenumber $k\sigma$", ylabel="Normalized noise PSD")
    ax.grid(False, which="both"); ax.legend()
    save_figure(fig, out, "pilot6_fig5_noise_psd"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6))
    surface_wave = np.arange(nsurface) * 2.0 * math.pi / length
    for mode in MODES:
        mean, _ = surface_stats[mode]
        keep = (np.arange(nsurface) > 0) & (mean[:nsurface] > 0)
        ax.loglog(surface_wave[keep], mean[:nsurface][keep], color=COLORS[mode], linestyle=STYLES[mode], label=mode)
    ax.set(xlabel=r"Wavenumber $k$", ylabel="Film-height PSD")
    ax.grid(False, which="both"); ax.legend()
    save_figure(fig, out, "pilot6_fig5_surface_psd"); plt.close(fig)

    print(out / "pilot6_summary.md")
    return 0 if numeric_pass and fig4_pass and noise_psd_pass else 2


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--burnin", type=int, default=1000)
    parser.add_argument("--film-end", type=int, default=0)
    parser.add_argument("--ou-extra-root", type=Path)
    parser.add_argument("--length", type=float, default=166.666666667)
    parser.add_argument("--sigma", type=float, default=1.30208333333594)
    parser.add_argument("--tau", type=float, default=0.01)
    parser.add_argument("--dt", type=float, default=0.001)
    args = parser.parse_args()
    return analyze(args.root, args.out or args.root / "analysis", args.burnin, args.film_end,
                   args.ou_extra_root, args.length, args.sigma, args.tau, args.dt)


if __name__ == "__main__":
    raise SystemExit(main())
