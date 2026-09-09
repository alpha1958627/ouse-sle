#!/usr/bin/env python3
"""2026-09-09: validate SIPF 2-D OU-SE smoke outputs."""
from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np


PAIR_RE = re.compile(r"([A-Za-z0-9_]+)=([^\s]+)")
SUMMARY_RE = re.compile(
    r"TCW_SOLVER_SUMMARY calls=(\d+) failures=(\d+) max_picard=(\d+) "
    r"max_mg_cycles=(\d+) max_picard_update=([^\s]+) max_mg_residual=([^\s]+)"
)


def assignments(path: Path) -> dict[str, str]:
    return dict(PAIR_RE.findall(path.read_text(errors="replace"))) if path.exists() else {}


def load_grid(path: Path) -> np.ndarray:
    with path.open("rb") as handle:
        n = np.fromfile(handle, dtype=np.int32, count=1)
        if n.size != 1:
            raise ValueError(f"missing grid size: {path}")
        values = np.fromfile(handle, dtype=np.float64)
    if values.size != int(n[0]) ** 2:
        raise ValueError(f"bad grid payload: {path}")
    return values.reshape((int(n[0]), int(n[0])))


def radial_mean(radius: np.ndarray, values: np.ndarray, bins: int = 48) -> tuple[np.ndarray, np.ndarray]:
    edges = np.linspace(0.0, float(radius.max()), bins + 1)
    index = np.digitize(radius.ravel(), edges) - 1
    centers, means = [], []
    for i in range(bins):
        selected = values.ravel()[index == i]
        if selected.size:
            centers.append(0.5 * (edges[i] + edges[i + 1]))
            means.append(float(selected.mean()))
    return np.asarray(centers), np.asarray(means)


def spatial_errors(path: Path, length: float, sigma: float) -> tuple[float, float]:
    field = load_grid(path)
    n = field.shape[0]
    field = field - field.mean()
    measured_power = np.abs(np.fft.fft2(field)) ** 2
    measured_power /= measured_power.sum()
    wave = 2.0 * math.pi * np.fft.fftfreq(n, d=length / n)
    kx, ky = np.meshgrid(wave, wave)
    radius_k = np.sqrt(kx * kx + ky * ky)
    target_power = np.exp(-sigma * sigma * radius_k * radius_k / 4.0)
    target_power[0, 0] = 0.0
    target_power /= target_power.sum()
    _, measured_psd = radial_mean(radius_k, measured_power)
    _, target_psd = radial_mean(radius_k, target_power)
    target_psd /= target_psd[0]
    measured_psd /= measured_psd[0]
    mask = target_psd > 0.1
    psd_error = float(np.max(np.abs(measured_psd[mask] / target_psd[mask] - 1.0)))

    measured_acf = np.fft.ifft2(measured_power).real
    target_acf = np.fft.ifft2(target_power).real
    measured_acf /= measured_acf[0, 0]
    target_acf /= target_acf[0, 0]
    offset = np.minimum(np.arange(n), n - np.arange(n)) * length / n
    x, y = np.meshgrid(offset, offset)
    radius_x = np.sqrt(x * x + y * y)
    _, measured_radial = radial_mean(radius_x, measured_acf)
    _, target_radial = radial_mean(radius_x, target_acf)
    mask = target_radial > 0.1
    acf_error = float(np.max(np.abs(measured_radial[mask] / target_radial[mask] - 1.0)))
    return psd_error, acf_error


def temporal_error(path: Path, dt: float, tau: float) -> float:
    if not path.exists():
        return math.nan
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.size < 50:
        return math.nan
    curves = []
    for name in ("xface0", "yface0", "xface_mid", "yface_mid"):
        values = np.asarray(data[name], float)
        values -= values.mean()
        variance = float(np.dot(values, values))
        curves.append([
            float(np.dot(values[:-lag], values[lag:]) / variance)
            for lag in range(1, min(40, values.size // 4))
        ])
    measured = np.mean(curves, axis=0)
    target = np.exp(-np.arange(1, measured.size + 1) * dt / tau)
    mask = target > 0.1
    return float(np.max(np.abs(measured[mask] / target[mask] - 1.0)))


def mass_metrics(path: Path) -> tuple[int, float, float, float]:
    rows = []
    if path.exists():
        for line in path.read_text(errors="replace").splitlines():
            fields = line.split()
            if len(fields) != 9:
                continue
            try:
                rows.append([float(value) for value in fields])
            except ValueError:
                pass
    if not rows:
        return 0, math.nan, math.nan, math.nan
    volume0 = rows[0][6]
    drift = max(abs(row[6] / volume0 - 1.0) for row in rows)
    return len(rows), drift, rows[-1][2], rows[-1][8]


def analyze_case(case: Path) -> dict[str, object]:
    meta = assignments(case / "run_meta.txt")
    done = assignments(case / "SMOKE_DONE")
    stderr = (case / "run.stderr").read_text(errors="replace") if (case / "run.stderr").exists() else ""
    summary = SUMMARY_RE.search(stderr)
    steps = int(meta.get("steps", "0"))
    mode = int(meta.get("mode", "-1"))
    rows, drift, hmin, roughness = mass_metrics(case / "log_restart")
    result: dict[str, object] = {
        "case": case.name,
        "level": int(meta.get("level", "0")),
        "mode": mode,
        "seed": int(meta.get("seed", "0")),
        "steps": steps,
        "rc": int(done.get("rc", "-1")),
        "log_rows": rows,
        "mass_max_relative_drift": drift,
        "final_hmin": hmin,
        "final_r_rms": roughness,
        "solver_calls": int(summary.group(1)) if summary else -1,
        "solver_failures": int(summary.group(2)) if summary else -1,
        "max_picard": int(summary.group(3)) if summary else -1,
        "max_mg_cycles": int(summary.group(4)) if summary else -1,
        "max_picard_update": float(summary.group(5)) if summary else math.nan,
        "max_mg_residual": float(summary.group(6)) if summary else math.nan,
        "time_acf_max_relative_error": math.nan,
        "noise_psd_max_relative_error": math.nan,
        "space_acf_max_relative_error": math.nan,
    }
    if mode == 2:
        result["time_acf_max_relative_error"] = temporal_error(
            case / "noise_probe.csv", float(meta["dt"]), float(meta["tau"])
        )
        snapshots = sorted((case / "noise").glob("noise_face_x_*.bin"))
        if snapshots:
            psd_error, acf_error = spatial_errors(
                snapshots[0], 166.666666667, float(meta["sigma"])
            )
            result["noise_psd_max_relative_error"] = psd_error
            result["space_acf_max_relative_error"] = acf_error
    finite = lambda value: isinstance(value, (float, int)) and math.isfinite(value)
    result["status"] = "PASS" if (
        result["rc"] == 0 and result["solver_calls"] == steps
        and result["solver_failures"] == 0 and finite(drift) and drift <= 1e-10
        and finite(hmin) and hmin > 0
    ) else "FAIL"
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.root / "analysis"
    output.mkdir(parents=True, exist_ok=True)
    cases = sorted(path for path in (args.root / "smoke").iterdir() if path.is_dir())
    rows = [analyze_case(case) for case in cases]
    if not rows:
        raise SystemExit("no smoke cases")
    with (output / "strict_smoke_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (output / "strict_smoke_summary.md").open("w", encoding="utf-8") as handle:
        handle.write("# 2-D OU-SE strict smoke summary\n\n")
        handle.write("|case|status|calls|failures|max Picard|max MG|mass drift|hmin|r_rms|time ACF err|PSD err|space ACF err|\n")
        handle.write("|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
        for row in rows:
            handle.write(
                f"|{row['case']}|{row['status']}|{row['solver_calls']}|{row['solver_failures']}|"
                f"{row['max_picard']}|{row['max_mg_cycles']}|{row['mass_max_relative_drift']:.3g}|"
                f"{row['final_hmin']:.6g}|{row['final_r_rms']:.6g}|"
                f"{row['time_acf_max_relative_error']:.3g}|{row['noise_psd_max_relative_error']:.3g}|"
                f"{row['space_acf_max_relative_error']:.3g}|\n"
            )
    print(output / "strict_smoke_summary.md")
    return 0 if all(row["status"] == "PASS" for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
