"""
Mie scattering analysis using only the local Mie irradiance raw data files.

Lens A is used only as the formatting and workflow reference for the
final_verify.log output and the comparison figure layout.
"""

from __future__ import annotations

import hashlib
import pathlib
from dataclasses import dataclass
from datetime import date

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


N_PIXELS = 1024
DETECTOR_SIZE_MM = 140.0
WING_RADIUS_LIMIT_MM = 2.0
EE_THRESHOLDS = (0.50, 0.80, 0.90, 0.95, 0.99)
LOG_EXTRA_THRESHOLDS = (0.70, 0.75)
PLOT_HIGHLIGHT_THRESHOLDS = (0.50, 0.70, 0.80, 0.90, 0.95, 0.99)

PROJECT_ROOT = pathlib.Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_ROOT / "output"
FINAL_VERIFY_PATH = PROJECT_ROOT / "final_verify.log"

DATASETS = {
    "Without Mie Model": PROJECT_ROOT / "irradiance data for without mie model.txt",
    "With Mie Model": PROJECT_ROOT / "Irradiance data for wit mie model.txt",
}


@dataclass(frozen=True)
class PreparedDataset:
    label: str
    raw_path: pathlib.Path
    grid: np.ndarray
    radius_sorted: np.ndarray
    ee_curve: np.ndarray
    profile: np.ndarray
    wing_energy_fraction: float
    threshold_radii_mm: dict[float, float]


def load_zemax_file(filepath: pathlib.Path, label: str) -> np.ndarray:
    """Read a Zemax Detector Viewer Listing text file into a 2-D grid."""
    if not filepath.exists():
        raise FileNotFoundError(f"Input file not found: {filepath}")

    for encoding in ("utf-16", "utf-8-sig", "utf-8"):
        try:
            text = filepath.read_text(encoding=encoding, errors="strict")
            break
        except (UnicodeDecodeError, UnicodeError):
            continue
    else:
        text = filepath.read_text(encoding="utf-8", errors="replace")

    tokens = text.split()
    start_idx = -1

    for index in range(len(tokens) - 5):
        if tokens[index] != "1":
            continue
        try:
            if tokens[index + 1] != "2":
                float(tokens[index + 1])
                start_idx = index
                break
        except ValueError:
            continue

    if start_idx == -1:
        try:
            start_idx = tokens.index(str(N_PIXELS)) + 1
        except ValueError as exc:
            raise ValueError(f"Could not find detector data in {label}.") from exc

    all_values: list[float] = []
    token_index = start_idx
    for row_number in range(1, N_PIXELS + 1):
        if token_index >= len(tokens):
            break

        data_tokens = tokens[token_index + 1 : token_index + 1 + N_PIXELS]
        try:
            row_values = [float(token) for token in data_tokens]
            all_values.extend(row_values)
            token_index += 1 + N_PIXELS
        except (ValueError, IndexError):
            found_next_row = False
            for scan_index in range(token_index + 1, len(tokens)):
                if tokens[scan_index] == str(row_number + 1):
                    token_index = scan_index
                    found_next_row = True
                    break
            if not found_next_row:
                break

    expected_total = N_PIXELS * N_PIXELS
    if len(all_values) != expected_total:
        raise ValueError(
            f"Parsing failed for '{label}'. Expected {expected_total} values, "
            f"found {len(all_values)}."
        )

    return np.array(all_values, dtype=np.float64).reshape(N_PIXELS, N_PIXELS)


def build_coordinates() -> tuple[np.ndarray, float]:
    """Return radius map and pixel area in mm^2."""
    half_width = DETECTOR_SIZE_MM / 2.0
    x_axis = np.linspace(-half_width, half_width, N_PIXELS)
    y_axis = np.linspace(-half_width, half_width, N_PIXELS)
    x_grid, y_grid = np.meshgrid(x_axis, y_axis)
    radius_map = np.sqrt(x_grid**2 + y_grid**2)

    pixel_pitch = DETECTOR_SIZE_MM / N_PIXELS
    pixel_area = pixel_pitch * pixel_pitch
    return radius_map, pixel_area


def calculate_ee(
    irradiance_grid: np.ndarray,
    radius_map: np.ndarray,
    pixel_area: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute normalized encircled energy versus radius."""
    power_grid = irradiance_grid * pixel_area
    radii_flat = radius_map.ravel()
    power_flat = power_grid.ravel()

    sort_index = np.argsort(radii_flat)
    radius_sorted = radii_flat[sort_index]
    power_sorted = power_flat[sort_index]

    cumulative_power = np.cumsum(power_sorted)
    total_power = cumulative_power[-1]
    if total_power == 0:
        return radius_sorted, np.zeros_like(radius_sorted)
    return radius_sorted, cumulative_power / total_power


def ee_at_threshold(radius_sorted: np.ndarray, ee_curve: np.ndarray, threshold: float) -> float:
    """Interpolate the radius at the requested EE threshold."""
    index = np.searchsorted(ee_curve, threshold)
    if index == 0:
        return float(radius_sorted[0])
    if index >= len(radius_sorted):
        return float(radius_sorted[-1])

    r0, r1 = radius_sorted[index - 1], radius_sorted[index]
    e0, e1 = ee_curve[index - 1], ee_curve[index]
    if e1 == e0:
        return float(r0)
    return float(r0 + (threshold - e0) / (e1 - e0) * (r1 - r0))


def smooth_display_curve(
    radius_sorted: np.ndarray,
    ee_curve: np.ndarray,
    n_points: int = 6000,
) -> tuple[np.ndarray, np.ndarray]:
    """Build the same display-only smoothing used by the Lens A style EE plot."""
    keep_mask = np.r_[radius_sorted[1:] > radius_sorted[:-1], True]
    radius_unique = radius_sorted[keep_mask]
    ee_unique = ee_curve[keep_mask]

    if radius_unique[0] > 0.0:
        radius_unique = np.r_[0.0, radius_unique]
        ee_unique = np.r_[0.0, ee_unique]

    radius_smooth = np.linspace(radius_unique[0], radius_unique[-1], n_points)
    ee_smooth = np.interp(radius_smooth, radius_unique, ee_unique)
    return radius_smooth, ee_smooth


def exact_display_curve(
    radius_sorted: np.ndarray,
    ee_curve: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the exact raw-data EE curve collapsed to unique radii."""
    keep_mask = np.r_[radius_sorted[1:] > radius_sorted[:-1], True]
    radius_unique = radius_sorted[keep_mask]
    ee_unique = ee_curve[keep_mask]

    if radius_unique[0] > 0.0:
        radius_unique = np.r_[0.0, radius_unique]
        ee_unique = np.r_[0.0, ee_unique]

    return radius_unique, ee_unique


def prepare_datasets() -> list[PreparedDataset]:
    """Load the two local Mie datasets and prepare EE and profile data."""
    radius_map, pixel_area = build_coordinates()
    prepared: list[PreparedDataset] = []

    for label, raw_path in DATASETS.items():
        grid = load_zemax_file(raw_path, label)
        radius_sorted, ee_curve = calculate_ee(grid, radius_map, pixel_area)
        wing_index = np.searchsorted(radius_sorted, WING_RADIUS_LIMIT_MM)
        if wing_index >= len(ee_curve):
            wing_energy_fraction = 0.0
        else:
            wing_energy_fraction = float(1.0 - ee_curve[wing_index])

        threshold_radii_mm = {
            threshold: ee_at_threshold(radius_sorted, ee_curve, threshold)
            for threshold in EE_THRESHOLDS
        }

        prepared.append(
            PreparedDataset(
                label=label,
                raw_path=raw_path,
                grid=grid,
                radius_sorted=radius_sorted,
                ee_curve=ee_curve,
                profile=grid[grid.shape[0] // 2, :],
                wing_energy_fraction=wing_energy_fraction,
                threshold_radii_mm=threshold_radii_mm,
            )
        )

    return prepared


def build_ee_summary_lines(datasets: list[PreparedDataset]) -> list[str]:
    """Build the annotation block shown on the EE comparison figure."""
    summary_lines = ["Exact EE Radii (mm)"]
    for dataset in datasets:
        summary_parts = [
            f"EE{int(threshold * 100):02d}={ee_at_threshold(dataset.radius_sorted, dataset.ee_curve, threshold):0.3f}"
            for threshold in PLOT_HIGHLIGHT_THRESHOLDS
        ]
        summary_lines.append(f"{dataset.label:<20} " + "  ".join(summary_parts))
    return summary_lines


def plot_ee_comparison(datasets: list[PreparedDataset], out_path: pathlib.Path) -> pathlib.Path:
    """Generate a smooth display EE and wing-energy comparison figure."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig, (axis_linear, axis_log) = plt.subplots(1, 2, figsize=(16, 7))
    colors = ["#1f77b4", "#ff7f0e"]
    line_styles = ["-", "--"]
    summary_lines = build_ee_summary_lines(datasets)
    max_focus_radius = 0.0

    for dataset, color, line_style in zip(datasets, colors, line_styles):
        max_focus_radius = max(max_focus_radius, dataset.threshold_radii_mm[0.99])
        radius_smooth, ee_smooth = smooth_display_curve(dataset.radius_sorted, dataset.ee_curve)
        axis_linear.plot(
            radius_smooth,
            ee_smooth,
            linestyle=line_style,
            color=color,
            linewidth=1.8,
            alpha=0.95,
            label=dataset.label,
        )

        wing_curve = np.clip(1.0 - ee_smooth, 1e-7, 1.0)
        axis_log.plot(
            radius_smooth,
            wing_curve,
            linestyle=line_style,
            color=color,
            linewidth=1.6,
            alpha=0.95,
            label=dataset.label,
        )

    axis_linear.set_xlabel("Radius (mm)")
    axis_linear.set_ylabel("Encircled Energy")
    axis_linear.set_title("EE Comparison (Linear)", fontweight="bold")
    axis_linear.set_xlim(0, 2.5)
    axis_linear.set_xticks(np.arange(0.0, 2.51, 0.5))
    axis_linear.set_ylim(0, 1.05)
    axis_linear.legend(loc="lower right", fontsize=9)
    axis_linear.grid(True, linestyle="--", alpha=0.5)

    axis_log.set_xlabel("Radius (mm)")
    axis_log.set_ylabel("1 - Encircled Energy (Log)")
    axis_log.set_title("Wing Energy Comparison (Log scale)", fontweight="bold")
    axis_log.set_yscale("log")
    axis_log.set_xlim(0, DETECTOR_SIZE_MM / 2.0)
    axis_log.set_ylim(1e-6, 1.1)
    axis_log.legend(loc="upper right", fontsize=9)
    axis_log.grid(True, which="both", linestyle="--", alpha=0.5)

    fig.suptitle("Mie Scattering Encircled Energy Analysis", fontsize=16, fontweight="bold")
    fig.text(
        0.5,
        0.02,
        "\n".join(summary_lines),
        ha="center",
        va="bottom",
        family="monospace",
        fontsize=8,
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "edgecolor": "0.75", "alpha": 0.95},
    )
    fig.tight_layout(rect=[0, 0.12, 1, 0.95])
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_spatial_profiles(datasets: list[PreparedDataset], out_path: pathlib.Path) -> pathlib.Path:
    """Generate the spatial cross-section comparison figure."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig, axis = plt.subplots(figsize=(12.8, 8.0))
    fig.patch.set_facecolor("white")
    axis.set_facecolor("white")

    position_mm = np.linspace(-(DETECTOR_SIZE_MM / 2.0), DETECTOR_SIZE_MM / 2.0, N_PIXELS)
    colors = ["#0072B2", "#D55E00"]

    for dataset, color in zip(datasets, colors):
        axis.semilogy(
            position_mm,
            dataset.profile + 1e-15,
            color=color,
            linestyle="-",
            linewidth=2.0,
            alpha=0.8,
            label=f"{dataset.label} Cross-section",
            zorder=3,
        )

    axis.set_xlim(-(DETECTOR_SIZE_MM / 2.0 + 4.0), DETECTOR_SIZE_MM / 2.0 + 4.0)
    axis.set_ylim(1e-12, None)
    axis.set_xlabel("Detector X-Position (mm)", fontsize=16, labelpad=8)
    axis.set_ylabel("Irradiance (W/cm^2) [Logarithmic Scale]", fontsize=16, labelpad=8)
    axis.set_title(
        "Spatial Profile Comparison: Detector Irradiance Cross-section",
        fontsize=20,
        fontweight="bold",
        pad=10,
    )
    axis.legend(loc="upper right", fontsize=12, framealpha=0.92)
    axis.tick_params(axis="both", which="both", labelsize=13)
    axis.grid(which="both", linestyle=":", linewidth=1.0, alpha=0.6, zorder=0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    return out_path


def sha256_file(filepath: pathlib.Path) -> str:
    """Return the SHA-256 hash of a file."""
    digest = hashlib.sha256()
    with filepath.open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest().upper()


def png_dimensions(filepath: pathlib.Path) -> tuple[int, int]:
    """Read PNG dimensions from the IHDR header."""
    with filepath.open("rb") as handle:
        signature = handle.read(8)
        if signature != b"\x89PNG\r\n\x1a\n":
            raise ValueError(f"Not a PNG file: {filepath}")
        _length = int.from_bytes(handle.read(4), "big")
        chunk_type = handle.read(4)
        if chunk_type != b"IHDR":
            raise ValueError(f"PNG header missing IHDR chunk: {filepath}")
        width = int.from_bytes(handle.read(4), "big")
        height = int.from_bytes(handle.read(4), "big")
    return width, height


def write_final_verify_log(
    datasets: list[PreparedDataset],
    spatial_plot: pathlib.Path,
    ee_plot: pathlib.Path,
) -> pathlib.Path:
    """Write the Lens A style final_verify log using only local Mie data."""
    ee_hash = sha256_file(ee_plot)
    spatial_width, spatial_height = png_dimensions(spatial_plot)
    ee_width, ee_height = png_dimensions(ee_plot)

    lines = [
        "Mie Scattering Final Verification",
        f"Date: {date.today().isoformat()}",
        "",
        "Project root:",
        str(PROJECT_ROOT),
        "",
        "Command run:",
        "python mie_scattering_analysis.py",
        "",
        "Prepared detector datasets:",
    ]

    for dataset in datasets:
        lines.append(f"  {dataset.label}")
        lines.append(f"    File: {dataset.raw_path.name}")
        lines.append(f"    Peak irradiance: {dataset.grid.max():.4E}")
        lines.append(
            f"    Wing energy outside {WING_RADIUS_LIMIT_MM:.0f} mm: "
            f"{dataset.wing_energy_fraction * 100:.4f}%"
        )
        for threshold in (0.50, 0.70, 0.75, 0.80, 0.90, 0.95, 0.99):
            if threshold in dataset.threshold_radii_mm:
                threshold_radius = dataset.threshold_radii_mm[threshold]
            else:
                threshold_radius = ee_at_threshold(dataset.radius_sorted, dataset.ee_curve, threshold)
            lines.append(
                f"    EE{int(threshold * 100):02d} radius: "
                f"{threshold_radius:.4f} mm"
            )
        lines.append("")

    lines.extend(
        [
            "Generated output files:",
            f"  {spatial_plot.relative_to(PROJECT_ROOT)}",
            f"  {ee_plot.relative_to(PROJECT_ROOT)}",
            "",
            "Verification notes:",
            f"  {ee_plot.name} hash:",
            f"    {ee_hash}",
            f"  {spatial_plot.name} dimensions:",
            f"    {spatial_width} x {spatial_height}",
            f"  {ee_plot.name} dimensions:",
            f"    {ee_width} x {ee_height}",
            "",
            "Result:",
            "  The EE50, EE80, EE90, EE95, and EE99 values were computed from the",
            "  two local Mie irradiance raw data files in this folder only.",
            "  Lens A was used only as the final_verify.log formatting reference.",
            "  No Lens A raw detector data was used for this Mie scattering output.",
        ]
    )

    FINAL_VERIFY_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return FINAL_VERIFY_PATH


def main() -> None:
    print("=== Mie Scattering Analysis ===")
    datasets = prepare_datasets()

    for dataset in datasets:
        print(f"\nResults for {dataset.label}:")
        print(f"  Max Irradiance: {dataset.grid.max():.4E} W/cm^2")
        print(
            f"  Wing Energy (> {WING_RADIUS_LIMIT_MM:.0f} mm): "
            f"{dataset.wing_energy_fraction * 100:.4f}%"
        )
        for threshold in EE_THRESHOLDS:
            print(
                f"  EE{int(threshold * 100):02d} radius: "
                f"{dataset.threshold_radii_mm[threshold]:.4f} mm"
            )

    ee_plot = plot_ee_comparison(datasets, OUTPUT_DIR / "encircled_energy_comparison.png")
    spatial_plot = plot_spatial_profiles(datasets, OUTPUT_DIR / "spatial_profile_comparison.png")
    final_verify = write_final_verify_log(datasets, spatial_plot, ee_plot)

    print("\nGenerated output files:")
    print(f"  {spatial_plot}")
    print(f"  {ee_plot}")
    print(f"  {final_verify}")
    print("\nProcessing complete.")


if __name__ == "__main__":
    main()
