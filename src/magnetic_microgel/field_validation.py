"""Independent magnetic-charge boundary integral for field validation."""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

from .spatial_magnetics import AxialCylinderMagnet, axial_flux_density_t


@dataclass(frozen=True)
class DiskQuadrature:
    radial_nodes_m: tuple[float, ...]
    radial_weights_m: tuple[float, ...]
    cos_phi: tuple[float, ...]
    sin_phi: tuple[float, ...]
    phi_weight: float


@dataclass(frozen=True)
class NumericalField:
    radial_t: float
    axial_t: float

    @property
    def magnitude_t(self) -> float:
        return math.hypot(self.radial_t, self.axial_t)


def _gauss_legendre(order: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
    if order < 2:
        raise ValueError("Gauss-Legendre order must be at least two")
    nodes = [0.0] * order
    weights = [0.0] * order
    midpoint = (order + 1) // 2
    for index in range(midpoint):
        root = math.cos(math.pi * (index + 0.75) / (order + 0.5))
        for _ in range(50):
            p0 = 1.0
            p1 = root
            for degree in range(2, order + 1):
                p0, p1 = p1, (
                    (2.0 * degree - 1.0) * root * p1 - (degree - 1.0) * p0
                ) / degree
            derivative = order * (root * p1 - p0) / (root * root - 1.0)
            update = p1 / derivative
            root -= update
            if abs(update) < 1.0e-15:
                break
        weight = 2.0 / ((1.0 - root * root) * derivative * derivative)
        nodes[index] = -root
        nodes[-index - 1] = root
        weights[index] = weight
        weights[-index - 1] = weight
    return tuple(nodes), tuple(weights)


def make_disk_quadrature(
    radius_m: float, radial_order: int = 24, azimuthal_order: int = 48
) -> DiskQuadrature:
    if not math.isfinite(radius_m) or radius_m <= 0.0:
        raise ValueError("radius_m must be finite and positive")
    if azimuthal_order < 4:
        raise ValueError("azimuthal_order must be at least four")
    nodes, weights = _gauss_legendre(radial_order)
    radial_nodes = tuple(0.5 * radius_m * (node + 1.0) for node in nodes)
    radial_weights = tuple(0.5 * radius_m * weight for weight in weights)
    phi_weight = 2.0 * math.pi / azimuthal_order
    angles = tuple(phi_weight * index for index in range(azimuthal_order))
    return DiskQuadrature(
        radial_nodes_m=radial_nodes,
        radial_weights_m=radial_weights,
        cos_phi=tuple(math.cos(angle) for angle in angles),
        sin_phi=tuple(math.sin(angle) for angle in angles),
        phi_weight=phi_weight,
    )


def boundary_integral_field_t(
    magnet: AxialCylinderMagnet,
    radial_offset_m: float,
    wall_distance_m: float,
    quadrature: DiskQuadrature,
) -> NumericalField:
    """Integrate the two equivalent magnetic-charge disks outside the magnet."""
    if not math.isfinite(radial_offset_m):
        raise ValueError("radial_offset_m must be finite")
    if not math.isfinite(wall_distance_m) or wall_distance_m < 0.0:
        raise ValueError("wall_distance_m must be finite and non-negative")
    observation_z = magnet.face_gap_m + wall_distance_m
    radial_sum = 0.0
    axial_sum = 0.0
    for source_z, sign in ((0.0, 1.0), (-magnet.length_m, -1.0)):
        delta_z = observation_z - source_z
        for source_radius, radial_weight in zip(
            quadrature.radial_nodes_m,
            quadrature.radial_weights_m,
            strict=True,
        ):
            area_weight = source_radius * radial_weight * quadrature.phi_weight
            for cosine, sine in zip(
                quadrature.cos_phi, quadrature.sin_phi, strict=True
            ):
                delta_x = radial_offset_m - source_radius * cosine
                delta_y = -source_radius * sine
                distance_squared = delta_x**2 + delta_y**2 + delta_z**2
                inverse_cube = distance_squared**-1.5
                radial_sum += sign * delta_x * inverse_cube * area_weight
                axial_sum += sign * delta_z * inverse_cube * area_weight
    coefficient = magnet.remanence_t / (4.0 * math.pi)
    return NumericalField(coefficient * radial_sum, coefficient * axial_sum)


def _write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _relative_error(reference: float, candidate: float) -> float:
    return abs(candidate - reference) / abs(reference)


def generate_field_validation(
    output_dir: Path,
    *,
    radial_points: int = 61,
    wall_points: int = 41,
    radial_order: int = 24,
    azimuthal_order: int = 48,
) -> dict[str, object]:
    if radial_points < 3 or wall_points < 3:
        raise ValueError("map dimensions must each be at least three")
    output_dir.mkdir(parents=True, exist_ok=True)
    magnet = AxialCylinderMagnet(2.0e-3, 2.0e-3, 1.2, 2.0e-3)
    map_rule = make_disk_quadrature(
        magnet.radius_m, radial_order, azimuthal_order
    )
    validation_rule = make_disk_quadrature(magnet.radius_m, 48, 96)

    validation_rows: list[dict[str, object]] = []
    for index in range(21):
        wall_distance_m = 50.0e-6 + index * 47.5e-6
        analytic = axial_flux_density_t(magnet, wall_distance_m)
        numerical = boundary_integral_field_t(
            magnet, 0.0, wall_distance_m, validation_rule
        )
        validation_rows.append(
            {
                "wall_distance_um": 1.0e6 * wall_distance_m,
                "analytic_flux_density_t": analytic,
                "numerical_flux_density_t": numerical.axial_t,
                "numerical_radial_flux_density_t": numerical.radial_t,
                "relative_error": _relative_error(analytic, numerical.axial_t),
            }
        )
    _write_rows(output_dir / "field_axis_validation.csv", validation_rows)

    radial_min = -3.0e-3
    radial_max = 3.0e-3
    wall_min = 0.0
    wall_max = 2.0e-3
    map_rows: list[dict[str, object]] = []
    magnitude_grid: list[list[float]] = []
    for wall_index in range(wall_points):
        wall_distance = wall_min + wall_index * (wall_max - wall_min) / (
            wall_points - 1
        )
        grid_row = []
        for radial_index in range(radial_points):
            radial_offset = radial_min + radial_index * (radial_max - radial_min) / (
                radial_points - 1
            )
            field = boundary_integral_field_t(
                magnet, radial_offset, wall_distance, map_rule
            )
            grid_row.append(field.magnitude_t)
            map_rows.append(
                {
                    "radial_offset_mm": 1.0e3 * radial_offset,
                    "wall_distance_mm": 1.0e3 * wall_distance,
                    "radial_flux_density_t": field.radial_t,
                    "axial_flux_density_t": field.axial_t,
                    "magnitude_t": field.magnitude_t,
                }
            )
        magnitude_grid.append(grid_row)
    _write_rows(output_dir / "field_map.csv", map_rows)

    center_initial = boundary_integral_field_t(magnet, 0.0, 1.0e-3, validation_rule)
    edge_initial = boundary_integral_field_t(magnet, 50.0e-6, 1.0e-3, validation_rule)
    offset_capture = boundary_integral_field_t(magnet, 1.2e-3, 50.0e-6, validation_rule)
    center_capture = boundary_integral_field_t(magnet, 0.0, 50.0e-6, validation_rule)

    convergence_points = ((0.7e-3, 0.2e-3), (1.2e-3, 0.8e-3), (2.0e-3, 1.5e-3))
    fine_rule = make_disk_quadrature(magnet.radius_m, 48, 96)
    medium_rule = make_disk_quadrature(magnet.radius_m, 32, 64)
    convergence_errors = []
    for radial_offset, wall_distance in convergence_points:
        fine = boundary_integral_field_t(
            magnet, radial_offset, wall_distance, fine_rule
        ).magnitude_t
        medium = boundary_integral_field_t(
            magnet, radial_offset, wall_distance, medium_rule
        ).magnitude_t
        convergence_errors.append(_relative_error(fine, medium))

    _write_figure(validation_rows, magnitude_grid, output_dir)
    summary: dict[str, object] = {
        "method": "magnetic surface-charge boundary integral",
        "map_points": len(map_rows),
        "map_quadrature": {
            "radial_order": radial_order,
            "azimuthal_order": azimuthal_order,
        },
        "axis_validation_max_relative_error": max(
            float(row["relative_error"]) for row in validation_rows
        ),
        "axis_validation_max_abs_radial_t": max(
            abs(float(row["numerical_radial_flux_density_t"]))
            for row in validation_rows
        ),
        "medium_fine_off_axis_max_relative_difference": max(convergence_errors),
        "channel_half_width_field_difference_percent_at_initial": 100.0
        * _relative_error(center_initial.magnitude_t, edge_initial.magnitude_t),
        "field_at_1p2_mm_offset_relative_to_center_capture": (
            offset_capture.magnitude_t / center_capture.magnitude_t
        ),
    }
    (output_dir / "field_validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def _write_figure(
    validation_rows: list[dict[str, object]],
    magnitude_grid: list[list[float]],
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    image = axes[0].imshow(
        magnitude_grid,
        origin="lower",
        aspect="auto",
        extent=(-3.0, 3.0, 0.0, 2.0),
        cmap="viridis",
    )
    axes[0].set_xlabel("Radial offset from magnet axis (mm)")
    axes[0].set_ylabel("Distance from capture wall (mm)")
    axes[0].set_title("Boundary-integral field magnitude")
    fig.colorbar(image, ax=axes[0], label="|B| (T)")

    axes[1].semilogy(
        [float(row["wall_distance_um"]) for row in validation_rows],
        [max(float(row["relative_error"]), 1.0e-16) for row in validation_rows],
        "o-",
    )
    axes[1].set_xlabel("Distance from capture wall (µm)")
    axes[1].set_ylabel("Relative error")
    axes[1].set_title("Independent integral vs axial formula")
    axes[1].grid(alpha=0.25, which="both")
    fig.tight_layout()
    fig.savefig(output_dir / "field_validation.png", dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    print(json.dumps(generate_field_validation(args.output), indent=2))


if __name__ == "__main__":
    main()
