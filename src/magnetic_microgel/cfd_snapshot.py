"""Plot an alpha field from an ASCII legacy VTK export."""

from __future__ import annotations

import argparse
from pathlib import Path


def read_point_scalar(
    path: Path, field: str = "alpha.dispersed"
) -> tuple[list[float], list[float], list[float]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    points_line = next(
        index for index, line in enumerate(lines) if line.startswith("POINTS ")
    )
    point_count = int(lines[points_line].split()[1])
    coordinates: list[float] = []
    index = points_line + 1
    while len(coordinates) < 3 * point_count:
        coordinates.extend(float(value) for value in lines[index].split())
        index += 1
    field_lines = [
        index
        for index, line in enumerate(lines)
        if line.startswith(f"{field} 1 {point_count} ")
    ]
    if not field_lines:
        raise ValueError(f"point field {field!r} not found in {path}")
    values: list[float] = []
    index = field_lines[-1] + 1
    while len(values) < point_count:
        values.extend(float(value) for value in lines[index].split())
        index += 1
    x = coordinates[0::3]
    y = coordinates[1::3]
    return x, y, values[:point_count]


def plot_snapshot(source: Path, output: Path, title: str) -> None:
    import matplotlib.pyplot as plt

    x, y, alpha = read_point_scalar(source)
    fig, ax = plt.subplots(figsize=(10, 4))
    plot = ax.scatter(
        [value * 1.0e6 for value in x],
        [value * 1.0e6 for value in y],
        c=alpha,
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
        s=8,
        marker="s",
        linewidths=0,
    )
    fig.colorbar(plot, ax=ax, label="Dispersed-phase volume fraction")
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title(title)
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--title", default="OpenFOAM dispersed-phase interface")
    args = parser.parse_args()
    plot_snapshot(args.source, args.output, args.title)


if __name__ == "__main__":
    main()
