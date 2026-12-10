#!/usr/bin/env python3
"""Sample pressure at user-defined points, lines, and circular areas."""

import argparse
import csv
import math
import re
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon

from field_reader import read_frame


FIELD_FILE = re.compile(r"^([A-Za-z][A-Za-z0-9_-]*)\.(\d+)$")
OUTPUT_SUBDIR = "analysis"
CMAP = "viridis"
MATERIALS = ("fluid", "solid", "unknown")


def resolve_output_dir(run_path):
    """Find the simulation output directory directly inside a run folder."""
    path = Path(run_path).expanduser().resolve()
    if not path.is_dir():
        raise FileNotFoundError(f"Run directory does not exist: {path}")
    candidates = sorted(child for child in path.glob("*.odr") if child.is_dir())
    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) > 1:
        names = ", ".join(candidate.name for candidate in candidates)
        raise ValueError(
            f"Multiple .odr directories found directly in {path}: {names}."
        )
    raise FileNotFoundError(f"No .odr directory found directly in {path}")


def discover_fields(odr_dir):
    grouped = {}
    for path in odr_dir.iterdir():
        match = FIELD_FILE.match(path.name)
        if match and path.is_file() and match.group(1) != "trace":
            grouped.setdefault(match.group(1), []).append(int(match.group(2)))
    return {field: sorted(set(frames)) for field, frames in grouped.items()}


def read_configured_objects(odr_dir):
    run_dir = odr_dir.parent
    preferred_config = run_dir / f"{odr_dir.stem}.cfg"
    if preferred_config.is_file():
        config_path = preferred_config
    else:
        candidates = sorted(run_dir.glob("*.cfg"))
        if not candidates:
            warnings.warn(
                f"No simulation config found in {run_dir}; "
                "object outlines will be omitted."
            )
            return []
        if len(candidates) > 1:
            names = ", ".join(candidate.name for candidate in candidates)
            raise ValueError(
                f"Multiple config files found in {run_dir}: {names}."
            )
        config_path = candidates[0]

    object_sections = []
    current_object = None
    for line_number, raw_line in enumerate(
            config_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw_line.split("#", maxsplit=1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            if current_object is not None:
                object_sections.append(current_object)
            current_object = (
                {} if line[1:-1].strip() == "object" else None
            )
            continue
        if current_object is None:
            continue
        if "=" not in line:
            raise ValueError(
                f"Invalid object setting in {config_path}:{line_number}: "
                f"{line!r}"
            )
        key, value = line.split("=", maxsplit=1)
        current_object[key.strip()] = value.strip()
    if current_object is not None:
        object_sections.append(current_object)

    supported_shapes = {
        "circle", "square", "rectangle", "triangle", "right_triangle",
        "spinner",
    }
    objects = []
    for index, values in enumerate(object_sections, start=1):
        shape = values.get("shape")
        if shape not in supported_shapes:
            raise ValueError(
                f"Object {index} in {config_path} has unsupported shape "
                f"{shape!r}."
            )

        def number(key, default):
            raw_value = values.get(key, str(default))
            try:
                parsed = float(raw_value)
            except ValueError as error:
                raise ValueError(
                    f"Object {index} in {config_path} has invalid "
                    f"{key} value {raw_value!r}."
                ) from error
            if not math.isfinite(parsed):
                raise ValueError(
                    f"Object {index} in {config_path} has non-finite "
                    f"{key} value {raw_value!r}."
                )
            return parsed

        rigid_value = values.get("rigid", "false")
        if rigid_value not in ("true", "false", "1", "0"):
            raise ValueError(
                f"Object {index} in {config_path} has invalid rigid value "
                f"{rigid_value!r}."
            )
        objects.append({
            "shape": shape,
            "rigid": rigid_value in ("true", "1"),
            "center_x": number("center_x", 0.0),
            "center_y": number("center_y", 0.0),
            "radius": number("radius", 0.25),
            "half_width": number("half_width", 0.5),
            "half_height": number("half_height", 0.5),
            "rotation": number("rotation", 0.0),
            "spin_scale": number("spin_scale", 0.8),
            "spin_a1": number("spin_a1", 0.5),
            "spin_a2": number("spin_a2", 0.125),
        })
    return objects


def read_header(odr_dir):
    header = odr_dir / "header"
    if not header.is_file():
        warnings.warn(f"No header file in {odr_dir}; using frame numbers as time.")
        return []

    segments = []
    for line in header.read_text(encoding="ascii", errors="replace").splitlines():
        values = line.split()
        if len(values) != 3:
            continue
        try:
            start, end = float(values[0]), float(values[1])
            count = int(values[2])
        except ValueError:
            continue
        if count > 0:
            segments.append((start, end, count))
    if not segments:
        warnings.warn(f"Could not parse simulation times from {header}.")
    return segments


def frame_time(frame, segments):
    first_frame = 0
    for start, end, count in segments:
        if first_frame <= frame <= first_frame + count:
            return start + (end - start) * (frame - first_frame) / count
        first_frame += count
    return float(frame)


def make_probe_definitions(points, lines, circles):
    probes = []
    for index, (x, y) in enumerate(points or [], start=1):
        probes.append({
            "name": f"probe_{index} (x={x:g}, y={y:g})",
            "file_key": f"probe_{index}",
            "geometry": "point",
            "x": x,
            "y": y,
        })
    for index, (y,) in enumerate(lines or [], start=1):
        probes.append({
            "name": f"line_{index} (y={y:g})",
            "file_key": f"line_{index}",
            "geometry": "line",
            "y": y,
        })
    for index, (x, y, radius) in enumerate(circles or [], start=1):
        probes.append({
            "name": f"circle_{index} (x={x:g}, y={y:g}, r={radius:g})",
            "file_key": f"circle_{index}",
            "geometry": "circle",
            "x": x,
            "y": y,
            "radius": radius,
        })
    return probes


def probe_sample_locations(pressure_grid, probe):
    x, y, _ = pressure_grid
    geometry = probe["geometry"]
    if geometry == "point":
        targets = [(probe["x"], probe["y"], 0.0)]
    elif geometry == "line":
        j = int(np.argmin(np.abs(y - probe["y"])))
        return [{
            "probe_x": float(x[i]),
            "probe_y": probe["y"],
            "sample_x": float(x[i]),
            "sample_y": float(y[j]),
            "distance": float(x[i] - x[0]),
            "i": i,
            "j": j,
        } for i in range(x.size)]
    else:
        xx, yy = np.meshgrid(x, y)
        distance = np.hypot(xx - probe["x"], yy - probe["y"])
        locations = []
        for j, i in np.argwhere(distance <= probe["radius"]):
            locations.append({
                "probe_x": probe["x"],
                "probe_y": probe["y"],
                "sample_x": float(x[i]),
                "sample_y": float(y[j]),
                "distance": float(distance[j, i]),
                "i": int(i),
                "j": int(j),
            })
        if not locations:
            raise ValueError(
                f"{probe['name']} does not include any pressure-grid points."
            )
        return locations

    locations = []
    seen = set()
    for target_x, target_y, distance in targets:
        i = int(np.argmin(np.abs(x - target_x)))
        j = int(np.argmin(np.abs(y - target_y)))
        if (i, j) in seen:
            continue
        seen.add((i, j))
        locations.append({
            "probe_x": float(target_x),
            "probe_y": float(target_y),
            "sample_x": float(x[i]),
            "sample_y": float(y[j]),
            "distance": distance,
            "i": i,
            "j": j,
        })
    if not locations:
        raise ValueError(
            f"{probe['name']} does not include any pressure-grid points."
        )
    return locations


def sample_probe(location, pressure_grid, phi_grid, include_solid_pressure):
    px, py, pressure = pressure_grid
    i, j = location["i"], location["j"]
    sample_x, sample_y = location["sample_x"], location["sample_y"]
    material = "unknown"
    if phi_grid is not None:
        fx, fy, phi = phi_grid
        if (fx[0] <= sample_x <= fx[-1]
                and fy[0] <= sample_y <= fy[-1]):
            fi = int(np.argmin(np.abs(fx - sample_x)))
            fj = int(np.argmin(np.abs(fy - sample_y)))
            material = "solid" if phi[fj, fi] <= 0 else "fluid"
        else:
            # Saved phi grids are cropped around the solid support.
            material = "fluid"
    value = float(pressure[j, i])
    if material == "solid" and not include_solid_pressure:
        value = float("nan")
    return value, material


def plot_pressure_probe_layout(pressure_grid, frame, probes, objects,
                               output_dir):
    x, y, pressure = pressure_grid
    fig, ax = plt.subplots(figsize=(9, 7))
    image = ax.pcolormesh(x, y, pressure, cmap=CMAP, shading="auto")
    fig.colorbar(image, ax=ax, label="pressure")

    colors = plt.get_cmap("tab10")
    for index, probe in enumerate(probes):
        color = colors(index % 10)
        locations = probe_sample_locations(pressure_grid, probe)
        if probe["geometry"] == "point":
            location = locations[0]
            ax.scatter(
                location["sample_x"], location["sample_y"], color=color,
                edgecolors="white", linewidths=0.8, s=48,
                label=probe["name"], zorder=3,
            )
        elif probe["geometry"] == "line":
            ax.axhline(
                locations[0]["sample_y"], color=color, linestyle="--",
                linewidth=1.5, label=probe["name"],
            )
        else:
            ax.add_patch(Circle(
                (probe["x"], probe["y"]), probe["radius"], fill=False,
                edgecolor=color, linewidth=1.5, label=probe["name"],
            ))
            ax.scatter(
                probe["x"], probe["y"], color=color, marker="+", s=36,
                zorder=3,
            )

    for index, obj in enumerate(objects, start=1):
        color = "#ff8c00" if obj["rigid"] else "#00cfe8"
        linestyle = "--" if obj["rigid"] else "-"
        label = (
            f"Object {index}: {obj['shape']} "
            f"({'rigid' if obj['rigid'] else 'non-rigid'})"
        )
        if obj["shape"] == "circle":
            patch = Circle(
                (obj["center_x"], obj["center_y"]), obj["radius"],
                fill=False, edgecolor=color, linestyle=linestyle,
                linewidth=2, label=label, zorder=4,
            )
        elif obj["shape"] in ("square", "rectangle", "right_triangle"):
            half_width = (
                obj["radius"] if obj["shape"] == "square"
                else obj["half_width"]
            )
            half_height = (
                obj["radius"] if obj["shape"] == "square"
                else obj["half_height"]
            )
            if obj["shape"] == "right_triangle":
                local_vertices = np.asarray([
                    [-half_width, half_height],
                    [half_width, half_height],
                    [half_width, -half_height],
                ])
            else:
                local_vertices = np.asarray([
                    [-half_width, -half_height],
                    [half_width, -half_height],
                    [half_width, half_height],
                    [-half_width, half_height],
                ])
            cosine = math.cos(obj["rotation"])
            sine = math.sin(obj["rotation"])
            rotation = np.asarray([[cosine, -sine], [sine, cosine]])
            vertices = (
                local_vertices @ rotation.T
                + np.asarray([obj["center_x"], obj["center_y"]])
            )
            patch = Polygon(
                vertices, closed=True, fill=False, edgecolor=color,
                linestyle=linestyle, linewidth=2, label=label, zorder=4,
            )
        elif obj["shape"] == "triangle":
            angles = (
                obj["rotation"] + math.pi / 6
                + np.arange(3) * (2 * math.pi / 3)
            )
            vertices = np.column_stack((
                obj["center_x"] + 2 * obj["radius"] * np.cos(angles),
                obj["center_y"] + 2 * obj["radius"] * np.sin(angles),
            ))
            patch = Polygon(
                vertices, closed=True, fill=False, edgecolor=color,
                linestyle=linestyle, linewidth=2, label=label, zorder=4,
            )
        else:
            angles = np.linspace(-math.pi, math.pi, 361)
            a1, a2 = obj["spin_a1"], obj["spin_a2"]
            scale = obj["spin_scale"] / (1 + a1 + a2)
            c0 = scale * (1 - a2)
            c1 = scale * a1
            c2 = 2 * scale * a2
            cosine = np.cos(3 * angles)
            radius = c0 + cosine * (c1 + c2 * cosine)
            vertices = np.column_stack((
                radius * np.cos(angles), radius * np.sin(angles),
            ))
            patch = Polygon(
                vertices, closed=True, fill=False, edgecolor=color,
                linestyle=linestyle, linewidth=2, label=label, zorder=4,
            )
        ax.add_patch(patch)

    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"Pressure field with probes and configured objects (frame {frame})"
    )
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(output_dir / "pressure_probe_layout.png", dpi=140)
    plt.close(fig)


def plot_pressure_line_kymograph(probe, samples, output_dir,
                                 include_solid_pressure):
    rows = [row for row in samples if row["probe"] == probe["name"]]
    frames = sorted({row["frame"] for row in rows})
    x_coordinates = [np.asarray([
        row["sample_x"] for row in rows if row["frame"] == frame
    ]) for frame in frames]
    common_x = np.unique(np.concatenate(x_coordinates))
    values = np.full((len(frames), common_x.size), np.nan)
    times = []
    sampled_y = []
    for frame_index, frame in enumerate(frames):
        frame_rows = [row for row in rows if row["frame"] == frame]
        x = np.asarray([row["sample_x"] for row in frame_rows])
        pressure = np.asarray([row["pressure"] for row in frame_rows])
        finite = np.isfinite(pressure)
        if np.any(finite):
            inside = (common_x >= x[finite][0]) & (common_x <= x[finite][-1])
            values[frame_index, inside] = np.interp(
                common_x[inside], x[finite], pressure[finite]
            )
        times.append(frame_rows[0]["time"])
        sampled_y.extend(row["sample_y"] for row in frame_rows)

    xx, tt = np.meshgrid(common_x, times)
    fig, ax = plt.subplots(figsize=(9, 5))
    image = ax.pcolormesh(xx, tt, values, cmap=CMAP, shading="auto")
    fig.colorbar(image, ax=ax, label="pressure")
    ax.set_xlabel("x")
    ax.set_ylabel("time")
    ax.set_title(
        f"Solver pressure along y={probe['y']:g} "
        f"(sampled y={min(sampled_y):.4g} to {max(sampled_y):.4g})"
    )
    if include_solid_pressure:
        ax.set_title(ax.get_title() + " (includes solid samples)")
    fig.tight_layout()
    fig.savefig(
        output_dir / f"pressure_{probe['file_key']}_kymograph.png", dpi=140
    )
    plt.close(fig)


def plot_pressure_probe_comparisons(summaries, probes, output_dir):
    frame_times = {row["frame"]: row["time"] for row in summaries}
    frames = sorted(frame_times)
    times = np.asarray([frame_times[frame] for frame in frames])
    by_probe_material = {
        (probe["name"], material): {
            row["frame"]: row
            for row in summaries
            if row["probe"] == probe["name"] and row["material"] == material
        }
        for probe in probes
        for material in MATERIALS
    }

    def plot_series(ax, key, label, geometry):
        rows_by_frame = by_probe_material[key]
        means = np.asarray([
            rows_by_frame[frame]["mean"]
            if frame in rows_by_frame else np.nan
            for frame in frames
        ], dtype=float)
        minimum = np.asarray([
            rows_by_frame[frame]["min"]
            if frame in rows_by_frame else np.nan
            for frame in frames
        ], dtype=float)
        maximum = np.asarray([
            rows_by_frame[frame]["max"]
            if frame in rows_by_frame else np.nan
            for frame in frames
        ], dtype=float)
        if not np.any(np.isfinite(means)):
            return
        ax.plot(times, means, linewidth=1.4, label=label)
        if geometry != "point":
            ax.fill_between(times, minimum, maximum, alpha=0.14)

    for probe in probes:
        fig, ax = plt.subplots(figsize=(9, 5))
        for material in MATERIALS:
            plot_series(
                ax, (probe["name"], material), material, probe["geometry"]
            )
        ax.set_xlabel("time")
        ax.set_ylabel("pressure")
        ax.set_title(f"Pressure by material: {probe['name']}")
        ax.grid(True, alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(
            output_dir / f"pressure_{probe['file_key']}_materials.png", dpi=140
        )
        plt.close(fig)

    for material in MATERIALS:
        fig, ax = plt.subplots(figsize=(9, 5))
        for probe in probes:
            plot_series(
                ax, (probe["name"], material), probe["name"],
                probe["geometry"],
            )
        ax.set_xlabel("time")
        ax.set_ylabel("pressure")
        ax.set_title(f"{material.capitalize()} pressure across probes")
        ax.grid(True, alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best")
        fig.tight_layout()
        fig.savefig(
            output_dir / f"pressure_{material}_probes.png", dpi=140
        )
        plt.close(fig)


def write_pressure_probes(odr_dir, fields, segments, probes, output_dir,
                          include_solid_pressure, objects):
    frames = fields["p"]
    phi_available = "phi" in fields
    samples = []
    summaries = []
    for frame in frames:
        pressure_grid = read_frame(odr_dir / f"p.{frame}")
        if frame == frames[0]:
            plot_pressure_probe_layout(
                pressure_grid, frame, probes, objects, output_dir
            )
        phi_path = odr_dir / f"phi.{frame}"
        phi_grid = (read_frame(phi_path)
                    if phi_available and phi_path.is_file() else None)
        time = frame_time(frame, segments)
        for probe in probes:
            locations = probe_sample_locations(pressure_grid, probe)
            frame_samples = []
            for location in locations:
                value, material = sample_probe(
                    location, pressure_grid, phi_grid, include_solid_pressure
                )
                frame_samples.append({
                    "probe": probe["name"],
                    "geometry": probe["geometry"],
                    "material": material,
                    "frame": frame,
                    "time": time,
                    "probe_x": location["probe_x"],
                    "probe_y": location["probe_y"],
                    "sample_x": location["sample_x"],
                    "sample_y": location["sample_y"],
                    "distance": location["distance"],
                    "pressure": value,
                })
            samples.extend(frame_samples)
            for material in MATERIALS:
                material_samples = [
                    row for row in frame_samples if row["material"] == material
                ]
                if not material_samples:
                    continue
                finite = np.asarray([
                    row["pressure"] for row in material_samples
                ])
                finite = finite[np.isfinite(finite)]
                summaries.append({
                    "probe": probe["name"],
                    "geometry": probe["geometry"],
                    "material": material,
                    "frame": frame,
                    "time": time,
                    "sample_count": int(finite.size),
                    "min": float(finite.min()) if finite.size else float("nan"),
                    "mean": float(finite.mean()) if finite.size else float("nan"),
                    "max": float(finite.max()) if finite.size else float("nan"),
                })

    with (output_dir / "pressure_probes.csv").open(
            "w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(
            output, fieldnames=(
                "probe", "geometry", "material", "frame", "time", "probe_x",
                "probe_y", "sample_x", "sample_y", "distance", "pressure",
            )
        )
        writer.writeheader()
        writer.writerows(samples)

    with (output_dir / "pressure_probe_summary.csv").open(
            "w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(
            output, fieldnames=(
                "probe", "geometry", "material", "frame", "time",
                "sample_count", "min", "mean", "max",
            )
        )
        writer.writeheader()
        writer.writerows(summaries)

    plot_pressure_probe_comparisons(summaries, probes, output_dir)
    for probe in probes:
        if probe["geometry"] == "line":
            plot_pressure_line_kymograph(
                probe, samples, output_dir, include_solid_pressure
            )


def parse_probe_values(value, count, message):
    try:
        values = tuple(float(part.strip()) for part in value.split(","))
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            f"{message} (received {value!r})"
        ) from error
    if len(values) != count or not all(math.isfinite(v) for v in values):
        raise argparse.ArgumentTypeError(f"{message} (received {value!r})")
    return values


def parse_point_probe(value):
    return parse_probe_values(value, 2, "point probe must be specified as X,Y")


def parse_line_probe(value):
    return parse_probe_values(value, 1, "line probe must be specified as Y")


def parse_circle_probe(value):
    circle = parse_probe_values(
        value, 3, "circular area probe must be specified as X,Y,RADIUS"
    )
    if circle[2] <= 0:
        raise argparse.ArgumentTypeError("circle probe radius must be positive")
    return circle


def normalize_probe_arguments(argv):
    arguments = list(sys.argv[1:] if argv is None else argv)
    probe_options = {"--probe", "--probe-circle"}
    index = 0
    while index < len(arguments) - 1:
        if (arguments[index] in probe_options
                and "," in arguments[index + 1]):
            arguments[index] = (
                f"{arguments[index]}={arguments[index + 1]}"
            )
            del arguments[index + 1]
        index += 1
    return arguments


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Generate pressure-probe CSVs and plots for a simulation run."
    )
    parser.add_argument(
        "run_folder", help="timestamped run folder containing an .odr directory"
    )
    parser.add_argument(
        "--output-dir", help="output directory (default: <run folder>/analysis)"
    )
    parser.add_argument(
        "--probe", action="append", type=parse_point_probe, metavar="X,Y",
        help="point probe; may be repeated",
    )
    parser.add_argument(
        "--probe-line", action="append", type=parse_line_probe, metavar="Y",
        help="horizontal line across the x-domain at y=Y; may be repeated",
    )
    parser.add_argument(
        "--probe-circle", action="append", type=parse_circle_probe,
        metavar="X,Y,RADIUS", help="circular area probe; may be repeated",
    )
    parser.add_argument(
        "--include-solid-pressure", action="store_true",
        help="include stored solver p values inside solid regions",
    )
    args = parser.parse_args(normalize_probe_arguments(argv))
    probes = make_probe_definitions(
        args.probe, args.probe_line, args.probe_circle
    )
    if not probes:
        parser.error("specify at least one of --probe, --probe-line, or --probe-circle")

    odr_dir = resolve_output_dir(args.run_folder)
    fields = discover_fields(odr_dir)
    if "p" not in fields:
        raise FileNotFoundError(f"No pressure frames found in {odr_dir}")
    segments = read_header(odr_dir)
    objects = read_configured_objects(odr_dir)
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir \
        else odr_dir.parent / OUTPUT_SUBDIR
    output_dir.mkdir(parents=True, exist_ok=True)
    write_pressure_probes(
        odr_dir, fields, segments, probes, output_dir,
        args.include_solid_pressure, objects,
    )
    print(f"Pressure-probe analysis saved to {output_dir}")


if __name__ == "__main__":
    main()
