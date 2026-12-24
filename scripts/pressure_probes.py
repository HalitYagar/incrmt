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
PROBE_TYPE_COLORS = {
    "point": "#0072B2",
    "line": "#E69F00",
    "vertical_line": "#009E73",
    "circle": "#D55E00",
    "object_band": "#CC79A7",
}


def probe_colors(probes):
    colors = {}
    occurrences = {}
    for probe in probes:
        geometry = probe["geometry"]
        base_color = PROBE_TYPE_COLORS[geometry]
        occurrence = occurrences.get(geometry, 0)
        occurrences[geometry] = occurrence + 1
        if occurrence == 0:
            colors[probe["name"]] = base_color
            continue

        base_rgb = matplotlib.colors.to_rgb(base_color)
        shade = (occurrence + 1) // 2
        amount = min(0.1 * shade, 0.45)
        if occurrence % 2:
            color = tuple(
                channel + (1 - channel) * amount
                for channel in base_rgb
            )
        else:
            color = tuple(channel * (1 - amount) for channel in base_rgb)
        colors[probe["name"]] = color
    return colors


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
        material_value = values.get("material_enabled", "true")
        if material_value not in ("true", "false", "1", "0"):
            raise ValueError(
                f"Object {index} in {config_path} has invalid "
                f"material_enabled value {material_value!r}."
            )
        objects.append({
            "shape": shape,
            "rigid": rigid_value in ("true", "1"),
            "material_enabled": material_value in ("true", "1"),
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


def make_probe_definitions(points, lines, circles, object_bands=None,
                           vertical_lines=None):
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
    for index, (x,) in enumerate(vertical_lines or [], start=1):
        probes.append({
            "name": f"vertical_line_{index} (x={x:g})",
            "file_key": f"vertical_line_{index}",
            "geometry": "vertical_line",
            "x": x,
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
    for index, (object_index, thickness) in enumerate(
            object_bands or [], start=1):
        probes.append({
            "name": (
                f"object_{object_index}_band_{index} "
                f"(thickness={thickness:g})"
            ),
            "file_key": f"object_band_{index}",
            "geometry": "object_band",
            "object_index": object_index,
            "thickness": thickness,
        })
    return probes


def object_polygon_vertices(obj):
    if obj["shape"] == "right_triangle":
        half_width = obj["half_width"]
        half_height = obj["half_height"]
        local_vertices = np.asarray([
            [-half_width, half_height],
            [half_width, half_height],
            [half_width, -half_height],
        ])
    elif obj["shape"] == "triangle":
        angles = (
            obj["rotation"] + math.pi / 3
            + np.arange(3) * (2 * math.pi / 3)
        )
        return np.column_stack((
            obj["center_x"] + 2 * obj["radius"] * np.cos(angles),
            obj["center_y"] + 2 * obj["radius"] * np.sin(angles),
        ))
    elif obj["shape"] == "square":
        local_vertices = np.asarray([
            [-obj["radius"], -obj["radius"]],
            [obj["radius"], -obj["radius"]],
            [obj["radius"], obj["radius"]],
            [-obj["radius"], obj["radius"]],
        ])
    elif obj["shape"] == "rectangle":
        half_width = obj["half_width"]
        half_height = obj["half_height"]
        local_vertices = np.asarray([
            [-half_width, -half_height],
            [half_width, -half_height],
            [half_width, half_height],
            [-half_width, half_height],
        ])
    elif obj["shape"] == "spinner":
        angles = np.linspace(-math.pi, math.pi, 361)
        a1, a2 = obj["spin_a1"], obj["spin_a2"]
        scale = obj["spin_scale"] / (1 + a1 + a2)
        c0 = scale * (1 - a2)
        c1 = scale * a1
        c2 = 2 * scale * a2
        cosine = np.cos(3 * angles)
        radius = c0 + cosine * (c1 + c2 * cosine)
        return np.column_stack((
            radius * np.cos(angles), radius * np.sin(angles),
        ))
    else:
        raise ValueError(f"Unsupported object shape: {obj['shape']}")

    cosine = math.cos(obj["rotation"])
    sine = math.sin(obj["rotation"])
    rotation = np.asarray([[cosine, -sine], [sine, cosine]])
    return (
        local_vertices @ rotation.T
        + np.asarray([obj["center_x"], obj["center_y"]])
    )


def polygon_signed_distance(x, y, vertices):
    distance = np.full(x.shape, np.inf, dtype=float)
    inside = np.zeros(x.shape, dtype=bool)
    previous_x, previous_y = vertices[-1]
    for current_x, current_y in vertices:
        edge_x = current_x - previous_x
        edge_y = current_y - previous_y
        edge_length_squared = edge_x * edge_x + edge_y * edge_y
        projection = np.clip(
            ((x - previous_x) * edge_x + (y - previous_y) * edge_y)
            / edge_length_squared,
            0.0, 1.0,
        )
        nearest_x = previous_x + projection * edge_x
        nearest_y = previous_y + projection * edge_y
        distance = np.minimum(
            distance, np.hypot(x - nearest_x, y - nearest_y)
        )
        crosses_edge = (current_y > y) != (previous_y > y)
        crossing_x = (
            edge_x * (y - previous_y) / edge_y + previous_x
            if edge_y != 0 else previous_x
        )
        inside ^= crosses_edge & (x < crossing_x)
        previous_x, previous_y = current_x, current_y
    return np.where(inside, -distance, distance)


def object_signed_distance(x, y, obj):
    if obj["shape"] == "circle":
        return (
            np.hypot(x - obj["center_x"], y - obj["center_y"])
            - obj["radius"]
        )
    if obj["shape"] in ("square", "rectangle"):
        half_width = (
            obj["radius"] if obj["shape"] == "square"
            else obj["half_width"]
        )
        half_height = (
            obj["radius"] if obj["shape"] == "square"
            else obj["half_height"]
        )
        dx = x - obj["center_x"]
        dy = y - obj["center_y"]
        cosine = math.cos(obj["rotation"])
        sine = math.sin(obj["rotation"])
        local_x = cosine * dx + sine * dy
        local_y = -sine * dx + cosine * dy
        qx = np.abs(local_x) - half_width
        qy = np.abs(local_y) - half_height
        outside = np.hypot(np.maximum(qx, 0), np.maximum(qy, 0))
        inside = np.minimum(np.maximum(qx, qy), 0)
        return outside + inside
    return polygon_signed_distance(x, y, object_polygon_vertices(obj))


def probe_sample_locations(pressure_grid, probe, objects=None):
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
    elif geometry == "vertical_line":
        i = int(np.argmin(np.abs(x - probe["x"])))
        return [{
            "probe_x": probe["x"],
            "probe_y": float(y[j]),
            "sample_x": float(x[i]),
            "sample_y": float(y[j]),
            "distance": float(y[j] - y[0]),
            "i": i,
            "j": j,
        } for j in range(y.size)]
    elif geometry == "object_band":
        object_index = probe["object_index"]
        if objects is None or object_index > len(objects):
            raise ValueError(
                f"{probe['name']} refers to object {object_index}, but only "
                f"{len(objects or [])} configured objects are available."
            )
        obj = objects[object_index - 1]
        xx, yy = np.meshgrid(x, y)
        distance = object_signed_distance(xx, yy, obj)
        included = (distance > 0) & (distance <= probe["thickness"])
        locations = []
        for j, i in np.argwhere(included):
            locations.append({
                "probe_x": float(obj["center_x"]),
                "probe_y": float(obj["center_y"]),
                "sample_x": float(x[i]),
                "sample_y": float(y[j]),
                "distance": float(distance[j, i]),
                "i": int(i),
                "j": int(j),
            })
        if not locations:
            raise ValueError(
                f"{probe['name']} contains no pressure-grid points. "
                "Increase the band thickness or check the object location."
            )
        return locations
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
    x, y, _ = pressure_grid
    fig, ax = plt.subplots(figsize=(9, 7), facecolor="white")
    ax.set_facecolor("white")

    probe_color_map = probe_colors(probes)
    object_colors = plt.get_cmap("hsv")(
        np.linspace(0, 1, max(len(objects), 1), endpoint=False)
    )

    for probe in probes:
        color = probe_color_map[probe["name"]]
        locations = probe_sample_locations(pressure_grid, probe, objects)
        if probe["geometry"] == "point":
            location = locations[0]
            ax.plot(
                [location["sample_x"]], [location["sample_y"]],
                color=color, linestyle="None", marker="o", markersize=5,
                markeredgecolor="white", markeredgewidth=0.5,
                label=probe["name"], zorder=5,
            )
        elif probe["geometry"] == "line":
            ax.axhline(
                locations[0]["sample_y"], color=color, linestyle="--",
                linewidth=1.5, label=probe["name"],
            )
        elif probe["geometry"] == "vertical_line":
            ax.axvline(
                locations[0]["sample_x"], color=color, linestyle="--",
                linewidth=1.5, label=probe["name"],
            )
        elif probe["geometry"] == "object_band":
            obj = objects[probe["object_index"] - 1]
            xx, yy = np.meshgrid(x, y)
            distance = object_signed_distance(xx, yy, obj)
            ax.contour(
                x, y, distance,
                levels=[0, probe["thickness"]],
                colors=[color], linewidths=1.5,
                linestyles=["--", "--"],
            )
            ax.plot(
                [], [], color=color, linestyle="--", linewidth=1.5,
                label=probe["name"],
            )
        else:
            ax.add_patch(Circle(
                (probe["x"], probe["y"]), probe["radius"], fill=False,
                edgecolor=color, linestyle="--", linewidth=1.5,
                label=probe["name"], zorder=5,
            ))
            ax.plot(
                [probe["x"]], [probe["y"]], color=color, linestyle="None",
                marker="+", markersize=8, markeredgewidth=1.8, zorder=5,
            )

    for index, obj in enumerate(objects, start=1):
        color = object_colors[index - 1]
        label = (
            f"Object {index}: {obj['shape']} "
            f"({'rigid' if obj['rigid'] else 'non-rigid'})"
        )
        linewidth = 2.2 if obj["rigid"] else 1.7
        is_solid = obj["material_enabled"]
        facecolor = (*color[:3], 0.22) if is_solid else "none"
        hatch = "///" if is_solid and not obj["rigid"] else None
        if obj["shape"] == "circle":
            patch = Circle(
                (obj["center_x"], obj["center_y"]), obj["radius"],
                fill=is_solid, facecolor=facecolor, hatch=hatch,
                edgecolor=color, linestyle="-",
                linewidth=linewidth, label=label, zorder=4,
            )
        else:
            patch = Polygon(
                object_polygon_vertices(obj), closed=True, fill=is_solid,
                facecolor=facecolor, hatch=hatch, edgecolor=color,
                linestyle="-", linewidth=linewidth, label=label, zorder=4,
            )
        ax.add_patch(patch)

    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"Probe and object layout (frame {frame})")
    ax.set_xlim(float(x[0]), float(x[-1]))
    ax.set_ylim(float(y[0]), float(y[-1]))
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(
        output_dir / "pressure_probe_layout.png", dpi=140,
        facecolor="white",
    )
    plt.close(fig)


def plot_pressure_probe_comparisons(summaries, probes, output_dir,
                                   show_total_pressure):
    frame_times = {row["frame"]: row["time"] for row in summaries}
    frames = sorted(frame_times)
    times = np.asarray([frame_times[frame] for frame in frames])
    probe_color_map = probe_colors(probes)
    summary_materials = (
        MATERIALS + ("total",) if show_total_pressure else MATERIALS
    )
    material_colors = {
        "fluid": "#0072B2",
        "solid": "#D55E00",
        "unknown": "#777777",
        "total": "#111111",
    }
    by_probe_material = {
        (probe["name"], material): {
            row["frame"]: row
            for row in summaries
            if row["probe"] == probe["name"] and row["material"] == material
        }
        for probe in probes
        for material in summary_materials
    }

    def plot_series(ax, key, label, geometry, linestyle="-", color=None):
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
            return False
        line, = ax.plot(
            times, means, linewidth=1.4, linestyle=linestyle, label=label,
            color=color,
        )
        if geometry == "point":
            return False

        valid_indices = np.flatnonzero(
            np.isfinite(means)
            & np.isfinite(minimum)
            & np.isfinite(maximum)
        )
        indices = valid_indices[
            np.linspace(
                0, valid_indices.size - 1,
                min(20, valid_indices.size), dtype=int,
            )
        ] if valid_indices.size else valid_indices
        if indices.size:
            ax.errorbar(
                times[indices], means[indices],
                yerr=np.vstack((
                    means[indices] - minimum[indices],
                    maximum[indices] - means[indices],
                )),
                fmt="none", ecolor=line.get_color(), elinewidth=0.9,
                capsize=2, alpha=0.55, zorder=2,
            )
            return True
        return False

    for probe in probes:
        fig, ax = plt.subplots(figsize=(9, 5))
        has_min_max = False
        for material in MATERIALS:
            label = "liquid" if material == "fluid" else material
            has_min_max |= plot_series(
                ax, (probe["name"], material), label, probe["geometry"],
                color=material_colors[material],
            )
        if show_total_pressure:
            has_min_max |= plot_series(
                ax, (probe["name"], "total"), "total", probe["geometry"],
                linestyle="--", color=material_colors["total"],
            )
        ax.set_xlabel("time")
        ax.set_ylabel("pressure")
        ax.set_title(f"Pressure by material and total: {probe['name']}")
        ax.grid(True, alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best")
        if has_min_max:
            fig.text(
                0.5, 0.01,
                "Lines: mean; whiskers: min-max "
                "(up to 20 time samples per series).",
                ha="center", color="0.35", fontsize=9,
            )
        fig.tight_layout(rect=(0, 0.05 if has_min_max else 0, 1, 1))
        fig.savefig(
            output_dir / f"pressure_{probe['file_key']}_materials.png", dpi=140
        )
        plt.close(fig)

    for material in summary_materials:
        fig, ax = plt.subplots(figsize=(9, 5))
        has_min_max = False
        for probe in probes:
            has_min_max |= plot_series(
                ax, (probe["name"], material), probe["name"],
                probe["geometry"],
                linestyle="--" if material == "total" else "-",
                color=probe_color_map[probe["name"]],
            )
        ax.set_xlabel("time")
        ax.set_ylabel("pressure")
        title = "Liquid" if material == "fluid" else material.capitalize()
        ax.set_title(f"{title} pressure across probes")
        ax.grid(True, alpha=0.3)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best")
        if has_min_max:
            fig.text(
                0.5, 0.01,
                "Lines: mean; whiskers: min-max "
                "(up to 20 time samples per series).",
                ha="center", color="0.35", fontsize=9,
            )
        fig.tight_layout(rect=(0, 0.05 if has_min_max else 0, 1, 1))
        fig.savefig(output_dir / f"pressure_{material}_probes.png", dpi=140)
        plt.close(fig)

    probes_by_geometry = {}
    for probe in probes:
        probes_by_geometry.setdefault(probe["geometry"], []).append(probe)

    for geometry, geometry_probes in probes_by_geometry.items():
        if len(geometry_probes) < 2:
            continue
        for material in ("fluid", "solid"):
            fig, ax = plt.subplots(figsize=(9, 5))
            has_min_max = False
            for probe in geometry_probes:
                has_min_max |= plot_series(
                    ax, (probe["name"], material), probe["name"],
                    geometry, color=probe_color_map[probe["name"]],
                )
            ax.set_xlabel("time")
            ax.set_ylabel("pressure")
            title = "Liquid" if material == "fluid" else "Solid"
            ax.set_title(
                f"{title} pressure across {geometry.replace('_', ' ')} probes"
            )
            ax.grid(True, alpha=0.3)
            if ax.get_legend_handles_labels()[0]:
                ax.legend(loc="best")
            if has_min_max:
                fig.text(
                    0.5, 0.01,
                    "Lines: mean; whiskers: min-max "
                    "(up to 20 time samples per series).",
                    ha="center", color="0.35", fontsize=9,
                )
            fig.tight_layout(rect=(0, 0.05 if has_min_max else 0, 1, 1))
            fig.savefig(
                output_dir / f"pressure_{geometry}_{material}_probes.png",
                dpi=140,
            )
            plt.close(fig)


def plot_overall_pressure(summaries, output_dir):
    times = np.asarray([row["time"] for row in summaries], dtype=float)
    means = np.asarray([row["mean"] for row in summaries], dtype=float)
    standard_deviations = np.asarray(
        [row["std"] for row in summaries], dtype=float
    )
    minimum = np.asarray([row["min"] for row in summaries], dtype=float)
    maximum = np.asarray([row["max"] for row in summaries], dtype=float)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.fill_between(
        times, means - standard_deviations, means + standard_deviations,
        color="0.75", alpha=0.45, label="mean ± 1 std",
    )
    ax.plot(times, minimum, color="tab:blue", linewidth=1.2, label="min")
    ax.plot(times, maximum, color="tab:red", linewidth=1.2, label="max")
    ax.plot(times, means, color="black", linewidth=1.5, label="mean", zorder=3)
    ax.set_xlabel("time")
    ax.set_ylabel("pressure")
    ax.set_title("p: domain-wide values over time")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(output_dir / "pressure_overall.png", dpi=140)
    plt.close(fig)


def overall_pressure_statistics(pressure_grid, phi_grid,
                                include_solid_pressure):
    px, py, pressure = pressure_grid
    included = np.isfinite(pressure)
    if not include_solid_pressure and phi_grid is not None:
        fx, fy, phi = phi_grid
        inside_i = np.flatnonzero((px >= fx[0]) & (px <= fx[-1]))
        inside_j = np.flatnonzero((py >= fy[0]) & (py <= fy[-1]))
        if inside_i.size and inside_j.size:
            fi = np.abs(fx[:, None] - px[inside_i]).argmin(axis=0)
            fj = np.abs(fy[:, None] - py[inside_j]).argmin(axis=0)
            solid_mask = np.zeros(pressure.shape, dtype=bool)
            solid_mask[np.ix_(inside_j, inside_i)] = (
                phi[np.ix_(fj, fi)] <= 0
            )
            included &= ~solid_mask
    return pressure[included]


def write_pressure_probes(odr_dir, fields, segments, probes, output_dir,
                          include_solid_pressure, objects,
                          show_total_pressure):
    frames = fields["p"]
    phi_available = "phi" in fields
    samples = []
    summaries = []
    overall_summaries = []
    for frame in frames:
        pressure_grid = read_frame(odr_dir / f"p.{frame}")
        if probes and frame == frames[0]:
            plot_pressure_probe_layout(
                pressure_grid, frame, probes, objects, output_dir
            )
        phi_path = odr_dir / f"phi.{frame}"
        phi_grid = (read_frame(phi_path)
                    if phi_available and phi_path.is_file() else None)
        time = frame_time(frame, segments)
        overall_values = overall_pressure_statistics(
            pressure_grid, phi_grid, include_solid_pressure
        )
        overall_summaries.append({
            "frame": frame,
            "time": time,
            "sample_count": int(overall_values.size),
            "min": (
                float(overall_values.min())
                if overall_values.size else float("nan")
            ),
            "mean": (
                float(overall_values.mean())
                if overall_values.size else float("nan")
            ),
            "std": (
                float(np.std(overall_values, ddof=1))
                if overall_values.size > 1 else (
                    0.0 if overall_values.size == 1 else float("nan")
                )
            ),
            "max": (
                float(overall_values.max())
                if overall_values.size else float("nan")
            ),
        })
        for probe in probes:
            locations = probe_sample_locations(
                pressure_grid, probe, objects
            )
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
            if show_total_pressure:
                total_finite = np.asarray([
                    row["pressure"] for row in frame_samples
                ])
                total_finite = total_finite[np.isfinite(total_finite)]
                summaries.append({
                    "probe": probe["name"],
                    "geometry": probe["geometry"],
                    "material": "total",
                    "frame": frame,
                    "time": time,
                    "sample_count": int(total_finite.size),
                    "min": (
                        float(total_finite.min())
                        if total_finite.size else float("nan")
                    ),
                    "mean": (
                        float(total_finite.mean())
                        if total_finite.size else float("nan")
                    ),
                    "max": (
                        float(total_finite.max())
                        if total_finite.size else float("nan")
                    ),
                })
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

    if probes:
        with (output_dir / "pressure_probes.csv").open(
                "w", newline="", encoding="utf-8") as output:
            writer = csv.DictWriter(
                output, fieldnames=(
                    "probe", "geometry", "material", "frame", "time",
                    "probe_x", "probe_y", "sample_x", "sample_y",
                    "distance", "pressure",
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
        plot_pressure_probe_comparisons(
            summaries, probes, output_dir, show_total_pressure
        )

    with (output_dir / "overall_pressure_summary.csv").open(
            "w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(
            output,
            fieldnames=(
                "frame", "time", "sample_count", "min", "mean", "std", "max"
            ),
        )
        writer.writeheader()
        writer.writerows(overall_summaries)
    plot_overall_pressure(overall_summaries, output_dir)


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


def parse_vertical_line_probe(value):
    return parse_probe_values(
        value, 1, "vertical line probe must be specified as X"
    )


def parse_circle_probe(value):
    circle = parse_probe_values(
        value, 3, "circular area probe must be specified as X,Y,RADIUS"
    )
    if circle[2] <= 0:
        raise argparse.ArgumentTypeError("circle probe radius must be positive")
    return circle


def parse_object_probe(value):
    object_index, thickness = parse_probe_values(
        value, 2, "object probe must be specified as OBJECT_INDEX,THICKNESS"
    )
    if object_index <= 0 or not object_index.is_integer():
        raise argparse.ArgumentTypeError(
            "object probe index must be a positive integer"
        )
    if thickness <= 0:
        raise argparse.ArgumentTypeError(
            "object probe thickness must be positive"
        )
    return int(object_index), thickness


def normalize_probe_arguments(argv):
    arguments = list(sys.argv[1:] if argv is None else argv)
    probe_options = {"--probe", "--probe-circle", "--probe-object"}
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
        description=(
            "Generate pressure-probe analysis and overall pressure plots "
            "for a simulation run."
        )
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
        "--probe-vertical", action="append", type=parse_vertical_line_probe,
        metavar="X",
        help="vertical line across the y-domain at x=X; may be repeated",
    )
    parser.add_argument(
        "--probe-circle", action="append", type=parse_circle_probe,
        metavar="X,Y,RADIUS", help="circular area probe; may be repeated",
    )
    parser.add_argument(
        "--probe-object", action="append", type=parse_object_probe,
        metavar="INDEX,THICKNESS",
        help="sample a band outside configured object INDEX; may be repeated",
    )
    parser.add_argument(
        "--show-total-pressure", action="store_true",
        help="show combined probe pressure lines and the across-probes graph",
    )
    solid_pressure_group = parser.add_mutually_exclusive_group()
    solid_pressure_group.add_argument(
        "--include-solid-pressure", dest="include_solid_pressure",
        action="store_true",
        help="include stored solver p values inside solid regions (default)",
    )
    solid_pressure_group.add_argument(
        "--exclude-solid-pressure", dest="include_solid_pressure",
        action="store_false",
        help="exclude solid samples from pressure summaries",
    )
    parser.set_defaults(include_solid_pressure=True)
    args = parser.parse_args(normalize_probe_arguments(argv))
    probes = make_probe_definitions(
        args.probe, args.probe_line, args.probe_circle, args.probe_object,
        args.probe_vertical,
    )

    odr_dir = resolve_output_dir(args.run_folder)
    fields = discover_fields(odr_dir)
    if "p" not in fields:
        raise FileNotFoundError(f"No pressure frames found in {odr_dir}")
    segments = read_header(odr_dir)
    objects = read_configured_objects(odr_dir) if probes else []
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir \
        else odr_dir.parent / OUTPUT_SUBDIR
    output_dir.mkdir(parents=True, exist_ok=True)
    write_pressure_probes(
        odr_dir, fields, segments, probes, output_dir,
        args.include_solid_pressure, objects, args.show_total_pressure,
    )
    print(f"Pressure-probe analysis saved to {output_dir}")


if __name__ == "__main__":
    main()
