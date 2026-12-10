#!/usr/bin/env python3
"""Generate plots and videos for the fields saved by one IncRMT run."""

import argparse
import csv
import math
import re
import shutil
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import Normalize
import numpy as np

from field_reader import read_frame


FIELD_FILE = re.compile(r"^([A-Za-z][A-Za-z0-9_-]*)\.(\d+)$")
FIELD_ORDER = ("p", "u", "v", "spd", "w", "rho", "div",
               "X", "Y", "phi", "J", "ds", "dp")
OUTPUT_SUBDIR = "analysis"
CMAP = "viridis"
OPTIONAL_PLOTS = ("contour", "surface", "cross-section", "kymograph")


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
    order = {name: index for index, name in enumerate(FIELD_ORDER)}
    return {
        field: sorted(set(frames))
        for field, frames in sorted(
            grouped.items(),
            key=lambda item: (order.get(item[0], len(order)), item[0].lower()),
        )
    }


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
            frames = int(values[2])
        except ValueError:
            continue
        if frames > 0:
            segments.append((start, end, frames))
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


def scan_fields(odr_dir, fields, segments):
    results = {}
    for field, frames in fields.items():
        print(f"Scanning {field}: {len(frames)} frames")
        rows = []
        extent = [math.inf, -math.inf, math.inf, -math.inf]
        for frame in frames:
            x, y, z = read_frame(odr_dir / f"{field}.{frame}")
            finite = z[np.isfinite(z)]
            if finite.size == 0:
                raise ValueError(f"{field}.{frame} contains no finite field values")
            if finite.size != z.size:
                warnings.warn(f"{field}.{frame} contains non-finite values; "
                              "excluding them from statistics.")
            rows.append({
                "frame": frame,
                "time": frame_time(frame, segments),
                "min": float(finite.min()),
                "max": float(finite.max()),
                "mean": float(finite.mean()),
                "std": float(finite.std(ddof=1)) if finite.size > 1 else 0.0,
            })
            extent[0] = min(extent[0], float(x.min()))
            extent[1] = max(extent[1], float(x.max()))
            extent[2] = min(extent[2], float(y.min()))
            extent[3] = max(extent[3], float(y.max()))
        results[field] = {
            "frames": frames,
            "rows": rows,
            "extent": extent,
            "limits": (min(row["min"] for row in rows),
                       max(row["max"] for row in rows)),
        }
    return results


def save_statistics_csv(results, filename):
    columns = ("field", "frame", "time", "min", "max", "mean", "std")
    with filename.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=columns)
        writer.writeheader()
        for field, result in results.items():
            for row in result["rows"]:
                writer.writerow({"field": field, **row})


def plot_field_statistics(field, rows, output_path):
    times = [row["time"] for row in rows]
    minimum = np.asarray([row["min"] for row in rows])
    maximum = np.asarray([row["max"] for row in rows])
    mean = np.asarray([row["mean"] for row in rows])
    std = np.asarray([row["std"] for row in rows])

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.fill_between(times, mean - std, mean + std, color="0.35",
                    alpha=0.18, linewidth=0, label="mean ± 1 std")
    ax.plot(times, minimum, color="tab:blue", linewidth=1, label="min")
    ax.plot(times, maximum, color="tab:red", linewidth=1, label="max")
    ax.plot(times, mean, color="black", linewidth=1.6, label="mean")
    ax.set_xlabel("time")
    ax.set_ylabel(field)
    ax.set_title(f"{field}: domain-wide values over time")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(output_path, dpi=140)
    plt.close(fig)


def plot_kymograph(odr_dir, field, frames, segments, y_slice, output_path):
    if len(frames) < 2:
        warnings.warn(f"Skipping {field} kymograph; fewer than two frames.")
        return

    frame_rows = []
    x_coordinates = []
    sampled_y = []
    times = []
    for frame in frames:
        x, y, z = read_frame(odr_dir / f"{field}.{frame}")
        y_index = int(np.argmin(np.abs(y - y_slice)))
        frame_rows.append((x, z[y_index, :]))
        x_coordinates.append(x)
        sampled_y.append(float(y[y_index]))
        times.append(frame_time(frame, segments))

    common_x = np.unique(np.concatenate(x_coordinates))
    values = np.full((len(frames), common_x.size), np.nan)
    for index, (x, row) in enumerate(frame_rows):
        finite = np.isfinite(row)
        if not np.any(finite):
            continue
        inside = (common_x >= x[finite][0]) & (common_x <= x[finite][-1])
        values[index, inside] = np.interp(
            common_x[inside], x[finite], row[finite]
        )

    xx, tt = np.meshgrid(common_x, times)
    fig, ax = plt.subplots(figsize=(9, 5))
    image = ax.pcolormesh(xx, tt, values, cmap=CMAP, shading="auto")
    fig.colorbar(image, ax=ax, label=field)
    ax.set_xlabel("x")
    ax.set_ylabel("time")
    ax.set_title(
        f"{field} kymograph near y={y_slice:g} "
        f"(sampled y={min(sampled_y):.4g} to {max(sampled_y):.4g})"
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=140)
    plt.close(fig)


def render_field_frame(odr_dir, field, frame, time, output_path,
                       plot_types):
    x, y, z = read_frame(odr_dir / f"{field}.{frame}")
    xx, yy = np.meshgrid(x, y)

    fig, ax = plt.subplots(figsize=(7, 6))
    image = ax.pcolormesh(xx, yy, z, cmap=CMAP, shading="gouraud")
    fig.colorbar(image, ax=ax, label=field)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"{field} colour map at t={time:.6g} (frame {frame})")
    fig.tight_layout()
    fig.savefig(output_path, dpi=140)
    plt.close(fig)

    if "contour" in plot_types:
        fig, ax = plt.subplots(figsize=(7, 6))
        filled = ax.contourf(xx, yy, z, 10, cmap=CMAP)
        fig.colorbar(filled, ax=ax, label=field)
        ax.contour(xx, yy, z, 10, colors="k", linewidths=0.3)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"{field} contours at t={time:.6g} (frame {frame})")
        fig.tight_layout()
        fig.savefig(output_path.with_name(f"{output_path.stem}_contours.png"),
                    dpi=140)
        plt.close(fig)

    if "surface" in plot_types:
        fig = plt.figure(figsize=(8, 6))
        ax = fig.add_subplot(111, projection="3d")
        surface = ax.plot_surface(
            xx, yy, z, cmap=CMAP, edgecolor="none", rcount=200, ccount=200
        )
        fig.colorbar(surface, ax=ax, label=field, shrink=0.7)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel(field)
        ax.set_title(f"{field} surface at t={time:.6g} (frame {frame})")
        ax.view_init(elev=30, azim=-45)
        fig.tight_layout()
        fig.savefig(output_path.with_name(f"{output_path.stem}_surface.png"),
                    dpi=140)
        plt.close(fig)

    if "cross-section" in plot_types:
        mid_xi = int(np.argmin(np.abs(x)))
        mid_yi = int(np.argmin(np.abs(y)))
        fig, (ax_x, ax_y) = plt.subplots(2, 1, figsize=(8, 7))
        ax_x.plot(x, z[mid_yi, :], "b-", linewidth=1.5)
        ax_x.set_xlabel("x")
        ax_x.set_ylabel(field)
        ax_x.set_title(f"Horizontal slice at y={y[mid_yi]:.6g}")
        ax_x.grid(True)
        ax_y.plot(y, z[:, mid_xi], "r-", linewidth=1.5)
        ax_y.set_xlabel("y")
        ax_y.set_ylabel(field)
        ax_y.set_title(f"Vertical slice at x={x[mid_xi]:.6g}")
        ax_y.grid(True)
        fig.suptitle(f"{field} cross-sections at t={time:.6g} (frame {frame})")
        fig.tight_layout()
        fig.savefig(
            output_path.with_name(f"{output_path.stem}_cross_sections.png"),
            dpi=140,
        )
        plt.close(fig)


def make_field_video(odr_dir, field, result, segments, output_path,
                     stride, fps):
    frames = result["frames"][::stride]
    if frames[-1] != result["frames"][-1]:
        frames.append(result["frames"][-1])

    low, high = result["limits"]
    if low == high:
        padding = max(abs(low) * 1e-6, 1e-12)
        low -= padding
        high += padding
    norm = Normalize(vmin=low, vmax=high)
    xlo, xhi, ylo, yhi = result["extent"]

    fig, ax = plt.subplots(figsize=(7, 6))
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=CMAP), ax=ax,
                 label=field)
    writer = FFMpegWriter(
        fps=fps, codec="mpeg4", metadata={"title": f"{field} evolution"}
    )
    with writer.saving(fig, str(output_path), dpi=110):
        for frame in frames:
            x, y, z = read_frame(odr_dir / f"{field}.{frame}")
            xx, yy = np.meshgrid(x, y)
            ax.clear()
            ax.pcolormesh(xx, yy, z, cmap=CMAP, norm=norm, shading="auto")
            ax.set_aspect("equal")
            ax.set_xlim(xlo, xhi)
            ax.set_ylim(ylo, yhi)
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.set_title(f"{field} at t={frame_time(frame, segments):.6g} "
                         f"(frame {frame})")
            writer.grab_frame()
    plt.close(fig)


def plot_solver_diagnostics(run_dir, output_dir):
    log_path = run_dir / "run.log"
    if not log_path.is_file():
        return
    pattern = re.compile(
        r"^# Output frame (\d+) \[(\d+), ([\d.eE+-]+) s, "
        r"([\d.eE+-]+) s\] \{MAC ([\d.eE+-]+), FEM ([\d.eE+-]+)\}"
    )
    rows = []
    failure_lines = []
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = pattern.match(line)
        if match:
            frame, steps = int(match.group(1)), int(match.group(2))
            sim_seconds, output_seconds, mac, fem = (
                float(value) for value in match.groups()[2:]
            )
            rows.append((frame, steps, sim_seconds, output_seconds, mac, fem))
        if "V-cycle failed to converge" in line or "Residual=" in line:
            failure_lines.append(line.strip())
    if not rows:
        return

    frames = [row[0] for row in rows]
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    axes[0].plot(frames, [row[2] for row in rows], label="simulation step time")
    axes[0].plot(frames, [row[3] for row in rows], label="output time")
    axes[0].set_ylabel("wall time (s)")
    axes[0].legend(loc="best")
    axes[0].grid(True, alpha=0.3)
    axes[1].plot(frames, [row[4] for row in rows], label="MAC V-cycles")
    axes[1].plot(frames, [row[5] for row in rows], label="FEM V-cycles")
    axes[1].set_xlabel("frame")
    axes[1].set_ylabel("average V-cycles")
    axes[1].legend(loc="best")
    axes[1].grid(True, alpha=0.3)
    title = "Solver diagnostics"
    if failure_lines:
        title += " — " + failure_lines[-1]
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(output_dir / "solver_diagnostics.png", dpi=140)
    plt.close(fig)


def prompt_input(prompt, option):
    try:
        return input(prompt).strip()
    except EOFError as error:
        raise RuntimeError(
            f"Interactive selection required; provide {option} explicitly "
            "when running without interactive input."
        ) from error


def prompt_fields(available_fields):
    names = list(available_fields)
    while True:
        answer = prompt_input(
            f"Available fields: {', '.join(names)}. "
            "Enter field names separated by commas, or 'all': ",
            "--fields",
        )
        if answer.lower() == "all":
            return names
        selected = answer.replace(",", " ").split()
        if not selected:
            print("Enter at least one field, or type 'all'.")
            continue
        missing = sorted(set(selected) - available_fields.keys())
        if missing:
            print(f"Unknown field(s): {', '.join(missing)}")
            continue
        return list(dict.fromkeys(selected))


def prompt_plot_types():
    choices = ", ".join(OPTIONAL_PLOTS)
    while True:
        answer = prompt_input(
            f"Optional plots ({choices}); enter one or more separated by "
            "commas, or 'none': ",
            "--plots",
        ).lower()
        if answer == "none":
            return set()
        selected = answer.replace(",", " ").split()
        if not selected:
            print("Choose at least one plot, or type 'none'.")
            continue
        invalid = sorted(set(selected) - set(OPTIONAL_PLOTS))
        if invalid:
            print(f"Unknown plot type(s): {', '.join(invalid)}")
            continue
        return set(selected)


def analyze_run(run_path, output_path=None, make_video=False, stride=1, fps=15,
                kymograph_y=0.0, selected_fields=None, plot_types=None):
    run_path = Path(run_path).expanduser().resolve()
    odr_dir = resolve_output_dir(run_path)
    run_dir = odr_dir.parent
    output_dir = Path(output_path).expanduser().resolve() if output_path else \
        run_dir / OUTPUT_SUBDIR

    available_fields = discover_fields(odr_dir)
    if not available_fields:
        raise FileNotFoundError(f"No numbered field frames found in {odr_dir}")
    if selected_fields is None:
        selected_fields = prompt_fields(available_fields)
    elif len(selected_fields) == 1 and selected_fields[0].lower() == "all":
        selected_fields = list(available_fields)
    elif any(field.lower() == "all" for field in selected_fields):
        raise ValueError("'all' must be used alone with --fields.")
    if selected_fields:
        missing_fields = sorted(set(selected_fields) - available_fields.keys())
        if missing_fields:
            raise ValueError(
                f"Requested field(s) not found in {odr_dir}: "
                f"{', '.join(missing_fields)}"
            )
        fields = {
            field: frames for field, frames in available_fields.items()
            if field in selected_fields
        }
    else:
        raise ValueError("Select at least one field with --fields.")
    if plot_types is None:
        plot_types = prompt_plot_types()
    else:
        plot_types = set(plot_types)
        if "none" in plot_types:
            if len(plot_types) != 1:
                raise ValueError("'none' cannot be combined with plot types.")
            plot_types.clear()
    output_dir.mkdir(parents=True, exist_ok=True)
    segments = read_header(odr_dir)
    results = scan_fields(odr_dir, fields, segments)

    save_statistics_csv(results, output_dir / "field_statistics.csv")
    for field, result in results.items():
        plot_field_statistics(field, result["rows"],
                              output_dir / f"{field}_statistics.png")
        if "kymograph" in plot_types:
            plot_kymograph(
                odr_dir, field, result["frames"], segments, kymograph_y,
                output_dir / f"{field}_kymograph.png",
            )
        frame_indices = sorted(set((result["frames"][0],
                                    result["frames"][len(result["frames"]) // 2],
                                    result["frames"][-1])))
        for frame in frame_indices:
            render_field_frame(
                odr_dir, field, frame, frame_time(frame, segments),
                output_dir / f"{field}_{frame:05d}.png",
                plot_types,
            )

    ffmpeg_available = shutil.which("ffmpeg") is not None
    if make_video and ffmpeg_available:
        for field, result in results.items():
            make_field_video(
                odr_dir, field, result, segments,
                output_dir / f"{field}.mp4", stride, fps,
            )
    elif make_video:
        warnings.warn("FFmpeg was not found; saved PNGs and statistics only.")

    plot_solver_diagnostics(run_dir, output_dir)
    print(f"Analysis saved to {output_dir}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Generate field plots and videos for a simulation run."
    )
    parser.add_argument("run_folder", help="timestamped run folder containing an .odr directory")
    parser.add_argument("--output-dir", help="analysis output directory "
                        "(default: <run folder>/analysis)")
    parser.add_argument("--video", action="store_true",
                        help="create MP4 videos (requires FFmpeg)")
    parser.add_argument("--stride", type=int, default=1,
                        help="use every Nth frame in videos (default: 1)")
    parser.add_argument("--fps", type=int, default=15,
                        help="video frame rate (default: 15)")
    parser.add_argument("--kymograph-y", type=float, default=0.0,
                        help="sample near this y coordinate (default: 0)")
    parser.add_argument("--fields", nargs="+", metavar="FIELD",
                        help="fields to analyse (default: prompt interactively)")
    parser.add_argument("--plots", nargs="+",
                        choices=OPTIONAL_PLOTS + ("none",),
                        metavar="PLOT",
                        help="optional plots to make (default: prompt "
                             "interactively; choose none to skip)")
    args = parser.parse_args(argv)
    if args.stride < 1:
        parser.error("--stride must be positive")
    if args.fps < 1:
        parser.error("--fps must be positive")
    analyze_run(args.run_folder, args.output_dir, args.video,
                args.stride, args.fps, args.kymograph_y,
                args.fields, args.plots)


if __name__ == "__main__":
    main()
