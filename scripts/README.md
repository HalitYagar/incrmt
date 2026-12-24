# Analysing simulation output

The scripts in this directory analyse binary fields produced by the IncRMT C++
code:

- `analyze_run.py` generates plots and CSV reports for one complete or partial
  run.
- `pressure_probes.py` samples pressure with user-defined point, line, and
  circular-area probes, then generates CSVs and comparison graphs.
- `grid_convergence.py` compares simulation results across grid resolutions and
  performs Richardson extrapolation.

## Requirements

Install Python 3 and the required packages:

```bash
python -m pip install numpy scipy matplotlib contourpy
```

MP4 export from `analyze_run.py` is optional and requires FFmpeg available as
`ffmpeg` on `PATH`.

## Binary field format

Field frames are named `field.frame`, for example `phi.20`. The shared
`field_reader.py` module reads the binary layout:

```text
[ grid width n ]
[ n x-coordinates ]
[ y-coordinate, n field values ]
[ y-coordinate, n field values ]
...
```

Values and coordinates are stored as little-endian 32-bit floats.

## Analyse a simulation run

Pass the timestamped run directory containing the simulation's `.odr`
directory directly inside it. The script fails if no such directory exists.
Analysis output is saved to `<run-directory>/analysis` by default. The frames
available are analysed even if the run stopped before completion.

```bash
python scripts/analyze_run.py /path/to/output/run-name
```

Video generation is off by default. Use `--video` to create MP4s, or choose a
different output directory:

```bash
python scripts/analyze_run.py /path/to/run --video
python scripts/analyze_run.py /path/to/run --output-dir /path/to/analysis
```

If `--fields` is omitted, the script asks which fields to analyse; enter
comma-separated names or `all`. If `--plots` is omitted, it asks which
additional plot types to generate; enter comma-separated choices or `none`.
This avoids automatically generating every field and plot. For non-interactive
runs, provide both options explicitly:

```bash
python scripts/analyze_run.py /path/to/run --fields p phi
python scripts/analyze_run.py /path/to/run --fields p \
  --plots contour surface
```

`--plots` accepts any combination of `contour`, `surface`, `cross-section`,
and `kymograph`. Colour-map snapshots, field statistics
(`field_statistics.csv`), and min/max/mean plots are generated for the selected
fields. Kymographs show values near `y=0` over simulation time by default; use
`--kymograph-y Y` to choose another horizontal slice.

Solver diagnostics from `run.log` are included. Overview, run-summary, and
tracer files are not generated.

Run `python scripts/analyze_run.py --help` for all command-line options.

## Pressure probes

To run pressure-probe analysis on every immediate run folder under `output`,
use the batch script and pass the same probe options to each run:

```bash
bash scripts/analyze_all_outputs.sh \
  --probe 0.5,-0.5 \
  --probe-line -0.5
```

The output directory defaults to the repository's `output` folder; an
alternative output root may be supplied as the first argument. The script uses
the first available command from `winpython`, `python`, and `python3`; set
`PYTHON` to choose an interpreter explicitly. When using a Windows `.exe`
interpreter from Cygwin, the script converts the script and run-folder paths
with `cygpath`. Only folders containing exactly one `.odr` directory are
analyzed. Failures are reported and do not stop analysis of later folders.
Probe options are passed unchanged to each run, so object-band indices must
exist in every run's config.

Run pressure-probe analysis separately from the field plots. Pass the
timestamped run folder containing the `.odr` directory. Probe options are
optional and may be repeated:

```bash
python scripts/pressure_probes.py /path/to/run \
  --probe 0,-0.51 \
  --probe-line -0.5 \
  --probe-vertical 0.5 \
  --probe-circle 0.4,-0.6,0.08 \
  --probe-object 1,0.05
```

- `--probe X,Y` samples the nearest pressure-grid point.
- `--probe-line Y` samples the horizontal grid row nearest to `Y` across the
  x-domain.
- `--probe-vertical X` samples the vertical grid column nearest to `X` across
  the y-domain.
- `--probe-circle X,Y,RADIUS` samples grid points inside a circle.
- `--probe-object INDEX,THICKNESS` samples grid points in an exterior band of
  the given thickness around the configured object (object indices start at 1).
  Band distances are measured outward from the object's configured initial
  boundary. This uses the run's initial configuration, so the band does not
  follow later object motion or deformation.
- `--show-total-pressure` opts in to total-pressure summary rows and plot lines.

The script always writes `pressure_overall_summary.csv` and
`pressure_overall.png`. The graph shows the domain-wide mean and its +/- 1
standard-deviation band, with separate minimum and maximum lines, for all
finite pressure-grid values at each frame. The CSV includes `min`, `mean`,
`std`, and `max`; standard deviation is the sample standard deviation (zero
when there is only one finite value). Run the script without probe options to
generate just these domain-wide results.

When probes are specified, the script also writes individual samples to
`pressure_probes.csv` and per-frame material min/mean/max values to
`pressure_probe_summary.csv`. By default, comparison plots show liquid
(`pressure_fluid_probes.png`), solid, and unknown material values across probes.
Add `--show-total-pressure` to include total pressure in these plots and the
summary CSV. Total pressure combines all finite probe samples across material
classifications for each frame and is represented by the mean, not a sum. When
enabled, each per-probe comparison shows total pressure as a dashed line, and
`pressure_total_probes.png` compares total pressure across probes. Comparison
plots show mean values as lines and min-to-max ranges as whiskers at up to 20
time samples per series. If at least two probes share a geometry, additional
liquid and solid comparison plots isolate that probe type, for example
`pressure_point_fluid_probes.png` and `pressure_point_solid_probes.png`.
Probe colors are consistent across the layout and comparison graphs: each
geometry has its own color family, and probes of the same geometry get
different shades. In graphs comparing probes, each probe keeps the same color
even when different geometries appear together.
`pressure_probe_layout.png` shows the first saved pressure frame with the
probes overlaid, along with object outlines from the run's `.cfg` file at their
configured initial locations. Line and area probes use dashed outlines with
distinct colors; point probes use dots, and circle probes show a cross at the
center. Objects use solid outlines with distinct colors. Object labels
identify each shape and rigidity. If no matching config is available, the plot
omits object outlines with a warning. The layout uses a white background
without pressure shading; the axes show the coordinate values. Object-band
probes show both the object boundary and the outer edge of the sampled band.
Material-enabled non-rigid objects are filled with a light hatch, while
material-enabled rigid objects have a uniform shaded fill. Rigid objects with
material disabled remain unfilled. Line probes do not generate kymographs.

Stored solver pressure inside solid regions is included by default. This is
the global pressure field, not a separate pressure computed from solid elastic
stress. Use `--exclude-solid-pressure` to omit solid-classified samples from
probe summaries and the overall pressure statistics; `--include-solid-pressure`
remains accepted as a compatibility option. If `phi` is missing for a frame,
probe material is marked `unknown`. Saved `phi` grids may be cropped around the
solid support; samples outside that cropped grid are classified as fluid.

Use `--output-dir` to choose a different output directory and
`python scripts/pressure_probes.py --help` to see all options.

## Grid convergence

Run a convergence study against a base directory containing resolution
subdirectories such as `256`, `512`, `1280`, and `2520`:

```bash
python scripts/grid_convergence.py /path/to/convergence-results
```

The convergence resolutions, comparison frames, and reference grid are
configured near the top of `grid_convergence.py`. Run
`python scripts/grid_convergence.py --help` for command-line options.


