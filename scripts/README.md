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

Run pressure-probe analysis separately from the field plots. Pass the
timestamped run folder containing the `.odr` directory. At least one probe
must be specified; options may be repeated:

```bash
python scripts/pressure_probes.py /path/to/run \
  --probe 0,-0.51 \
  --probe-line -0.5 \
  --probe-circle 0.4,-0.6,0.08
```

- `--probe X,Y` samples the nearest pressure-grid point.
- `--probe-line Y` samples the horizontal grid row nearest to `Y` across the
  x-domain.
- `--probe-circle X,Y,RADIUS` samples grid points inside a circle.

The script writes individual samples to `pressure_probes.csv` and per-frame
material min/mean/max values to `pressure_probe_summary.csv`. It generates
graphs with fluid, solid, and unknown series grouped by probe, as well as
separate graphs comparing probes within each material category. Line probes
also produce pressure-versus-time kymographs. `pressure_probe_layout.png` shows
the first saved pressure frame with the point, line, and circle probes
overlaid, along with object outlines from the run's `.cfg` file at their
configured initial locations. Rigid objects use orange dashed outlines;
non-rigid objects use cyan solid outlines. Object labels identify each shape
and rigidity. If no matching config is available, the plot omits object
outlines with a warning.

Samples classified as solid by `phi` are recorded as NaN by default and
excluded from summaries. Use `--include-solid-pressure` to include the saved
solver `p` values at solid locations. This is the global pressure field, not a
separate pressure computed from solid elastic stress. If `phi` is missing for
a frame, its material is marked `unknown`. The saved `phi` grids may be cropped
around the solid support; samples outside that cropped grid are classified as
fluid.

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


