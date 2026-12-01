# Analysing simulation output

The scripts in this directory analyse binary fields produced by the IncRMT C++
code:

- `analyze_run.py` generates plots and CSV reports for one complete or partial
  run.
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

Pressure-probe plots and CSV data are generated only when a point, line, or
point, line, or circular-area probe is specified; there are no automatic
probes. Use `--probe X,Y` for a point, `--probe-line Y` for a horizontal line
across the x-domain at the specified y coordinate, and
`--probe-circle X,Y,RADIUS` for a circular area. Each option can be repeated.
The line samples every pressure-grid x coordinate at the nearest y row. Area
samples use grid points inside the circle. The per-sample `pressure_probes.csv`
and per-frame min/mean/max `pressure_probe_summary.csv` are both written. Each
line probe also produces a `pressure_line_N_kymograph.png`, showing pressure
along x over time. The summary plot shows the mean with the spatial min/max
range for lines and areas. Samples inside a material (according to `phi`) are
recorded as NaN by default and excluded from summaries. Pass
`--include-solid-pressure` to include the saved solver `p` values at those
locations. These are values from the global pressure field inside the solid,
not a separate pressure variable calculated from the solid elastic stress.
Both CSVs identify whether each sample is fluid, solid, or unknown.
Solver diagnostics from `run.log` are included. Overview and run-summary files
are not generated. Tracer plots and files are not generated.

```bash
python scripts/analyze_run.py /path/to/run --fields p phi \
  --plots surface kymograph --kymograph-y -0.5 \
  --probe 0,-0.51 --include-solid-pressure \
  --probe-line -0.5 \
  --probe-circle 0.4,-0.6,0.08
```

Run `python scripts/analyze_run.py --help` for all command-line options.

## Grid convergence

Run a convergence study against a base directory containing resolution
subdirectories such as `256`, `512`, `1280`, and `2520`:

```bash
python scripts/grid_convergence.py /path/to/convergence-results
```

The convergence resolutions, comparison frames, and reference grid are
configured near the top of `grid_convergence.py`. Run
`python scripts/grid_convergence.py --help` for command-line options.
