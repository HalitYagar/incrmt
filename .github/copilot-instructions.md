# Copilot instructions

## Project
IncRMT is a C++ implementation of the incompressible reference map technique for fluid–structure interaction. This is a research-code fork; consult `README.md` for project background, dependencies, and detailed examples.

## Build environment
- On Windows, use a **Cygwin Bash terminal**, not PowerShell or Command Prompt.
  The build and run scripts use Bash, GNU Make, and Unix utilities. Run commands
  from the `incrmt` repository root. In Cygwin, `C:\path\to\workspace` maps
  to `/cygdrive/c/path/to/workspace`.
- The sibling repositories `tgmg` and `utils-gp` and the shared `config.mk` are
  expected in the parent directory. Check that `../config.mk` exists before
  building. If it is missing, create it from the Windows/Cygwin template:
  `cp config/config.mk.win_cw ../config.mk`. Do not overwrite an existing
  shared config without checking it first.
- Check the checkout and required commands before building:
  `test -d ../tgmg && test -d ../utils-gp && test -f ../config.mk`
  and `command -v make g++ perl gnuplot ffmpeg`.
- The shared config selects `g++ -fopenmp`; Cygwin therefore needs the C++
  compiler with OpenMP support and GNU Make. The plotting/movie workflow also
  needs Perl, Gnuplot, FFmpeg, and the `utils-gp` programs. Ensure these
  commands are available in the Cygwin `PATH` before building or rendering.
  In particular, `gnuplot_movie.pl` invokes a command named `gnuplot`; a
  `gnuplot-base.exe` binary without that command name is not sufficient.
- Build the project and its sibling dependencies from the repository root:
  `make`. The top-level Makefile builds `utils-gp`, the TGMG library, levelset,
  and the IncRMT executables. Use `make clean && make` only when a clean rebuild
  is actually needed.

## Running configurable simulations
- Config files have one `[simulation]` section followed by one or more
  `[object]` sections. Existing examples include `sims/default.cfg`,
  `sims/circ-move.cfg`, `sims/circle-right-triangle.cfg`, and
  `sims/thin-rect-circle.cfg`.
- Validate a config without starting a simulation:
  `./fconfig --validate sims/<name>.cfg`
- To run and generate plots/video from the available frames:
  `./run_simulation.sh sims/<name>.cfg`
- `run_simulation.sh` sets `OMP_NUM_THREADS=16`, creates
  `output/run_<timestamp>/`, and starts the work detached. The initial command
  only reports the PID and paths; it does not mean the run has finished. Check
  `output/run_<timestamp>/run.log` with
  `tail -f output/run_<timestamp>/run.log`. The run directory contains the
  copied config, log, PID file, simulation `.odr` data, and (when rendering
  succeeds) a `_w.mov` video. A failed or interrupted simulation may still
  produce a video from partial frames; inspect the log and frame count before
  interpreting it as a complete run.
- For a foreground simulation without automatic plotting, use
  `OMP_NUM_THREADS=16 ./fconfig sims/<name>.cfg [output-directory]`. The
  optional directory is where `fconfig` creates `<output_name>.odr`; it must
  not already contain that output directory. To render manually, run
  `./gnuplot_movie.pl -t -u <output-directory>/<output_name>.odr w -10 10`.
- To run from a different shell, first open Cygwin Bash and change directory
  to this repository. Do not invoke `run_simulation.sh` directly from
  PowerShell; its Bash syntax and Unix tools require Cygwin.

## Making changes
- Keep changes focused and preserve existing behavior unless the request calls for a behavior change.
- For config-related changes, check `config.cc` and `config.hh`; keep parsing and validation consistent.
- For simulation behavior, consult `README.md`’s code-structure section and the relevant C++ implementation before editing.
- Validate affected configs and run the narrowest relevant build or test. Do not claim a build or simulation succeeded unless it was actually run.