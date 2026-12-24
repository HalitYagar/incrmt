#!/usr/bin/env bash
set -uo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd -- "$script_dir/.." && pwd)
output_root="$repo_root/output"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    echo "Usage: $0 [OUTPUT_DIR] [pressure_probes.py options...]"
    echo "Runs pressure-probe analysis on each immediate child with one .odr directory."
    echo "Uses winpython, python, or python3; set PYTHON to choose explicitly."
    exit 0
fi

if [[ $# -gt 0 && "$1" != -* ]]; then
    output_root=$1
    shift
fi

if [[ ! -d "$output_root" ]]; then
    echo "Output directory not found: $output_root" >&2
    exit 1
fi
output_root=$(cd -- "$output_root" && pwd)

for argument in "$@"; do
    if [[ "$argument" == "--output-dir" || "$argument" == --output-dir=* ]]; then
        echo "Do not pass --output-dir; results are saved in each run's analysis directory." >&2
        exit 2
    fi
done

if [[ -n "${PYTHON:-}" ]]; then
    python_command=$PYTHON
elif command -v winpython >/dev/null 2>&1; then
    python_command=winpython
elif command -v python >/dev/null 2>&1; then
    python_command=python
elif command -v python3 >/dev/null 2>&1; then
    python_command=python3
else
    echo "No Python command found; set PYTHON to the desired interpreter." >&2
    exit 127
fi
if ! command -v "$python_command" >/dev/null 2>&1; then
    echo "Python command not found: $python_command." >&2
    exit 127
fi
resolved_python_command=$(command -v "$python_command")
windows_python=false
case "$python_command:$resolved_python_command" in
    *.exe:*|*.EXE:*|*:*\.exe|*:*\.EXE)
        windows_python=true
        ;;
esac

pressure_script="$script_dir/pressure_probes.py"
if [[ "$windows_python" == true ]]; then
    if ! command -v cygpath >/dev/null 2>&1; then
        echo "cygpath is required when using a Windows Python executable." >&2
        exit 127
    fi
    pressure_script=$(cygpath -aw "$pressure_script") || exit 1
fi

shopt -s nullglob
run_count=0
failure_count=0
for run_dir in "$output_root"/*; do
    [[ -d "$run_dir" ]] || continue
    odr_dirs=("$run_dir"/*.odr)
    if [[ ${#odr_dirs[@]} -eq 0 ]]; then
        echo "Skipping $run_dir (no .odr directory)." >&2
        continue
    fi
    if [[ ${#odr_dirs[@]} -ne 1 ]]; then
        echo "Skipping $run_dir (expected one .odr directory, found ${#odr_dirs[@]})." >&2
        failure_count=$((failure_count + 1))
        continue
    fi

    run_count=$((run_count + 1))
    echo "Analyzing $run_dir"
    run_argument=$run_dir
    if [[ "$windows_python" == true ]]; then
        run_argument=$(cygpath -aw "$run_dir") || {
            echo "Could not convert run path to Windows format: $run_dir" >&2
            failure_count=$((failure_count + 1))
            continue
        }
    fi
    if "$python_command" "$pressure_script" "$run_argument" "$@"; then
        echo "Completed $run_dir"
    else
        status=$?
        echo "Failed $run_dir (exit $status)." >&2
        failure_count=$((failure_count + 1))
    fi
done

if [[ $run_count -eq 0 ]]; then
    echo "No run folders containing a single .odr directory were found in $output_root." >&2
    exit 1
fi

echo "Processed $run_count run folder(s); $failure_count failed."
if [[ $failure_count -gt 0 ]]; then
    exit 1
fi
