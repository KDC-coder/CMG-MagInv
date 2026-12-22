#!/bin/sh
# Screen the M1 parameters or run one inversion with the reference pair.
set -eu
export LC_ALL=C
die() { echo "ERROR: $*" >&2; exit 1; }
usage='Usage: sh run.sh synthetic|field [A|B|C|reset|screen] [1|2|3] [new-output-directory]'
case "${1:-}" in
    -h|--help) echo "$usage"; exit 0 ;;
    synthetic) beta=30; prefix=''; input=../02_Data/Synthetic ;;
    field) beta=500; prefix=field-; input=../02_Data/Field ;;
    *) die "$usage" ;;
esac
[ "$#" -le 4 ] || die "$usage"
survey=$1
method=${2:-C}
default=1
if [ "$method" = reset ]; then default=3; fi
levels=${3:-$default}
out=${4:-../03_Results/Runs/$survey-$method-M$levels}
case "$levels" in 1|2|3) ;; *) die "$usage" ;; esac
case "$method" in
    A) mode=conventional-$survey ;;
    B) mode=${prefix}cmg-model ;;
    C) mode=${prefix}cmg-triquadric ;;
    screen) [ "$levels" = 1 ] || die "Screening requires one level."
            mode=screen ;;
    reset) [ "$levels" = 3 ] || die "The reset control requires three levels."
           mode=${prefix}cmg-last-model ;;
    *) die "$usage" ;;
esac
threads=${CMG_THREADS:-8}
case "$threads" in 0*|*[!0-9]*) die "CMG_THREADS must be a positive integer." ;; esac

CDPATH='' cd -P -- "$(dirname -- "$0")"
if [ -e "$out" ] || [ -L "$out" ]; then die "Choose a new output directory. Already exists: $out"; fi
if [ "$survey" = field ]; then
    for axis in X Y Z; do
        grid=$input/${axis}dem.csv
        [ -s "$grid" ] || die "Missing $grid. See ../README.md."
    done
fi
for tool in sha256sum awk make; do
    command -v "$tool" >/dev/null || die "Missing $tool. See ../README.md."
done

# Check the common sources and only the selected survey, including its DEM if applicable.
awk -v input="$input/" '$2 ~ /\.f90$/ || index($2,input)==1' inputs.sha256 |
    sha256sum --check --quiet - ||
    die "Inputs differ from the $survey reference. Check inputs.sha256 and any field DEM."

mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out"
mkdir -- "$out/build"
cp -- Makefile magnetic_ops.f90 terrain.f90 inversion.f90 "$out/build/"
if [ "$method" = screen ]; then
    cp -- screen.f90 "$out/build/"
    target=mag_screen
    set -- "$survey" "$input" "$out" "$beta"
else
    cp -- synthetic_metrics.f90 main.f90 "$out/build/"
    target=mag_cmg
    params=$out/selected_parameters.txt
    cp -- "$input/parameters.txt" "$params"
    set -- "$mode" "$levels" "$input" "$out" "$params" "$beta"
fi
(cd "$out/build" && make --no-print-directory "$target")
export OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_STACKSIZE=128M
export OMP_NUM_THREADS=$threads MKL_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=$threads
echo "Running $survey $method on $levels grid(s). See $out/solver.log"
if ! "$out/build/$target" "$@" > "$out/solver.log" 2>&1; then
    tail -n 20 -- "$out/solver.log" >&2
    die "The solver failed. Inspect $out/solver.log."
fi

if [ "$method" = screen ]; then
    [ -s "$out/selected_parameters.txt" ] || die "No admissible trial in $out."
    cat "$out/trials.csv"
    exit 0
fi

# A successful process exit can still mean that an iteration limit was reached.
awk -F, -v levels="$levels" '
    NR > 1 {
        printf "M%s %s cells, ADMM %s, CGNR %s, WRMS %s, %s\n", $3,$7,$17,$18,$13,$20
        if (NF!=27 || $3!=NR-1 || $19!=0 || $20!="converged") bad=1
    }
    END {exit (bad || NR!=levels+1)}
' "$out/level_statistics.csv" || die "Check convergence in $out/level_statistics.csv."
