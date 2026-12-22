#!/usr/bin/env bash
#SBATCH --job-name=cmg-maginv
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=cmg-%A_%a.log

# One allocation per survey. All three rounds and the control run sequentially on its node.
if [ -z "$BASH_VERSION" ]; then exec bash "$0" "$@"; fi
set -eo pipefail
export LC_ALL=C
die(){ echo "ERROR: $*" >&2; exit 1; }
preview=0
if [[ ${1:-} == plan ]]; then preview=1; shift; fi
mode=paired
usage='Usage: sh work.sh [plan] [synthetic|field|both]'
[[ $# -le 1 ]] || die "$usage"
selection=${1:-auto}
if [[ -z ${SLURM_ARRAY_TASK_ID:-} ]]; then
    cd -- "$(dirname -- "$0")"
else
    cd -- "${SLURM_SUBMIT_DIR:?Submit from 01_Fortran}"
    # Direct sbatch uses the declared array. The wrapper passes an explicit selection.
    if [[ $selection == auto ]]; then
        selection=both
        if [[ ${SLURM_ARRAY_TASK_COUNT:-2} == 1 ]]; then
            if [[ $SLURM_ARRAY_TASK_ID == 0 ]]; then selection=synthetic; else selection=field; fi
        fi
    fi
fi
root=$PWD
dem_help='Prepare the terrain as described in ../README.md.'
if [[ $selection == auto ]]; then
    selection=synthetic
    for f in ../02_Data/Field/{X,Y,Z}dem.csv; do
        if [[ -e $f || -L $f ]]; then selection=both; break; fi
    done
    if [[ $selection == synthetic ]]; then echo "No local DEM. Selecting synthetic only. $dem_help"; fi
fi
case "$selection" in
    synthetic) tasks=(0); indices=0;;
    field) tasks=(1); indices=1;;
    both) selection=both; tasks=(0 1); indices=0-1;;
    *) die "$usage";;
esac
if [[ $selection != synthetic ]]; then
    for f in ../02_Data/Field/{X,Y,Z}dem.csv; do
        [[ -s $f ]] || die "Missing or empty $f. $dem_help"
    done
fi
# Only the selected surveys require matching reference inputs.
command -v sha256sum >/dev/null || die 'Install GNU coreutils.'
awk -v survey="$selection" '
    survey=="both" || $2 ~ /\.f90$/ || index(tolower($2),"../02_data/" survey "/")==1
' inputs.sha256 | sha256sum --check --quiet - || die "Inputs differ from the $selection reference. Check inputs.sha256."
methods=(conventional cmg-model cmg-triquadric)
select_task(){
    task=$1
    case "$task" in
        0) kind=synthetic; input=../02_Data/Synthetic; beta=30; reset_mode=cmg-last-model;;
        1) kind=field; input=../02_Data/Field; beta=500; reset_mode=field-cmg-last-model;;
        *) die 'Expected array task 0 (synthetic) or 1 (field).';;
    esac
    par=$input/parameters.txt
}
check_input(){
    local f
    local files=(grid.txt observations.txt)
    if [[ $kind == synthetic ]]; then files+=(bodies.txt); else files+=(Xdem.csv Ydem.csv Zdem.csv); fi
    for f in "${files[@]}"; do [[ -s $input/$f ]] || die "Missing $input/$f"; done
    for f in magnetic_ops terrain inversion synthetic_metrics main; do [[ -s $f.f90 ]] || die "Missing $f.f90"; done
    [[ -s $par ]] || die "Missing $par"
    awk -v b="$beta" '
        NR==1 {if(NF!=3)exit 1; for(j=1;j<=3;j++){n[j]=$j;if(n[j]<=0)exit 1}}
        NR>=2 && NR<=4 {v=($2-$1)/n[NR-1]-b; if(v>1e-8 || v< -1e-8)exit 1}
        END{if(NR<7)exit 1}' "$input/grid.txt" || die "Coarse mesh differs from the one used for screening."
    awk 'NR!=1||NF!=2||$1+0<=0||$2+0<=0 {exit 1} END{if(NR!=1)exit 1}' "$par" || die "Invalid screened parameters in $par."
}
select_run(){
    method=${methods[($1+$2-2)%3]}
    case "$method" in
        conventional) solver_mode=conventional-$kind;;
        cmg-model|cmg-triquadric)
            solver_mode=$method
            if [[ $kind == field ]]; then solver_mode=field-$method; fi;;
        *) die "Unexpected method $method";;
    esac
}
# The plan and the actual run use the same order, with no background jobs.
run_rounds(){
    local round position folder
    for round in 1 2 3; do
        folder=$out/repeat-$round
        if ((!preview)); then mkdir -- "$folder"; fi
        for position in 1 2 3; do
            select_run "$round" "$position"
            if ((preview)); then
                printf '  repeat-%s/%s  %s\n' "$round" "$method" "$solver_mode"
            else
                run_one "$folder/$method" "$round" "$position"
            fi
        done
    done
}
if ((preview)); then
    out=.
    for item in "${tasks[@]}"; do
        select_task "$item"; check_input
        printf 'Task %s %s beta=%s m  lambda rho: %s\n' "$task" "$kind" "$beta" "$(<"$par")"
        run_rounds
        echo "  last-transfer   $reset_mode (untimed control)"
    done
    echo "Selection $selection, Slurm array $indices. ABC -> BCA -> CAB -> control on one node per survey."
    echo "Timed inversions: $((9*${#tasks[@]})). Controls: ${#tasks[@]}. No submission."
    exit 0
fi
if [[ -z ${SLURM_ARRAY_TASK_ID:-} ]]; then
    [[ -z ${SLURM_JOB_ID:-} ]] || die 'Submit from the cluster login node.'
    for item in "${tasks[@]}"; do select_task "$item"; check_input; done
    command -v sbatch >/dev/null || die 'Run on the cluster login node.'
    exec sbatch --array="$indices" work.sh "$selection"
fi
select_task "$SLURM_ARRAY_TASK_ID"
[[ $selection == both || $selection == "$kind" ]] || die 'Array task does not match the requested survey.'
check_input
id=${SLURM_ARRAY_JOB_ID:?Missing array id}
[[ $id =~ ^[0-9]+$ ]] || die 'Invalid array job id'
# Supply the compiler environment when submitting the job.
set -euo pipefail
export LC_ALL=C OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_STACKSIZE=128M
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=$OMP_NUM_THREADS OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS
ulimit -s unlimited
node=${SLURMD_NODENAME:-${HOSTNAME:-unknown}}
[[ -n $node && $node != unknown ]] || die 'Missing node name'
cpu=unknown
if [[ -r /proc/cpuinfo ]]; then
    cpu=$(awk -F': *' '/^model name[[:space:]]*:/ {print $2;exit}' /proc/cpuinfo)
fi
fc=${FC:-}
if [[ -z $fc ]]; then
    for c in ifort ifx gfortran; do
        if command -v "$c" >/dev/null; then fc=$c; break; fi
    done
fi
case "${fc##*/}" in
    ifort) flags=(-O3 -fp-model precise -qopenmp -heap-arrays); libs=(-mkl);;
    ifx) flags=(-O3 -fp-model precise -qopenmp -heap-arrays); libs=(-qmkl);;
    gfortran) flags=(-O3 -fopenmp -ffree-line-length-none); libs=(-llapack -lblas);;
    *) die 'Load ifort/ifx with MKL or gfortran with BLAS and LAPACK.';;
esac
runs=$root/../03_Results/Runs
out=$runs/$id/$kind
mkdir -p -- "$runs/$id"
mkdir -- "$out" || die "Refusing to overwrite $out"
trap 'echo "Failure in $kind at line $LINENO. Existing output retained in $out." >&2' ERR
build=$out/build
mkdir "$build"
cp magnetic_ops.f90 terrain.f90 inversion.f90 synthetic_metrics.f90 main.f90 "$build/"
cp "$par" "$out/parameters.txt"
cp inputs.sha256 "$out/"
cp work.sh "$out/"
printf '%s\n' "$mode" > "$out/run_mode.txt"
printf '%s\n' "$selection" > "$out/selection.txt"
echo "Job $id task $task  $kind  node $node  compiler $fc  beta $beta m  mode $mode  cpu $cpu"
(
    cd "$build"
    "$fc" "${flags[@]}" magnetic_ops.f90 terrain.f90 inversion.f90 synthetic_metrics.f90 main.f90 -o mag_cmg "${libs[@]}"
)
printf 'round,position,method,level_1,level_2,level_3\n' > "$out/progress.csv"
bad=0
run_one(){
    local dest=$1 order=$2 pos=$3 suffix stage status
    local -a states=()
    mkdir -- "$dest"
    cp "$out/parameters.txt" "$dest/selected_parameters.txt"
    printf 'survey=%s\nmethod=%s\nnode=%s\nthreads=%s\ncompiler=%s\nbeta_m=%s\nround=%s\nposition=%s\nslurm_job_id=%s\n' \
        "$kind" "$method" "$node" "$OMP_NUM_THREADS" "$fc" "$beta" "$order" "$pos" "${SLURM_JOB_ID:-$id}" > "$dest/run_info.txt"
    awk '{print "lambda=" $1; print "rho=" $2}' "$out/parameters.txt" >> "$dest/run_info.txt"
    printf 'cpu=%s\nmode=%s\narray_task_id=%s\narray_job_id=%s\nwrms_role=diagnostic\n' \
        "$cpu" "$mode" "$task" "$id" >> "$dest/run_info.txt"
    printf 'Starting %s %s %s (beta=%s m)\n' "$kind" "$order" "$method" "$beta"
    if ! "$build/mag_cmg" "$solver_mode" 3 "$root/$input" "$dest" "$dest/selected_parameters.txt" "$beta" \
                 > "$dest/solver.log" 2>&1; then
        tail -n 25 "$dest/solver.log" >&2
        die "Numerical or system error: $dest"
    fi
    for suffix in '' _l2 _l3; do
        for stage in "iteration_history$suffix.csv" "Inverse_solution_magnetic$suffix.txt" "survey$suffix.txt" \
                     "basic_data$suffix.txt" "optimality$suffix.csv" "status$suffix.txt"; do
            [[ -s $dest/$stage ]] || die "Missing $dest/$stage"
        done
        status=$(tr -d '[:space:]' < "$dest/status$suffix.txt")
        case "$status" in
            converged) ;;
            max_iterations) bad=1;;
            *) die "Unexpected solver status: $status";;
        esac
        states+=("$status")
    done
    awk -F, -v b="$beta" 'NR==1{next} {k=2^(NR-2)
      if(NF!=8 || $1!=NR-1 || $2!=b)exit 1
      for(j=3;j<=5;j++)if(($j+0)!=b/k || ($(j+3)+0)!=k)exit 1}
      END{if(NR!=4)exit 1}' "$dest/tv_scaling.csv" || die "Invalid beta/h in $dest"
    awk -F, -v threads="$OMP_NUM_THREADS" 'NR>1 && (NF!=27 || $3!=NR-1 || $9!=threads){exit 1} END{if(NR!=4)exit 1}' \
        "$dest/level_statistics.csv" || die "Invalid level statistics in $dest"
    if awk -F, 'NR>1 && $19+0>0{hit=1} END{exit !hit}' "$dest/level_statistics.csv"; then
        echo "CGNR reached the iteration cap above tolerance in $dest. Check level_statistics.csv." >&2
        bad=1
    fi
    if [[ $kind == synthetic ]]; then
        for stage in synthetic_metrics synthetic_metrics_initial synthetic_iou synthetic_iou_initial; do
            [[ -s $dest/$stage.csv ]] || die "Missing $dest/$stage.csv"
        done
    fi
    printf '%s,%s,%s,%s,%s,%s\n' "$order" "$pos" "$method" "${states[@]}" >> "$out/progress.csv"
    tail -n 1 "$out/progress.csv"
    if [[ $order != control ]]; then : > "$dest/FINISHED"; fi
}
run_control(){
    local extra complete file bytes
    # Outside all timing pairs. Compare all nine final M2 fields and only the initial M3 model.
    method=cmg-last-model; solver_mode=$reset_mode
    extra=$out/last-transfer
    run_one "$extra" control 1
    complete=$out/repeat-1/cmg-triquadric
    echo 'state,components,max_abs_difference,relative_l2,matched' > "$extra/transfer_check.csv"
    for file in state_l2.bin state_l3_I.bin; do
        bytes=$(wc -c < "$complete/$file")
        ((bytes>0 && bytes%72==0 && bytes==$(wc -c < "$extra/$file"))) || die 'Invalid transfer state size.'
        if [[ $file == state_l3_I.bin ]]; then bytes=$((bytes/9)); fi
        if cmp -s -n "$bytes" "$complete/$file" "$extra/$file"; then
            echo "$file,$((bytes/8)),0,0,1" >> "$extra/transfer_check.csv"
        else
            echo "$file,$((bytes/8)),,,0" >> "$extra/transfer_check.csv"
            echo 'Transfer validation failed. Do not use the reset comparison.' >&2
            bad=1
        fi
    done
    : > "$extra/FINISHED"
}
run_rounds
run_control
if ((bad)); then
    : > "$out/REVIEW"
    echo "Check $out/progress.csv before using results. Inspect the ADMM residuals, CGNR and transfer checks." >&2
    exit 3
fi
# Time A on M3 alone. For B and C include setup, all three grids and both transfers.
# Report the median of the three paired time ratios. The field table includes only A and C.
table=Table3.csv
if [[ $kind == field ]]; then table=Table6.csv; fi
awk -F, -v survey="$kind" '
    function median(a,b,c) {
        if ((a-b)*(c-a)>=0) return a
        if ((b-a)*(c-b)>=0) return b
        return c
    }
    FNR==4 {
        r=int(count/3)+1
        count++
        t=($2=="conventional" ? $26 : $27)+0
        if ($1!=survey || $3!=3 || $20!="converged" || t<=0 || (r,$2) in time_s) bad=1
        time_s[r,$2]=t
    }
    END {
        if (count!=9 || bad) exit 1
        split("conventional cmg-model cmg-triquadric",methods," ")
        print "method,round1_s,round2_s,round3_s,median_s,paired_median_speedup,min_speedup,max_speedup"
        for (j=1;j<=3;j++) {
            m=methods[j]
            if (m=="cmg-model" && survey=="field") continue
            for (i=1;i<=3;i++) {
                v[i]=time_s[i,m]
                if (v[i]<=0) exit 1
                speed[i]=time_s[i,"conventional"]/v[i]
                if (i==1 || speed[i]<low) low=speed[i]
                if (i==1 || speed[i]>high) high=speed[i]
            }
            printf "%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",m,v[1],v[2],v[3], \
                median(v[1],v[2],v[3]),median(speed[1],speed[2],speed[3]),low,high
        }
    }
' "$out"/repeat-{1,2,3}/{conventional,cmg-model,cmg-triquadric}/level_statistics.csv > "$out/$table"
: > "$out/DONE"
echo "Finished $kind on $node (3 rounds and control). Paired times: $out/$table"
