#!/bin/bash
# Simulate, run BEAST inference and make validation graphs.
# Run from the skyline-SRFBD-validation folder:
#   bash pipeline.sh                  # all three setups:
#                                     #   1. four intervals, FOUR_TEMPLATE below
#                                     #   2. one interval, ONE_TEMPLATE below
#                                     #   3. one interval, CHECK_TEMPLATE below
#   bash pipeline.sh one              # one interval only, using CHECK_TEMPLATE
#   bash pipeline.sh two              # four interval, and one interval using ONE_TEMPLATE
#   bash pipeline.sh both             # four analyses: four + one interval, each with
#                                     # fixed clock rates AND with estimated clock rates
#   bash pipeline.sh four             # four intervals only, using FOUR_TEMPLATE
#   bash pipeline.sh four path/to.xml # four intervals only, with a different template
#
# Add --ntrees=N (anywhere on the command line) to simulate N trees instead of 200.
#   bash pipeline.sh one path/to.xml  # one interval only, with a different template
#   bash pipeline.sh submit 3 4 5     # no simulation: submit inference + graphs
#                                     # for existing runs/run_3, run_4, run_5
#
# Add --clock (anywhere on the command line) to estimate clock rates, i.e. use the
# *_clock_rate.xml versions of the four-interval and one-interval templates:
#   bash pipeline.sh two --clock      # four + one interval, clock-rate templates
#   bash pipeline.sh --clock          # all three setups, clock-rate templates for 1 and 2
#
# Only one pipeline.sh can simulate in this folder at a time (simulate.R picks the next
# run number, so two at once would write to the same run). A second call stops with a
# message instead; use 'both' to run the clock and no-clock analyses together.
#
# Finished replicates are moved to /mnt/crocodilian-conditioned-analysis automatically:
# a small mover job per run (auto_move.sh) checks every 10 minutes and moves finished
# replicate folders, leaving a symlink in runs/run_N/inf/. BEAST still writes to /home.
# Graphs start once both the BEAST array and the mover are done. Unfinished or failed
# replicates stay in /home. Add --no-move to turn this off.
# Needs auto_move.sh and move_completed.sh in this folder.
#
# This script finishes once the jobs are submitted; the SLURM jobs keep running
# afterwards. Check progress with:  squeue -u $USER
 
# Created using Claude
 
set -e
shopt -s inherit_errexit 2>/dev/null || true   # make set -e apply inside $(...) too (bash >= 4.4)
 
CLOCK=false
NTREES=200
NTREES_ARGS=()
AUTO_MOVE=true
MOVER_TIME=7-00:00:00   # must outlast the BEAST array; lower it if your partition's limit is shorter
args=()
for a in "$@"; do
    if [[ "$a" == "--clock" ]]; then
        CLOCK=true
    elif [[ "$a" == "--no-move" ]]; then
        AUTO_MOVE=false
    elif [[ "$a" == --ntrees=* ]]; then
        NTREES=${a#--ntrees=}
        if ! [[ "$NTREES" =~ ^[1-9][0-9]*$ ]]; then
            echo "--ntrees must be a positive whole number: got '$NTREES'" >&2
            exit 1
        fi
        NTREES_ARGS=("$a")
    else
        args+=("$a")
    fi
done
set -- "${args[@]}"
 
MODE=${1:-all}
 
FOUR_TEMPLATE_NOCLOCK=templates/ssRanges_inference_template.xml
ONE_TEMPLATE_NOCLOCK=templates/ssRanges_inference_template_one_int.xml
FOUR_TEMPLATE_CLOCK=templates/ssRanges_inference_template_clock_rate.xml
ONE_TEMPLATE_CLOCK=templates/ssRanges_inference_template_one_int_clock_rate.xml
 
if [[ "$CLOCK" == true ]]; then
    FOUR_TEMPLATE=$FOUR_TEMPLATE_CLOCK
    ONE_TEMPLATE=$ONE_TEMPLATE_CLOCK
else
    FOUR_TEMPLATE=$FOUR_TEMPLATE_NOCLOCK
    ONE_TEMPLATE=$ONE_TEMPLATE_NOCLOCK
fi
CHECK_TEMPLATE=${2:-templates/check_single_int.xml}
FOUR_ONLY_TEMPLATE=${2:-$FOUR_TEMPLATE}
 
if [[ "$MODE" != "all" && "$MODE" != "one" && "$MODE" != "two" && "$MODE" != "both" && "$MODE" != "four" && "$MODE" != "submit" ]]; then
    echo "Unknown mode: '$MODE'" >&2
    echo "Usage: bash pipeline.sh [all|one|two|both|four] [inference_template] [--clock] [--ntrees=N] [--no-move]" >&2
    echo "       bash pipeline.sh submit RUN [RUN...]" >&2
    exit 1
fi
if [[ "$CLOCK" == true && ( "$MODE" == "submit" || "$MODE" == "one" || "$MODE" == "both" ) ]]; then
    echo "Note: --clock has no effect with $MODE." >&2
fi
if [[ "$MODE" != "submit" ]]; then
    case "$MODE" in
        all)  templates=("$FOUR_TEMPLATE" "$ONE_TEMPLATE" "$CHECK_TEMPLATE") ;;
        one)  templates=("$CHECK_TEMPLATE") ;;
        two)  templates=("$FOUR_TEMPLATE" "$ONE_TEMPLATE") ;;
        four) templates=("$FOUR_ONLY_TEMPLATE") ;;
        both) templates=("$FOUR_TEMPLATE_NOCLOCK" "$ONE_TEMPLATE_NOCLOCK"
                         "$FOUR_TEMPLATE_CLOCK" "$ONE_TEMPLATE_CLOCK") ;;
    esac
    for tpl in "${templates[@]}"; do
        if [[ ! -f "$tpl" ]]; then
            echo "Inference template not found: $tpl" >&2
            exit 1
        fi
    done
fi
 
# Always use the same R and package library, whatever conda env or module is active.
# Packages in ~/Rlibs were built with the system R 4.5.2; a different R can't load them.
# Any R_LIBS_USER from ~/.bashrc is ignored on purpose. To use something else:
#   RSCRIPT=/other/Rscript PIPELINE_RLIBS=~/Rlibs/other bash pipeline.sh ...
RSCRIPT=${RSCRIPT:-/usr/bin/Rscript}
export R_LIBS_USER=${PIPELINE_RLIBS:-$HOME/Rlibs}
unset R_LIBS
if [[ ! -x "$RSCRIPT" ]]; then
    echo "R not found at $RSCRIPT (set RSCRIPT=/path/to/Rscript)" >&2
    exit 1
fi
echo "Using $("$RSCRIPT" --version 2>&1 | head -n 1) at $RSCRIPT, packages from $R_LIBS_USER" >&2
if ! "$RSCRIPT" -e 'for (p in c("ape", "beastio", "geiger")) suppressPackageStartupMessages(library(p, character.only = TRUE))' >/dev/null 2>/tmp/pipeline_rcheck_$$; then
    echo "R packages failed to load with this R:" >&2
    cat /tmp/pipeline_rcheck_$$ >&2
    rm -f /tmp/pipeline_rcheck_$$
    exit 1
fi
rm -f /tmp/pipeline_rcheck_$$
 
if [[ "$AUTO_MOVE" == true ]]; then
    for f in auto_move.sh move_completed.sh; do
        if [[ ! -f "$f" ]]; then
            echo "$f not found in this folder (needed to move finished runs; or add --no-move)" >&2
            exit 1
        fi
    done
fi
 
mkdir -p runs/slurm_logs
 
# Lock: only one pipeline.sh may simulate here at a time. The lock is released
# automatically when this script exits (i.e. once all jobs are submitted).
if [[ "$MODE" != "submit" ]] && command -v flock >/dev/null 2>&1; then
    exec 9> runs/.pipeline.lock
    if ! flock -n 9; then
        echo "Another pipeline.sh is already simulating in this folder." >&2
        echo "Wait until it has submitted its jobs, or use 'bash pipeline.sh both' to run" >&2
        echo "the clock and no-clock analyses together." >&2
        exit 1
    fi
fi
 
# The run simulate.R just wrote to is always the highest-numbered run_NUM
# (overwrite = FALSE creates highest + 1; overwrite = TRUE reuses the highest).
latest_run() {
    ls -1 runs | grep -E '^run_[0-9]+$' | sed 's/^run_//' | sort -n | tail -n 1
}
 
# For one run, submit two chained jobs:
#   1. BEAST inference (array job)
#   2. make graphs, once every array task has finished (afterany: also runs if some failed;
#      the graphing script reads logs directly from runs/run_NUM/inf/ and skips missing ones)
# If either sbatch call fails, the script stops with an error message.
submit_run() {
    local run=$1
    local logs="runs/run_${run}/slurm_logs"
    mkdir -p "$logs"
 
    local ntasks
    if [[ ! -d "runs/run_${run}/inf" ]]; then
        echo "run_${run}: no inf/ folder" >&2
        exit 1
    fi
    # count replicate folders, including ones already moved to /mnt (symlinks)
    ntasks=$(find "runs/run_${run}/inf" -mindepth 1 -maxdepth 1 \( -type d -o -type l \) \
             ! -name '*.moving' | wc -l)
 
    local inf_job plot_job move_job="" deps
    if ! inf_job=$(sbatch --parsable --array=1-"$ntasks" run_BEAST_inferences.sh "$run"); then
        echo "run_${run}: inference submission FAILED" >&2
        exit 1
    fi
    inf_job=${inf_job%%;*}   # strip cluster name if present
    deps="afterany:${inf_job}"
 
    # mover: moves finished replicates to /mnt while the array runs (see auto_move.sh)
    if [[ "$AUTO_MOVE" == true ]]; then
        if move_job=$(sbatch --parsable \
               --job-name="move_${run}" \
               --time="$MOVER_TIME" --mem=1000M --cpus-per-task=1 \
               --output="$logs/move-%j.out" \
               --error="$logs/move-%j.err" \
               auto_move.sh "$run" "$inf_job"); then
            move_job=${move_job%%;*}
            deps="${deps}:${move_job}"
        else
            echo "run_${run}: mover submission FAILED - inference still submitted; move later with move_completed.sh" >&2
            move_job=""
        fi
    fi
 
    if ! plot_job=$(sbatch --parsable \
           --dependency="$deps" \
           --job-name="plots_${run}" \
           --time=04:00:00 --mem=8000M \
           --output="$logs/plots-%j.out" \
           --error="$logs/plots-%j.err" \
           --wrap="R_LIBS_USER='${R_LIBS_USER}' '${RSCRIPT}' validation_plots.R ${run}"); then
        echo "run_${run}: graphing submission FAILED" >&2
        exit 1
    fi
    plot_job=${plot_job%%;*}
 
    echo "run_${run}: inference ${inf_job}${move_job:+, mover ${move_job}} -> graphs ${plot_job}"
}
 
# Simulate one setup, submit its jobs, and print the run number.
# Usage: simulate_and_submit LABEL [simulate.R arguments...]
# Progress messages go to stderr so that only the run number is captured.
simulate_and_submit() {
    local label=$1; shift
    local before run
    before=$(latest_run)
    "$RSCRIPT" simulate.R "${NTREES_ARGS[@]}" "$@" >&2
    run=$(latest_run)
    if [[ -n "$before" && "$run" == "$before" ]]; then
        echo "WARNING: simulate.R wrote to the existing run_${run} (overwrite = TRUE?)" >&2
    fi
    echo "${label}: run_${run}" >&2
    submit_run "$run" >&2
    echo "$run"
}
 
if [[ "$MODE" == "submit" ]]; then
    shift
    if [[ $# -eq 0 ]]; then
        echo "Usage: bash pipeline.sh submit RUN [RUN...]" >&2
        exit 1
    fi
    for run in "$@"; do
        run=${run#run_}   # accept "3" or "run_3"
        if [[ ! -d "runs/run_${run}" ]]; then
            echo "No such run: runs/run_${run}" >&2
            exit 1
        fi
        submit_run "$run"
    done
    echo "$(date '+%Y-%m-%d %H:%M')  resubmitted=$(printf 'run_%s ' "${@#run_}")" >> runs/pipeline_runs.txt
    echo "All jobs submitted - they keep running after this script exits. Check with: squeue -u \$USER"
    exit 0
fi
 
if [[ "$MODE" == "one" ]]; then
    RUN_CHECK=$(simulate_and_submit "One interval (template: $CHECK_TEMPLATE)" \
                --times=0 --inference_template="$CHECK_TEMPLATE")
 
    echo "$(date '+%Y-%m-%d %H:%M')  one_interval_check=run_${RUN_CHECK}  template=${CHECK_TEMPLATE}" >> runs/pipeline_runs.txt
    echo "Run number saved to runs/pipeline_runs.txt"
    echo "Graphs will appear in runs/run_${RUN_CHECK}/figures/"
elif [[ "$MODE" == "four" ]]; then
    RUN_FOUR=$(simulate_and_submit "Four intervals (template: $FOUR_ONLY_TEMPLATE)" \
               --inference_template="$FOUR_ONLY_TEMPLATE")
 
    echo "$(date '+%Y-%m-%d %H:%M')  clock=${CLOCK}  ntrees=${NTREES}  four_intervals=run_${RUN_FOUR}  four_template=${FOUR_ONLY_TEMPLATE}" >> runs/pipeline_runs.txt
    echo "Run number saved to runs/pipeline_runs.txt"
    echo "Graphs will appear in runs/run_${RUN_FOUR}/figures/"
elif [[ "$MODE" == "both" ]]; then
    # fixed clock rates
    RUN_FOUR=$(simulate_and_submit "Four intervals, fixed clock (template: $FOUR_TEMPLATE_NOCLOCK)" \
               --inference_template="$FOUR_TEMPLATE_NOCLOCK")
    RUN_ONE=$(simulate_and_submit "One interval, fixed clock (template: $ONE_TEMPLATE_NOCLOCK)" \
              --times=0 --inference_template="$ONE_TEMPLATE_NOCLOCK")
    # estimated clock rates
    RUN_FOUR_CLOCK=$(simulate_and_submit "Four intervals, estimated clock (template: $FOUR_TEMPLATE_CLOCK)" \
                     --inference_template="$FOUR_TEMPLATE_CLOCK")
    RUN_ONE_CLOCK=$(simulate_and_submit "One interval, estimated clock (template: $ONE_TEMPLATE_CLOCK)" \
                    --times=0 --inference_template="$ONE_TEMPLATE_CLOCK")
 
    echo "$(date '+%Y-%m-%d %H:%M')  clock=false  four_intervals=run_${RUN_FOUR}  one_interval=run_${RUN_ONE}  four_template=${FOUR_TEMPLATE_NOCLOCK}  one_template=${ONE_TEMPLATE_NOCLOCK}" >> runs/pipeline_runs.txt
    echo "$(date '+%Y-%m-%d %H:%M')  clock=true  four_intervals=run_${RUN_FOUR_CLOCK}  one_interval=run_${RUN_ONE_CLOCK}  four_template=${FOUR_TEMPLATE_CLOCK}  one_template=${ONE_TEMPLATE_CLOCK}" >> runs/pipeline_runs.txt
    echo "Run numbers saved to runs/pipeline_runs.txt"
    echo "Fixed clock:     graphs in runs/run_${RUN_FOUR}/figures/ and runs/run_${RUN_ONE}/figures/"
    echo "Estimated clock: graphs in runs/run_${RUN_FOUR_CLOCK}/figures/ and runs/run_${RUN_ONE_CLOCK}/figures/"
else
    # 1. four intervals (simulate.R defaults, template passed explicitly)
    RUN_FOUR=$(simulate_and_submit "Four intervals (template: $FOUR_TEMPLATE)" \
               --inference_template="$FOUR_TEMPLATE")
 
    # 2. one interval
    RUN_ONE=$(simulate_and_submit "One interval (template: $ONE_TEMPLATE)" \
              --times=0 --inference_template="$ONE_TEMPLATE")
 
    if [[ "$MODE" == "all" ]]; then
        # 3. one interval, check_single_int template
        RUN_CHECK=$(simulate_and_submit "One interval (template: $CHECK_TEMPLATE)" \
                    --times=0 --inference_template="$CHECK_TEMPLATE")
 
        echo "$(date '+%Y-%m-%d %H:%M')  clock=${CLOCK}  four_intervals=run_${RUN_FOUR}  one_interval=run_${RUN_ONE}  one_interval_check=run_${RUN_CHECK}  four_template=${FOUR_TEMPLATE}  one_template=${ONE_TEMPLATE}  check_template=${CHECK_TEMPLATE}" >> runs/pipeline_runs.txt
        echo "Run numbers saved to runs/pipeline_runs.txt"
        echo "Graphs will appear in runs/run_${RUN_FOUR}/figures/, runs/run_${RUN_ONE}/figures/ and runs/run_${RUN_CHECK}/figures/"
    else
        echo "$(date '+%Y-%m-%d %H:%M')  clock=${CLOCK}  four_intervals=run_${RUN_FOUR}  one_interval=run_${RUN_ONE}  four_template=${FOUR_TEMPLATE}  one_template=${ONE_TEMPLATE}" >> runs/pipeline_runs.txt
        echo "Run numbers saved to runs/pipeline_runs.txt"
        echo "Graphs will appear in runs/run_${RUN_FOUR}/figures/ and runs/run_${RUN_ONE}/figures/"
    fi
fi
 
echo "All jobs submitted - they keep running after this script exits. Check with: squeue -u \$USER"