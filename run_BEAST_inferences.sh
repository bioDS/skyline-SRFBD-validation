#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --mem=10000M
#SBATCH --cpus-per-task=1
#SBATCH --output=runs/slurm_logs/slurm-%A_%a.out
#SBATCH --error=runs/slurm_logs/slurm-%A_%a.err
#SBATCH --job-name=sranges-validation
#SBATCH --array=1-200
#SBATCH --signal=B:TERM@120

# Usage (from the skyline-SRFBD-validation folder):
#   mkdir -p runs/slurm_logs                  # once; SLURM won't create it
#   sbatch run_inference.sh                   # highest-numbered run in runs/
#   sbatch run_inference.sh 3                 # runs/run_3
#   sbatch --array=1-50 run_inference.sh 3    # different number of trees
#
# All output from BEAST and this script is written to
# runs/run_NUM/slurm_logs/. The files in runs/slurm_logs/ only catch messages
# SLURM itself writes (time-limit or out-of-memory kills) and are deleted
# when empty.
#
# Each task starts its own private Xvfb. Xvfb picks a free display itself
# (-displayfd), so tasks sharing a node can't collide, and it is always shut
# down and its files removed when the task ends, including on time-limit
# (SLURM sends SIGTERM 120 s before the limit, see --signal above).
#
# Two known start-up failures are retried automatically:
#   - "Origin parameter (...) must be larger than tree height": the random starting
#     tree is above the fixed origin. Retried with seed 43, 44, ... up to BEAST_TRIES
#     attempts in total (default 5; pipeline.sh passes it in).
#   - "Likelihood incorrectly calculated" (run stopped before the end): scaling="always"
#     is added to every TreeLikelihood in ssRanges_inference.xml (original kept as
#     ssRanges_inference.xml.noscaling.bak) and the same seed is re-run once, with
#     -beagle_scaling always. Not retried again if it happens with scaling on.
# The log/trees/state files of a failed attempt are deleted before the next one.
# Exit status 3: origin error in every attempt; 4: likelihood error with scaling on.
# Note: after an origin retry the logs are named with the new seed (sRanges.43.log ...).

BASE_DIR="$SLURM_SUBMIT_DIR"
TASK=$SLURM_ARRAY_TASK_ID
FALLBACK_OUT="$BASE_DIR/runs/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.out"
FALLBACK_ERR="$BASE_DIR/runs/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.err"

if [ -n "$1" ]; then
    RUN_NAME="run_$1"
else
    RUN_NAME=$(ls -1 "$BASE_DIR/runs" | grep -E '^run_[0-9]+$' | sort -V | tail -n 1)
fi
RUN_DIR="$BASE_DIR/runs/$RUN_NAME"

if [ -z "$RUN_NAME" ] || [ ! -d "$RUN_DIR/inf/${TASK}" ]; then
    # still writing to runs/slurm_logs/ here, so this message is kept
    echo "Missing $RUN_DIR/inf/${TASK}" >&2
    exit 1
fi

# from here on, all output goes into the run folder
mkdir -p "$RUN_DIR/slurm_logs"
exec > "$RUN_DIR/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.out" \
    2> "$RUN_DIR/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.err"

echo "Run: $RUN_NAME  Task: $TASK  Node: $(hostname)  Started: $(date)"
cd "$RUN_DIR/inf/${TASK}/"

JAR_PATH="$BASE_DIR/ssr.jar"
VERSION_DIR="$BASE_DIR/Intellij_module_versions"
JAVA="$HOME/skyline/zulu17.54.21-ca-fx-jdk17.0.13-linux_x64/bin/java"

# ---------------------------------------------------------------------------
# Clear X leftovers from earlier jobs on this node: lock files whose process
# is gone, and sockets nothing is listening on. Live servers (including other
# tasks running right now) are never touched.
# ---------------------------------------------------------------------------
for f in /tmp/.X*-lock; do
    [ -e "$f" ] || continue
    pid=$(tr -d ' ' < "$f" 2>/dev/null)
    [ -n "$pid" ] && [ ! -d "/proc/$pid" ] && rm -f "$f" 2>/dev/null
done
live=$(grep -o '/tmp/\.X11-unix/X[0-9]*' /proc/net/unix | sed 's/.*X//' | sort -u)
for s in /tmp/.X11-unix/X*; do
    [ -e "$s" ] || continue
    n=${s##*/X}
    grep -qx "$n" <<< "$live" || rm -f "$s" 2>/dev/null
done

# ---------------------------------------------------------------------------
# Start a private Xvfb; it chooses a free display and reports it on fd 3.
# ---------------------------------------------------------------------------
XVFB_LOG="$RUN_DIR/slurm_logs/xvfb-${SLURM_ARRAY_JOB_ID}_${TASK}.log"
fifo=$(mktemp -u /tmp/xvfb-fifo.XXXXXX) && mkfifo "$fifo"
Xvfb -displayfd 3 -screen 0 1280x1024x24 -nolisten tcp 3>"$fifo" 2>"$XVFB_LOG" &
XVFB_PID=$!
read -r DISPLAY_NUM < "$fifo"
rm -f "$fifo"
if [ -z "$DISPLAY_NUM" ]; then
    echo "Xvfb failed to start, see $XVFB_LOG" >&2
    exit 1
fi
export DISPLAY=":$DISPLAY_NUM"
echo "Xvfb running on display $DISPLAY (pid $XVFB_PID)"

stop_xvfb() {
    kill "$XVFB_PID" 2>/dev/null
    wait "$XVFB_PID" 2>/dev/null
    # Only remove files that still belong to our server, in case another
    # task has already claimed this display number.
    lock="/tmp/.X${DISPLAY_NUM}-lock"
    if [ -f "$lock" ] && [ "$(tr -d ' ' < "$lock")" = "$XVFB_PID" ]; then
        rm -f "$lock" "/tmp/.X11-unix/X${DISPLAY_NUM}"
    fi
}
trap stop_xvfb EXIT

# On SIGTERM (time limit warning or scancel), stop BEAST, then carry on to
# the normal end of the script so logging and cleanup still happen.
GOT_SIGNAL=false
on_signal() {
    echo "Signal received at $(date), stopping BEAST" >&2
    GOT_SIGNAL=true
    kill -TERM "$JAVA_PID" 2>/dev/null
}
trap on_signal TERM INT HUP

# ---------------------------------------------------------------------------
# Retry settings and helpers
# ---------------------------------------------------------------------------
XML=ssRanges_inference.xml
SEED=42
BEAST_TRIES=${BEAST_TRIES:-5}
OUT_FILE="$RUN_DIR/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.out"
ERR_FILE="$RUN_DIR/slurm_logs/slurm-${SLURM_ARRAY_JOB_ID}_${TASK}.err"
ORIGIN_ERROR="must be larger than tree height"
LIKELIHOOD_ERROR="Likelihood incorrectly calculated"
CHAIN_END="End likelihood"   # BEAST prints this when the chain has run to the end
# TreeLikelihood elements, short or full class name, either quote style
TL_SPEC="spec=[\"'](beast\.base\.evolution\.likelihood\.)?TreeLikelihood[\"']"

SCALED=false
grep -Eq "$TL_SPEC[^>]*scaling=[\"']always[\"']" "$XML" && SCALED=true
EXTRA_ARGS=()

# what BEAST wrote to the .out and .err files during the current attempt
attempt_output() {
    tail -c +$((OUT_OFF + 1)) "$OUT_FILE"
    tail -c +$((ERR_OFF + 1)) "$ERR_FILE"
}

# remove what a failed attempt wrote, so it is not mistaken for a finished run
clean_attempt() {
    rm -f "sRanges.${SEED}.log" "sRanges.${SEED}.trees" "${XML}.state"
}

# add scaling="always" to every TreeLikelihood that has no scaling attribute yet
turn_on_scaling() {
    if ! grep -Eq "$TL_SPEC" "$XML"; then
        echo "No TreeLikelihood found in $XML - cannot turn on scaling" >&2
        return 1
    fi
    [ -f "${XML}.noscaling.bak" ] || cp "$XML" "${XML}.noscaling.bak"
    sed -E -i "/$TL_SPEC/{/scaling=/!s/($TL_SPEC)/\1 scaling=\"always\"/}" "$XML"
    echo "TreeLikelihood lines now:"
    grep -E "$TL_SPEC" "$XML"
}

# ---------------------------------------------------------------------------
# Run BEAST in the background and wait, so signals are handled immediately.
# Repeated only for the two start-up failures described at the top.
# ---------------------------------------------------------------------------
ATTEMPT=1
while true; do
    OUT_OFF=$(stat -c %s "$OUT_FILE")
    ERR_OFF=$(stat -c %s "$ERR_FILE")
    echo "Attempt $ATTEMPT/$BEAST_TRIES  seed $SEED  scaling always: $SCALED  $(date)"

    "$JAVA" \
        -Djava.awt.headless=true -Djava.library.path=/lib/x86_64-linux-gnu/ \
        --add-modules javafx.fxml,javafx.base \
        -jar "$JAR_PATH" -threads -1 -seed "$SEED" "${EXTRA_ARGS[@]}" \
        -version_file "$VERSION_DIR/version-ssr.xml" \
        -version_file "$VERSION_DIR/version-sr.xml" \
        -version_file "$VERSION_DIR/version-feast.xml" \
        -version_file "$VERSION_DIR/version-beast.xml" \
        -version_file "$VERSION_DIR/version-sa.xml" \
        -version_file "$VERSION_DIR/version-beastLabs.xml" \
        -version_file "$VERSION_DIR/version-mm.xml" \
        -version_file "$VERSION_DIR/version-beastfx.xml" \
        -overwrite "$XML" &
    JAVA_PID=$!

    wait "$JAVA_PID"
    STATUS=$?
    # If a signal interrupted the wait, keep waiting until BEAST has really exited
    while kill -0 "$JAVA_PID" 2>/dev/null; do
        wait "$JAVA_PID"
        STATUS=$?
    done

    # stopped by SLURM or scancel: never retry
    [ "$GOT_SIGNAL" = true ] && break

    if attempt_output | grep -q "$ORIGIN_ERROR"; then
        clean_attempt
        if [ "$ATTEMPT" -ge "$BEAST_TRIES" ]; then
            echo "Starting tree above the origin in all $BEAST_TRIES attempts - giving up" >&2
            STATUS=3
            break
        fi
        echo "Starting tree above the origin with seed $SEED - retrying with a new seed" >&2
        ATTEMPT=$((ATTEMPT + 1))
        SEED=$((SEED + 1))
        continue
    fi

    if attempt_output | grep -q "$LIKELIHOOD_ERROR" && ! attempt_output | grep -q "$CHAIN_END"; then
        clean_attempt
        if [ "$SCALED" = true ]; then
            echo "'$LIKELIHOOD_ERROR' again with scaling=\"always\" - not retrying" >&2
            STATUS=4
            break
        fi
        turn_on_scaling || { STATUS=4; break; }
        SCALED=true
        EXTRA_ARGS=(-beagle_scaling always)
        echo "'$LIKELIHOOD_ERROR' - re-running seed $SEED with scaling=\"always\"" >&2
        continue   # same seed; does not use up an origin attempt
    fi

    break
done

echo "Finished: $(date)  Exit status: $STATUS  Seed: $SEED  Scaling always: $SCALED"

# remove the SLURM fallback files if nothing was written to them
for f in "$FALLBACK_OUT" "$FALLBACK_ERR"; do
    [ -f "$f" ] && [ ! -s "$f" ] && rm -f "$f"
done

# keep the Xvfb log only if something went wrong
[ "$STATUS" -eq 0 ] && rm -f "$XVFB_LOG"

exit $STATUS