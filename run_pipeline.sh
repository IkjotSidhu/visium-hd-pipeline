#!/bin/bash
# =============================================================================
# Submit the pipeline as chained LSF jobs: step 01 once, then steps 02-09 for
# every resolution in bin_sizes (each resolution is its own chain, so 8 um,
# 16 um and cells run in parallel). Step 10 waits for every selected chain.
#
# Usage:
#   bash run_pipeline.sh config.yaml                 # all steps, all resolutions
#   bash run_pipeline.sh config.yaml -s 03-05        # only steps 03 to 05 (-s 04 = single step)
#   bash run_pipeline.sh config.yaml -r 8,cells      # only these resolutions
#   bash run_pipeline.sh config.yaml -c              # validate config + sample sheet and show job plan
#   bash run_pipeline.sh config.yaml -n              # dry run: print exact bsub commands
#   bash run_pipeline.sh config.yaml -t 0.1          # test mode: 10% of each replicate -> output_test/
# =============================================================================
set -euo pipefail

usage() {
  sed -n '7,13s/^# \{0,1\}//p' "${BASH_SOURCE[0]}"
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then usage; exit 0; fi

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="$(realpath "${1:?Usage: run_pipeline.sh config.yaml [-s 02-05] [-r 8,16,cells] [-t 0.1] [-c] [-n]}")"
shift
STEPS="01-10"; RES_FILTER=""; DRY=0; CHECK_ONLY=0; TEST=""
while getopts "s:r:t:nch" opt; do
  case $opt in
    s) STEPS="$OPTARG" ;;
    r) RES_FILTER="$OPTARG" ;;
    t) TEST="$OPTARG" ;;
    n) DRY=1 ;;
    c) CHECK_ONLY=1 ;;
    h) usage; exit 0 ;;
    *) usage >&2; exit 1 ;;
  esac
done
if [[ ! "$STEPS" =~ ^[0-9]{1,2}(-[0-9]{1,2})?$ ]]; then
  echo "ERROR: -s must be a step or range such as 04 or 03-10 (got '${STEPS}')" >&2
  exit 1
fi
FIRST="${STEPS%-*}"; LAST="${STEPS#*-}"
if (( 10#$FIRST < 1 || 10#$LAST > 10 || 10#$FIRST > 10#$LAST )); then
  echo "ERROR: step range ${FIRST}-${LAST} must be within 01-10 with start <= end" >&2
  exit 1
fi
export VHD_TEST_FRACTION="$TEST"   # read by R/utils.R (empty = full data)

# Plan from the config (validated in R): one line per job = step res cores mem walltime queue project logdir.
# Guard `module` against nonzero returns or environments without Environment Modules.
if command -v module >/dev/null 2>&1; then
  module purge >/dev/null 2>&1 || true
  module load R/4.4.1 >/dev/null 2>&1 || true
fi
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found on PATH (load R/4.4.1 first)" >&2; exit 1; }
PLAN="$(Rscript -e "source('${PIPELINE_DIR}/R/utils.R'); cat(plan_jobs(load_config('${CONFIG}'), '${FIRST}', '${LAST}', '${RES_FILTER}'), sep = '\n')")"

if [[ $CHECK_ONLY -eq 1 ]]; then
  echo "Config OK: ${CONFIG}"
  printf '%-22s %-8s %-6s %-10s %-10s %-10s %s\n' "STEP" "RES" "CORES" "MEM_MB" "WALLTIME" "QUEUE" "PROJECT"
  while read -r STEP RES CORES MEM WALL QUEUE PROJECT _LOGDIR; do
    [[ -z "$STEP" ]] && continue
    printf '%-22s %-8s %-6s %-10s %-10s %-10s %s\n' "$STEP" "$RES" "$CORES" "$MEM" "$WALL" "$QUEUE" "$PROJECT"
  done <<< "$PLAN"
  exit 0
fi

declare -A LAST_JOB   # last submitted job id per resolution chain
STEP01_JOB=""
while read -r STEP RES CORES MEM WALL QUEUE PROJECT LOGDIR; do
  [[ -z "$STEP" ]] && continue
  mkdir -p "$LOGDIR"

  # Dependency: previous step of this resolution, or step 01 for the first job in a chain
  DEP="${LAST_JOB[$RES]:-$STEP01_JOB}"
  WAIT=()
  if [[ "$STEP" == 10_report ]]; then
    DEPS=()
    for KEY in "${!LAST_JOB[@]}"; do DEPS+=("done(${LAST_JOB[$KEY]})"); done
    if [[ ${#DEPS[@]} -eq 0 && -n "$STEP01_JOB" ]]; then DEPS+=("done(${STEP01_JOB})"); fi
    EXPR=""
    for ITEM in "${DEPS[@]}"; do EXPR+="${EXPR:+ && }${ITEM}"; done
    [[ -n "$EXPR" ]] && WAIT=(-w "$EXPR")
  elif [[ -n "$DEP" ]]; then
    WAIT=(-w "done(${DEP})")
  fi

  CMD=(bsub -P "$PROJECT" -q "$QUEUE" -n "$CORES" -W "$WALL" -R "rusage[mem=${MEM}]" -R "span[hosts=1]"
       -J "vhd_${STEP}_${RES}" -oo "${LOGDIR}/${STEP}_${RES}.out" -eo "${LOGDIR}/${STEP}_${RES}.err" "${WAIT[@]}"
       -env "all, STEP=${STEP}, CONFIG=${CONFIG}, RES=${RES}, PIPELINE_DIR=${PIPELINE_DIR}${TEST:+, VHD_TEST_FRACTION=${TEST}}${RES_FILTER:+, VHD_REPORT_RESOLUTIONS=${RES_FILTER//,/:}}")
  if [[ $DRY -eq 1 ]]; then
    printf '%q ' "${CMD[@]}"
    printf '< %q\n' "${PIPELINE_DIR}/submit_step.sh"
    JOB="DRY_${STEP}_${RES}"
  else
    OUT="$("${CMD[@]}" < "${PIPELINE_DIR}/submit_step.sh" 2>&1)" || true
    JOB="$(grep -oE 'Job <[0-9]+>' <<< "$OUT" | grep -oE '[0-9]+' || true)"
    if [[ -z "$JOB" ]]; then echo "ERROR: bsub failed for ${STEP} (${RES}):" >&2; echo "$OUT" >&2; exit 1; fi
    echo "Submitted ${STEP} (${RES}) as job ${JOB}${DEP:+ after ${DEP}}"
  fi

  if [[ "$STEP" == 01_* ]]; then STEP01_JOB="$JOB"; else LAST_JOB[$RES]="$JOB"; fi
done <<< "$PLAN"
