#!/usr/bin/env bash

###############################################################################
#           Aydin Loid Karatas
#           ---
#           University of Southern California
#           Department of Quantitative and Computational Biology
#           Mooney Lab
#           ---
#           simulated_kinship_degrees.sh
###############################################################################

# Run with bash from any directory; this wrapper submits exactly two jobs.
set -euo pipefail
project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
population_sizes="100,250,500,750,1000,2500,5000,7500,10000"
generations=50
seed=1
output_dir="${HOME}/scratch/kinship_structure"
seen_arguments=" "
while [[ $# -gt 0 ]]; do
  [[ $# -ge 2 && "$seen_arguments" != *" $1 "* ]] || {
    printf '%s\n' 'Invalid, missing or duplicate argument' >&2; exit 1;
  }
  seen_arguments="$seen_arguments$1 "
  case "$1" in
    --population-sizes) population_sizes="$2" ;;
    --generations) generations="$2" ;;
    --seed) seed="$2" ;;
    --output-dir) output_dir="$2" ;;
    *) printf 'Unknown argument: %s\n' "$1" >&2; exit 1 ;;
  esac
  shift 2
done
[[ "$generations" =~ ^[0-9]{1,3}$ && "$seed" =~ ^[0-9]{1,10}$ &&
   "$population_sizes" =~ ^[0-9]+(,[0-9]+)*$ && -n "$output_dir" ]] || {
  printf '%s\n' 'Invalid simulation arguments' >&2; exit 1;
}
[[ $((10#$generations)) -ge 1 && $((10#$generations)) -le 128 &&
   $((10#$seed)) -le 2147483647 ]] || {
  printf '%s\n' 'Generations or seed out of range' >&2; exit 1;
}
IFS=',' read -r -a sizes <<< "$population_sizes"
seen_sizes=","
for size in "${sizes[@]}"; do
  [[ ${#size} -le 9 ]] || { printf 'Invalid size: %s\n' "$size" >&2; exit 1; }
  size=$((10#$size))
  [[ $size -ge 2 && $size -le 715827882 && $((size % 2)) -eq 0 &&
     "$seen_sizes" != *",$size,"* ]] || {
    printf 'Invalid or duplicate size: %s\n' "$size" >&2; exit 1;
  }
  seen_sizes="$seen_sizes$size,"
done
case "$output_dir" in
  '~') output_dir="$HOME" ;;
  '~/'*) output_dir="$HOME/${output_dir:2}" ;;
esac
log_dir="${KINSHIP_DEGREE_LOG_DIR:-/home1/karatas/logs/kinshipDegrees}"
mkdir -p "$output_dir" "$log_dir"
output_dir="$(cd "$output_dir" && pwd)"
log_dir="$(cd "$log_dir" && pwd)"
batch_dir="$(mktemp -d "$output_dir/degrees_$(date +%Y%m%d_%H%M%S)_XXXXXX")"
printf 'Batch directory: %s\n' "$batch_dir"
cd "$project_dir"
simulation_job=$(sbatch --parsable --chdir="$project_dir" \
  --array="1-$((${#sizes[@]} * 2))" \
  --output="$log_dir/%A_%a.%x.out" --error="$log_dir/%A_%a.%x.err" \
  "$project_dir/simulate_kinship_degrees.slurm.sh" \
  --batch-dir "$batch_dir" --population-sizes "$population_sizes" \
  --seed "$seed" --generations "$generations" --output-dir "$output_dir")
simulation_job_id="${simulation_job%%;*}"
[[ "$simulation_job_id" =~ ^[0-9]+$ ]] || {
  printf 'Unexpected sbatch response: %s\n' "$simulation_job" >&2; exit 1;
}
printf 'Simulation job ID: %s\n' "$simulation_job_id"
analysis_command=(sbatch --parsable --chdir="$project_dir"
  --dependency="afterok:$simulation_job_id"
  --output="$log_dir/%j.%x.out" --error="$log_dir/%j.%x.err"
  "$project_dir/analyze_kinship_degrees.slurm.sh" --batch-dir "$batch_dir")
if ! analysis_job=$("${analysis_command[@]}"); then
  printf '%s\n' 'Analysis submission failed; simulation remains submitted.' >&2
  printf 'Submit analysis separately:' >&2
  printf ' %q' "${analysis_command[@]}" >&2
  printf '\n' >&2
  exit 1
fi
printf 'Analysis job ID: %s\n' "${analysis_job%%;*}"
