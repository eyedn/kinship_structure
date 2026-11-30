#!/usr/bin/env bash

###############################################################################
#           Aydin Loid Karatas
#           ---
#           University of Southern California
#           Department of Quantitative and Computational Biology
#           Mooney Lab
#           ---
#           test_degree_jobs.sh
###############################################################################

set -euo pipefail
project_dir="$(pwd)"
test_dir="$(mktemp -d "${TMPDIR:-/tmp}/degree_jobs_XXXXXX")"
trap 'rm -rf "$test_dir"' EXIT
mkdir -p "$test_dir/bin"
cat > "$test_dir/bin/sbatch" <<'MOCK'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$TEST_SBATCH_CALLS"
count=$(wc -l < "$TEST_SBATCH_CALLS")
if [[ ${TEST_FAIL_ANALYSIS:-0} == 1 && $count -eq 2 ]]; then exit 1; fi
if [[ ${TEST_RUN_JOB:-0} == 1 ]]; then
  submission_dir="$PWD"
  job_dir="$PWD"
  while [[ "$1" == --* ]]; do
    case "$1" in --chdir=*) job_dir="${1#--chdir=}" ;; esac
    shift
  done
  (cd "$job_dir"; SLURM_SUBMIT_DIR="$submission_dir" bash "$@")
fi
printf '%d;mock\n' "$((100 + count))"
MOCK
chmod +x "$test_dir/bin/sbatch"
(cd "$test_dir"
PATH="$test_dir/bin:$PATH" TEST_SBATCH_CALLS="$test_dir/calls" \
  KINSHIP_DEGREE_LOG_DIR="$test_dir/logs" \
  bash "$project_dir/simulated_kinship_degrees.sh" \
  --generations 3 --population-sizes 4,6 --seed 7 \
  --output-dir "$test_dir/results with spaces" > "$test_dir/output")
[[ $(wc -l < "$test_dir/calls") -eq 2 ]]
rg -q -- '--array=1-4' "$test_dir/calls"
rg -q -- '--dependency=afterok:101' "$test_dir/calls"
rg -q -- '--population-sizes 4,6 --seed 7 --generations 3' "$test_dir/calls"
rg -q '%A_%a' "$test_dir/calls"
rg -q 'Simulation job ID: 101' "$test_dir/output"
rg -q 'Analysis job ID: 102' "$test_dir/output"
: > "$test_dir/calls"
if PATH="$test_dir/bin:$PATH" TEST_SBATCH_CALLS="$test_dir/calls" \
  TEST_FAIL_ANALYSIS=1 KINSHIP_DEGREE_LOG_DIR="$test_dir/logs" \
  bash "$project_dir/simulated_kinship_degrees.sh" \
  --output-dir "$test_dir/second" > "$test_dir/failure" 2>&1; then exit 1; fi
[[ $(wc -l < "$test_dir/calls") -eq 2 ]]
rg -q -- '--array=1-18' "$test_dir/calls"
rg -q -- '--population-sizes 100,250,500,750,1000,2500,5000,7500,10000' \
  "$test_dir/calls"
rg -q 'Simulation job ID: 101' "$test_dir/failure"
rg -q 'Submit analysis separately:' "$test_dir/failure"
rg -q 'afterok:101' "$test_dir/failure"
for script in simulate_kinship_degrees.slurm.sh \
  analyze_kinship_degrees.slurm.sh; do
  for directive in '--mem=64G' '--time=2-00:00:00' '--ntasks=1' \
    '--cpus-per-task=1' '-N 1' '-p qcb' '-A jazlynmo_738'; do
    rg -q -- "#SBATCH $directive" "$script"
  done
  rg -q 'ml rstats/4.5.1' "$script"
done
# Slurm --chdir establishes job cwd independently of its submission directory.
for command in module ml; do
  cat > "$test_dir/bin/$command" <<'MOCK'
#!/usr/bin/env bash
exit 0
MOCK
  chmod +x "$test_dir/bin/$command"
done
cat > "$test_dir/bin/Rscript" <<'MOCK'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$TEST_RSCRIPT_ARGS"
[[ -f "$1" ]] || {
  printf 'Rscript target missing: %s\n' "$1" >&2
  exit 1
}
MOCK
chmod +x "$test_dir/bin/Rscript"
for kind in analyze simulate; do
  PATH="$test_dir/bin:$PATH" TEST_RSCRIPT_ARGS="$test_dir/rscript_args" \
    SLURM_SUBMIT_DIR=/private/tmp SLURM_ARRAY_TASK_ID=2 \
    bash "$project_dir/${kind}_kinship_degrees.slurm.sh" --batch-dir example
  if [[ "$kind" == analyze ]]; then
    expected_script="$project_dir/analyze_simulated_kinship_degrees.R"
  else
    expected_script="$project_dir/simulated_kinship_degrees.R"
  fi
  [[ $(head -n 1 "$test_dir/rscript_args") == "$expected_script" ]]
done
# Execute the exact printed recovery command from outside the checkout.
recovery_command="$(sed -n 's/^Submit analysis separately: //p' \
  "$test_dir/failure")"
(cd "$test_dir"
PATH="$test_dir/bin:$PATH" TEST_SBATCH_CALLS="$test_dir/calls" \
  TEST_RSCRIPT_ARGS="$test_dir/recovery_args" TEST_RUN_JOB=1 \
  bash -c "$recovery_command" > "$test_dir/recovery_output")
[[ $(head -n 1 "$test_dir/recovery_args") == \
  "$project_dir/analyze_simulated_kinship_degrees.R" ]]
printf '%s\n' 'Submission count, forwarding, dependency and recovery: PASS'
# Invalid odd N is rejected before submitting either job.
: > "$test_dir/calls"
if PATH="$test_dir/bin:$PATH" TEST_SBATCH_CALLS="$test_dir/calls" \
  KINSHIP_DEGREE_LOG_DIR="$test_dir/logs" \
  bash "$project_dir/simulated_kinship_degrees.sh" --population-sizes 4,5 \
  --output-dir "$test_dir/odd" > "$test_dir/odd_output" 2>&1; then exit 1; fi
[[ ! -s "$test_dir/calls" ]]
printf '%s\n' 'Odd population rejection before submission: PASS'
