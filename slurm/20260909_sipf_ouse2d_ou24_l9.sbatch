#!/usr/bin/env bash
# 2026-09-09: add OU-SE realizations 07-30 for Level-9 temporal ACF statistics.
# 24 tasks x 8 MPI ranks, at most 48 cores; field snapshots disabled.
#SBATCH --job-name=ouse2dou24
#SBATCH --partition=C64
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=10G
#SBATCH --time=03:00:00
#SBATCH --array=0-23%6
#SBATCH --output=/public/home/ljh/20260909_sipf_ouse2d_ou24_l9/logs/slurm-%A_%a.out
#SBATCH --error=/public/home/ljh/20260909_sipf_ouse2d_ou24_l9/logs/slurm-%A_%a.err

set -euo pipefail

ROOT=${ROOT:-/public/home/ljh/20260909_sipf_ouse2d_ou24_l9}
SOURCE_ROOT=${SOURCE_ROOT:-/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2}
LEVEL=9
DT=0.001
TAU=0.01
SIGMA=1.30208333333594
STEPS=6000
MODE=2
MG_TOL=1e-6
PICARD_TOL=1e-8
PICARD_MAX=30
FACTOR=0.520484
FLOOR=0

real=$((SLURM_ARRAY_TASK_ID + 7))
seed=$((202609091000 + real))
case_dir=$(printf '%s/runs/OU_SE/run_%02d' "$ROOT" "$real")
if [[ -e "$case_dir" ]]; then
  echo "Refusing to overwrite $case_dir" >&2
  exit 3
fi
mkdir -p "$case_dir/.tmp"
cd "$case_dir"
export TMPDIR="$PWD/.tmp" TMP="$PWD/.tmp" TEMP="$PWD/.tmp"
export OMP_NUM_THREADS=1

cp "$SOURCE_ROOT/20260909_sipf_ouse2d_strict_template.c" source.c
cp "$SOURCE_ROOT/build.sha256" build.sha256
printf 'date=2026-09-09 name=OU_SE mode=2 realization=%s seed=%s ranks=8 level=9 steps=6000 dt=0.001 tau=0.01 sigma=%s sample_every=0 noise_snapshot_every=0 noise_probe_every=1 mg_tol=1e-6 picard_tol=1e-8 picard_max=30 factor=%s floor=0 purpose=temporal_acf_30\n' \
  "$real" "$seed" "$SIGMA" "$FACTOR" > run_meta.txt

set +e
/usr/bin/time -f 'WALL_SECONDS=%e' \
  srun --mpi=pmix_v3 -n 8 "$SOURCE_ROOT/thinfilm_ouse2d_strict" \
  "$seed" "$DT" "$STEPS" "$TAU" "$MODE" \
  0 0 1 "$SIGMA" "$LEVEL" 0 "$FACTOR" "$LEVEL" "$MG_TOL" \
  "$PICARD_TOL" "$PICARD_MAX" "$FLOOR" \
  > run.stdout 2> run.stderr
rc=$?
set -e

grep -ahE 'TCW_CONFIG|TCW_OUSE_RATIO|TCW_SOLVER_SUMMARY|TCW_SOLVER_FAIL|NUMERIC_GUARD|WALL_SECONDS' \
  run.stderr > selfcheck.txt 2>/dev/null || true
printf 'OU24_DONE name=OU_SE mode=2 realization=%s level=9 steps=6000 seed=%s rc=%s finished=%s\n' \
  "$real" "$seed" "$rc" "$(date -Is)" | tee OU24_DONE
exit "$rc"
