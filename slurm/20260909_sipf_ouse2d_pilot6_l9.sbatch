#!/usr/bin/env bash
# 2026-09-09: Level-9, three-mode, six-realization 2-D OU-SE pilot on SIPF.
# 18 tasks x 8 MPI ranks, at most 48 cores.
#SBATCH --job-name=ouse2dp6
#SBATCH --partition=C64
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=12G
#SBATCH --time=06:00:00
#SBATCH --array=0-17%6
#SBATCH --output=/public/home/ljh/20260909_sipf_ouse2d_pilot6_l9/logs/slurm-%A_%a.out
#SBATCH --error=/public/home/ljh/20260909_sipf_ouse2d_pilot6_l9/logs/slurm-%A_%a.err

set -euo pipefail

ROOT=${ROOT:-/public/home/ljh/20260909_sipf_ouse2d_pilot6_l9}
SOURCE_ROOT=${SOURCE_ROOT:-/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2}
LEVEL=9
DT=0.001
TAU=0.01
# Fixed physical length: 2*Delta at Level 8 = 4*Delta at Level 9.
SIGMA=1.30208333333594
STEPS=${STEPS:-6000}
SAMPLE_EVERY=500
NOISE_SNAPSHOT_EVERY=500
NOISE_PROBE_EVERY=1
MG_TOL=1e-6
PICARD_TOL=1e-8
PICARD_MAX=30
FLOOR=0
FACTOR=0.520484

idx=${SLURM_ARRAY_TASK_ID}
mode=$((idx / 6))
real=$((idx % 6 + 1))
case "$mode" in
  0) name=WHITE_FINE ;;
  1) name=LINEAR_L6 ;;
  2) name=OU_SE ;;
  *) echo "bad array index: $idx" >&2; exit 2 ;;
esac

# Identical seed for the three modes at each realization index.
seed=$((202609091000 + real))
case_dir=$(printf '%s/runs/%s/run_%02d' "$ROOT" "$name" "$real")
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
printf 'date=2026-09-09 name=%s mode=%s realization=%s seed=%s ranks=8 level=%s steps=%s dt=%s tau=%s sigma=%s sample_every=%s noise_snapshot_every=%s noise_probe_every=%s mg_tol=%s picard_tol=%s picard_max=%s factor=%s floor=%s\n' \
  "$name" "$mode" "$real" "$seed" "$LEVEL" "$STEPS" "$DT" "$TAU" \
  "$SIGMA" "$SAMPLE_EVERY" "$NOISE_SNAPSHOT_EVERY" "$NOISE_PROBE_EVERY" \
  "$MG_TOL" "$PICARD_TOL" "$PICARD_MAX" "$FACTOR" "$FLOOR" > run_meta.txt

set +e
/usr/bin/time -f 'WALL_SECONDS=%e' \
  srun --mpi=pmix_v3 -n 8 "$SOURCE_ROOT/thinfilm_ouse2d_strict" \
  "$seed" "$DT" "$STEPS" "$TAU" "$mode" \
  "$SAMPLE_EVERY" "$NOISE_SNAPSHOT_EVERY" "$NOISE_PROBE_EVERY" \
  "$SIGMA" "$LEVEL" 0 "$FACTOR" "$LEVEL" "$MG_TOL" \
  "$PICARD_TOL" "$PICARD_MAX" "$FLOOR" \
  > run.stdout 2> run.stderr
rc=$?
set -e

grep -ahE 'TCW_CONFIG|TCW_OUSE_RATIO|TCW_SOLVER_SUMMARY|TCW_SOLVER_FAIL|NUMERIC_GUARD|WALL_SECONDS' \
  run.stderr > selfcheck.txt 2>/dev/null || true
printf 'PILOT_DONE name=%s mode=%s realization=%s level=%s steps=%s seed=%s rc=%s finished=%s\n' \
  "$name" "$mode" "$real" "$LEVEL" "$STEPS" "$seed" "$rc" "$(date -Is)" | tee PILOT_DONE
exit "$rc"
