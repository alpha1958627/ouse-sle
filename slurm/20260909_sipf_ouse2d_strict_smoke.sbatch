#!/usr/bin/env bash
# 2026-09-09: Level-8/9 and tolerance smoke for the strict 2-D OU-SE port.
# Six tasks x 8 MPI ranks, at most 48 cores.
#SBATCH --job-name=ouse2ds
#SBATCH --partition=C64
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=0-5%6
#SBATCH --output=/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2/logs/slurm-%A_%a.out
#SBATCH --error=/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2/logs/slurm-%A_%a.err

set -euo pipefail

ROOT=${ROOT:-/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2}
DT=0.001
TAU=0.01
# Fixed physical correlation length: 2*Delta at Level 8 and 4*Delta at Level 9.
SIGMA=1.30208333333594
STEPS=${STEPS:-1000}
PICARD_TOL=1e-8
PICARD_MAX=30
FLOOR=0
FACTOR=0.520484

case "${SLURM_ARRAY_TASK_ID}" in
  0) name=L8_OU_MG1E8; level=8; mode=2; mg_tol=1e-8; seed=2026090901 ;;
  1) name=L8_OU_MG1E6; level=8; mode=2; mg_tol=1e-6; seed=2026090901 ;;
  2) name=L9_OU_MG1E8; level=9; mode=2; mg_tol=1e-8; seed=2026090903 ;;
  3) name=L9_OU_MG1E6; level=9; mode=2; mg_tol=1e-6; seed=2026090903 ;;
  4) name=L8_WHITE_MG1E8; level=8; mode=0; mg_tol=1e-8; seed=2026090905 ;;
  5) name=L9_WHITE_MG1E8; level=9; mode=0; mg_tol=1e-8; seed=2026090906 ;;
  *) echo "bad task id ${SLURM_ARRAY_TASK_ID}" >&2; exit 2 ;;
esac

case_dir="$ROOT/smoke/$name"
if [[ -e "$case_dir" ]]; then
  echo "Refusing to overwrite $case_dir" >&2
  exit 3
fi
mkdir -p "$case_dir/.tmp"
cd "$case_dir"
export TMPDIR="$PWD/.tmp" TMP="$PWD/.tmp" TEMP="$PWD/.tmp"
export OMP_NUM_THREADS=1

cp "$ROOT/20260909_sipf_ouse2d_strict_template.c" source.c
cp "$ROOT/build.sha256" build.sha256
printf 'date=2026-09-09 name=%s level=%s mode=%s seed=%s ranks=8 steps=%s dt=%s tau=%s sigma=%s mg_tol=%s picard_tol=%s picard_max=%s factor=%s floor=%s\n' \
  "$name" "$level" "$mode" "$seed" "$STEPS" "$DT" "$TAU" \
  "$SIGMA" "$mg_tol" "$PICARD_TOL" "$PICARD_MAX" "$FACTOR" "$FLOOR" \
  > run_meta.txt

set +e
/usr/bin/time -f 'WALL_SECONDS=%e' \
  srun --mpi=pmix_v3 -n 8 "$ROOT/thinfilm_ouse2d_strict" \
  "$seed" "$DT" "$STEPS" "$TAU" "$mode" 500 500 1 \
  "$SIGMA" "$level" 0 "$FACTOR" "$level" "$mg_tol" \
  "$PICARD_TOL" "$PICARD_MAX" "$FLOOR" \
  > run.stdout 2> run.stderr
rc=$?
set -e

grep -ahE 'TCW_CONFIG|TCW_OUSE_RATIO|TCW_SOLVER_SUMMARY|TCW_SOLVER_FAIL|NUMERIC_GUARD|WALL_SECONDS' \
  run.stderr > selfcheck.txt 2>/dev/null || true
printf 'SMOKE_DONE name=%s level=%s mode=%s mg_tol=%s rc=%s finished=%s\n' \
  "$name" "$level" "$mode" "$mg_tol" "$rc" "$(date -Is)" | tee SMOKE_DONE
exit "$rc"
