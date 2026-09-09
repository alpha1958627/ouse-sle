#!/usr/bin/env bash
# 2026-09-09: build the strict 2-D OU-SE Basilisk solver on SIPF.
set -euo pipefail

ROOT=${ROOT:-/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2}
BASILISK=${BASILISK:-/public/home/ljh/pnas_sharp_interface_20260812/basilisk/src}

cd "$ROOT"
mkdir -p .tmp logs
export TMPDIR="$ROOT/.tmp" TMP="$ROOT/.tmp" TEMP="$ROOT/.tmp"
export PATH="$BASILISK:/usr/bin:/bin:$PATH"
export CC99=/public/software/mpi/openmpi/gnu/4.0.3/bin/mpicc

qcc -D_GNU_SOURCE -Wall -D_MPI=1 -O2 \
  20260909_sipf_ouse2d_strict_template.c -o thinfilm_ouse2d_strict \
  -L"$BASILISK/gl" -lglutils -lfb_tiny -lm

sha256sum 20260909_sipf_ouse2d_strict_template.c \
  thinfilm_ouse2d_strict > build.sha256
test -x thinfilm_ouse2d_strict
echo "BUILD_OK root=$ROOT basilisk=$BASILISK"
