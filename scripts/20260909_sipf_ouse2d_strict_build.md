# 2026-09-09 SIPF 二维 OU-SE 严格版构建脚本

`20260909_sipf_ouse2d_strict_build.sh` 在 SIPF 上使用 Basilisk `qcc` 和
`mpicc` 构建 MPI 可执行文件 `thinfilm_ouse2d_strict`。

- 默认目录：`/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2`
- Basilisk：`/public/home/ljh/pnas_sharp_interface_20260812/basilisk/src`
- 编译器：`/public/software/mpi/openmpi/gnu/4.0.3/bin/mpicc`
- 编译：`-D_GNU_SOURCE`、`-O2`、`-D_MPI=1`
- 输出 `build.sha256`，固定源码与可执行文件版本。

脚本末尾只检查可执行权限；数值验证由独立 smoke 数组完成。
