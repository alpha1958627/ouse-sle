# 2026-09-09 SIPF 二维 OU-SE Level-9 pilot6

对应脚本：`20260909_sipf_ouse2d_pilot6_l9.sbatch`。

## 内容

- 使用已经通过 smoke test 的 IMEX 二维 SLE 可执行文件。
- 比较 `WHITE_FINE`、`LINEAR_L6`、`OU_SE` 三种模式。
- 每种模式 6 个 realization，共 18 个数组任务；相同 realization 在三种模式中使用相同 seed。
- 每个任务 8 MPI ranks，数组最多并发 6 项，总计最多 48 核。
- 固定 `Level=9`、`dt=0.001`、`tau=0.01`、`sigma=1.30208333333594`、`6000` 步。
- 每 500 步保存膜厚场和噪声场，每步保存四个面噪声探针。
- 使用 `MG tolerance=1e-6`、`Picard tolerance=1e-8`、`Picard max=30`。

## 目的

先验证二维生产 SLE 中三路噪声的 ensemble 相关函数、噪声谱和膜厚谱差异。该批次是测试 pilot，不是 30 realization 正式批次。

## 输出

远端根目录：

```text
/public/home/ljh/20260909_sipf_ouse2d_pilot6_l9
```

每个 run 写入 `run_meta.txt`、`log_restart`、`noise_probe.csv`、膜厚场、面噪声场、求解器诊断和 `PILOT_DONE`。
