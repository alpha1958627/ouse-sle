# 2026-09-09 SIPF 二维 OU-SE 严格版 smoke

## 目的

验证 OU-SE 已合入当前 `h0=0.60` 二维 Basilisk SLE，并区分网格误差和
线性求解容差误差。本批不是正式 realization 统计，也不用于破裂时间。

## 工况

- 二维周期区域，当前无量纲 `h0=1`、`L0=166.666666667`；
- 生产系数：`A=0.00365527777778`、`varphi=0.0277777777778`；
- `dt=0.001`、`tau=0.01`；
- 固定物理相关长度 `sigma=2*Delta_LEVEL8=1.30208333333594`；
- OU-SE 使用直接交错面场和二维幅值乘子 `0.520484`；
- Level 8/9，MG 容差 `1e-6/1e-8`，Picard 容差 `1e-8`、最多 30 次；
- 同一 level 的两档 MG 容差使用同一 seed，可直接逐点比较；
- 白噪声 Level 8/9 控制；默认 1000 步；不启用厚度硬截断。

共 6 个 array task，每个 8 MPI ranks，最多同时 6 个，即 48 核。

## 验收

1. 六个任务 `rc=0`，无 `TCW_SOLVER_FAIL`、`NUMERIC_GUARD`；
2. MG 最终残差不超过指定容差，Picard 更新不超过 `1e-8`；
3. 质量相对漂移小于 `1e-10`；
4. OU-SE 空间 ACF/PSD、时间 ACF 与目标曲线一致；
5. Level 8/9 在 resolved 波数区的膜厚谱趋势一致；
6. 若 `1e-8` 相比 `1e-6` 不改变膜厚统计，则正式批使用更经济的一档。

## 远端目录

`/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2`
