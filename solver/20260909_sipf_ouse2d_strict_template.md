# 2026-09-09 当前 SIPF SLE 的二维 OU-SE 严格移植

`20260909_sipf_ouse2d_strict_template.c` 以当前 SIPF
`20260908_v2_pair_h060_l678_log1000` 求解器为确定性基础，合入此前已验证的
直接交错面 OU-SE 生成器。

## 主要改动

- 保留当前 `h0=0.60` 批次的无量纲系数和二维分离压；
- OU 时间更新使用实际 `dt_step`，支持后续可变时间步；
- 随机通量散度进入同一步隐式方程右端，避免细网格显式噪声脉冲先把膜厚推离可解区；
- x/y 噪声分别定义在对应交错面格，避免横向双线性滤波；
- Eq.52 幅值保留二维修正乘子；
- Level、MG 容差、Picard 容差和最大次数改为运行时参数；
- MG 调用显式传入容差，并记录 Picard/MG 最大迭代、残差及失败次数；
- 修复 MPI 体积重复归约；
- 厚度截断改为可选，论文统计默认关闭，负厚度直接失败。
- 停止事件按实际隐式更新次数计数，`steps=N` 精确执行 N 步。

## 参数接口

```text
thinfilm seed dt steps tau mode sample_every snapshot_every probe_every
         sigma ou_grid_level legacy factor solver_level mg_tolerance
         picard_tolerance picard_max height_floor
```

`mode=0/1/2` 分别为细网格白噪声、Level-6 线性插值噪声和 OU-SE。

## 限制

论文 Eq.52 是一维 STFE 的严格结果；这里的二维双通量幅值仍采用已通过 SIPF
六 realization 标定的 `0.520484` 工程映射。二维 Fig.5/6 可比较 ACF、谱形和
网格趋势，但在完成二维 FDT 推导前，不宣称绝对幅值逐点严格等同于论文。
