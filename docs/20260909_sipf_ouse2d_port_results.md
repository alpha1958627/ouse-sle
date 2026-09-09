# 2026-09-09 OU-SE 移植到 SIPF 二维 SLE：实现与 smoke 结果

## 结论

OU-SE 已合入 SIPF 当前 `h0=0.60` 二维 Basilisk SLE。最终 IMEX 版本把随机
通量散度放入同一步隐式方程右端，Level 8/9、白噪声/OU-SE 和两档 MG 容差均
完成 1000 步，无 NaN、负膜厚、MPI 错误或求解失败。该结果证明二维移植和
Level-9 稳定性，但单 realization 尚不足以验收论文 Fig.5/6 的统计谱。

## 文件

- `20260909_sipf_ouse2d_strict_template.c`
- `20260909_sipf_ouse2d_strict_build.sh`
- `20260909_sipf_ouse2d_strict_smoke.sbatch`
- `20260909_sipf_ouse2d_strict_analyze.py`
- 每个脚本均有同名 Markdown 说明。

本地结果：`results_sipf_ouse2d_strict_20260909`。

远端最终目录：

```text
/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2
/public/home/ljh/20260909_sipf_ouse2d_tolerance_pair
```

源码 SHA-256：

```text
5b12139040348337c3c268398ede4f18512e0cd80f2172a129ea51d6c1b13454
```

## 数值结果

|工况|步数|失败|最大 Picard|最大 MG|质量漂移|最终 hmin|最终 r_rms|耗时|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|L8 OU, MG 1e-8|1000|0|3|1|2.16e-14|0.899234|0.0268511|123.6 s|
|L8 OU, MG 1e-6|1000|0|3|1|2.16e-14|0.900510|0.0262447|116.7 s|
|L8 white, MG 1e-8|1000|0|4|1|2.16e-14|0.513963|0.105881|102.1 s|
|L9 OU, MG 1e-8|1000|0|3|1|2.51e-14|0.852861|0.0377349|580.0 s|
|L9 OU, MG 1e-6|1000|0|3|1|5.40e-14|0.847445|0.0372443|516.0 s|
|L9 white, MG 1e-8|1000|0|6|6|3.23e-14|0.319130|0.117660|1251 s|

不同容差的上表 OU 工况 seed 不同，只用于稳定性。另做同 seed Level-8 配对：

```text
第 500 步场最大绝对差 = 1.2113e-11
第 500 步场相对 RMS 差 = 6.0972e-13
最终 hmin/r_rms 在输出精度内一致
MG 1e-8 / 1e-6 耗时 = 105.65 / 99.59 s
```

因此后续统计推荐 `MG tolerance=1e-6`、`Picard tolerance=1e-8`、
`Picard max=30`。

## 关联统计

单 realization 的空间 ACF 最大相对误差为 `0.036%--2.47%`，已经进入 5% 门限。
噪声 PSD 误差为 `13.3%--39.7%`，时间 ACF 误差为 `11.4%--70.5%`；这些量对
单条 1000 步轨迹和单张噪声快照非常敏感，不能据此否定生成器，也不能宣称
ensemble 通过。此前六 realization 直接交错面测试已显示 ensemble PSD 7.01%、
时间 ACF 3.88%、空间 ACF 0.069%，说明下一步应增加样本而不是继续收紧容差。

## 关键修正

1. OU 时间系数按实际 `dt_step` 更新。
2. x/y 独立 OU-SE 场直接落在各自交错面格。
3. 随机通量散度进入隐式右端；旧显式分裂在 Level-9 white 的第二步出现
   MG 残差 `3.26e14` 和浮点异常，IMEX 后 1000 步通过。
4. MG 和 Picard 分别设置容差并输出每步累计收敛诊断。
5. 删除 MPI 体积重复归约；当前质量漂移约 `1e-14`。
6. 论文统计默认不做 `h=0.005` 强制截断，负厚度直接报错。

## 下一阶段

先做 Level-9 的 6-realization pilot，使用同 seed 的 WHITE_FINE、LINEAR_L6、
OU_SE 三路对照，至少保存 10 个后期膜厚场和 10 个面噪声快照。只有 ensemble
空间 ACF <=5%、时间 ACF <=5%、噪声 PSD <=10%，且膜厚谱在 resolved 波段随
Level 8 到 9 收敛后，才提交 30 realization。

论文 Fig.5/6 不含当前分离压；要比较论文膜厚解析谱，还需单独运行
`COEFF_A=0` 的 paper-like 分支。当前 `h0=0.60` 结果用于验证 OU-SE 已进入生产
SLE，不应与一维论文绝对曲线混为一批。
