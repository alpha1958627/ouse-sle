# 2026-09-09 SIPF 二维 OU-SE Level-9 pilot6 结果

## 结论

二维 IMEX SLE 中的 OU-SE 空间相关函数和噪声谱已经达到论文 Fig.4/5 对应门槛。时间 ACF 的理论曲线位于所有 resolved lag 的 95% CI 内，但 6 realization 的最末端点估计误差仍为 10.58%，因此已提交仅增加 OU 时间样本的作业 `5271`，不调整 OU 参数。

长时间 6000 步下，WHITE_FINE 有 3/6 条轨迹在薄膜穿零时按保护条件退出；LINEAR_L6 和 OU_SE 均为 6/6 完成。由于本研究当前不以破碎时间为指标，三路膜厚谱采用所有 realization 均有效的共同窗口 `t<=1.0`，该窗口为 6/6、6/6、6/6 有效。

## Fig.4/5 噪声验收

|指标|数值|目标|结论|
|---|---:|---:|:---:|
|OU 时间 ACF 最大相对误差|10.5849%|5%|补样中|
|OU 时间 ACF 理论值的 95% CI 覆盖率|100%|报告 CI|通过|
|OU 空间 ACF 最大相对误差|0.5144%|5%|通过|
|OU 噪声 PSD 最大相对误差|6.5357%|10%|通过|
|OU 噪声 PSD 理论值的 95% CI 覆盖率|96.7%|报告 CI|通过|

空间 ACF 的理论曲线和数值曲线采用相同的 Level-9 离散径向壳平均。旧的 8.52% 数值来自“测量壳平均、理论壳中心值”的不一致比较，不能作为最终误差。

![OU-SE temporal ACF](results_sipf_ouse2d_pilot6_l9_20260909/analysis_t1000/pilot6_fig4_temporal_acf.png)

![OU-SE spatial ACF](results_sipf_ouse2d_pilot6_l9_20260909/analysis_t1000/pilot6_fig4_spatial_acf.png)

![OU-SE noise PSD](results_sipf_ouse2d_pilot6_l9_20260909/analysis_t1000/pilot6_fig5_noise_psd.png)

## 三路膜厚响应

共同窗口 `t=1.0` 的平均粗糙度：

|模式|有效 realization|平均 r_rms|最小 h 的范围/状态|
|---|---:|---:|---|
|WHITE_FINE|6|0.116904|全部为正，单条最低约 0.322|
|LINEAR_L6|6|0.049043|全部为正，单条最低约 0.790|
|OU_SE|6|0.037404|全部为正，单条最低约 0.806|

相对 WHITE_FINE 的膜厚谱平均比值：LINEAR_L6 在 `k sigma<0.5` 为 1.93、相关尺度带为 0.64、高波数带为 0.01；OU_SE 分别为 0.47、0.27、0.05。两种空间平滑噪声均抑制高波数，OU-SE 还因时间相关进一步降低整体膜厚粗糙度。

![Three-mode film-height PSD](results_sipf_ouse2d_pilot6_l9_20260909/analysis_t1000/pilot6_fig5_surface_psd.png)

## 数值安全

- `t<=1.0`：三模式各 6/6 有效，求解失败均为 0。
- 平均质量相对漂移：WHITE_FINE `3.05e-13`、LINEAR_L6 `1.80e-12`、OU_SE `4.14e-14`。
- 最大单条 x/y 探针交叉相关绝对值：WHITE_FINE 0.0245、LINEAR_L6 0.0153、OU_SE 0.0602。
- 6000 步下 WHITE_FINE 的 run 01/06/02 分别在 `t=1.337/3.336/5.088` 出现负膜厚并退出。这是长窗口跨过薄膜穿零，不是 MG/Picard 不收敛；对应 solver failure 均为 0。

## 下一步

SIPF 作业 `5271_[0-23%6]` 增加 OU-SE realization 07--30，Level 9、6000 步、每步四探针，关闭大体积场输出。和现有 01--06 合并后重新计算 30 realization 时间 ACF；通过 5% 点误差后，再提交三模式各 30 realization 的 `t=1.0` 正式膜厚谱统计。
