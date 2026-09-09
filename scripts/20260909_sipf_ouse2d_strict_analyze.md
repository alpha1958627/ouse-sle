# 2026-09-09 二维 OU-SE 严格 smoke 分析脚本

`20260909_sipf_ouse2d_strict_analyze.py` 对下载后的 SIPF smoke 目录执行科学验收，
不把 Slurm `COMPLETED` 直接当作数值成功。

输出：

- `analysis/strict_smoke_summary.csv`
- `analysis/strict_smoke_summary.md`

检查内容包括实际步数、求解器失败数、最大 Picard/MG 迭代、质量漂移、正膜厚、
OU 时间 ACF、交错面噪声空间 ACF 和 PSD。单次 smoke 的 ACF/PSD 误差只用于定位，
正式 5%/10% 判据仍需多 realization ensemble。

运行：

```bash
python 20260909_sipf_ouse2d_strict_analyze.py <downloaded-root>
```
