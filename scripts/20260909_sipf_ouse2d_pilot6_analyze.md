# 2026-09-09 SIPF 二维 OU-SE pilot6 后处理

对应脚本：`20260909_sipf_ouse2d_pilot6_analyze.py`。

## 内容

- 检查每个 run 的返回码、精确步数、求解器失败、NaN、正膜厚和质量守恒。
- 从四个交错面探针计算 OU 时间 ACF；先在每个 realization 内平均，再计算 6 个 realization 的均值和 95% CI。
- 从 x/y 面噪声快照计算空间 ACF 和噪声 PSD，并和 `exp(-r^2/sigma^2)`、`exp(-sigma^2 k^2/4)` 比较。
- 输出三种模式的膜厚 PSD 与相对 WHITE_FINE 的谱比。
- 数值安全与论文统计分开验收：时间/空间 ACF 误差门限 5%，噪声 PSD 误差门限 10%。
- 图片执行学术 Matplotlib 规范：8x6 英寸、20 pt、LaTeX、无网格，同时输出 600 dpi PNG 和 PDF。

## 用法

```powershell
$env:MPLCONFIGDIR='F:\CorrelatedNoise\.mplconfig'
python 20260909_sipf_ouse2d_pilot6_analyze.py <下载结果根目录>
```

退出码 `0` 表示数值门槛和 OU ACF/PSD 门槛全部通过；退出码 `2` 表示分析完成但至少一项统计门槛未通过。

对 6000 步 pilot 使用 `--film-end 1000` 时，数值安全和膜厚谱只检查共同有效的早期窗口，OU 噪声统计仍使用完整轨迹。可用 `--ou-extra-root` 合并额外 OU realization，以增加时间 ACF 的样本量而不重复空间谱计算。
