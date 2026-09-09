# 2026-09-09 发布清单

本清单对应分支 `codex/20260909-ouse-sle-reproduction`。除本仓库级说明文件外，内容均从只读源工作区 `F:\CorrelatedNoise` 复制；脚本、日期说明、CSV 和 PNG 未改动科学内容。为通过 `git diff --check`，克隆内的 C 求解器仅删除了既有行尾空格；`git diff --no-index -w` 用于确认不存在非空白差异。

## 求解器

- `solver/20260909_sipf_ouse2d_strict_template.c`：当前二维 IMEX SLE / OU-SE Basilisk 求解器；格式化前源 SHA-256 `5b12139040348337c3c268398ede4f18512e0cd80f2172a129ea51d6c1b13454`。
- `solver/20260909_sipf_ouse2d_strict_template.md`：模型、接口和二维幅值边界说明。

## 构建与分析

- `scripts/20260909_sipf_ouse2d_strict_build.sh`
- `scripts/20260909_sipf_ouse2d_strict_build.md`
- `scripts/20260909_sipf_ouse2d_strict_analyze.py`
- `scripts/20260909_sipf_ouse2d_strict_analyze.md`
- `scripts/20260909_sipf_ouse2d_pilot6_analyze.py`
- `scripts/20260909_sipf_ouse2d_pilot6_analyze.md`
- `scripts/academic_style_20260909.py`
- `scripts/20260909_academic_style.md`

## Slurm

- `slurm/20260909_sipf_ouse2d_strict_smoke.sbatch`
- `slurm/20260909_sipf_ouse2d_strict_smoke.md`
- `slurm/20260909_sipf_ouse2d_pilot6_l9.sbatch`
- `slurm/20260909_sipf_ouse2d_pilot6_l9.md`
- `slurm/20260909_sipf_ouse2d_ou24_l9.sbatch`
- `slurm/20260909_sipf_ouse2d_ou24_l9.md`

## 结果说明

- `docs/20260909_sipf_ouse2d_port_results.md`
- `docs/20260909_sipf_ouse2d_pilot6_results.md`
- `results/pilot6/pilot6_summary.md`

## pilot6 汇总表

- `results/pilot6/tables/pilot6_run_status.csv`
- `results/pilot6/tables/pilot6_mode_summary.csv`
- `results/pilot6/tables/pilot6_time_acf.csv`
- `results/pilot6/tables/pilot6_space_acf.csv`
- `results/pilot6/tables/pilot6_noise_psd.csv`
- `results/pilot6/tables/pilot6_surface_psd.csv`
- `results/pilot6/tables/pilot6_surface_ratio.csv`

这些表来自 `results_sipf_ouse2d_pilot6_l9_20260909/analysis_t1000`，即膜厚统计采用三模式共同有效的 `t<=1.0` 窗口；OU 噪声 ACF 使用完整探针轨迹。

## pilot6 图

- `results/pilot6/figures/pilot6_fig4_temporal_acf.png`：SHA-256 `10bbb09a5c8262bc8ffec88c43aebcffb31d108e0e666a859e7d7e2447af77d8`。
- `results/pilot6/figures/pilot6_fig4_spatial_acf.png`：SHA-256 `414c6a832bfaa4e6076a7b662d85adc708123886fcebc27fc5aea3b3f10617a1`。
- `results/pilot6/figures/pilot6_fig5_noise_psd.png`：SHA-256 `6674ebc04109452e46a63a890980b142ba3676000a687412ecd5da51e6564102`。
- `results/pilot6/figures/pilot6_fig5_surface_psd.png`：SHA-256 `f4a0e719c963c74f7ce99a5ad4bb9b40e2cd0dfeadd4d06def6bf0916b22d897`。

## 直接依赖

- `20260909_sipf_ouse2d_strict_build.sh` 直接编译求解器，并生成运行时需要但不入库的 `thinfilm_ouse2d_strict` 与 `build.sha256`。
- 三个 `.sbatch` 文件直接调用该可执行文件；每个 run 会复制求解器源码和 `build.sha256` 作为远端溯源材料。
- 求解器直接依赖 Basilisk 的 `poisson.h`、`run.h`、`view.h`、`grid/tree.h` 以及脚本指定的 OpenMPI/GNU 工具链和链接库。
- 两个分析脚本依赖 NumPy；pilot6 绘图还依赖 Matplotlib、LaTeX 工具链和外部 `academic_style.py`。后者位于本机 Codex 技能目录，不在源工作区，未入库。
- 分析脚本读取各 run 的 `run_meta.txt`、完成标记、求解器日志、`noise_probe.csv`、膜厚场与交错面噪声场；这些大体积原始输入未入库。

在 `F:\CorrelatedNoise` 中未发现上述脚本直接引用的其他项目内源码。`academic_style.py` 是唯一识别出的项目外 Python helper，已在 README 中声明重绘要求。

## 明确跳过

- `results_sipf_ouse2d_pilot6_l9_20260909/runs/` 全部原始 run 数据。
- 原始 `hfield`、面噪声场、`.bin`、每条完整探针轨迹。
- `thinfilm_ouse2d_strict`、`build.sha256`、Slurm `.out/.err`、`run.stdout/run.stderr`。
- 1.9 GB 原始数据包和任何超过 20 MB 的单文件。
- PDF 重复图、SSH 配置、主机连接信息、token、密码和其他凭据。

## 仓库辅助文件

- `README.md`：模型、参数、SIPF 运行方法、分析命令和验收边界。
- `MANIFEST.md`：本清单。
- `requirements.txt`：本地分析的 Python 包依赖。
- `.gitignore`、`.gitattributes`：阻止误提交生成物并固定文本换行。
