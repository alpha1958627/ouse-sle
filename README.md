# OU-SE / SLE 二维论文复现代码

本仓库保存 2026-09-09 在 SIPF 上实际使用的二维随机薄膜方程（SLE）求解、构建、Slurm 提交、诊断、统计和绘图代码，以及 Level-9 pilot6 的小体积汇总结果。源码与结果从只读工作区 `F:\CorrelatedNoise` 整理；原始场、可执行文件和 Slurm 日志未入库。

## 模型与三种噪声

求解器在二维周期区域内推进含分离压的薄膜方程，并把守恒随机面通量的散度放入同一步隐式方程右端。三种运行模式为：

| `mode` | 名称 | 定义 |
|---:|---|---|
| 0 | `WHITE_FINE` | 计算网格上的时空独立白噪声 |
| 1 | `LINEAR_L6` | Level-6 粗网格白噪声经双线性插值，时间独立 |
| 2 | `OU_SE` | 空间平方指数相关、时间 Ornstein-Uhlenbeck 相关的交错面噪声 |

OU-SE 的目标协方差为 `exp(-r^2/sigma^2)` 和 `exp(-|dt|/tau)`；时间更新系数使用实际步长 `alpha=exp(-dt/tau)`。当前二维实现使用论文 Eq. (52) 比值及经 SIPF 六 realization 标定的二维面通量乘子 `0.520484`。这一乘子是二维工程映射，不代表论文一维 STFE 绝对幅值的逐点严格等同。

## 当前工况

| 参数 | 值 |
|---|---:|
| 周期区域长度 `L0` | `166.666666667` |
| 生产分离压系数 `A` | `0.00365527777778` |
| 随机强度 `varphi` | `0.0277777777778` |
| Level | `9`（smoke 同时检查 `8/9`） |
| `dt` | `0.001` |
| `tau` | `0.01` |
| `sigma` | `1.30208333333594` |
| pilot 步数 | `6000` |
| MG / Picard 容差 | `1e-6` / `1e-8` |
| Picard 最大次数 | `30` |
| 厚度硬截断 | 关闭；负厚度触发失败 |

求解器完整命令行接口见 [`solver/20260909_sipf_ouse2d_strict_template.md`](solver/20260909_sipf_ouse2d_strict_template.md)。

## 目录

- `solver/`：Basilisk C 求解器及日期说明。
- `scripts/`：SIPF 构建、smoke 分析、pilot6 统计与绘图代码及日期说明。
- `slurm/`：smoke、三模式 pilot6、OU 额外 24 realization 提交脚本及日期说明。
- `docs/`：二维移植和 pilot6 的原始结果记录。
- `results/pilot6/`：`t<=1.0` 共同有效窗口的汇总 CSV、Markdown 和四张 600 dpi PNG。
- `MANIFEST.md`：逐项文件清单、依赖和未入库内容。

## SIPF 构建与运行

脚本保留了实际 SIPF 默认路径。提交前应先在 SIPF 创建对应目录，并把求解器放到构建根目录：

```bash
export ROOT=/public/home/ljh/20260909_sipf_ouse2d_strict_imex_r2
export BASILISK=/public/home/ljh/pnas_sharp_interface_20260812/basilisk/src
mkdir -p "$ROOT"
cp solver/20260909_sipf_ouse2d_strict_template.c "$ROOT/"
ROOT="$ROOT" BASILISK="$BASILISK" bash scripts/20260909_sipf_ouse2d_strict_build.sh
```

构建需要 Basilisk `qcc`、OpenMPI 4.0.3 `mpicc` 及脚本列出的链接库。构建会生成未入库的 `thinfilm_ouse2d_strict` 和 `build.sha256`。

三个 Slurm 文件内含本次实际使用的绝对输出目录。按顺序运行 smoke、pilot6，再按需要补充 OU 时间 ACF 样本：

```bash
sbatch slurm/20260909_sipf_ouse2d_strict_smoke.sbatch
sbatch slurm/20260909_sipf_ouse2d_pilot6_l9.sbatch
sbatch slurm/20260909_sipf_ouse2d_ou24_l9.sbatch
```

`pilot6` 与 `ou24` 通过 `SOURCE_ROOT` 读取已构建的求解器和 `build.sha256`。这些脚本会拒绝覆盖已存在的工况目录。

## 本地分析

```bash
python -m pip install -r requirements.txt
python scripts/20260909_sipf_ouse2d_strict_analyze.py /path/to/strict-results
python scripts/20260909_sipf_ouse2d_pilot6_analyze.py /path/to/pilot6-results \
  --film-end 1000 --out /path/to/pilot6-results/analysis_t1000
```

合并 OU realization 07--30 时增加 `--ou-extra-root /path/to/ou24-results`。pilot6 绘图脚本原样保留了本次运行使用的外部 `academic_style.py` 导入：`~/.codex/skills/matplotlib-academic-figures/scripts`。该 helper 不在源工作区，故未复制；重绘需要该 helper、Matplotlib、NumPy、LaTeX、`dvipng` 和 `dvips`。已生成的四张图已随仓库提供。

## 已验收与未验收边界

`strict smoke` 的六个任务均完成 1000 步，无 NaN、负膜厚、MPI 错误或求解失败，质量相对漂移约为 `1e-14`，支持 Level-9 稳定运行和采用 `MG=1e-6`。

pilot6 在共同窗口 `t<=1.0` 内三种模式均为 6/6 有效。OU 空间 ACF 最大相对误差 `0.5144%`（5% 门限，通过），噪声 PSD 最大相对误差 `6.5357%`（10% 门限，通过）；OU 时间 ACF 点估计误差 `10.5849%`（5% 门限，未通过），但目标曲线的 95% CI 覆盖率为 100%。完整 6000 步窗口中 `WHITE_FINE` 有 3/6 条轨迹因膜厚穿零而退出，`LINEAR_L6` 和 `OU_SE` 为 6/6 完成。

因此，这批结果支持二维移植、数值安全和部分 Fig. 4/5 统计验收，但不是三模式各 30 realization 的正式整图复现；非线性膜厚谱也是模型比较诊断，不是论文线性谱的严格恒等复现。

![OU-SE temporal ACF](results/pilot6/figures/pilot6_fig4_temporal_acf.png)

![OU-SE spatial ACF](results/pilot6/figures/pilot6_fig4_spatial_acf.png)

![OU-SE noise PSD](results/pilot6/figures/pilot6_fig5_noise_psd.png)

![Three-mode film-height PSD](results/pilot6/figures/pilot6_fig5_surface_psd.png)

## 数据边界

仓库不包含原始 `hfield`/二进制场、各 run 的探针轨迹、`thinfilm_ouse2d_strict` 可执行文件、`build.sha256`、Slurm 原始日志或 1.9 GB 数据包。所有入库文件均小于 20 MB。
