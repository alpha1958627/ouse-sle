# ouse-sle —— 关联噪声（OU–SE）驱动的二维薄液膜 SLE

求解二维周期薄液膜的**随机润滑方程（SLE）**：在确定性通量上叠加**守恒型随机面通量的散度**。
噪声为空间平方指数相关 + 时间 Ornstein–Uhlenbeck（OU–SE），用于复现 Lockerby 等人关联噪声论文的
Fig.4 / Fig.5（噪声 ACF / PSD、膜厚谱）。

> **与 [sle-tcw](https://github.com/alpha1958627/sle-tcw) 的关系**：本仓库相当于 SLE_TCW 的 TCW 求解器
> 加上分离压与 OU–SE 噪声的三模式二维移植版。SLE_TCW 的 `tcw/solvers/sle_L31_C035.c` 取 `COEFF_A = 0.0`
> （无分离压，纯 TCW 线性谱对照）；本仓库取 `COEFF_A = 0.00365527777778`。

## 物理问题

- 二维周期薄液膜，润滑近似下由分离压与表面张力驱动。
- 关联噪声（OU–SE）代替白噪声，考察噪声相关性对膜厚涨落谱的影响。
- 三种噪声模式对照：细网格白噪声、粗网格白噪声插值、OU–SE。

## 控制方程

Picard 收敛后（由 `solver/20260909_sipf_ouse2d_strict_template.c` 的 `solve_thin_film` / `residual_thin_film` 反推）：

```
∂_t h = ∇·[ hⁿ ∇p ] + ∇·J_s
p     = −∇²h + A ( h⁻ᵐ − h_* h⁻ᵈᵈ )
```

| 参数 | 取值 |
|---|---|
| 迁移率指数 `n` | 3 |
| 吸引指数 `m` | 3 |
| 排斥指数 `dd` | 5 |
| `h_*` | `0.1^(dd−3) = 0.01` |
| 吸引系数 `A` | `0.00365527777778` |
| 噪声强度 `φ` | `COEFF_VARPHI = 1/36` |

代码中的对应记号：`D = ff^n`（面算术平均）、`pres = −∇²h`、
`beta = −nA h^{n−m−1} + dd·A·h_*·h^{n−dd−1}`、`gamma` 为对应 Newton 项。

该符号约定给出 `∂_t h = −h³∇⁴h`，与 SLE_TCW 解析解的 `e^{−2k⁴τ}` 衰减一致。

区域 `L0 = 166.666666667`（`= 100/h0`，`h0 = 0.60` 批次），初值 `h ≡ 1`（可用 `restore("Layer-00029100")` 重启）。

### 随机通量

```
flux = √(2φ) · h^{3/2} · noise_scale / Δ_noise · ξ
```

OU–SE 模式额外乘：

```
√( σ⁴ τ Λ(h/σ) Υ(Δ/σ) Θ(dt/τ) / (2π h³ Δ dt) ) · 0.520484
```

`Λ / Υ / Θ` 为代码内的 `tcw_Lambda` / `tcw_Upsilon` / `tcw_Theta`，例如
`Λ(x) = 1 − 3x² − e^{−x²}(1 − 2x²) + 2√π x³ erf x`。

## 数值方法

### 噪声生成 —— 周期离散谱滤波

> 仓库内**没有 Cholesky / SVD / 特征分解**。关联噪声由 FFT 谱滤波直接生成。

`tcw_se_innovation_field` 在 `n = 2^level` 的周期网格上做离散谱滤波：

1. 生成白场
2. FFT
3. 乘 `exp(−σ²q²/8)`
4. IFFT
5. 去均值并归一化到单位方差

得到平方指数相关场：`ACF = exp(−r²/σ²)`，`PSD ∝ exp(−σ²k²/4)`。

白数用 **counter-based hash RNG**（SplitMix64 + Box–Muller）：`tcw_hash_gaussian` 以
`seed / ix / iy / component / timestep` 为 key，因此结果**与 MPI 分区无关**，可复现。

### 时间推进 —— 一阶 IMEX

- 确定性算子整体**隐式**（`mg_solve` + Picard）
- 噪声通量散度**冻结在旧时刻 `h`**（`h_noise_old`），放进**同一步隐式方程右端**
- `dt` 固定（`tcw_fixed_dt = 1`），`T2OR = 0`，二阶 `ckstp` 分支被编译掉

### 空间离散

- **有限体积**：`h` 在单元中心，噪声与通量在交错面
- `pres` 用二阶中心差分
- `grid/tree.h` 虽被 include，但 `init_grid` 建的是均匀网格，AMR 的 `adapt` 事件**整体注释掉**
- 线性解用 Basilisk multigrid（`nrelax = 4`，容差运行时给定）+ Picard（`tol = 1e-8`，`max = 30`）

## 关键假设

- 周期边界（`periodic(right/top)`）；质量守恒实测漂移 `1e-13 ~ 1e-12`
- 长波 / 润滑近似：`p` 只含 `−∇²h` 与分离压，**无惯性、无滑移**，迁移率 `h³`
- 噪声统计：
  - 空间平方指数相关，`σ = 1.3020833`（`= L8 的 2Δ = L9 的 4Δ`）
  - 时间 OU，`τ = 0.01`，`α = exp(−dt/τ)`、`β = √(1−α²)`，精确离散
  - `x` / `y` 两分量互相独立，各自定义在自身交错面格（`tcw_se_sample`，shift 0.5）
- 厚度截断默认关闭（`floor = 0`），出现负膜厚直接判失败（`numeric_guard`）

### 三种噪声模式

| mode | 含义 |
|---|---|
| 0 | 细网格白噪声 |
| 1 | Level-6 粗网格白噪声双线性插值，方差按 `((1−tx)²+tx²)((1−ty)²+ty²)` 归一 |
| 2 | OU–SE 关联噪声 |

> `mode 1` 的 Level 6 是**编译期宏** `TCW_NOISE_LEVEL`，不能运行时改。
> `MODE` 的默认宏值是 1，但所有脚本都显式传参。

### 幅值标定 —— 重要提醒

`Eq.(52)` 是一维 STFE 的严格结果；二维情形用 SIPF 六个 realization 标定出乘子 `0.520484`，属**工程映射**而非严格推导。

现有 README 中「white limit → 1」的说法**不成立**。代码核实：

- `h = 1`、`σ = 1.302` 时 `Λ(h/σ) = 0.490`
- `Δ/σ, dt/τ → ∞` 的极限比值约 `0.553`（因 `Λ(x) ~ 1.5x⁴`），不是 1
- pilot6 实际参数下比值仅 **`0.0454`**

乘 `0.520484` 后，OU 噪声幅值约为白噪声前因子的 **2.4%**。这个量级在使用时必须注意。

另外，OU 网格到交错面的双线性插值会引入**额外的高频衰减**（`tx` / `ty` 恰为 0.5 时等价于两点平均）。

## 程序清单

| 路径 | 作用 |
|---|---|
| `solver/20260909_sipf_ouse2d_strict_template.c` | 唯一的 Basilisk C 求解器（44 KB），含 multigrid / Picard、FFT OU 生成器、探针、快照、日志、退出码 |
| `solver/…template.md` | argv 接口说明与二维幅值边界 |
| `scripts/20260909_sipf_ouse2d_strict_build.sh` | SIPF 上用 `qcc -D_MPI=1 -O2` 构建 `thinfilm_ouse2d_strict`，写 `build.sha256` |
| `scripts/20260909_sipf_ouse2d_strict_analyze.py` | smoke 验收（步数、失败数、质量、正膜厚、ACF / PSD） |
| `scripts/20260909_sipf_ouse2d_pilot6_analyze.py` | pilot6 ensemble 统计与四张图（5% / 10% 门限、退出码 0/2） |
| `scripts/academic_style_20260909.py` | 8×6 inch、20 pt、LaTeX、600 dpi 绘图样式 |
| `slurm/*.sbatch` | smoke（6 任务）、pilot6（三模式 × 6 realization，18 任务）、ou24（OU realization 07–30，24 任务）；均 8 ranks、`C64`、拒绝覆盖已有目录 |
| `docs/` | 二维移植与 pilot6 原始结果记录 |
| `results/pilot6/` | 汇总 CSV + 4 张 PNG + `pilot6_summary.md` |

### 输出文件

`log_restart`、`solver_convergence.log`、`noise_probe.csv`、
`noise/noise_*_{x,y}_*.bin`、`tcw_t%06d.hfield`。

重启用 `restore` 机制。

## 运行

### 依赖

- Basilisk `qcc`（`poisson.h` / `run.h` / `view.h` / `grid/tree.h`，链接 `-lglutils -lfb_tiny -lm`）
- OpenMPI 4.0.3 `mpicc`
- 本地分析 `requirements.txt`：`numpy`、`matplotlib`
- 重绘图需 LaTeX + `dvipng` + `dvips`

### 编译

```sh
# 先把求解器 cp 到 $ROOT
ROOT=… BASILISK=… bash scripts/20260909_sipf_ouse2d_strict_build.sh
```

### 运行

```sh
sbatch slurm/20260909_sipf_ouse2d_strict_smoke.sbatch   # smoke
sbatch slurm/…pilot6_l9…                               # pilot6
sbatch slurm/…ou24_l9…                                 # ou24
```

后两者用 `SOURCE_ROOT` 读取已构建的可执行文件与 `build.sha256`。

### 命令行 17 个参数

```
thinfilm_ouse2d_strict  seed  dt  steps  tau  mode
                        sample_every  snapshot_every  probe_every
                        sigma  ou_grid_level  legacy  factor
                        solver_level  mg_tol  picard_tol  picard_max  height_floor
```

`argv[13]`（solver_level）限制在 6–10；`mode 2` 需要 `τ > 0`。

### 后处理

```sh
python scripts/20260909_sipf_ouse2d_strict_analyze.py <root>
python scripts/20260909_sipf_ouse2d_pilot6_analyze.py <root> \
    --film-end 1000 --out … [--ou-extra-root …]
```

## 结果图（pilot6）

![OU-SE temporal ACF](results/pilot6/figures/pilot6_fig4_temporal_acf.png)

![OU-SE spatial ACF](results/pilot6/figures/pilot6_fig4_spatial_acf.png)

![OU-SE noise PSD](results/pilot6/figures/pilot6_fig5_noise_psd.png)

![Three-mode film-height PSD](results/pilot6/figures/pilot6_fig5_surface_psd.png)

## 相关仓库

| 仓库 | 关系 |
|---|---|
| [sle-tcw](https://github.com/alpha1958627/sle-tcw) | 上游大项目；本仓库是其 TCW 求解器 + 分离压 + OU–SE 噪声 |
| [supported-film-rupture](https://github.com/alpha1958627/supported-film-rupture) | 附壁膜 SLE，实空间局部迁移率 |
| [interf-extract-md](https://github.com/alpha1958627/interf-extract-md) | 从 MD 轨迹算实测涨落谱 |
