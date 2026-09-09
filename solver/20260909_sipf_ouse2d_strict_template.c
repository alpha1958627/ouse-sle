/**
 * @file    thinfilm_stochastic.c
 * @brief   Stochastic Thin-Film Equation (STFE) solver .
 * @date    2026-01-04
 * @author  <Liang jiahua/Department of Modern Mechanics,USTC><liangjh@mail.ustc.edu.cn>
 * @version 2.1.0 (2026-09-09)
 *
 * 2026-09-03 OU-SE update (paper: Lockerby et al., correlated-noise FH):
 *  - mode 2 flux amplitude now carries the paper Eq.(52) ratio
 *      sigma^4 tau Lambda(h/sigma) Upsilon(Dx/sigma) Theta(dt/tau)/(2 pi h^3 Dx dt),
 *    which goes to 1 in the white limit (Dx/sigma, dt/tau -> inf), so mode 2
 *    reverts exactly to the white-noise prefactor when correlation is
 *    unresolved. The 20260902 legacy scaling is kept behind argv[11]=1.
 *  - sigma and the OU noise-grid level are command-line inputs (argv[9], argv[10]).
 *  - argv[12] multiplies the Eq.(52) amplitude for the 2D face-flux calibration scan.
 *  - each OU component lives directly on its staggered face lattice, avoiding an
 *    unintended transverse bilinear-filter factor at uniform LEVEL=8.
 *  - log_restart gains a trailing r_rms (rms interface height) column.
 *
 * 2026-09-09 strict SIPF port:
 *  - uses the h0=0.60 production nondimensional coefficients and L0;
 *  - exposes grid level, multigrid tolerance and Picard controls at runtime;
 *  - advances OU memory with the actual time step and records solver convergence;
 *  - inserts the stochastic divergence into the implicit right-hand side;
 *  - disables the positivity floor by default for spectrum/ACF reproduction.
 */

 #include "poisson.h"
 #include "run.h"
 #include "view.h"
 #include "grid/tree.h"
 #include <sys/stat.h>
 #include <string.h>
 #include <stdbool.h>
 #include <stdlib.h>
 #include <limits.h>
 #include <stdio.h>
 #include <math.h>
 #include <time.h>
#include <stdint.h>
#include <complex.h>

 /* --- 全局参数与宏定义 (原 parameters.h & layer.c) --- */

 #define T2OR 0          // 0: 一阶时间积分, 1: 二阶时间积分

 // 物理系数
 #define COEFF_A 0.00365527777778
 #define COEFF_VARPHI 0.0277777777778
#define TCW_DIAGNOSTIC_NO_DETERMINISTIC 0

// 0: fine-grid white, 1: coarse-64 bilinear, 2: periodic OU-SE.
#define TCW_NOISE_MODE_DEFAULT 1
#define TCW_NOISE_LEVEL 6

/* 2026-09-03 OU-SE (mode 2) switches */
static int tcw_ouse_legacy_scale = 0; /* 0: Eq.(52) ratio; 1: 20260902 legacy */
static int tcw_ouse_level = 0;       /* 0: noise grid = LEVEL_MIN; else 1<<level */
static double tcw_ouse_amp_multiplier = 1.; /* 2D face-flux calibration only */
static double tcw_r_rms = 0.0;       /* rms(h - <h>) interface roughness */
static double tcw_mg_tolerance = 1e-8;
static double tcw_picard_tolerance = 1e-8;
static int tcw_picard_max = 30;
static double tcw_height_floor = 0.;
static long tcw_solver_calls = 0, tcw_solver_failures = 0;
static int tcw_solver_max_picard = 0, tcw_solver_max_mg_cycles = 0;
static double tcw_solver_max_update = 0., tcw_solver_max_residual = 0.;
static int tcw_run_failed = 0;
static double tcw_Lambda (double xi);
static double tcw_Upsilon (double xi);
static double tcw_Theta (double xi);
static double tcw_grid_delta (void);
static int tcw_ouse_grid_level (void);

 // 目录路径
 char dirFlowFields[] = "dat/";
 char dirFigures[]    = "png/";

 // 全局物理参数

 double n_exp = 3.0;     // 指数 n
 double m_exp = 3.0;     // 指数 m
 double dd_exp = 5.0;    // 指数 dd (分离压)

 // 时间步长参数
 double DTMAX = 5e-5;
 double DTMIN = 5e-5;
double tcw_dt = 1e-3;
int tcw_test_steps = 3;
int tcw_stop_index = 2;
 double dtold;
 double errorstep = 0.;

 // --- 体积统计 ---
double V_total  = 0.0;   // ∫ h dA
double V_excess = 0.0;   // ∫ max(h - HOUT, 0) dA（可选）
double HOUT = 0.1;
static uint64_t tcw_noise_seed = 1;       // 若你有基底厚度（hout），填对应值；没有就保持 0


static int tcw_noise_mode = TCW_NOISE_MODE_DEFAULT;
static double tcw_tau = 0.;
static double tcw_sigma = 0.;
static int tcw_fixed_dt = 1;
static int tcw_sample_every = 10000;
static int tcw_noise_snapshot_every = 10000;
static int tcw_noise_probe_every = 10;
static int tcw_noise_snapshot_index = 0;
static int tcw_noise_initialized = 0;
static int tcw_noise_n = 0;
static double *tcw_se_field[2] = {NULL, NULL};
static double *tcw_se_innovation = NULL;
static double complex *tcw_se_fft = NULL;
static double complex *tcw_se_col = NULL;

 // 网格与求解器状态变量
 scalar h[], hi[], l[], h_noise_old[], tcw_stochastic_rhs[];
 static int tcw_stochastic_rhs_active = 0;
 #if T2OR
 scalar h2[], h1[], err[];
 #endif

 double hmin, hmin1;
 int lm = 8;
 int levelm;
 int LEVEL_MAX = 8;
 int LEVEL_MIN = 8;
 /* --- 输出管理功能 (原 outputManager.h & myoutput.h) --- */

 /**
  * @brief 创建目录 (如果不存在)
  */

void write_hfield_binary(const char *path) {
    int n = 1 << LEVEL_MIN;
    double *buf = calloc((size_t)n * (size_t)n, sizeof(double));
    foreach() {
        int ix = (int)floor((x - X0)/Delta);
        int iy = (int)floor((y - Y0)/Delta);
        if (ix >= 0 && ix < n && iy >= 0 && iy < n)
            buf[(size_t)iy * (size_t)n + (size_t)ix] = h[];
    }
#if _MPI
    double *sum = NULL;
    if (pid() == 0) sum = calloc((size_t)n * (size_t)n, sizeof(double));
    MPI_Reduce(buf, sum, n * n, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    free(buf); buf = sum;
#endif
    if (pid() == 0) {
        FILE *fp = fopen(path, "wb");
        fwrite(&n, sizeof(int), 1, fp);
        fwrite(buf, sizeof(double), (size_t)n * (size_t)n, fp);
        fclose(fp);
    }
    if (buf) free(buf);
}

void create_directory(const char *path) {
    if (pid() == 0) {
        char temp_path[256];
        strncpy(temp_path, path, 255);
        temp_path[255] = '\0';

        // 确保路径以 '/' 结尾 (为了兼容性，虽然 mkdir 不需要)
        size_t len = strlen(temp_path);
        if (len > 0 && temp_path[len - 1] != '/')
            strncat(temp_path, "/", 255 - len);

        struct stat st = {0};
        if (stat(temp_path, &st) == -1 && mkdir(temp_path, 0700) != 0)
            fprintf(stderr, "Warning: Could not create directory %s\n", temp_path);
    }
#if _MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

 /**
  * @brief 保存二进制数据 (原 myoutput.h 中的 output_data)
  *
  * @param list 要保存的标量列表 (如 {h})
  * @param fname 完整文件路径
  */
 void save_binary_data(scalar *list, const char *fname) {
     FILE *fh = fopen(fname, "w");
     if (!fh) {
         fprintf(stderr, "Error: Cannot open file %s for writing.\n", fname);
         return;
     }

     for (scalar f in list) {
         boundary({f});

 #if _MPI
         // MPI 并行模式下的输出逻辑
         scalar index = {-1};
         index = new scalar;
         z_indexing(index, true);

         // 计算每个单元的数据大小
         #if dimension == 2
             const int len = 5 * sizeof(double); // level, x, y, Delta, val
         #elif dimension == 3
             const int len = 6 * sizeof(double); // level, x, y, z, Delta, val
         #endif

         foreach() {
             if (is_local(cell)) {
                 long offset = index[] * len;
                 fseek(fh, offset, SEEK_SET);

                 double lvl = (double)level;
                 double val = f[];

                 fwrite(&lvl, sizeof(double), 1, fh);
                 fwrite(&x, sizeof(double), 1, fh);
                 fwrite(&y, sizeof(double), 1, fh);
                 #if dimension == 3
                 fwrite(&z, sizeof(double), 1, fh);
                 #endif
                 fwrite(&Delta, sizeof(double), 1, fh);
                 fwrite(&val, sizeof(double), 1, fh);
             }
         }
         delete({index});
 #else
         // 串行模式下的输出逻辑
         foreach() {
             double lvl = (double)level;
             double val = f[];

             fwrite(&lvl, sizeof(double), 1, fh);
             fwrite(&x, sizeof(double), 1, fh);
             fwrite(&y, sizeof(double), 1, fh);
             #if dimension == 3
             fwrite(&z, sizeof(double), 1, fh);
             #endif
             fwrite(&Delta, sizeof(double), 1, fh);
             fwrite(&val, sizeof(double), 1, fh);
         }
 #endif
     }
     fclose(fh);
 }

 /* --- 求解器结构体与核心函数 (原 layer.c) --- */

 struct EquationParams {
     scalar f;
     double dt;
     double m;
     double n;
     double dd;
     face vector D;
     face vector beta;
     face vector gamma;
     scalar lambda;
     double tolerance;
 };

 /**
  * @brief 计算残差
  */
 static double residual_thin_film(scalar *al, scalar *bl, scalar *resl, void *data) {
     scalar h_sol = al[0], b_rhs = bl[0], res = resl[0];
     struct EquationParams *p = (struct EquationParams *)data;

     (const) face vector alpha = p->D;
     (const) face vector beta = p->beta;
     (const) face vector gamma = p->gamma;
     (const) scalar lambda = p->lambda;

     double maxres = 0.;
     face vector g[], hf[];

     foreach_face()
         hf.x[] = face_gradient_x(h_sol, 0);

     boundary((scalar *){hf});

     scalar pres[];
     foreach() {
         pres[] = 0.;
         foreach_dimension()
             pres[] -= (hf.x[1] - hf.x[0]) / Delta;
     }
     boundary({pres});

     foreach_face() {
         g.x[] = alpha.x[] * face_gradient_x(pres, 0);
         hf.x[] = beta.x[] * face_gradient_x(h_sol, 0) +
                  gamma.x[] * (h_sol[] + h_sol[-1]) / 2.;
     }
     // 替换 boundary_flux 为 boundary
     boundary((scalar *){g, hf});

     foreach(reduction(max:maxres)) {
         res[] = b_rhs[] - lambda[] * h_sol[];
         foreach_dimension()
             res[] -= (g.x[1] - g.x[]) / Delta +
                      (hf.x[1] - hf.x[]) / Delta ;

         if (fabs(res[]) > maxres)
             maxres = fabs(res[]);
     }
     boundary(resl);
     return maxres;
 }

 /**
  * @brief 松弛/平滑函数
  */
 static void relax_thin_film(scalar *al, scalar *bl, int l, void *data) {
     scalar h_sol = al[0], b_rhs = bl[0];
     struct EquationParams *p = (struct EquationParams *)data;

     (const) face vector alpha = p->D;
     (const) face vector beta = p->beta;
     (const) face vector gamma = p->gamma;
     (const) scalar lambda = p->lambda;

 #if JACOBI
     scalar c[];
 #else
     scalar c = h_sol;
 #endif

     foreach_level_or_leaf(l) {
         double num = sq(sq(Delta)) * b_rhs[];
         double den = lambda[] * sq(sq(Delta));

         den -= 5 * (alpha.x[] + alpha.x[1] + alpha.y[] + alpha.y[1]);
         den += 0.5 * Delta * sq(Delta) * (gamma.x[1] - gamma.x[] + gamma.y[1] - gamma.y[]);

         foreach_dimension() {
             num -= (beta.x[1] * h_sol[1] + beta.x[] * h_sol[-1]) * sq(Delta);
             den -= (beta.x[1] + beta.x[]) * sq(Delta);
         }

         num -= alpha.x[] * (-h_sol[-2] - h_sol[-1,-1] + 5*h_sol[-1] - h_sol[-1,1] + h_sol[0,-1] + h_sol[0,1] + h_sol[1]) +
                alpha.x[1] * (h_sol[-1] + h_sol[0,-1] + h_sol[0,1] - h_sol[1,-1] + 5*h_sol[1] - h_sol[1,1] - h_sol[2]) +
                alpha.y[] * (-h_sol[-1,-1] + h_sol[-1] - h_sol[0,-2] + 5*h_sol[0,-1] + h_sol[0,1] - h_sol[1,-1] + h_sol[1]) +
                alpha.y[1] * (h_sol[-1] - h_sol[-1,1] + h_sol[0,-1] + 5*h_sol[0,1] - h_sol[0,2] + h_sol[1] - h_sol[1,1]);

         num -= 0.5 * Delta * sq(Delta) * (h_sol[1]*gamma.x[1] - h_sol[-1]*gamma.x[] +
                                           h_sol[0,1]*gamma.y[1] - h_sol[0,-1]*gamma.y[]);
         c[] = num / den;
     }

 #if JACOBI
     foreach_level_or_leaf(l)
         h_sol[] = (h_sol[] + 2. * c[]) / 3.;
 #endif
 }

 /**
  * @brief 求解器主函数
  */
 trace
 mgstats solve_thin_film(scalar f_scalar, double dt_step, double m_val, double n_val, double dd_val, int timestep) {
     struct EquationParams p;
     p.dt = dt_step;
     p.f = f_scalar;
     p.m = m_val;
     p.n = n_val;
     p.dd = dd_val;
     p.tolerance = tcw_mg_tolerance;

     if (p.dt == 0.) {
         mgstats s = {0};
         return s;
     }

     scalar f = p.f;
     scalar b[], fold[], fa[];
     const scalar lambda[] = -1. / p.dt;

     face vector D[], beta[], gamma[];

     foreach() {
         fold[] = f[];
     }

     double maxres;
     mgstats s;
     int niter = 0;

     // 初始化噪声场

     do {
         foreach_face()
             beta.x[] = face_gradient_x(f, 0);

         boundary((scalar *){beta});

         scalar pres[];
         foreach() {
             pres[] = 0.;
             foreach_dimension()
                 pres[] -= (beta.x[1] - beta.x[0]) / Delta;
         }
         boundary({pres});

         face vector g[];

         foreach_face() {
             double hstar = pow(0.1, p.dd - 3.);
             double ff = (f[] + f[-1]) / 2.;

             if (ff <= 0) ff = 1e-9;

             D.x[] = pow(ff, p.n);

             beta.x[] = -p.n * COEFF_A * pow(ff, p.n - p.m - 1.) +
                           p.dd * COEFF_A * hstar * pow(ff, p.n - p.dd - 1.);

             gamma.x[] = p.n * pow(ff, p.n - 1.) * (pres[] - pres[-1]) / Delta -
                           p.n * COEFF_A * (p.n - p.m - 1.) * pow(ff, p.n - p.m - 2.) * (f[] - f[-1]) / Delta +
                           p.dd * COEFF_A * hstar * (p.n - p.dd - 1.) * pow(ff, p.n - p.dd - 2.) * (f[] - f[-1]) / Delta;

             g.x[] = gamma.x[] * ff;
         }
         boundary((scalar *){g});

         foreach() {
             b[] = -fold[] / p.dt;
             if (tcw_stochastic_rhs_active)
                 b[] -= tcw_stochastic_rhs[];
             fa[] = f[];
             foreach_dimension()
                 b[] += (g.x[1] - g.x[]) / Delta;
         }

         restriction({beta, D, lambda, gamma});

         p.lambda = lambda;
         p.D = D;
         p.beta = beta;
         p.gamma = gamma;

         s = mg_solve({f}, {b}, residual_thin_film, relax_thin_film,
                      &p, 4, NULL, 0, tcw_mg_tolerance);

         maxres = 0;
         foreach(reduction(max:maxres)) {
             double res = fabs(f[] - fa[]);
             if (res > maxres)
                 maxres = res;
         }
         boundary({fa});
         niter++;

     } while (maxres > tcw_picard_tolerance && niter < tcw_picard_max);

     tcw_solver_calls++;
     if (niter > tcw_solver_max_picard) tcw_solver_max_picard = niter;
     if (s.i > tcw_solver_max_mg_cycles) tcw_solver_max_mg_cycles = s.i;
     if (maxres > tcw_solver_max_update) tcw_solver_max_update = maxres;
     if (s.resa > tcw_solver_max_residual) tcw_solver_max_residual = s.resa;
     if (!isfinite(maxres) || !isfinite(s.resa) ||
         maxres > tcw_picard_tolerance || s.resa > tcw_mg_tolerance) {
         tcw_solver_failures++;
         if (pid() == 0)
             fprintf(stderr,
                     "TCW_SOLVER_FAIL step=%d picard=%d update=%.12g mg_cycles=%d mg_residual=%.12g picard_tol=%.12g mg_tol=%.12g\n",
                     timestep, niter, maxres, s.i, s.resa,
                     tcw_picard_tolerance, tcw_mg_tolerance);
     }

     return s;
 }

 /**
  * @brief 自适应时间步长调整 (原 lininterp)
  */
 double adjust_timestep(double h1, double h2, double dt_curr, int lm_curr, double dtmax_curr, int step_idx) {
     // 检查数值不稳定性
     int error = (step_idx > 100 && h2 > 100);

 #if _MPI
     MPI_Allreduce(MPI_IN_PLACE, &error, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
 #endif

     if (error) {
         if (pid() == 0)
             fprintf(stderr, "Error: Instability detected. Step=%d, h_max=%g\n", step_idx, h2);
 #if _MPI
         MPI_Finalize();
 #endif
         exit(EXIT_FAILURE);
     }

     // 寻找全局最小高度
     double h_min_local = h1;
     double h_min_global = h1;

 #if _MPI
     MPI_Allreduce(&h_min_local, &h_min_global, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
 #endif

     // 经验公式调整 dtmax
     if (h_min_global < 0.5) {
         dtmax_curr = 0.000134 * pow(55.901699, h_min_global);
     }

     if (pid() == 0) {
         printf("Status: h_min=%g dt=%g dtmax=%g lm=%d t=%g step=%08d\n",
                h_min_global, dt_curr, dtmax_curr, lm_curr, t, step_idx);
     }

     return dtmax_curr;
 }

 /* --- 主程序 --- */
int main(int argc, char *argv[]) {
    unsigned int seed = argc > 1 ? (unsigned int)strtoul(argv[1], NULL, 10) : 1u;
    tcw_noise_seed = seed;
    if (argc > 2) tcw_dt = strtod(argv[2], NULL);
    if (argc > 3) tcw_test_steps = (int)strtol(argv[3], NULL, 10);
    if (argc > 4) tcw_tau = strtod(argv[4], NULL);
    if (argc > 5) tcw_noise_mode = (int)strtol(argv[5], NULL, 10);
    if (argc > 6) tcw_sample_every = (int)strtol(argv[6], NULL, 10);
    if (argc > 7) tcw_noise_snapshot_every = (int)strtol(argv[7], NULL, 10);
    if (argc > 8) tcw_noise_probe_every = (int)strtol(argv[8], NULL, 10);
    double tcw_sigma_cli = argc > 9 ? strtod(argv[9], NULL) : 0.;
    if (argc > 10) tcw_ouse_level = (int)strtol(argv[10], NULL, 10);
    if (argc > 11) tcw_ouse_legacy_scale = (int)strtol(argv[11], NULL, 10);
    if (argc > 12) tcw_ouse_amp_multiplier = strtod(argv[12], NULL);
    if (argc > 13) LEVEL_MIN = LEVEL_MAX = (int)strtol(argv[13], NULL, 10);
    if (argc > 14) tcw_mg_tolerance = strtod(argv[14], NULL);
    if (argc > 15) tcw_picard_tolerance = strtod(argv[15], NULL);
    if (argc > 16) tcw_picard_max = (int)strtol(argv[16], NULL, 10);
    if (argc > 17) tcw_height_floor = strtod(argv[17], NULL);
    if (!(tcw_dt > 0.) || tcw_test_steps < 2) return 2;
    if (tcw_noise_mode == 2 && !(tcw_tau > 0.)) return 3;
    if (tcw_noise_mode == 2 && !(tcw_ouse_amp_multiplier > 0.)) return 5;
    if (LEVEL_MIN < 6 || LEVEL_MIN > 10 || !(tcw_mg_tolerance > 0.) ||
        !(tcw_picard_tolerance > 0.) || tcw_picard_max < 1 ||
        tcw_height_floor < 0.) return 6;
    tcw_stop_index = tcw_test_steps - 1;
    periodic(right);
    periodic(top);
    origin(0., 0.);
    L0 = 166.666666667;
    init_grid(1 << LEVEL_MIN);
    tcw_sigma = tcw_sigma_cli > 0. ? tcw_sigma_cli : 2.*L0/(1 << LEVEL_MIN);
    if (tcw_noise_mode == 2 && !(tcw_sigma > 0.)) return 4;
    if (pid() == 0)
        fprintf(stderr, "TCW_CONFIG level=%d n=%d L0=%.13g dt=%.13g tau=%.13g sigma=%.13g mode=%d steps=%d ouse_grid=%d scale=%s amp_multiplier=%.13g mg_tol=%.13g picard_tol=%.13g picard_max=%d height_floor=%.13g\n",
                LEVEL_MIN, 1 << LEVEL_MIN, L0, tcw_dt, tcw_tau, tcw_sigma,
                tcw_noise_mode, tcw_test_steps, 1 << tcw_ouse_grid_level(),
                tcw_ouse_legacy_scale ? "legacy20260902" : "eq52",
                tcw_ouse_amp_multiplier, tcw_mg_tolerance,
                tcw_picard_tolerance, tcw_picard_max, tcw_height_floor);
    if (pid() == 0 && tcw_noise_mode == 2 && !tcw_ouse_legacy_scale) {
        /* one-shot Eq.(52) amplitude-ratio diagnostic at h0 = 1. */
        double dxc = tcw_grid_delta();
        double lam = tcw_Lambda(1./tcw_sigma);
        double ups = tcw_Upsilon(dxc/tcw_sigma);
        double th  = tcw_Theta(tcw_dt/tcw_tau);
        double r2  = sq(sq(tcw_sigma))*tcw_tau*lam*ups*th/
                     (2.*pi*dxc*tcw_dt);
        fprintf(stderr, "TCW_OUSE_RATIO eq52_amp_factor=%.8g base_factor=%.8g multiplier=%.8g lambda=%.6g upsilon=%.6g theta=%.6g dx=%.6g\n",
                (r2 > 0. ? sqrt(r2) : 0.)*tcw_ouse_amp_multiplier,
                r2 > 0. ? sqrt(r2) : 0., tcw_ouse_amp_multiplier,
                lam, ups, th, dxc);
    }
    run();
    return tcw_run_failed ? 7 : 0;
}

event init(i = 0) {
    create_directory(dirFlowFields);
    create_directory(dirFigures);
    create_directory("noise");
    if (!restore(file = "Layer-00029100")) {
        if (pid() == 0) printf("Initializing simulation...\n");
        hmin = 1.;
        hmin1 = 1. + 1e-9;
        foreach() h[] = 1.;
        boundary({h});
    }
}
static uint64_t tcw_mix64 (uint64_t z) {
    z += 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27))*0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static double tcw_u01 (uint64_t key) {
    return ((double)(tcw_mix64(key) >> 11) + .5)*(1./9007199254740992.);
}

static int tcw_wrap_n (int i, int n) {
    return (i % n + n) % n;
}

/* --- 2026-09-03: variance functions, Lockerby et al. Eqs. (20)/(49)/(52) --- */
static double tcw_Lambda (double xi) {
    double x2 = xi*xi;
    return 1. - 3.*x2 - exp(-x2)*(1. - 2.*x2)
         + 2.*sqrt(pi)*x2*xi*erf(xi);
}
static double tcw_Upsilon (double xi) {
    return exp(-xi*xi) - 1. + sqrt(pi)*xi*erf(xi);
}
static double tcw_Theta (double xi) {
    return xi - 1. + exp(-xi);
}
/* OU-SE noise-grid level: 0 = follow LEVEL_MIN (20260902 behavior). */
static int tcw_ouse_grid_level (void) {
    if (tcw_ouse_level > 0 && tcw_ouse_level < 17) return tcw_ouse_level;
    return LEVEL_MIN;
}

static double tcw_hash_gaussian (int ix, int iy, unsigned component,
                                 int timestep, int n, uint64_t tag) {
    uint64_t key = tcw_noise_seed ^ tag;
    key ^= (uint64_t)tcw_wrap_n(ix, n)*0x9e3779b97f4a7c15ULL;
    key ^= (uint64_t)tcw_wrap_n(iy, n)*0xbf58476d1ce4e5b9ULL;
    key ^= (uint64_t)component*0x94d049bb133111ebULL;
    key ^= (uint64_t)timestep*0xd6e8feb86659fd93ULL;
    double u1 = tcw_u01(key), u2 = tcw_u01(key ^ 0xa0761d6478bd642fULL);
    return sqrt(-2.*log(u1))*cos(2.*pi*u2);
}

static double tcw_grid_delta (void);

static double tcw_face_gaussian_native (double xx, double yy,
                                        unsigned component, int timestep) {
    int n = 1 << LEVEL_MIN;
    double d = tcw_grid_delta();
    int ix = (int)floor((xx - X0)/d);
    int iy = (int)floor((yy - Y0)/d);
    return tcw_hash_gaussian(ix, iy, component, timestep, n,
                             0x243f6a8885a308d3ULL);
}

static double tcw_grid_delta (void) {
    return L0/(1 << LEVEL_MIN);
}

static double tcw_noise_delta (void) {
    return L0/(1 << TCW_NOISE_LEVEL);
}

static double tcw_face_gaussian_l6 (double xx, double yy, unsigned component,
                                    int timestep) {
    double d = tcw_noise_delta();
    double gx = (xx - X0)/d, gy = (yy - Y0)/d;
    int ix = (int)floor(gx), iy = (int)floor(gy);
    double tx = gx - ix, ty = gy - iy;
    double z = (1.-tx)*(1.-ty)*tcw_hash_gaussian(ix, iy, component, timestep,
                                                  1 << TCW_NOISE_LEVEL,
                                                  0x13198a2e03707344ULL)
             + tx*(1.-ty)*tcw_hash_gaussian(ix+1, iy, component, timestep,
                                             1 << TCW_NOISE_LEVEL,
                                             0x13198a2e03707344ULL)
             + (1.-tx)*ty*tcw_hash_gaussian(ix, iy+1, component, timestep,
                                            1 << TCW_NOISE_LEVEL,
                                            0x13198a2e03707344ULL)
             + tx*ty*tcw_hash_gaussian(ix+1, iy+1, component, timestep,
                                       1 << TCW_NOISE_LEVEL,
                                       0x13198a2e03707344ULL);
    double var = ((1.-tx)*(1.-tx) + tx*tx)*
                 ((1.-ty)*(1.-ty) + ty*ty);
    return z/sqrt(var);
}

static void tcw_fft1d (double complex *a, int n, int inverse) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double complex tmp = a[i]; a[i] = a[j]; a[j] = tmp;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double angle = (inverse ? 2. : -2.)*pi/len;
        double complex wlen = cos(angle) + I*sin(angle);
        for (int i = 0; i < n; i += len) {
            double complex w = 1.;
            for (int j = 0; j < len/2; j++) {
                double complex u = a[i+j];
                double complex v = a[i+j+len/2]*w;
                a[i+j] = u + v;
                a[i+j+len/2] = u - v;
                w *= wlen;
            }
        }
    }
    if (inverse)
        for (int i = 0; i < n; i++) a[i] /= n;
}

static void tcw_fft2d (double complex *a, int n, int inverse) {
    for (int y = 0; y < n; y++) tcw_fft1d(a + (size_t)y*n, n, inverse);
    for (int x = 0; x < n; x++) {
        for (int y = 0; y < n; y++) tcw_se_col[y] = a[(size_t)y*n+x];
        tcw_fft1d(tcw_se_col, n, inverse);
        for (int y = 0; y < n; y++) a[(size_t)y*n+x] = tcw_se_col[y];
    }
}

static void tcw_se_ensure (void) {
    int want = 1 << tcw_ouse_grid_level();
    if (tcw_noise_n == want && tcw_se_field[0]) return;
    tcw_noise_n = want;
    size_t nn = (size_t)tcw_noise_n*tcw_noise_n;
    for (int c = 0; c < 2; c++)
        tcw_se_field[c] = calloc(nn, sizeof(double));
    tcw_se_innovation = calloc(nn, sizeof(double));
    tcw_se_fft = calloc(nn, sizeof(double complex));
    tcw_se_col = calloc(tcw_noise_n, sizeof(double complex));
    if (!tcw_se_field[0] || !tcw_se_field[1] || !tcw_se_innovation ||
        !tcw_se_fft || !tcw_se_col) {
        fprintf(stderr, "OU-SE allocation failed for %d x %d field\n",
                tcw_noise_n, tcw_noise_n);
        exit(EXIT_FAILURE);
    }
}

static void tcw_se_innovation_field (unsigned component, int timestep) {
    int n = tcw_noise_n;
    size_t nn = (size_t)n*n;
    for (int iy = 0; iy < n; iy++)
        for (int ix = 0; ix < n; ix++) {
            size_t p = (size_t)iy*n + ix;
            tcw_se_fft[p] = tcw_hash_gaussian(ix, iy, component, timestep, n,
                                               0x3c6ef372fe94f82bULL);
        }
    tcw_fft2d(tcw_se_fft, n, 0);
    double dx = L0/n;
    for (int iy = 0; iy < n; iy++) {
        int ky = iy <= n/2 ? iy : iy - n;
        for (int ix = 0; ix < n; ix++) {
            int kx = ix <= n/2 ? ix : ix - n;
            double qx = 2.*pi*kx/L0, qy = 2.*pi*ky/L0;
            double amp = exp(-.125*tcw_sigma*tcw_sigma*(qx*qx + qy*qy));
            size_t p = (size_t)iy*n + ix;
            tcw_se_fft[p] *= amp;
        }
    }
    tcw_fft2d(tcw_se_fft, n, 1);
    double mean = 0., var = 0.;
    for (size_t p = 0; p < nn; p++) mean += creal(tcw_se_fft[p]);
    mean /= nn;
    for (size_t p = 0; p < nn; p++) {
        double z = creal(tcw_se_fft[p]) - mean;
        tcw_se_innovation[p] = z;
        var += z*z;
    }
    var = sqrt(var/nn);
    if (!(var > 0.)) var = 1.;
    for (size_t p = 0; p < nn; p++) tcw_se_innovation[p] /= var;
    (void)dx;
}

static void tcw_prepare_noise (int timestep, double dt_step) {
    if (tcw_noise_mode != 2) return;
    tcw_se_ensure();
    double alpha = exp(-dt_step/tcw_tau);
    double beta = sqrt(fmax(0., 1.-alpha*alpha));
    size_t nn = (size_t)tcw_noise_n*tcw_noise_n;
    for (int c = 0; c < 2; c++) {
        tcw_se_innovation_field(c, timestep);
        if (!tcw_noise_initialized)
            for (size_t p = 0; p < nn; p++) tcw_se_field[c][p] = tcw_se_innovation[p];
        else
            for (size_t p = 0; p < nn; p++)
                tcw_se_field[c][p] = alpha*tcw_se_field[c][p] + beta*tcw_se_innovation[p];
    }
    tcw_noise_initialized = 1;
}

static double tcw_se_sample (double xx, double yy, unsigned component) {
    int n = tcw_noise_n;
    double d = L0/n;
    /* component 0: x faces (i,j+1/2); component 1: y faces (i+1/2,j).
       A stationary periodic FFT field is translation invariant, so assigning the
       two independent arrays to these shifted lattices preserves the SE spectrum. */
    double gx = (xx - X0)/d - (component ? .5 : 0.);
    double gy = (yy - Y0)/d - (component ? 0. : .5);
    int ix = (int)floor(gx), iy = (int)floor(gy);
    double tx = gx - ix, ty = gy - iy;
    ix = tcw_wrap_n(ix, n); iy = tcw_wrap_n(iy, n);
    int ix1 = tcw_wrap_n(ix+1, n), iy1 = tcw_wrap_n(iy+1, n);
    double *a = tcw_se_field[component];
    return (1.-tx)*(1.-ty)*a[(size_t)iy*n+ix]
         + tx*(1.-ty)*a[(size_t)iy*n+ix1]
         + (1.-tx)*ty*a[(size_t)iy1*n+ix]
         + tx*ty*a[(size_t)iy1*n+ix1];
}

static double tcw_noise_value (double xx, double yy, unsigned component,
                               int timestep) {
    if (tcw_noise_mode == 0)
        return tcw_face_gaussian_native(xx, yy, component, timestep);
    if (tcw_noise_mode == 2)
        return tcw_se_sample(xx, yy, component);
    return tcw_face_gaussian_l6(xx, yy, component, timestep);
}

static double tcw_time_scale (double dt_step) {
    if (tcw_noise_mode != 2 || !tcw_ouse_legacy_scale)
        return 1./sqrt(dt_step); /* Eq.(52) carries all tau corrections via tcw_Theta */
    double x = dt_step/tcw_tau;
    double theta = x + expm1(-x);
    return sqrt(tcw_tau*theta)/dt_step;
}

static void tcw_write_noise_snapshot (int timestep) {
    if (tcw_noise_snapshot_every <= 0 || timestep <= 0 ||
        timestep % tcw_noise_snapshot_every) return;
    if (pid() != 0) return;
    int n = tcw_noise_mode == 2 ? tcw_noise_n : 1 << LEVEL_MIN;
    double dn = L0/n;
    char name[128];
    for (int c = 0; c < 2; c++) {
        snprintf(name, sizeof(name), "noise/noise_%c_%06d.bin", c ? 'y' : 'x', timestep);
        FILE *fp = fopen(name, "wb");
        if (!fp) continue;
        fwrite(&n, sizeof(int), 1, fp);
        for (int iy = 0; iy < n; iy++)
            for (int ix = 0; ix < n; ix++) {
                double z;
                if (tcw_noise_mode == 2) z = tcw_se_field[c][(size_t)iy*n+ix];
                else z = tcw_noise_value(X0+(ix+.5)*dn, Y0+(iy+.5)*dn,
                                         c, timestep);
                fwrite(&z, sizeof(double), 1, fp);
            }
        fclose(fp);
    }
    /* Save the dimensionless noise at the exact x/y face locations used below.
       The raw OU-grid files above remain useful for checking the FFT generator. */
    int nf = 1 << LEVEL_MIN;
    double df = L0/nf;
    for (int c = 0; c < 2; c++) {
        snprintf(name, sizeof(name), "noise/noise_face_%c_%06d.bin", c ? 'y' : 'x', timestep);
        FILE *fp = fopen(name, "wb");
        if (!fp) continue;
        fwrite(&nf, sizeof(int), 1, fp);
        for (int iy = 0; iy < nf; iy++)
            for (int ix = 0; ix < nf; ix++) {
                double xx = X0 + (ix + (c ? .5 : 0.))*df;
                double yy = Y0 + (iy + (c ? 0. : .5))*df;
                double z = tcw_noise_value(xx, yy, c, timestep);
                fwrite(&z, sizeof(double), 1, fp);
            }
        fclose(fp);
    }
    tcw_noise_snapshot_index++;
}

static void tcw_write_noise_probe (int timestep, double dt_step) {
    static int header_written = 0;
    if (tcw_noise_probe_every <= 0 || timestep <= 0 ||
        timestep % tcw_noise_probe_every) return;
    if (pid() != 0) return;
    FILE *fp = fopen("noise_probe.csv", header_written ? "a" : "w");
    if (!fp) return;
    if (!header_written) {
        fprintf(fp, "step,t,dt,mode,xface0,yface0,xface_mid,yface_mid\n");
        header_written = 1;
    }
    double d = tcw_grid_delta();
    double xm = X0 + .5*L0, ym = Y0 + .5*L0;
    fprintf(fp, "%d,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g\n",
            timestep, t, dt_step, tcw_noise_mode,
            tcw_noise_value(X0,Y0+.5*d,0,timestep),
            tcw_noise_value(X0+.5*d,Y0,1,timestep),
            tcw_noise_value(xm,ym+.5*d,0,timestep),
            tcw_noise_value(xm+.5*d,ym,1,timestep));
    fclose(fp);
}

void prepare_stochastic_rhs (scalar f_old, double dt_step, int timestep) {
    tcw_prepare_noise(timestep, dt_step);
    tcw_write_noise_snapshot(timestep);
    tcw_write_noise_probe(timestep, dt_step);
    double dnoise = tcw_noise_mode == 1 ? tcw_noise_delta() : tcw_grid_delta();
    double noise_scale = tcw_time_scale(dt_step);
    /* 2026-09-03: Eq.(52)/Eq.(51) amplitude ratio,
       sqrt(sigma^4 tau Lambda(h/sigma) Upsilon(Dx/sigma) Theta(dt/tau)/(2 pi h^3 Dx dt));
       -> 1 as Dx/sigma, dt/tau -> inf (exact white-noise limit). Dx is the solver
       cell size Delta: the element the scheme averages over (paper Sec. 4.2). */
    int use_eq52 = tcw_noise_mode == 2 && !tcw_ouse_legacy_scale;
    face vector flux[];
    foreach_face(x) {
        double ff = (f_old[] + f_old[-1])/2.;
        if (ff <= 0.) ff = 1e-9;
        double amp = sqrt(2.*COEFF_VARPHI)*pow(ff, 1.5)*noise_scale/dnoise;
        if (use_eq52)
            amp *= sqrt(fmax(sq(sq(tcw_sigma))*tcw_tau*
                             tcw_Lambda(ff/tcw_sigma)*
                             tcw_Upsilon(Delta/tcw_sigma)*
                             tcw_Theta(dt_step/tcw_tau), 0.)/
                        (2.*pi*ff*ff*ff*Delta*dt_step))*tcw_ouse_amp_multiplier;
        flux.x[] = amp*tcw_noise_value(x, y, 0, timestep);
    }
    foreach_face(y) {
        double ff = (f_old[] + f_old[-1])/2.;
        if (ff <= 0.) ff = 1e-9;
        double amp = sqrt(2.*COEFF_VARPHI)*pow(ff, 1.5)*noise_scale/dnoise;
        if (use_eq52)
            amp *= sqrt(fmax(sq(sq(tcw_sigma))*tcw_tau*
                             tcw_Lambda(ff/tcw_sigma)*
                             tcw_Upsilon(Delta/tcw_sigma)*
                             tcw_Theta(dt_step/tcw_tau), 0.)/
                        (2.*pi*ff*ff*ff*Delta*dt_step))*tcw_ouse_amp_multiplier;
        flux.y[] = amp*tcw_noise_value(x, y, 1, timestep);
    }
    boundary((scalar *){flux});
    foreach() {
        tcw_stochastic_rhs[] = 0.;
        foreach_dimension()
            tcw_stochastic_rhs[] += (flux.x[1] - flux.x[])/Delta;
    }
    boundary({tcw_stochastic_rhs});
}
event stability(i++) {
    if (tcw_fixed_dt) {
        dt = dtnext(tcw_dt);
        return 0.;
    }
    double cap = hmin < 0.1 ? 1e-3 : (hmin < 0.5 ? 5e-3 : 1e-2);
    if (i > 0 && i % 20 == 0 && tcw_dt < cap) tcw_dt *= 1.25;
    if (tcw_dt > cap) tcw_dt = cap;
    if (tcw_dt < 1e-3) tcw_dt = 1e-3;
    dt = dtnext(tcw_dt);
}



event integration(i++) {
 #if T2OR
     // 二阶时间积分
     dt = dtnext(ckstp(DTMIN, DTMAX, dtold, errorstep));
     dtold = dt;
     foreach() {
         h2[] = h[];
         h1[] = h[];
     }
     boundary({h2, h1});

     solve_thin_film(h1, dt, m_exp, n_exp, dd_exp, i);
     solve_thin_film(h2, dt / 2., m_exp, n_exp, dd_exp, i);
     solve_thin_film(h2, dt / 2., m_exp, n_exp, dd_exp, i);

     double errormax = 0;
     foreach() {
         h[] = 2. * h2[] - h1[];
         err[] = fabs(h2[] - h1[]);
         if (err[] > errormax)
             errormax = err[];
     }
     boundary({h2, h1});
     stats s = statsf(err);
     errorstep = sqrt(s.sum);
#else
     // First-order IMEX: old-state multiplicative noise enters the same
     // implicit solve as a fixed right-hand-side flux divergence.
     dtold = dt;
     foreach() h_noise_old[] = h[];
     boundary({h_noise_old});
    prepare_stochastic_rhs(h_noise_old, dt, i);
#if !TCW_DIAGNOSTIC_NO_DETERMINISTIC
    tcw_stochastic_rhs_active = 1;
    solve_thin_film(h, dt, m_exp, n_exp, dd_exp, i);
    tcw_stochastic_rhs_active = 0;
#else
    foreach() h[] += dt*tcw_stochastic_rhs[];
    boundary({h});
#endif
#endif

     // 更新统计信息与限制器
     double minres = 1000;
     int levelmax = 1;
     levelm = -1;
     hmin1 = hmin;

     foreach(reduction(min:minres) reduction(max:levelmax)) {
         if (tcw_height_floor > 0. && h[] < tcw_height_floor)
             h[] = tcw_height_floor;

         hi[] = h[] != 0. ? 1.0 / h[] : HUGE_VAL;
         double res = h[];
         int ll = level;

         if (res < minres) minres = res;
         if (ll > levelmax) levelmax = ll;
     }
     hmin = minres;
     lm = levelmax;
 }
//  #if TREE
// event adapt(i++) {
//     static int refined_once = 0;

//     // 1. 初始阶段全域加密逻辑
//     if (!refined_once && hmin < 0.15) {
//         refine (level < 10);
//         refined_once = 1;
//         if (pid() == 0)
//             fprintf(stderr, "Refined whole domain to level 11 at i=%d (hmin=%g, t=%g)\n", i, hmin, t);
//     }

//     // 2. 标记核心坏点
//     scalar mark[];
//     foreach() {
//         mark[] = (h[] < 0.) ? 1.0 : 0.0;
//     }
//     boundary({mark});

//     // 3. 扩散标记以覆盖半径 1.0
//     // 计算当前最细网格尺寸对应的步数
//     // 半径 R = 1.0
//     // 需要步数 N ≈ R / Delta_min
//     // L0 = 100, Level_Max = 11 -> Delta_min ≈ 100 / 2048 ≈ 0.0488
//     // N ≈ 1.0 / 0.0488 ≈ 20.5 -> 取 22 次

//     // 动态计算需要的扩散次数 (基于当前最大层级)
//     // 注意：这里用全局最大层级估算，保证覆盖范围足够大
//     double delta_min = L0 / (1 << LEVEL_MAX);
//     int n_expand = (int)(1.0 / delta_min) + 2;

//     // 限制一下上限，避免极端情况卡死
//     if (n_expand > 50) n_expand = 50;

//     // 迭代扩散
//     // 使用临时场来避免迭代过程中的方向性偏差
//     for (int k = 0; k < n_expand; k++) {
//         scalar mark_new[];
//         foreach() {
//             mark_new[] = mark[]; // 继承当前状态
//         }

//         // 遍历更新：如果邻居被标记，自己也被标记
//         foreach() {
//             if (mark[] < 0.5) { // 只有未被标记的点才需要检查
//                 // 检查周围 8 个邻居 (包括对角线，这样扩散形状更接近圆/八边形)
//                 if (mark[1,0] > 0.5 || mark[-1,0] > 0.5 ||
//                     mark[0,1] > 0.5 || mark[0,-1] > 0.5 ||
//                     mark[1,1] > 0.5 || mark[1,-1] > 0.5 ||
//                     mark[-1,1] > 0.5 || mark[-1,-1] > 0.5) {
//                     mark_new[] = 1.0;
//                 }
//             }
//         }

//         //以此更新 mark 场
//         foreach() {
//             mark[] = mark_new[];
//         }
//         boundary({mark});
//     }

//     // 4. 执行加密
//     refine(mark[] > 0.5 && level < 11);
// }
// #endif

 event volume_stats (i++) {
    double vtot = 0.0;
    double vex  = 0.0;

    double hsum = 0.0, hsum2 = 0.0, ncell = 0.0;
    foreach (reduction(+:vtot) reduction(+:vex)
             reduction(+:hsum) reduction(+:hsum2) reduction(+:ncell)) {
      double dA = sq(Delta);   // 2D 单元面积
      double hh = h[];
      vtot += hh * dA;
      hsum += hh; hsum2 += hh*hh; ncell += 1.;

      double ex = hh - HOUT;
      if (ex > 0.) vex += ex * dA;
    }

  /* 2026-09-03: no explicit MPI_Allreduce here - the foreach(reduction(+:...))
     above already sums across ranks; an extra Allreduce multiplied V_total by
     the rank count (x8 on 8 ranks). */

    V_total  = vtot;
    V_excess = vex;
    { /* 2026-09-03: rms roughness for Fig.7-style dt-convergence checks */
      double hmean = ncell > 0. ? hsum/ncell : 0.;
      double hvar  = ncell > 0. ? hsum2/ncell - hmean*hmean : 0.;
      tcw_r_rms = hvar > 0. ? sqrt(hvar) : 0.;
    }
  }

 /* --- 日志与输出事件 --- */

 event logWriting (i++) {
    if (pid() != 0) return 0.;

    const char *fname = "log_restart";

    // --- 确保表头只在“文件不存在或为空”时写一次 ---
    static int header_checked = 0;
    if (!header_checked) {
      struct stat st;
      int need_header = (stat(fname, &st) != 0) || (st.st_size == 0);

      FILE *fp0 = fopen(fname, need_header ? "w" : "a");
      if (fp0) {
        if (need_header) {
            fprintf(fp0, "i h1 h2 t dt lm V_total V_excess r_rms\n");
        }
        fclose(fp0);
      }
      header_checked = 1;
    }

    // --- 每 100 步写时间戳（追加注释行）---
    if (i % 100 == 0) {
      time_t current_time = time(NULL);

      // 更推荐把 TZ 设置移到 main() 一次性做；这里先保留你的写法
      setenv("TZ", "Asia/Shanghai", 1);
      tzset();

      struct tm *local_time = localtime(&current_time);
      char time_str[100];
      strftime(time_str, sizeof(time_str), "%Y-%m-%d %H:%M:%S", local_time);

      printf("Step %d: Time %s, LevelMax = %d\n", i, time_str, lm);

      FILE *time_log = fopen(fname, "a");
      if (time_log) {
        fprintf(time_log, "# Time: Step %d: %s, lm = %d\n", i, time_str, lm);
        fclose(time_log);
      }
    }

    // --- 正常数据行追加 ---
    FILE *fp = fopen(fname, "a");
    if (fp) {
        fprintf(fp, "%d %g %g %g %g %d %.15g %.15g %.15g\n",
                i, hmin1, hmin, t, dt, lm, V_total, V_excess, tcw_r_rms);
      fclose(fp);
    }
    fp = fopen("solver_convergence.log", i == 0 ? "w" : "a");
    if (fp) {
        if (i == 0)
            fprintf(fp, "i calls failures max_picard max_mg_cycles max_picard_update max_mg_residual\n");
        fprintf(fp, "%d %ld %ld %d %d %.15g %.15g\n", i,
                tcw_solver_calls, tcw_solver_failures,
                tcw_solver_max_picard, tcw_solver_max_mg_cycles,
                tcw_solver_max_update, tcw_solver_max_residual);
        fclose(fp);
    }
  }


 // Legacy safe_figure time event removed: it forces t=28 and t=10000.
//  event outputH_byStep(i += 100) {
//      char filename[256];
//      snprintf(filename, sizeof(filename), "%s/h_ada_%08d.bin", dirFlowFields, i);

//      // 使用合并进来的二进制保存函数
//      save_binary_data({h}, filename);
//  }
// event outputsolutionadapt(i++)
// {

// }
event outputsolutionadapt(i++ ) {
    if (i%10<0) {

      char name[80];
      sprintf (name, "dat/adasnapshot-%08d.dat", i);

      // 计算总单元数 - 所有线程参与
      int n_cells = 0;
      foreach(reduction(+:n_cells))
        n_cells++;

        FILE * fpx = fopen(name, "w");

        // 输出文件头
        fprintf(fpx, "VARIABLES= X, Y, h \n");

        // 输出单元和节点信息
        fprintf(fpx, "ZONE N=%d, E=%d, F=FEPOINT, ET=QUADRILATERAL\n",
                n_cells*4, n_cells);

        // 使用foreach_serial禁用并行，确保只有线程1执行
        foreach(serial) {
          // 输出当前进程编号
          // printf("输出节点: 进程 %d, 位置 (%g, %g)\n", omp_get_thread_num(), x, y);

          // 输出四个顶点
          fprintf(fpx, "%g\t%g\t%g\n", x - Delta/2., y - Delta/2., interpolate(h, x - Delta/2., y - Delta/2.));
          fprintf(fpx, "%g\t%g\t%g\n", x + Delta/2., y - Delta/2., interpolate(h, x + Delta/2., y - Delta/2.));
          fprintf(fpx, "%g\t%g\t%g\n", x + Delta/2., y + Delta/2., interpolate(h, x + Delta/2., y + Delta/2.));
          fprintf(fpx, "%g\t%g\t%g\n", x - Delta/2., y + Delta/2., interpolate(h, x - Delta/2., y + Delta/2.));
        }

        // 输出单元连接关系
        int node = 1;
        for (int i = 0; i < n_cells; i++) {
          fprintf(fpx, "%d %d %d %d\n", node, node+1, node+2, node+3);
          node += 4;
        }

        fclose(fpx);

      }
    }

    event outputsolution(i++ ) {

        if (0)
       {
         char dump_name[80];
         sprintf(dump_name, "Lay/Layer-%08d", i);
         dump (file = dump_name);
       //   if(i==2) {
       //  dump (file = "hinit");}
           int NN= pow(2,LEVEL_MIN);
           double dl1=L0/NN;
         char name[80];
         sprintf (name, "dat/snapshot-%08d.dat", i);
         FILE *  fpx = fopen(name, "w");
         fprintf(fpx,"VARIABLES= X, Y, h \n");
         fprintf(fpx,"ZONE I=%d,J=%d, F=POINT \n",NN,NN);
         for (double y = 0.5*dl1 ; y <=L0-0.5*dl1 ; y += dl1)
         {
           for (double x = 0.5*dl1 ; x <=L0-0.5*dl1 ; x += dl1)
           {
           fprintf(fpx,"%g\t %g\t %g\n ",x,y,interpolate(h,x,y));
           }
         }
         fclose(fpx);

       }
       }


event tcw_samples(i++) {
    if (tcw_sample_every > 0 && i > 0 && i % tcw_sample_every == 0) {
        char name[80];
        snprintf(name, sizeof(name), "tcw_t%06d.hfield", i);
        write_hfield_binary(name);
        if (pid() == 0)
            fprintf(stderr, "TCW_SAMPLE step=%d t=%.12g file=%s\n",
                    i, t, name);
    }
    return 0;
}

event numeric_guard(i++) {
    if (!isfinite(hmin) || hmin <= 0. || tcw_solver_failures > 0) {
        tcw_run_failed = 1;
        if (pid() == 0)
            fprintf(stderr,
                    "NUMERIC_GUARD hmin=%.12g t=%.12g i=%d solver_failures=%ld\n",
                    hmin, t, i, tcw_solver_failures);
        return 1;
    }
    return 0;
}

event tcw_stop(i = tcw_stop_index) {
    if (pid() == 0)
        fprintf(stderr,
                "TCW_SOLVER_SUMMARY calls=%ld failures=%ld max_picard=%d max_mg_cycles=%d max_picard_update=%.12g max_mg_residual=%.12g\n",
                tcw_solver_calls, tcw_solver_failures,
                tcw_solver_max_picard, tcw_solver_max_mg_cycles,
                tcw_solver_max_update, tcw_solver_max_residual);
    return 1;
}
