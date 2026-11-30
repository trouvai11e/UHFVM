# UHFVM

本项目为论文 *A family of upwind high-order finite volume methods for convection-diffusion problems on rectangular meshes* 的 MATLAB 数值代码，实现了矩形网格上的迎风高阶有限体积元方法，用于求解对流–扩散问题。

## 环境

- MATLAB。
- `JacobiGL.m` 与 `JacobiGQ.m`：用于生成 Gauss–Lobatto 节点和 Gauss 求积点，已随仓库提供。
- `data/`：18 个算例结果缓存已随仓库提供，缓存完整时可直接加载结果并绘图。

## 运行

在 MATLAB 中将本仓库设为当前文件夹，然后运行：

```matlab
run_Test_UHFVM_1  % 制造解收敛阶算例
run_Test_UHFVM_2  % 内部层算例
```

`run_Test_UHFVM_1` 计算或加载误差与收敛阶并绘图；`run_Test_UHFVM_2` 计算或加载数值解，绘制 `k = 1、2、4` 的结果。两个脚本均会关闭已有图窗，需要保留图像时请先手动导出。

脚本仅在对应 MAT 缓存不存在时重新求解。若需从头计算，请先备份并移走 `data/` 中相应缓存，再运行入口脚本；新生成的结果仍保存至 `data/`。

## 代码结构

- `run_Test_UHFVM_*.m`：示例入口、误差后处理与绘图。
- `fvemQkSolver.m`、`fvemQkWUSolver.m`：普通迎风与加权迎风求解器。
- `fvemAssemble*.m`、`getQk*error.m`：离散项装配与误差计算。
- `generate*.m`、`JacobiGL.m`、`JacobiGQ.m`：网格、基函数、映射及求积节点生成。
- `data/`：误差、收敛阶、网格与数值解缓存。

## 论文

Renhui Teng, Yonghai Li, Hongtao Yang, Qin Zhou, Xia Cui, *A family of upwind high-order finite volume methods for convection-diffusion problems on rectangular meshes*, **Computers & Mathematics with Applications**, 206 (2026), 80–96.

DOI：[10.1016/j.camwa.2025.12.023](https://doi.org/10.1016/j.camwa.2025.12.023)
