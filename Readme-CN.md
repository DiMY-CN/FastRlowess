# FastRLOWESS（多通道、快速、免工具箱的鲁棒 LOWESS 平滑）

> **亮点**：基于 **C++ (MEX)** 加速、**多通道向量化**、支持 **delta（稀疏拟合+线性插值）**、**NaN 友好**、**不依赖任何工具箱**。
> 相比 Signal Processing Toolbox（SPT）中的 `rlowess`（`smooth`/`smoothdata`），在 `delta = 1` 下常见速度提升：**单通道 ≈ 2.8×**、**双通道 ≈ 3.5×**、**三通道 ≈ 4×**；通道越多，加速越明显。`delta > 1` 时，运行时间通常近似再按 `delta` 倍下降（近似线性加速）。

---

## 目录

* [RLOWESS 是什么](#rlowess-是什么)
* [与低通滤波/普通平滑的对比](#与低通滤波普通平滑的对比)
* [为何需要这个实现](#为何需要这个实现)
* [特性](#特性)
* [安装与编译](#安装与编译)
* [快速上手](#快速上手)
* [函数签名与参数](#函数签名与参数)
* [示例：可视化与基准对比](#示例可视化与基准对比)
* [性能与注意事项](#性能与注意事项)
* [引用与参考](#引用与参考)
* [许可](#许可)

---

## RLOWESS 是什么

**LOWESS/LOESS**（Locally Weighted Scatterplot Smoothing）是**局部加权回归**的非参数平滑方法。

* 本项目采用 **局部线性回归（order=1）** + **三次立方（tricube）距离权**；
* 再用 **Tukey bisquare** 对残差做**鲁棒再加权**（迭代多次），削弱离群点影响；
* 输出能在强噪声或含峰值/离群情况下更稳定地提取趋势。

在**等间隔采样**的一维时间序列中，可将 LOWESS 理解为“随位点滑动的局部线性回归”，窗口越大，越“低频/平滑”。

---

## 与低通滤波/普通平滑的对比

* **低通滤波（FIR/IIR）**：基于**频域**思想，具备明确的频率响应；但在**边界**处易出现振铃/畸变，且对**离群点较敏感**，强尖峰可能引入波纹；需要选择/设计滤波器参数（阶数、截止频率、窗函数等）。
* **普通平滑（移动平均 / Savitzky–Golay）**：

  * 移动平均对离群点敏感；
  * SG 平滑拟合局部多项式（卷积实现），保形能力强，但**非鲁棒**，尖峰会影响拟合。
* **RLOWESS（本项目）**：

  * **鲁棒**（离群点被降权），对尖峰/突发干扰不敏感；
  * **KNN 风格窗口**（按索引对称扩张），边界表现更自然；
  * **非频率线性**方法，不能精确给出“截止频率”，但**窗口越大等效平滑越强**；
  * 适合**趋势提取**与**含缺失/离群的传感器数据**。

---

## 为何需要这个实现

Matlab 官方 **Signal Processing Toolbox** 虽然提供了 `rlowess`（位于`smooth`/`smoothdata`函数中），但存在：

1. **速度相对较慢**；
2. **不支持多通道加速**：给定一个 `N×M` 数据，官方实现实际为 **逐通道独立处理**，耗时近似处理`N×1` 数据的M 倍；
3. **不支持 Python `statsmodels.lowess` 的 `delta` 参数**（“每隔 `delta` 点拟合一次，中间线性插值”），在大规模数据上很重要。

因此我们实现了 **FastRLOWESS**：

* C++ (MEX) 内核 + 向量化处理 **一次性**平滑所有通道；
* 支持 `delta` **稀疏拟合+线性插值**，显著减少计算量；
* **Base MATLAB 即可使用**，无需任何工具箱。

在 `demo_fast_rlowess.m` 中有**详细效果与速度对比**；`demo_fast_rlowess.mlx` 提供可交互的 **Live Script** 版本（可直接打开查看图表与结果）。

---

## 特性

* **多通道向量化**：所有非平滑维度视为“通道”，一次性拟合，加速明显；
* **C++ (MEX) 加速**：核心循环用 C++ 实现；
* **支持 `delta`**：`delta>1` 时，仅在 `1:delta:N` 处拟合，中间线性插值，**大幅降耗**；
* **NaN 友好**：`omitmissing` 忽略窗内的 NaN（全 NaN 则输出 NaN）；`includemissing` 遇 NaN 则输出 NaN；
* **免工具箱**：仅需 Base MATLAB；
* **与官方语义等价**：`delta=1`、默认参数下，结果与 SPT `rlowess` **等价**；
* **默认鲁棒迭代=5**：与 SPT `rlowess` 一致（Python `statsmodels.lowess` 默认为 3）。

---

## 安装与编译

仓库已提供编译后的rlowess_cpp. mexw64文件，可直接在Windows 64 位系统中使用，无需再次编译rlowess_cpp.cpp文件。只需将rlowess_cpp. mexw64和rlowess_fast.m文件添加至Matlab的搜索目录中。
对于其他操作系统，请编译该cpp文件为相应的mex文件。

```matlab
% 1) 选择编译器（首次需要）
mex -setup C++

% 2) 进入cpp文件所在目录并编译
mex -R2018a -O CXXFLAGS="$CXXFLAGS -O3" rlowess_cpp.cpp

% 3) 添加 rlowess_fast.m 和 mex 文件所在路径为Matlab搜索目录
```

> macOS/Linux/Windows 下均可。若需自定义编译选项，参考 `mex -help`。

---

## 快速上手

```matlab
x = randn(10000,1);           % 单通道
win = 101;                    % 窗口长度（自动转为奇数）
y1  = rlowess_fast(x, 1, win);                 % dim=1，默认 iter=5、delta=1、nanflag="omitmissing"

% 加速：每隔 10 点拟合一次，中间线性插值
y2 = rlowess_fast(x, 1, win, 'delta',10);

% 多通道（2 通道）
X = [x, x + 0.2*randn(size(x))];
Y = rlowess_fast(X, 1, win);                   % 一次性处理两个通道
```

---

## 函数签名与参数

```matlab
yhat = rlowess_fast(x, dim, window)
yhat = rlowess_fast(___, nanflag)
yhat = rlowess_fast(___, Name, Value)
```

* **`x`**：`double` 数组（向量/矩阵/N 维），在 `dim` 维度平滑，其余维度视为通道；
* **`dim`**：平滑维度（正整数）。典型一维时间序列取 `dim=1`（沿行向下）；
* **`window`**：窗口长度（样本数，自动转为奇数，并裁切不超过 `size(x,dim)`）；
* `nanflag`（默认 `'omitmissing'`）：`'omitmissing'|'omitnan'|'includemissing'|'includenan'`，含义与matlab官方实现一致；
* **`名称-值参数`**：
  * `iter`（默认 `5`）：鲁棒再加权迭代次数（Tukey-bisquare，尺度=每通道 `6*MAD`）；
  * `delta`（默认 `1`）：**稀疏拟合间隔**。仅在 `1:delta:N` 处做加权回归，其余点**线性插值**；

**返回**：`yhat` 与 `x` 同尺寸；在 `dim` 维度为 RLOWESS 平滑结果。

---

## 示例：可视化与基准对比

* `demos/demo_fast_rlowess.m`：脚本版 Demo，包含：

  * **含/不含 NaN** 的曲线对比图（阴影标注缺失区间）；
  * 与 `smoothdata(...,'rlowess')` 的**误差与速度对比**（1/2/3 通道）；
  * `delta=10` 的**三种通道**精度（Normalized RMSE）与速度对比；
* `demos/demo_fast_rlowess.mlx`：Live Script 版（**可直接打开查看图表**）。

---

## 性能与注意事项

* **典型速度（delta=1）**：
  单通道 **~2.8×**、双通道 **~3.5×**、三通道 **~4×** 于 SPT `smoothdata`的rlowess方法。通道数越多，**加速越明显**（共享预计算 + 向量化）。
  `delta>1` 时，时间开销通常**近似按 `delta` 倍下降**。
  **数据中存在部分 NaN** 时，本实现的 NaN 处理与向量化屏蔽**开销更低**，**相对 SPT 的加速比例将会更高**。
* **边界**：窗口使用“就近 KNN + 对称扩展”，确保边缘也稳定有 `window` 个样本。
* **非均匀采样**：当前按**索引距离**加权（默认等时间步），如采样不均匀，建议先重采样到等间隔。
* **delta 的影响**：`delta` 越大，速度越快，但**在拟合点之间使用线性插值**，会带来轻微近似误差；通常对趋势影响很小。
* **可重复性**：基准结果与 CPU/BLAS/编译器、MATLAB 版本有关；脚本中以**固定迭代中位数**计时，受限于计算机状态计时模块有时会出现异常，导致多通道（通道数为M）处理的耗时远超单通道的M倍（本实现和官方的`smoothdata`均可能出现此问题），建议重新运行计时模块，通常可以观察到正常计时结果。
* **Matlab版本**：
	* 主目录中的 **`rlowess_fast.m`** 使用 **`arguments`** 语法（R2019 b+），提供更好的参数校验与调用提示体验。
	* 考虑到 R2019 b 之前的版本不支持 `arguments`，我们在 **`./matlab-old-compat/`** 中提供了使用 **`varargin`** 实现的兼容版本 **`rlowess_fast.m`**。
	* **两者的调用语法**（位置参数与名称-值对）一致。  
	* **唯一差异**：主目录新版（`arguments` 版）**不支持**将名称-值参数**以 `struct` 一次性传入**（这是 `arguments` 的限制）；旧版兼容实现支持这两种写法。

---

## 引用与参考

* Cleveland, W. S. (1979). *Robust locally weighted regression and smoothing scatterplots*. JASA.
* Cleveland, W. S., & Devlin, S. J. (1988). *Locally weighted regression: an approach to regression analysis by local fitting*. JASA.
* MATLAB Documentation: `smooth`, `smoothdata`（`'rlowess'`）。
* `statsmodels.nonparametric.smoothers_lowess.lowess`（Python）：`delta` 参数说明与实现笔记。

---

## 许可

* 代码与文档的许可见仓库中的 `LICENSE` 文件。

---

## 致谢

* 感谢 MATLAB 社区与开源实现提供的启发与测试基线。
* 若你在生产中使用，欢迎提交 issue/PR 分享数据规模、通道数与加速比！
