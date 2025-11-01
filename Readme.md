# FastRLOWESS (Robust LOWESS smoothing — multi-channel, fast, toolbox-free)

> **Highlights:** **C++ (MEX)** acceleration, **vectorized multi-channel** processing, **delta** support (sparse fitting + linear interpolation), **NaN-friendly**, and **no toolboxes required**.
> Compared to Signal Processing Toolbox (SPT) `rlowess` (`smooth`/`smoothdata`), with `delta = 1` we typically see **~2.8×** speedup for **single-channel**, **~3.5×** for **two channels**, **~4×** for **three channels**; larger channel counts yield larger gains. When `delta > 1`, runtime usually decreases by roughly the `delta` factor (near-linear speedup).

---

## Table of Contents

* [What is RLOWESS](#what-is-rlowess)
* [Comparison with Low-pass Filters / Common Smoothers](#comparison-with-low-pass-filters--common-smoothers)
* [Why this implementation](#why-this-implementation)
* [Features](#features)
* [Install & Build](#install--build)
* [Quick Start](#quick-start)
* [API & Parameters](#api--parameters)
* [Examples: Visualization & Benchmarks](#examples-visualization--benchmarks)
* [Performance & Notes](#performance--notes)
* [References](#references)
* [License](#license)

---

## What is RLOWESS

**LOWESS/LOESS** (Locally Weighted Scatterplot Smoothing) is a **nonparametric, locally weighted regression** method.

* This project uses **local linear regression (order=1)** with **tricube distance weights**;
* Then applies **Tukey bisquare** robust reweighting on residuals (multiple iterations) to reduce outlier influence;
* The result is a trend estimate that remains stable under strong noise, peaks, and outliers.

For **uniformly sampled** 1-D time series, LOWESS can be viewed as a “moving” local linear regression. Larger windows yield stronger low-frequency smoothing.

---

## Comparison with Low-pass Filters / Common Smoothers

* **Low-pass filters (FIR/IIR):** Frequency-domain design with a clear frequency response, but may exhibit boundary ringing and are **sensitive to outliers** (spikes can create ripples). Require filter design choices (order, cutoff, windowing, etc.).
* **Common smoothers (moving average / Savitzky–Golay):**

  * Moving average is sensitive to outliers.
  * Savitzky–Golay fits local polynomials (via convolution) and preserves shape, but is **not robust**—spikes can bias the fit.
* **RLOWESS (this project):**

  * **Robust** (outliers are down-weighted), less sensitive to spikes/transients.
  * **KNN-style window** (symmetric expansion by index) for more natural edges.
  * **Not frequency-linear**—there’s no exact “cutoff,” but larger windows imply stronger smoothing.
  * Great for **trend extraction** and **sensor data with missing values/outliers**.

---

## Why this implementation

Although MATLAB’s **Signal Processing Toolbox** provides `rlowess` (in `smooth`/`smoothdata`), it:

1. Is **relatively slow**;
2. **Does not accelerate multi-channel** data: for an `N×M` array, channels are processed **independently**, so time ~ M× single-channel time;
3. **Does not support** the Python `statsmodels.lowess` **`delta`** parameter (“fit every `delta` points, linearly interpolate in between”), which can be crucial for large datasets.

Therefore we built **FastRLOWESS**:

* A C++ (MEX) core that smooths **all channels at once** (vectorized);
* **`delta`** for sparse fitting + **linear interpolation** to drastically reduce computation;
* **Base MATLAB only** (no toolbox dependency).

The script **`demo_fast_rlowess.m`** provides **detailed quality/speed comparisons**; **`demo_fast_rlowess.mlx`** is an interactive **Live Script** you can open directly to view plots and results.

---

## Features

* **Vectorized multi-channel**: all non-smoothing dimensions are treated as “channels” and processed together;
* **C++ (MEX) acceleration**: the core loops are implemented in C++;
* **`delta` support**: evaluate only at `1:delta:N`, linearly interpolate between fit points → **large savings**;
* **NaN-friendly**:

  * `omitmissing`: ignore NaNs within the window (if the entire window is NaN, output NaN);
  * `includemissing`: if any NaN is in the window, output NaN;
* **Toolbox-free**: Base MATLAB is enough;
* **Equivalent semantics** to SPT: with `delta=1` and default parameters, results match SPT `rlowess`;
* **Default robust iterations = 5**: same as SPT `rlowess` (Python `statsmodels.lowess` defaults to 3).

---

## Install & Build

This repo includes a prebuilt **`rlowess_cpp.mexw64`** for Windows 64-bit—use it directly with `rlowess_fast.m` (just put both on your MATLAB path).
For other OSes, compile the C++ source into the appropriate MEX:

```matlab
% 1) Choose a compiler (first time)
mex -setup C++

% 2) Go to the directory containing the C++ file and build
mex -R2018a -O CXXFLAGS="$CXXFLAGS -O3" rlowess_cpp.cpp

% 3) Add the folder containing rlowess_fast.m and the MEX to the MATLAB path
```

> Works on macOS/Linux/Windows. For custom flags, see `mex -help`.

---

## Quick Start

```matlab
x = randn(10000,1);            % single channel
win = 101;                     % window length (coerced to odd)
y1  = rlowess_fast(x, 1, win); % dim=1, default iter=5, delta=1, nanflag="omitmissing"

% Faster: fit every 10 samples, linearly interpolate in between
y2 = rlowess_fast(x, 1, win,'delta',10);

% Multi-channel (2 channels)
X = [x, x + 0.2*randn(size(x))];
Y = rlowess_fast(X, 1, win);   % both channels at once
```

---

## API & Parameters

```matlab
yhat = rlowess_fast(x, dim, window)
yhat = rlowess_fast(___, nanflag)
yhat = rlowess_fast(___, Name, Value)
```

* **`x`** — `double` array (vector/matrix/N-D). Smoothing is along `dim`; other dims are channels.
* **`dim`** — smoothing dimension (positive integer). For column time series, use `dim=1`.
* **`window`** — window length in samples (forced odd; clipped to `size(x,dim)`).
* **`nanflag`** *(default `'omitmissing'`)* — `'omitmissing'|'omitnan'|'includemissing'|'includenan'` (same semantics as MATLAB).
* **`Name-Value Parameters`** :
  * `iter` *(default `5`)* — iterations of Tukey-bisquare robust reweighting (scale per channel = `6*MAD`);
  * `delta` *(default `1`)* — **sparse fitting interval**. Fit at `1:delta:N` only; **linearly interpolate** between.

**Returns:** `yhat` with the same size as `x`; RLOWESS result along `dim`.

---

## Examples: Visualization & Benchmarks

* `demos/demo_fast_rlowess.m` (script):

  * Plots with/without NaNs (NaN spans are shaded);
  * **Error & speed** comparison vs `smoothdata(..., 'rlowess')` for **1/2/3 channels**;
  * **`delta=10`** accuracy (Normalized RMSE) and speed for **1/2/3 channels**.
* `demos/demo_fast_rlowess.mlx` (Live Script): open to view plots interactively.

---

## Performance & Notes

* **Typical speed (`delta=1`)**:
  ~**2.8×** (single-channel), **~3.5×** (two channels), **~4×** (three channels) vs SPT `smoothdata('rlowess')`. More channels → **greater speedups** thanks to shared precomputations and vectorization.
  With `delta>1`, cost usually **drops roughly in proportion to `delta`** (≈ linear).
  With **partial NaNs**, both implementations do less work, but this one generally has lighter NaN bookkeeping and vectorized masking, so the **relative speedup over SPT** often increases further.
* **Edges:** the window is kept full via nearest-neighbor, symmetric expansion—stable windows even at boundaries.
* **Non-uniform sampling:** weights use **index distance** (assumes uniform time steps). For irregular sampling, consider resampling first.
* **Effect of `delta`:** larger `delta` ⇒ faster, with small approximation error due to **linear interpolation** between fit points; trends are usually preserved.
* **Reproducibility:** benchmark numbers depend on CPU/BLAS/compiler and MATLAB version. The demo uses a **fixed-iteration median timer** to avoid biases from `timeit`’s adaptive runs. Rarely, system timing glitches can distort multi-channel results—re-run the timing cells to obtain stable numbers.
* **MATLAB Versions**：
	* The **`rlowess_fast.m`** in the **root directory** uses **`arguments`** (R2019b+), providing stronger validation and clearer call-time hints.
	* For releases **prior to R2019b, an **old-compatible** implementation using **`varargin`** is available in **`./matlab-old-compat/`**.
	* **Both variants** share the same calling style for **positional** and **name–value** arguments.  
	* The **only difference**: the root (`arguments`-based) version **does not support** passing **all name–value options via a single `struct`** (a limitation of `arguments`). The old-compatible (`varargin`) version **does** support that pattern.

---

## References

* Cleveland, W. S. (1979). *Robust locally weighted regression and smoothing scatterplots*. JASA.
* Cleveland, W. S., & Devlin, S. J. (1988). *Locally weighted regression: an approach to regression analysis by local fitting*. JASA.
* MATLAB Documentation: `smooth`, `smoothdata` (`'rlowess'`).
* `statsmodels.nonparametric.smoothers_lowess.lowess` (Python): notes on the `delta` parameter and implementation.

---

## License

See `LICENSE` in the repository.

---

## Acknowledgments

Thanks to the MATLAB community and open-source implementations for inspiration and baselines.
If you use this in production, please open an issue/PR with your data scale, channel count, and observed speedups!
