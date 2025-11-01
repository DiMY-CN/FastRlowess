function yhat = rlowess_fast(x, dim, window, nanflag, options)
% Fast, toolbox-free, **C++ (MEX)-accelerated** robust LOWESS for multi-channel data
% with NaN handling and delta-based acceleration (Interval fitting + linear
% interpolation)
%
% Written by
%
% Minyi Di
% Tongji University
% email: 2410072@tongji.edu.cn
% 11/1/2025
%
% Overview
% --------
% This implementation performs **robust LOWESS** (local linear regression with
% tricube distance weights and Tukey-bisquare robust reweighting) along a
% chosen dimension of an N-D array. It:
%   • supports **multi-channel** signals (all non-smoothing dims are treated as channels),
%   • supports **delta** (sparse evaluations with **linear interpolation** between fits),
%   • requires **no toolboxes** (Base MATLAB only),
%   • is **C++ (MEX)-accelerated** and **vectorized across channels**.
%     Compared to Signal Processing Toolbox rlowess (in `smooth`/`smoothdata`),
%     we typically observe about **x2.8 speedup for single-channel**, **x3.5 for
%     two channels**, **x4 for three channels**and **larger gains as the
%     number of channels increases** with `delta = 1`.
%     When delta > 1, the algorithm's execution speed is approximately multiplied by delta.
%     If partial NaN values exist in the data, the algorithm’s speed-up will be even larger.
%   • based on the significant acceleration offered by multi-channel processing,
%     users can fold a single-channel signal into a multi-channel signal
%     and run this function to achieve maximum efficiency.
%   • **Theory and parameter semantics follow MATLAB’s document**. With `delta = 1`
%     and default settings (`window`, `iter`, `nanflag`),
%     results are equivalent to the official implementation.
%
% Usage
%   yhat = rlowess_fast(x, dim, window)
%   yhat = rlowess_fast(___, nanflag)
%   yhat = rlowess_fast(___, Name,Value)
%
% Parameters
% ----------
% x        : double array
%            Input vector or N-D array. Smoothing is applied along options.dim,
%            other dimensions are treated as independent channels.
%
% dim      : integer
%            Smoothing dimension. dim=0 indicates use the first dimension with size > 1,
%            dim=1 indicates smoothing along the column direction,
%            while dim=2 indicates smoothing along the row direction.
%
% window   : positive integer (samples)
%            Fixed-size KNN-style window length. It is coerced to an odd
%            number and clipped to <= size(x, options.dim).
%
% nanflag  : string scalar, one of
%            "omitmissing" | "omitnan" | "includemissing" | "includenan"
%            - "omit*": ignore NaNs inside the local window; if the entire window
%              is NaN, the output is NaN.
%            - "include*": if any NaN appears in the window, the output is NaN.
%            (This wrapper converts the string scalar to a char vector before
%             calling the MEX, to satisfy the MEX string input requirement.)
%
% ---- Name-Value Parameters ----
%
% iter     : nonnegative integer (default = 5)
%            Number of robust reweighting iterations using Tukey-bisquare
%            on residuals with scale 6*MAD per channel.
%            • **Default differences:** Python `statsmodels.lowess` uses **3**
%              robust iterations by default, whereas MATLAB Signal Processing
%              Toolbox **rlowess** uses **5**; this implementation defaults to **5**
%              for MATLAB equivalence.
%
% delta    : positive integer (default = 1)
%            **Range of data points estimated via linear interpolation rather
%            than local weighted regression.** Concretely, the algorithm
%            evaluates the LOWESS fit every `delta` samples along the smoothing
%            dimension, then **linearly interpolates** the in-between samples.
%            Set `delta = 1` to evaluate at every sample (no interpolation).
%
% Returns
% -------
% yhat : double array, same size as x
%        Robust LOWESS result along options.dim, restored to the original shape.
%
%
% Notes
% -----
% • Local model: **local linear** regression (LOWESS) with a fixed-size, KNN-style
%   window (in index space). Distance weights follow the **tricube** kernel.
% • Robustness: After the initial fit, we perform `options.iter` robust
%   reweighting iterations using the **Tukey bisquare** weight on residuals,
%   with a per-channel scale of **6×MAD** of residuals (NaN-robust).
% • Delta acceleration: When `options.delta > 1`, LOWESS is computed only at
%   indices `1:delta:N` and **intermediate samples are filled by linear interpolation**
%   between fitted points (including linear extrapolation to the ends). This
%   can substantially reduce runtime for large N while preserving trends.
% • Edges: The window is expanded symmetrically using nearest-neighbor indices
%   and shifted as needed to keep **exactly** `window` samples even at boundaries.
% • NaN semantics: Controlled by `nanflag`. For "omit*" we zero out weights at
%   NaNs and return NaN if a window has no finite values. For "include*" any NaN
%   in the window forces a NaN output at that location.
% • Multi-channel: All non-smoothing dimensions are treated as independent columns
%   and processed in a vectorized manner.
% • **C++/MEX backend**: Core kernels (window/kernels precompute, local linear fit,
%   Tukey reweighting, and linear interpolation) are implemented in C++ and called
%   via `rlowess_cpp` for speed. To (re)build on Windows: mex rlowess_cpp.cpp
% • Toolboxes: Base MATLAB only; no additional toolboxes are required.
% • Performance (delta = 1): typically **~2.8× faster** than SPT rlowess for
%   **single-channel**, **~3.5×** for **two channels**, and **~4×** for
%   **three channels**, with **larger gains as the number of channels increases**
%   thanks to C++ (MEX) acceleration, vectorized multi-channel processing, and
%   shared precomputations.
%   With `delta > 1`, runtime decreases approximately in proportion to `delta`
%   (≈ linear speedup).
%   With partial NaNs, this implementation typically benefits more
%   from lighter NaN bookkeeping and vectorized masking, the **relative
%   speedup over SPT rlowess** usually increases further.
%
% See also: smooth, smoothdata

arguments
    x double
    dim (1,1) double {mustBeInteger, mustBeNonnegative}
    window (1,1) double {mustBePositive}
    nanflag (1,1) string {mustBeMember(nanflag, ...
        ["omitmissing","omitnan","includemissing","includenan"])} = "omitmissing"
    options.iter (1,1) double {mustBeInteger, mustBeNonnegative} = 5
    options.delta (1,1) double {mustBeInteger, mustBePositive} = 1
end

% Pack the minimal options required by the MEX (double scalars).
optStruct = struct( ...
    'iter',  double(options.iter), ...
    'delta', double(options.delta) );

% pass a **char** (single quotes) to the MEX, not a string scalar.
nanflag_char = char(nanflag);   % e.g., 'omitmissing'

% Call the MEX implementation (linear interpolation for delta > 1).
if exist('rlowess_cpp','file')==3
    yhat = rlowess_cpp(x, dim, window, nanflag_char, optStruct);
else
    error(['MEX backend not found. Compile rlowess_cpp.cpp first,' ...
        ' and ensure it is on the MATLAB path.']);
end
end
