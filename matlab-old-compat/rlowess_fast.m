function yhat = rlowess_fast(x, dim, window, varargin)
% Fast, toolbox-free, **C++ (MEX)-accelerated** robust LOWESS for multi-channel data
% with NaN handling and delta-based acceleration (Interval fitting + linear
% interpolation)
% Backward-compatible (pre-R2019b) wrapper using varargin.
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
%   yhat = rlowess_fast_old(___, struct('iter',5,'delta',10))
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
% ---------------- Basic validations ----------------
if ~isa(x,'double') || ~isreal(x)
    error('rlowess_fast:Type','x must be a real double array.');
end
if ~isscalar(dim) || ~isreal(dim) || floor(dim) ~= dim || dim < 0
    error('rlowess_fast:Dim','dim must be an integer scalar >= 0 (0 = auto).');
end
if ~isscalar(window) || ~isreal(window) || window <= 0
    error('rlowess_fast:Window','window must be a positive scalar.');
end
window = round(window);

% ---------------- Defaults ----------------
nanflag = 'omitmissing';     % char (older MEX prefers char)
opts.iter  = 5;
opts.delta = 1;

% ---------------- Parse varargin ----------------
args = varargin;

% 1) Optional nanflag as the first trailing argument (char or string)
if ~isempty(args) && (isCharLike(args{1}) || isStringLike(args{1}))
    tok = lower(toChar(args{1}));
    if ismember(tok, {'omitmissing','omitnan','includemissing','includenan'})
        nanflag = tok;
        args(1) = [];
    end
end

% 2) Optional options: either struct or name-value pairs ('iter','delta')
if ~isempty(args)
    if isscalar(args) && isstruct(args{1})
        user = args{1};
        if isfield(user,'iter'),  opts.iter  = user.iter;  end
        if isfield(user,'delta'), opts.delta = user.delta; end
        % Warn on unknown fields (not fatal)
        uf = setdiff(fieldnames(user), {'iter','delta'});
        if ~isempty(uf)
            warning('rlowess_fast:UnknownOptionField', ...
                'Unknown option field(s): %s', strjoin(uf,', '));
        end
    else
        if mod(numel(args),2) ~= 0
            error('rlowess_fast:NameValue','Name-value pairs are incomplete.');
        end
        for k = 1:2:numel(args)
            name = args{k};  val = args{k+1};
            if ~(isCharLike(name) || isStringLike(name))
                error('rlowess_fast:NameValue','Option name must be char/string.');
            end
            switch lower(toChar(name))
                case 'iter',  opts.iter  = val;
                case 'delta', opts.delta = val;
                otherwise
                    error('rlowess_fast:UnknownOption', ...
                        'Unknown option "%s". Use ''iter'' or ''delta''.', toChar(name));
            end
        end
    end
end

% ---------------- Final validation of options ----------------
if ~isscalar(opts.iter)  || ~isreal(opts.iter)  || floor(opts.iter)  ~= opts.iter  || opts.iter  < 0
    error('rlowess_fast_old:Iter','iter must be a nonnegative integer scalar.');
end
if ~isscalar(opts.delta) || ~isreal(opts.delta) || floor(opts.delta) ~= opts.delta || opts.delta < 1
    error('rlowess_fast_old:Delta','delta must be a positive integer scalar.');
end
if ~ismember(nanflag, {'omitmissing','omitnan','includemissing','includenan'})
    error('rlowess_fast_old:Nanflag', ...
        'nanflag must be ''omitmissing''|''omitnan''|''includemissing''|''includenan''.');
end

% ---------------- Prepare inputs for MEX ----------------
% cast to doubles (MEX expects double scalars inside struct)
optStruct = struct('iter', double(opts.iter), 'delta', double(opts.delta));
nanflag_char = toChar(nanflag);          % ensure **char** for MEX

% If dim==0, leave it as 0; the MEX handles auto-dim selection as in the C++ code.
dim_i = double(dim);

% ---------------- Call the MEX backend ----------------
if exist('rlowess_cpp','file') == 3
    yhat = rlowess_cpp(x, dim_i, window, nanflag_char, optStruct);
else
    error(['MEX backend not found. Compile rlowess_cpp.cpp (or robust_lowess_mex.cpp) first, ' ...
           'and make sure the MEX is on the MATLAB path.']);
end
end

% ---------------- Local helpers ----------------
function tf = isCharLike(v)
    tf = ischar(v);  % works in all old versions
end

function tf = isStringLike(v)
    % Test string scalar without hard-requiring string class on old MATLAB
    tf = false;
    % 'isstring' exists as a builtin in newer versions
    if exist('isstring','builtin') == 5 || exist('isstring','file') == 2
        tf = isstring(v) && isscalar(v);
    end
end

function c = toChar(v)
    % Convert char or string to char safely on old MATLAB
    if ischar(v), c = v; return; end
    % best-effort for string scalars on newer MATLAB:
    if exist('isstring','builtin') == 5 || exist('isstring','file') == 2
        if isstring(v) && isscalar(v)
            c = char(v);
            return;
        end
    end
    % last resort
    c = char(v);
end
