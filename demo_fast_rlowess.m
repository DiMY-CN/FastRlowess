%% Demo: Robust LOWESS (FastRlowess) vs smoothdata('rlowess')
% - For both no-NaN and with-NaN scenarios:
%     * Plot 1/2/3-channel examples (shade missing ranges for with-NaN)
%     * Compare to smoothdata('rlowess') if available
%     * Benchmark 1/2/3-channel timings and report speedups

clear; clc;

haveSmoothdata = exist('smoothdata','file') == 2;
win  = 601;              % smoothing window (odd)

%% =========================
%  A) PLOTTING (no-NaN)
%  =========================
nanflag = false;
Nplot   = 1e3;

% --- 1 channel ---
[x, y, true_baseline] = exampleData(Nplot, 0, nanflag);
yhat   = rlowess_fast(y, 1, win);
if haveSmoothdata, yhat_ref = smoothdata(y, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [no-NaN] (1-ch)'); ax = axes; hold(ax,'on'); grid(ax,'on');
plot(x, y, '-', 'DisplayName','noisy signal');
plot(x, yhat, '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
if haveSmoothdata, plot(x, yhat_ref, '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
plot(x, true_baseline, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
title('Robust LOWESS [no-NaN]'); hold(ax,'off');

% error vs reference
if haveSmoothdata
    rmse = abs(nanrmse(yhat, yhat_ref) / mean(yhat_ref,'omitnan'));
    fprintf('[no-NaN | 1-ch] Normalized RMSE (fast vs smoothdata) = %.6g\n', rmse);
end

% --- 2 channels ---
[x2, y2a, tb2a] = exampleData(Nplot, 0, nanflag);
[~,  y2b, tb2b] = exampleData(Nplot, 1, nanflag);
Y2p     = [y2a, y2b];
Y2p_hat = rlowess_fast(Y2p, 1, win);
if haveSmoothdata, Y2p_ref = smoothdata(Y2p, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [no-NaN] (2-ch)');
for ch = 1:2
    ax = subplot(2,1,ch); hold(ax,'on'); grid(ax,'on');
    plot(x2, Y2p(:,ch), '-', 'DisplayName',sprintf('noisy signal ch%d', ch));
    plot(x2, Y2p_hat(:,ch), '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
    if haveSmoothdata, plot(x2, Y2p_ref(:,ch), '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
    tb = (ch==1)*tb2a + (ch==2)*tb2b;
    plot(x2, tb, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
    xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
    title(sprintf('2-channel [no-NaN]: ch%d', ch)); hold(ax,'off');
end
if haveSmoothdata
    rmse2 = abs(nanrmse(Y2p_hat, Y2p_ref) ./ mean(Y2p_ref,1,'omitnan'));
    fprintf('[no-NaN | 2-ch] Normalized RMSE ch1=%.6g, ch2=%.6g\n', rmse2(1), rmse2(2));
end

% --- 3 channels ---
[x3, y3a, tb3a] = exampleData(Nplot, 0, nanflag);
[~,  y3b, tb3b] = exampleData(Nplot, 1, nanflag);
[~,  y3c, tb3c] = exampleData(Nplot, 2, nanflag);
Y3p     = [y3a, y3b, y3c];
Y3p_hat = rlowess_fast(Y3p, 1, win);
if haveSmoothdata, Y3p_ref = smoothdata(Y3p, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [no-NaN] (3-ch)');
for ch = 1:3
    ax = subplot(3,1,ch); hold(ax,'on'); grid(ax,'on');
    plot(x3, Y3p(:,ch), '-', 'DisplayName',sprintf('noisy signal ch%d', ch));
    plot(x3, Y3p_hat(:,ch), '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
    if haveSmoothdata, plot(x3, Y3p_ref(:,ch), '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
    tb = (ch==1)*tb3a + (ch==2)*tb3b + (ch==3)*tb3c;
    plot(x3, tb, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
    xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
    title(sprintf('3-channel [no-NaN]: ch%d', ch)); hold(ax,'off');
end
if haveSmoothdata
    rmse3 = abs(nanrmse(Y3p_hat, Y3p_ref) ./ mean(Y3p_ref,1,'omitnan'));
    fprintf('[no-NaN | 3-ch] Normalized RMSE ch1=%.6g, ch2=%.6g, ch3=%.6g\n', rmse3(1), rmse3(2), rmse3(3));
end

%% =========================
%  B) PLOTTING (with-NaN)
%  =========================
nanflag = true;

% --- 1 channel ---
[x, y, true_baseline] = exampleData(Nplot, 0, nanflag);
yhat   = rlowess_fast(y, 1, win);
if haveSmoothdata, yhat_ref = smoothdata(y, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [with-NaN] (1-ch)'); ax = axes; hold(ax,'on'); grid(ax,'on');
plot(x, y, '-', 'DisplayName','noisy signal');
plot(x, yhat, '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
if haveSmoothdata, plot(x, yhat_ref, '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
plot(x, true_baseline, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
nanMask = isnan(y);
if any(nanMask), shadeMissing(ax, x, nanMask, [0.6350 0.0780 0.1840], 0.18, 'missing data'); end
xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
title('Robust LOWESS [with-NaN]'); hold(ax,'off');

if haveSmoothdata
    rmse = abs(nanrmse(yhat, yhat_ref) / mean(yhat_ref,'omitnan'));
    fprintf('[with-NaN | 1-ch] Normalized RMSE (fast vs smoothdata) = %.6g\n', rmse);
end

% --- 2 channels ---
[x2, y2a, tb2a] = exampleData(Nplot, 0, nanflag);
[~,  y2b, tb2b] = exampleData(Nplot, 1, nanflag);
Y2p     = [y2a, y2b];
Y2p_hat = rlowess_fast(Y2p, 1, win);
if haveSmoothdata, Y2p_ref = smoothdata(Y2p, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [with-NaN] (2-ch)');
for ch = 1:2
    ax = subplot(2,1,ch); hold(ax,'on'); grid(ax,'on');
    plot(x2, Y2p(:,ch), '-', 'DisplayName',sprintf('noisy signal ch%d', ch));
    plot(x2, Y2p_hat(:,ch), '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
    if haveSmoothdata, plot(x2, Y2p_ref(:,ch), '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
    tb = (ch==1)*tb2a + (ch==2)*tb2b;
    plot(x2, tb, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
    nanMask = isnan(Y2p(:,ch));
    if any(nanMask), shadeMissing(ax, x2, nanMask, [0.6350 0.0780 0.1840], 0.18, 'missing data'); end
    xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
    title(sprintf('2-channel [with-NaN]: ch%d', ch)); hold(ax,'off');
end
if haveSmoothdata
    rmse2 = abs(nanrmse(Y2p_hat, Y2p_ref) ./ mean(Y2p_ref,1,'omitnan'));
    fprintf('[with-NaN | 2-ch] Normalized RMSE ch1=%.6g, ch2=%.6g\n', rmse2(1), rmse2(2));
end

% --- 3 channels ---
[x3, y3a, tb3a] = exampleData(Nplot, 0, nanflag);
[~,  y3b, tb3b] = exampleData(Nplot, 1, nanflag);
[~,  y3c, tb3c] = exampleData(Nplot, 2, nanflag);
Y3p     = [y3a, y3b, y3c];
Y3p_hat = rlowess_fast(Y3p, 1, win);
if haveSmoothdata, Y3p_ref = smoothdata(Y3p, 1, 'rlowess', win); end

figure('Name','RLOWESS demo [with-NaN] (3-ch)');
for ch = 1:3
    ax = subplot(3,1,ch); hold(ax,'on'); grid(ax,'on');
    plot(x3, Y3p(:,ch), '-', 'DisplayName',sprintf('noisy signal ch%d', ch));
    plot(x3, Y3p_hat(:,ch), '-', 'LineWidth',1.8, 'DisplayName','robust\_fast');
    if haveSmoothdata, plot(x3, Y3p_ref(:,ch), '-', 'LineWidth',1.2, 'DisplayName','smoothdata rlowess'); end
    tb = (ch==1)*tb3a + (ch==2)*tb3b + (ch==3)*tb3c;
    plot(x3, tb, '--', 'LineWidth',1.2, 'DisplayName','true baseline');
    nanMask = isnan(Y3p(:,ch));
    if any(nanMask), shadeMissing(ax, x3, nanMask, [0.6350 0.0780 0.1840], 0.18, 'missing data'); end
    xlabel('sample index'); ylabel('amplitude'); legend('Location','best');
    title(sprintf('3-channel [with-NaN]: ch%d', ch)); hold(ax,'off');
end
if haveSmoothdata
    rmse3 = abs(nanrmse(Y3p_hat, Y3p_ref) ./ mean(Y3p_ref,1,'omitnan'));
    fprintf('[with-NaN | 3-ch] Normalized RMSE ch1=%.6g, ch2=%.6g, ch3=%.6g\n', rmse3(1), rmse3(2), rmse3(3));
end

%% =========================
%  C) TIMING (no-NaN vs with-NaN)
%  =========================
Ntest = 1e4;

% --- Single channel ---
[~, y1_no, ~] = exampleData(Ntest, 0, false);
[~, y1_na, ~] = exampleData(Ntest, 0, true);

t_mex_1_no = timeit_stable(@() rlowess_fast(y1_no, 1, win));
if haveSmoothdata, t_ref_1_no = timeit_stable(@() smoothdata(y1_no, 1, 'rlowess', win)); else, t_ref_1_no = NaN; end
fprintf('[no-NaN | 1-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_1_no, t_mex_1_no);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_1_no/t_mex_1_no); else, fprintf('\n'); end

t_mex_1_na = timeit_stable(@() rlowess_fast(y1_na, 1, win));
if haveSmoothdata, t_ref_1_na = timeit_stable(@() smoothdata(y1_na, 1, 'rlowess', win)); else, t_ref_1_na = NaN; end
fprintf('[with-NaN | 1-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_1_na, t_mex_1_na);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_1_na/t_mex_1_na); else, fprintf('\n'); end

% --- Two channels ---
[~, y2a_no, ~] = exampleData(Ntest, 0, false);
[~, y2b_no, ~] = exampleData(Ntest, 1, false);
Y2_no = [y2a_no, y2b_no];

[~, y2a_na, ~] = exampleData(Ntest, 0, true);
[~, y2b_na, ~] = exampleData(Ntest, 1, true);
Y2_na = [y2a_na, y2b_na];

t_mex_2_no = timeit_stable(@() rlowess_fast(Y2_no, 1, win));
if haveSmoothdata, t_ref_2_no = timeit_stable(@() smoothdata(Y2_no, 1, 'rlowess', win)); else, t_ref_2_no = NaN; end
fprintf('[no-NaN | 2-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_2_no, t_mex_2_no);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_2_no/t_mex_2_no); else, fprintf('\n'); end

t_mex_2_na = timeit_stable(@() rlowess_fast(Y2_na, 1, win));
if haveSmoothdata, t_ref_2_na = timeit_stable(@() smoothdata(Y2_na, 1, 'rlowess', win)); else, t_ref_2_na = NaN; end
fprintf('[with-NaN | 2-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_2_na, t_mex_2_na);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_2_na/t_mex_2_na); else, fprintf('\n'); end

% --- Three channels ---
[~, y3a_no, ~] = exampleData(Ntest, 0, false);
[~, y3b_no, ~] = exampleData(Ntest, 1, false);
[~, y3c_no, ~] = exampleData(Ntest, 2, false);
Y3_no = [y3a_no, y3b_no, y3c_no];

[~, y3a_na, ~] = exampleData(Ntest, 0, true);
[~, y3b_na, ~] = exampleData(Ntest, 1, true);
[~, y3c_na, ~] = exampleData(Ntest, 2, true);
Y3_na = [y3a_na, y3b_na, y3c_na];

t_mex_3_no = timeit_stable(@() rlowess_fast(Y3_no, 1, win));
if haveSmoothdata, t_ref_3_no = timeit_stable(@() smoothdata(Y3_no, 1, 'rlowess', win)); else, t_ref_3_no = NaN; end
fprintf('[no-NaN | 3-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_3_no, t_mex_3_no);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_3_no/t_mex_3_no); else, fprintf('\n'); end

t_mex_3_na = timeit_stable(@() rlowess_fast(Y3_na, 1, win));
if haveSmoothdata, t_ref_3_na = timeit_stable(@() smoothdata(Y3_na, 1, 'rlowess', win)); else, t_ref_3_na = NaN; end
fprintf('[with-NaN | 3-ch] smoothdata: %.3f s | FastRlowess: %.3f s', t_ref_3_na, t_mex_3_na);
if haveSmoothdata, fprintf(' | speedup x%.2f\n', t_ref_3_na/t_mex_3_na); else, fprintf('\n'); end

%% ===== D) Delta=10 accelerated: accuracy & speed =====
% only change delta; other defaults unchanged

% ---------- 1 channel (no-NaN) ----------
% reuse the earlier no-NaN test data size for fair timing
[~, y1_no, ~] = exampleData(Ntest, 0, false);

% accuracy vs smoothdata
if haveSmoothdata
    yref_1 = smoothdata(y1_no, 1, 'rlowess', win);
    ydl1   = rlowess_fast(y1_no, 1, win, 'delta', 10);
    rmse1d = abs(nanrmse(ydl1, yref_1) / mean(yref_1,'omitnan'));
    fprintf('[no-NaN | 1-ch | delta=10] Normalized RMSE (fast vs smoothdata) = %.6g\n', rmse1d);
end

% speed vs smoothdata
t_mex_1_d10 = timeit_stable(@() rlowess_fast(y1_no, 1, win, 'delta', 10));
if haveSmoothdata
    % t_ref_1_no was computed above in section C; recompute if missing
    if ~exist('t_ref_1_no','var') || isnan(t_ref_1_no)
        t_ref_1_no = timeit_stable(@() smoothdata(y1_no, 1, 'rlowess', win));
    end
    fprintf('[no-NaN | 1-ch | delta=10] smoothdata: %.3f s | FastRlowess(d=10): %.3f s | speedup x%.2f\n',...
        t_ref_1_no, t_mex_1_d10, t_ref_1_no / t_mex_1_d10);
else
    fprintf('[no-NaN | 1-ch | delta=10] FastRlowess(d=10): %.3f s\n', t_mex_1_d10);
end

% ---------- 2 channels (no-NaN) ----------
[~, y2a_no, ~] = exampleData(Ntest, 0, false);
[~, y2b_no, ~] = exampleData(Ntest, 1, false);
Y2_no = [y2a_no, y2b_no];

if haveSmoothdata
    Yref_2 = smoothdata(Y2_no, 1, 'rlowess', win);
    Ydl2   = rlowess_fast(Y2_no, 1, win, 'delta', 10);
    rmse2d = abs(nanrmse(Ydl2(:,1), Yref_2(:,1)) / mean(Yref_2(:,1),'omitnan'));
    rmse2e = abs(nanrmse(Ydl2(:,2), Yref_2(:,2)) / mean(Yref_2(:,2),'omitnan'));
    fprintf('[no-NaN | 2-ch | delta=10] Normalized RMSE ch1=%.6g, ch2=%.6g\n', rmse2d, rmse2e);
end

t_mex_2_d10 = timeit_stable(@() rlowess_fast(Y2_no, 1, win, 'delta', 10));
if haveSmoothdata
    if ~exist('t_ref_2_no','var') || isnan(t_ref_2_no)
        t_ref_2_no = timeit_stable(@() smoothdata(Y2_no, 1, 'rlowess', win));
    end
    fprintf('[no-NaN | 2-ch | delta=10] smoothdata: %.3f s | FastRlowess(d=10): %.3f s | speedup x%.2f\n',...
        t_ref_2_no, t_mex_2_d10, t_ref_2_no / t_mex_2_d10);
else
    fprintf('[no-NaN | 2-ch | delta=10] FastRlowess(d=10): %.3f s\n', t_mex_2_d10);
end

% ---------- 3 channels (no-NaN) ----------
[~, y3a_no, ~] = exampleData(Ntest, 0, false);
[~, y3b_no, ~] = exampleData(Ntest, 1, false);
[~, y3c_no, ~] = exampleData(Ntest, 2, false);
Y3_no = [y3a_no, y3b_no, y3c_no];

if haveSmoothdata
    Yref_3 = smoothdata(Y3_no, 1, 'rlowess', win);
    Ydl3   = rlowess_fast(Y3_no, 1, win, 'delta', 10);
    rmse3  = zeros(1,3);
    for ch=1:3
        rmse3(ch) = abs(nanrmse(Ydl3(:,ch), Yref_3(:,ch)) / mean(Yref_3(:,ch),'omitnan'));
    end
    fprintf('[no-NaN | 3-ch | delta=10] Normalized RMSE ch1=%.6g, ch2=%.6g, ch3=%.6g\n', rmse3(1), rmse3(2), rmse3(3));
end

t_mex_3_d10 = timeit_stable(@() rlowess_fast(Y3_no, 1, win, 'delta', 10));
if haveSmoothdata
    if ~exist('t_ref_3_no','var') || isnan(t_ref_3_no)
        t_ref_3_no = timeit_stable(@() smoothdata(Y3_no, 1, 'rlowess', win));
    end
    fprintf('[no-NaN | 3-ch | delta=10] smoothdata: %.3f s | FastRlowess(d=10): %.3f s | speedup x%.2f\n',...
        t_ref_3_no, t_mex_3_d10, t_ref_3_no / t_mex_3_d10);
else
    fprintf('[no-NaN | 3-ch | delta=10] FastRlowess(d=10): %.3f s\n', t_mex_3_d10);
end

%% ===== Utilities =====
function shadeMissing(ax, x, nanMask, faceColor, faceAlpha, labelStr)
d = diff([false; nanMask(:); false]);
sIdx = find(d==1); eIdx = find(d==-1)-1;
yl = ylim(ax); shown = false;
for k = 1:numel(sIdx)
    x0 = x(sIdx(k)); x1 = x(eIdx(k));
    xv = [x0 x1 x1 x0]; yv = [yl(1) yl(1) yl(2) yl(2)];
    if ~shown
        ph = patch('XData',xv,'YData',yv,'FaceColor',faceColor,'EdgeColor','none',...
                   'FaceAlpha',faceAlpha,'Parent',ax,'DisplayName',labelStr);
        shown = true;
    else
        ph = patch('XData',xv,'YData',yv,'FaceColor',faceColor,'EdgeColor','none',...
                   'FaceAlpha',faceAlpha,'Parent',ax,'HandleVisibility','off');
    end
    uistack(ph,'bottom');
end
end

function e = nanrmse(a, b)
mask = ~(isnan(a) | isnan(b)); if ~any(mask), e = NaN; return; end
d = a(mask) - b(mask); e = sqrt(mean(d.^2));
end

function [x, y, true_baseline] = exampleData(nb_val, seed, nanflag)
rng(seed);
noise  = 1e2;
x = (1:nb_val)';

% Normalize index to [0,1] to keep baseline amplitude N-invariant
t = (x - 1) / max(numel(x)-1, 1);

A0 = 100*(rand-0.5);
A1 = 100*(rand-0.5);
A2 = 50*(rand-0.5);
A3 = 300*rand;

t0   = rand;
kcyc = 0.5 + 2.5*rand;
phi  = 2*pi*rand;

true_baseline = A0 + A1*(t - 0.5) + A2*(t - t0).^2 + A3*cos(2*pi*kcyc*t + phi);
y = true_baseline + noise*randn(size(x));

% Sparse Gaussian peaks (local support; memory-safe)
N_peaks = round(0.05*nb_val*rand);
h  = 5*std(y)*rand(1, N_peaks);
s  = 2 + rand(1, N_peaks) - 0.5;
mu = nb_val*rand(1, N_peaks);
Ktrunc = 4;
for k = 1:N_peaks
    r  = max(1, ceil(Ktrunc * s(k)));
    j0 = max(1, floor(mu(k) - r));
    j1 = min(nb_val, ceil(mu(k) + r));
    if j1 >= j0
        xi = x(j0:j1);
        z  = (xi - mu(k)) ./ s(k);
        y(j0:j1) = y(j0:j1) + h(k) * exp(-0.5 * (z .* z));
    end
end

if nanflag
    i0 = max(1, round(0.10*nb_val));
    i1 = min(nb_val, round(0.20*nb_val));
    y(i0:i1) = NaN;
end
end

function t_med = timeit_stable(fun)
% Fixed-iteration micro-benchmark (median over 20 runs)
fun();  % warm-up (JIT/MEX/cache)
Iters = 20; t_all = zeros(1,Iters);
for kk = 1:Iters
    tic; y = fun(); %#ok<NASGU>
    t_all(kk) = toc;
end
t_med = median(t_all);
end
