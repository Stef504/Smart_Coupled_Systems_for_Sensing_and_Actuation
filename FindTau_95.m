%% 1. Load the .mat file and check variable names
filename = 'Data/220uF.mat';   % <-- replace with your file name
whos('-file', filename)                      % display variable names and types in the Command Window
data = load(filename);

% <-- ADAPT THESE TWO LINES to the actual names shown by whos:
t = double(data.Data1_time_V(:));   % time [s]
V = double(data.Data1_V(:));        % capacitor voltage [V]

%% 2. Clean data
valid = isfinite(t) & isfinite(V);
t = t(valid);
V = V(valid);
t = t - t(1);                       % remove any initial time offset
N = numel(V);
assert(N >= 10, 'Not enough valid data points.');

%% 3. Auto-detect rising start and 95% of V_inf (no shrinking loop)
start_frac = 0.02;   % start when voltage rises above 2% of step
end_frac   = 0.95;   % stop at 95% of the step toward V_inf_ref

% Light median smoothing ONLY for edge detection (raw data is still fitted)
V_det    = movmedian(V, 5);
V_sorted = sort(V_det);
V_lo     = V_sorted(max(1, round(0.005 * N)));
V_hi     = V_sorted(max(1, round(0.995 * N)));
assert(V_hi - V_lo > 0, 'No rising step detected (signal appears flat).');

% Locate sustained 50% crossing (ignores brief spikes/switch bounce)
k_hold  = min(5, max(1, floor(0.002 * N)));
is_high = V_det >= (V_lo + 0.50 * (V_hi - V_lo));
idx_50  = find(conv(double(is_high), ones(k_hold, 1), 'valid') == k_hold, 1, 'first');
if isempty(idx_50)
    idx_50 = find(is_high, 1, 'first');
end
assert(~isempty(idx_50), 'Could not detect a rising edge in the voltage data.');

% Estimate baseline V0 strictly from the flat region BEFORE the rise
idx_rough = find(V_det(1:idx_50) <= (V_lo + 0.05 * (V_hi - V_lo)), 1, 'last');
if ~isempty(idx_rough) && idx_rough > 5
    idx_base_end = max(3, floor(0.8 * idx_rough));
    V0           = median(V_det(1:idx_base_end));
    sigma0       = 1.4826 * median(abs(V_det(1:idx_base_end) - V0));
else
    V0     = V_det(1);   % recording begins immediately on the rising edge
    sigma0 = 0;
end

dV_rough = V_hi - V0;
assert(dV_rough > 0, 'No rising step detected above the initial baseline.');

% Backtrack from 50% to find the actual onset of the rise (capped at 5%)
start_thresh = min(0.05, max(start_frac, 5 * sigma0 / dV_rough));
idx_pre      = find(V_det(1:idx_50) <= (V0 + start_thresh * dV_rough), 1, 'last');
if isempty(idx_pre)
    idx_start = 1;
else
    idx_start = idx_pre + 1;
end

% End of charging segment (stops before any sustained late discharge)
[~, rel_max] = max(V_det(idx_50:end));
idx_max      = idx_50 + rel_max - 1;
is_low_after = V_det(idx_max:end) < (V0 + 0.85 * dV_rough);
rel_drop     = find(conv(double(is_low_after), ones(k_hold, 1), 'valid') == k_hold, 1, 'first');
if ~isempty(rel_drop)
    idx_drop = idx_max + rel_drop - 1;
    rel_keep = find(V_det(idx_max:idx_drop) >= (V0 + 0.95 * dV_rough), 1, 'last');
    if isempty(rel_keep)
        idx_end_charge = idx_max;
    else
        idx_end_charge = idx_max + rel_keep - 1;
    end
else
    idx_end_charge = N;
end

% Step A: Estimate V_inf_ref ONCE from the full charging segment
t_full = t(idx_start:idx_end_charge);
V_full = V(idx_start:idx_end_charge);
assert(numel(t_full) >= 3 && t_full(end) > t_full(1), 'Not enough points in charging segment.');
[~, V_inf_full, ~, ~] = fit_exp_ls(t_full - t_full(1), V_full);

% Robust plateau from the top 5% of the charging segment
V_seg_sorted = sort(V_det(idx_start:idx_end_charge));
n_tail       = max(3, min(numel(V_seg_sorted), round(0.05 * numel(V_seg_sorted))));
V_plat       = median(V_seg_sorted(end - n_tail + 1 : end));

if isfinite(V_inf_full) && V_inf_full > V_plat && V_inf_full < (V0 + 5 * dV_rough)
    V_inf_ref = V_inf_full;   % recording hasn't finished charging; use extrapolated asymptote
else
    V_inf_ref = V_plat;       % floor at measured plateau (prevents underestimation)
end

% Step B: Cut window at 95% of V_inf_ref and fit once
V_target = V0 + end_frac * (V_inf_ref - V0);
% (For literal 0.95 * V_inf_ref ignoring V0, use: V_target = end_frac * V_inf_ref;)

rel_end = find(V_det(idx_50:idx_end_charge) >= V_target, 1, 'first');
if isempty(rel_end)
    idx_end        = idx_end_charge;
    reached_target = false;
else
    idx_end        = idx_50 + rel_end - 1;
    reached_target = true;
end

t_fit = t(idx_start:idx_end);
V_fit = V(idx_start:idx_end);
assert(numel(t_fit) >= 3 && t_fit(end) > t_fit(1), 'Not enough points in the [t_start, t_end] window.');
u = t_fit - t_fit(1);

[tau, V_inf, A, V_mod] = fit_exp_ls(u, V_fit);

% Goodness-of-fit metrics
res  = V_fit - V_mod;
RMSE = sqrt(mean(res.^2));
R2   = 1 - sum(res.^2) / sum((V_fit - mean(V_fit)).^2);

%% 4. Print results
fprintf('Window     = [%.3f, %.3f] s\n', t_fit(1), t_fit(end));
fprintf('Baseline   = %.3f V\n', V0);
fprintf('V_plat     = %.3f V  (top 5%% of charging segment)\n', V_plat);
fprintf('V_inf_full = %.3f V  (full-segment exponential fit)\n', V_inf_full);
fprintf('V_inf_ref  = %.3f V  (used for %.0f%% cutoff)\n', V_inf_ref, 100 * end_frac);
fprintf('%.0f%% target = %.3f V\n', 100 * end_frac, V_target);
if ~reached_target
    fprintf('Note: Recording ended before reaching %.0f%% of V_inf_ref; fitted to end of charge.\n', 100 * end_frac);
end
fprintf('tau        = %.4f s\n', tau);
fprintf('V_inf      = %.3f V  (from [t_start, t_end] fit)\n', V_inf);
fprintf('A          = %.3f V  (model value at t_start = %.3f V)\n', A, V_inf - A);
fprintf('R^2        = %.5f\n', R2);
fprintf('RMSE       = %.4f V\n', RMSE);
fprintf('3*tau      = %.3f s  (95.0%% of step)\n', 3 * tau);
fprintf('5*tau      = %.3f s  (99.3%% of step)\n', 5 * tau);

if abs(V_inf - V_inf_ref) / (V_inf_ref - V0) > 0.03
    fprintf('Note: Windowed V_inf (%.3f V) differs from V_inf_ref (%.3f V). Curve may not be a pure single exponential.\n', ...
            V_inf, V_inf_ref);
end

%% 5. Graphical check: data + fit and residuals
figure('Color', 'w');

subplot(2, 1, 1);
plot(t, V, 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2, 'DisplayName', 'Full data');
hold on;
plot(t_fit, V_fit, 'b', 'LineWidth', 1.2, 'DisplayName', 'Fitted data');
plot(t_fit, V_mod, 'r--', 'LineWidth', 1.8, ...
     'DisplayName', sprintf('Fit (\\tau = %.4f s, V_\\infty = %.2f V)', tau, V_inf));
yline(V_inf_ref, 'Color', [0.4 0.4 0.4], 'LineStyle', ':', 'LineWidth', 1.2, ...
      'DisplayName', sprintf('Ref. V_\\infty (%.2f V)', V_inf_ref));
yline(V_target, 'g:', 'LineWidth', 1.2, ...
      'DisplayName', sprintf('%.0f%% threshold (%.2f V)', 100 * end_frac, V_target));
xline(t_fit(1), 'k:', 'HandleVisibility', 'off');
xline(t_fit(end), 'k:', 'HandleVisibility', 'off');
grid on;
ylabel('Voltage [V]');
title('Exponential Fit of Capacitor Charging');
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(t_fit, res, 'k');
hold on;
yline(0, 'r--');
grid on;
xlabel('Time [s]');
ylabel('Residuals [V]');
title(sprintf('Residuals (RMSE = %.4f V, R^2 = %.5f)', RMSE, R2));

%% Helper function (must remain at the end of the script)
function [tau, V_inf, A, V_mod] = fit_exp_ls(u, V_seg)
    X_mat   = @(tau) [ones(size(u)), -exp(-u / tau)];
    sse_fun = @(tau) sum((V_seg - X_mat(tau) * (X_mat(tau) \ V_seg)).^2);
    T_dur   = u(end);
    opts    = optimset('TolX', min(1e-6, T_dur / 1e4));
    tau     = fminbnd(sse_fun, max(T_dur / 1000, eps), 10 * T_dur, opts);
    X       = X_mat(tau);
    c       = X \ V_seg;
    V_inf   = c(1);
    A       = c(2);
    V_mod   = X * c;
end
