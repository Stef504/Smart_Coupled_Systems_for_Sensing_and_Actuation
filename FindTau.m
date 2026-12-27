%% 1. Load the .mat file and check variable names
filename = 'Data/220uF_switch_390ohm.mat';   % <-- replace with your file name
whos('-file', filename)         % display variable names and types in the Command Window
data = load(filename);

% <-- ADAPT THESE TWO LINES to the actual names shown by whos:
t = double(data.Data1_time_V(:));   % time [s]
V = double(data.Data1_V(:));        % capacitor voltage [V]

%% 2. Clean data and trim start/end regions
valid = isfinite(t) & isfinite(V);
t = t(valid);
V = V(valid);
t = t - t(1);                   % remove any initial time offset

t_start = 121.22;                    % [s] exclude the initial knee (set to 0 to keep from the start)
t_end   = 135;                  % [s] exclude the end region (replace inf with your cutoff time)
mask    = (t >= t_start) & (t <= t_end);
t_fit   = t(mask);
V_fit   = V(mask);
assert(numel(t_fit) >= 3, 'Not enough points in the [t_start, t_end] window.');
u       = t_fit - t_fit(1);     % time shifted to 0 over the fitted segment

%% 3. Exponential fit (no toolbox required)
% For each fixed tau, V_inf and A are computed exactly via least squares
X_mat   = @(tau) [ones(size(u)), -exp(-u / tau)];
sse_fun = @(tau) sum((V_fit - X_mat(tau) * (X_mat(tau) \ V_fit)).^2);

T_dur = u(end);
opts  = optimset('TolX', 1e-6);
tau   = fminbnd(sse_fun, T_dur / 1000, 10 * T_dur, opts);

% Final parameters and estimated curve
X     = X_mat(tau);
c     = X \ V_fit;
V_inf = c(1);
A     = c(2);
V_mod = X * c;

% Goodness-of-fit metrics
res  = V_fit - V_mod;
RMSE = sqrt(mean(res.^2));
R2   = 1 - sum(res.^2) / sum((V_fit - mean(V_fit)).^2);

%% 4. Print results
fprintf('Window   = [%.2f, %.2f] s\n', t_fit(1), t_fit(end));
fprintf('tau      = %.2f s\n', tau);
fprintf('V_inf    = %.3f V\n', V_inf);
fprintf('A        = %.3f V  (model value at t_start = %.3f V)\n', A, V_inf - A);
fprintf('R^2      = %.5f\n', R2);
fprintf('RMSE     = %.4f V\n', RMSE);
fprintf('3*tau    = %.1f s  (95.0%% of V_inf)\n', 3 * tau);
fprintf('5*tau    = %.1f s  (99.3%% of V_inf)\n', 5 * tau);

%% 5. Graphical check: data + fit and residuals
figure('Color', 'w');

subplot(2, 1, 1);
plot(t, V, 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2, 'DisplayName', 'Full data');
hold on;
plot(t_fit, V_fit, 'b', 'LineWidth', 1.2, 'DisplayName', 'Fitted data');
plot(t_fit, V_mod, 'r--', 'LineWidth', 1.8, ...
     'DisplayName', sprintf('Fit (\\tau = %.2f s, V_\\infty = %.2f V)', tau, V_inf));
grid on;
ylabel('Voltage [V]');
title('Exponential Fit of 50uF Capacitor Charging');
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(t_fit, res, 'k');
hold on;
yline(0, 'r--');
grid on;
xlabel('Time [s]');
ylabel('Residuals [V]');
title(sprintf('Residuals (RMSE = %.4f V, R^2 = %.5f)', RMSE, R2));
