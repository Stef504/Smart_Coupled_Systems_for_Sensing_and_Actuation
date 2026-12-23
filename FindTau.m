%% 1. Carica il file .mat e controlla i nomi delle variabili
filename = 'Data/220uF.mat';   % <-- sostituisci con il nome del tuo file
whos('-file', filename)         % mostra in Command Window nomi e tipi
data = load(filename);

% <-- ADATTA QUESTE DUE RIGHE ai nomi reali mostrati da whos:
t = double(data.Data1_time_V(:));          % tempo [s]
V = double(data.Data1_V(:));          % tensione sul condensatore [V]

%% 2. Pulizia e taglio del transitorio iniziale
valid = isfinite(t) & isfinite(V);
t = t(valid);
V = V(valid);
t = t - t(1);                   % azzera eventuale offset iniziale

t_cut = 13;                     % [s] esclude il gomito iniziale (~11 s)
mask  = (t >= t_cut);
t_fit = t(mask);
V_fit = V(mask);
u     = t_fit - t_fit(1);       % tempo traslato a 0 sul tratto fittato

%% 3. Fit esponenziale (nessun toolbox richiesto)
% Per ogni tau fissato, V_inf e A si calcolano esattamente ai minimi quadrati
X_mat   = @(tau) [ones(size(u)), -exp(-u / tau)];
sse_fun = @(tau) sum((V_fit - X_mat(tau) * (X_mat(tau) \ V_fit)).^2);

T_dur = u(end);
opts  = optimset('TolX', 1e-6);
tau   = fminbnd(sse_fun, T_dur / 1000, 10 * T_dur, opts);

% Parametri finali e curva stimata
X     = X_mat(tau);
c     = X \ V_fit;
V_inf = c(1);
A     = c(2);
V_mod = X * c;

% Metriche di bonta' del fit
res  = V_fit - V_mod;
RMSE = sqrt(mean(res.^2));
R2   = 1 - sum(res.^2) / sum((V_fit - mean(V_fit)).^2);

%% 4. Stampa risultati
fprintf('tau      = %.2f s\n', tau);
fprintf('V_inf    = %.3f V\n', V_inf);
fprintf('A        = %.3f V  (valore modello a t_cut = %.3f V)\n', A, V_inf - A);
fprintf('R^2      = %.5f\n', R2);
fprintf('RMSE     = %.4f V\n', RMSE);
fprintf('3*tau    = %.1f s  (95.0%% di V_inf)\n', 3 * tau);
fprintf('5*tau    = %.1f s  (99.3%% di V_inf)\n', 5 * tau);

%% 5. Verifica grafica: curva + fit e residui
figure('Color', 'w');

subplot(2, 1, 1);
plot(t, V, 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2, 'DisplayName', 'Dati completi');
hold on;
plot(t_fit, V_fit, 'b', 'LineWidth', 1.2, 'DisplayName', 'Dati fittati');
plot(t_fit, V_mod, 'r--', 'LineWidth', 1.8, ...
     'DisplayName', sprintf('Fit (\\tau = %.2f s, V_\\infty = %.2f V)', tau, V_inf));
grid on;
ylabel('Tensione [V]');
title('Fit esponenziale della carica del condensatore');
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(t_fit, res, 'k');
hold on;
yline(0, 'r--');
grid on;
xlabel('Tempo [s]');
ylabel('Residui [V]');
title(sprintf('Residui (RMSE = %.4f V, R^2 = %.5f)', RMSE, R2));
