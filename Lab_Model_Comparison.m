clc; close all; clear;

run('experimental_data.m');

%% 1. Choose Zeta to test (change this line to test presets or custom values)
% Zeta_test = Zeta;                  % Currently active in experimental_data.m
% Zeta_test = Zeta_SC;             % Uncomment Zeta_SC/Zeta_OC in experimental_data.m first
% Zeta_test = Zeta_OC;
% Zeta_test = [0.0055; 0.0044; 0.0030];   % Custom [Mode1; Mode2; Mode3]

R_vals  = [46640, 142390, 434400]; % [Ohm]
R_files = {'Exports/R_46640.mat', 'Exports/R_142390.mat', 'Exports/R_434400.mat'};

%% 2. Load experimental v/F data (keep separate frequency vectors)
S = load('Exports/ShortCircuit.mat');
f_exp_sc  = S.Data1_X_H1_vel_Imag(:);
ex_FRF_sc = S.Data1_H1_vel_Real(:) + 1i*S.Data1_H1_vel_Imag(:);

S = load('Exports/OpenCircuit.mat');
f_exp_oc  = S.Data1_X_H1_vel_Imag(:);
ex_FRF_oc = S.Data1_H1_vel_Real(:) + 1i*S.Data1_H1_vel_Imag(:);

n_R      = length(R_vals);
f_exp_R  = cell(1, n_R);
ex_FRF_R = cell(1, n_R);
for k = 1:n_R
    S = load(R_files{k});
    f_exp_R{k}  = S.Data1_X_H1_vel_Imag(:);
    ex_FRF_R{k} = S.Data1_H1_vel_Real(:) + 1i*S.Data1_H1_vel_Imag(:);
end

%% 3. Setup numerical parameters (all 3 modes)
n_modes   = 3;
nf_sc_rad = f_SC_Hz(:) * 2 * pi;
nf_oc_rad = f_OC_Hz(:) * 2 * pi;
ki        = sqrt((nf_oc_rad.^2 - nf_sc_rad.^2) ./ nf_sc_rad.^2);

w     = linspace(0, max(nf_oc_rad)*1.2, 50000)';
f_num = w / (2*pi);


%% 3b. Auto-sweep Zeta for each mode (best match to Exp attenuation)
zeta_grid = linspace(0.0005, 0.02, 400);   % Range of Zeta values to try
Zeta_best = zeros(n_modes, 1);

for i = 1:n_modes
    half_span = max(4, 0.04 * f_SC_Hz(i));
    f_low     = f_SC_Hz(i) - half_span;
    f_high    = f_OC_Hz(i) + half_span;

    % Experimental target attenuation for mode i across all 3 resistors
    pk_exp_sc = max(abs(ex_FRF_sc((f_exp_sc >= f_low) & (f_exp_sc <= f_high))));
    att_exp_i = zeros(1, n_R);
    for k = 1:n_R
        idx_r        = (f_exp_R{k} >= f_low) & (f_exp_R{k} <= f_high);
        att_exp_i(k) = 20 * log10(max(abs(ex_FRF_R{k}(idx_r))) / pk_exp_sc);
    end

    % Fine local frequency grid around mode i
    w_i = 2 * pi * linspace(f_low, f_high, 2000)';

    % Try every Zeta in zeta_grid and record avg |Num - Exp| error in dB
    err = zeros(size(zeta_grid));
    for z = 1:length(zeta_grid)
        A_i       = -w_i.^2 + 2*1i*zeta_grid(z)*nf_sc_rad(i)*w_i + nf_sc_rad(i)^2;
        pk_sc     = max(abs((1i*w_i) ./ A_i));

        att_num_i = zeros(1, n_R);
        for k = 1:n_R
            tau_w        = 1i * R_vals(k) * w_i * C_pi_nF(i);
            v_r          = (1i * w_i .* (1 + tau_w)) ./ (A_i .* (1 + tau_w) + tau_w * (ki(i)^2) * (nf_sc_rad(i)^2));
            att_num_i(k) = 20 * log10(max(abs(v_r)) / pk_sc);
        end
        err(z) = mean(abs(att_num_i - att_exp_i));
    end

    [~, idx_best] = min(err);
    Zeta_best(i)  = zeta_grid(idx_best);
end

Zeta_test = Zeta_best;   % Feeds straight into Sections 4-7
fprintf('Auto-selected Zeta = [%.5f, %.5f, %.5f]\n', Zeta_test(1), Zeta_test(2), Zeta_test(3));

%% 4. Compute numerical v/F FRFs: SC, OC, and all 3 resistors

v_FRF_sc = zeros(size(w));
v_FRF_oc = zeros(size(w));

for i = 1:n_modes
    A = -w.^2 + 2*1i*Zeta_test(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
    v_FRF_sc = v_FRF_sc + (1i*w) ./ A;
    v_FRF_oc = v_FRF_oc + (1i*w) ./ (A + (ki(i)^2) * (nf_sc_rad(i)^2));
end

v_FRF_R = cell(1, n_R);

for k = 1:n_R
    v_temp = zeros(size(w));
    for i = 1:n_modes
        A     = -w.^2 + 2*1i*Zeta_test(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        tau_w = 1i * R_vals(k) * w * C_pi_nF(i);

        num_R  = 1i * w .* (1 + tau_w);  % d/F numerator multiplied by 1i*w -> v/F
        den_R  = A .* (1 + tau_w) + tau_w * (ki(i)^2) * (nf_sc_rad(i)^2);
        v_temp = v_temp + num_R ./ den_R;
    end
    v_FRF_R{k} = v_temp;
end

%% 5. Attenuation table (tight window around each mode, all 3 resistors)
diff_dB = zeros(n_modes, n_R);

fprintf('\nTesting Zeta = [%.5f, %.5f, %.5f]\n', Zeta_test(1), Zeta_test(2), Zeta_test(3));
fprintf('Mode | R (kOhm) |  Num dB |  Exp dB | Diff (Num-Exp)\n');
fprintf('-----+----------+---------+---------+---------------\n');

for i = 1:n_modes
    half_span = max(4, 0.04 * f_SC_Hz(i));
    f_low     = f_SC_Hz(i) - half_span;
    f_high    = f_OC_Hz(i) + half_span;

    idx_num = (f_num >= f_low)    & (f_num <= f_high);
    idx_sc  = (f_exp_sc >= f_low) & (f_exp_sc <= f_high);

    pk_num_sc = max(abs(v_FRF_sc(idx_num)));
    pk_exp_sc = max(abs(ex_FRF_sc(idx_sc)));

    for k = 1:n_R
        idx_r     = (f_exp_R{k} >= f_low) & (f_exp_R{k} <= f_high);
        att_num   = 20 * log10(max(abs(v_FRF_R{k}(idx_num)))  / pk_num_sc);
        att_exp   = 20 * log10(max(abs(ex_FRF_R{k}(idx_r)))   / pk_exp_sc);
        diff_dB(i, k) = att_num - att_exp;

        fprintf('  %d  | %8.1f | %7.2f | %7.2f | %+7.2f dB\n', ...
                i, R_vals(k)/1e3, att_num, att_exp, diff_dB(i, k));
    end
end

fprintf('\nAverage Diff per mode (goal = close to 0 dB):\n');
for i = 1:n_modes
    fprintf('  Mode %d: %+6.2f dB  (negative -> increase Zeta, positive -> decrease Zeta)\n', ...
            i, mean(diff_dB(i, :)));
end

%% 6. Normalization anchors (Mode 1 SC peak ONLY)
half_span1 = max(4, 0.04 * f_SC_Hz(1));
f_low1     = f_SC_Hz(1) - half_span1;
f_high1    = f_OC_Hz(1) + half_span1;

ref_num = max(abs(v_FRF_sc((f_num >= f_low1) & (f_num <= f_high1))));
ref_exp = max(abs(ex_FRF_sc((f_exp_sc >= f_low1) & (f_exp_sc <= f_high1))));

%% 7. Plots: Figure 1 (SC & OC) and Figure 2 (one subplot per resistor)

col_blue   = [0.10, 0.45, 0.95];  % Numerical SC / Numerical R
col_red    = [0.90, 0.20, 0.20];  % OC
col_orange = [0.95, 0.45, 0.05];  % Experimental R
col_gray   = [0.55, 0.55, 0.55];  % Numerical SC (ref)
col_purple = [0.65, 0.25, 0.85];  % Experimental SC (ref)

figure('Name', 'SC and OC: Numerical vs Experimental');
semilogy(f_num,    abs(v_FRF_sc)/ref_num,  '-',  'Color', col_blue, 'LineWidth', 1.6, 'DisplayName', 'Num SC'); hold on;
semilogy(f_num,    abs(v_FRF_oc)/ref_num,  '-',  'Color', col_red,  'LineWidth', 1.6, 'DisplayName', 'Num OC');
semilogy(f_exp_sc, abs(ex_FRF_sc)/ref_exp, '--', 'Color', col_blue, 'LineWidth', 1.5, 'DisplayName', 'Exp SC');
semilogy(f_exp_oc, abs(ex_FRF_oc)/ref_exp, '--', 'Color', col_red,  'LineWidth', 1.5, 'DisplayName', 'Exp OC');
grid on;
xlabel('Frequency (Hz)');
ylabel('Normalized |v/F| (ref: Mode 1 SC)');
title('v/F FRF: Short-Circuit and Open-Circuit');
legend('Location', 'best');
hold off;

figure('Name', 'Resistive Loads: Numerical vs Experimental');
for k = 1:n_R
    subplot(n_R, 1, k);
    semilogy(f_num,      abs(v_FRF_sc)/ref_num,    '-',  'Color', col_gray,   'LineWidth', 1.2, 'DisplayName', 'Num SC (ref)'); hold on;
    semilogy(f_exp_sc,   abs(ex_FRF_sc)/ref_exp,   '--', 'Color', col_purple, 'LineWidth', 1.2, 'DisplayName', 'Exp SC (ref)');
    semilogy(f_num,      abs(v_FRF_R{k})/ref_num,  '-',  'Color', col_blue,   'LineWidth', 1.8, 'DisplayName', 'Num R');
    semilogy(f_exp_R{k}, abs(ex_FRF_R{k})/ref_exp, '--', 'Color', col_orange, 'LineWidth', 1.8, 'DisplayName', 'Exp R');
    grid on;
    ylabel('Norm. |v/F|');
    title(sprintf('R = %.1f k\\Omega', R_vals(k)/1e3));
    if k == 1, legend('Location', 'best'); end
    if k == n_R, xlabel('Frequency (Hz)'); end
    hold off;
end

%% 8. Extra figure: all 3 resistors together (zoomed on Mode 1, numerical)
figure('Name', 'All Resistors Together (Mode 1)');
semilogy(f_num, abs(v_FRF_sc)/ref_num, 'k--', 'LineWidth', 1.5, 'DisplayName', 'SC (R = 0)'); hold on;
for k = 1:n_R
    semilogy(f_num, abs(v_FRF_R{k})/ref_num, 'LineWidth', 1.6, ...
             'DisplayName', sprintf('R = %.1f k\\Omega', R_vals(k)/1e3));
end
semilogy(f_num, abs(v_FRF_oc)/ref_num, 'k:', 'LineWidth', 1.5, 'DisplayName', 'OC (R \rightarrow \infty)');
xlim([f_SC_Hz(1) - 3, f_OC_Hz(1) + 3]);
grid on;
xlabel('Frequency (Hz)');
ylabel('Normalized |v/F| (ref: Mode 1 SC)');
title('Mode 1: Effect of All 3 Resistors (Numerical)');
legend('Location', 'best');
hold off;