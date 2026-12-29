%% Side-by-Side Comparison of Zeta_SC vs Zeta_OC (No Assumptions / No Averaging)
% Plots TWO separate analytical models directly from experimental_data.m:
%   - Model A: uses raw Zeta_SC
%   - Model B: uses raw Zeta_OC
% Compares both against the measured SC, OC, and resistive-load FRFs plus
% the attenuation table (dB and %). Pick the best single Zeta per mode
% ONLY AFTER inspecting the plots and table.

close all; clc; clear;

%% 1. Load raw experimental parameters (both Zeta_SC and Zeta_OC required)
run('experimental_data.m');

if ~exist('Zeta_SC', 'var') || ~exist('Zeta_OC', 'var')
    error('experimental_data.m must define both Zeta_SC and Zeta_OC.');
end

f_SC = f_SC_Hz(:);   % [Hz]
f_OC = f_OC_Hz(:);   % [Hz]
Z_sc = Zeta_SC(:);   % [-] Candidate A (raw SC damping)
Z_oc = Zeta_OC(:);   % [-] Candidate B (raw OC damping)
C_pi = C_pi_nF(:);   % [F] Capacitance (already stored in Farads)

% Set to false for instant run using DAQ exported H1 (df = 0.40 Hz).
% Set to true to recompute H1 from raw time signals at df = 0.05 Hz
% (needed if Mode 1 looks smeared by the coarse 0.40 Hz step).
use_fine_H1 = false;
df_target   = 0.05;  % [Hz] Used only when use_fine_H1 = true

R_vals  = [46640, 142390, 434400];  % [Ohm]
R_files = {'Exports/R_46640.mat', 'Exports/R_142390.mat', 'Exports/R_434400.mat'};

n_modes = length(f_SC);
n_R     = length(R_vals);

% Convert natural frequencies to rad/s and compute coupling factor k_i
w_sc = 2 * pi * f_SC;
w_oc = 2 * pi * f_OC;
ki   = sqrt((w_oc.^2 - w_sc.^2) ./ w_sc.^2);

fprintf('Comparing TWO raw damping candidates (no averaging):\n');
for i = 1:n_modes
    fprintf('  Mode %d: f_SC = %.3f Hz | f_OC = %.3f Hz | k = %.4f | Zeta_SC = %.5f | Zeta_OC = %.5f\n', ...
            i, f_SC(i), f_OC(i), ki(i), Z_sc(i), Z_oc(i));
end
fprintf('\n');

%% 2. Load measured FRFs and convert velocity/force -> displacement/force
fprintf('Loading experimental data (use_fine_H1 = %d)...\n', use_fine_H1);
SC = load_dF_exp('Exports/ShortCircuit.mat', use_fine_H1, df_target);
OC = load_dF_exp('Exports/OpenCircuit.mat',  use_fine_H1, df_target);

R_exp = cell(1, n_R);
for k = 1:n_R
    R_exp{k} = load_dF_exp(R_files{k}, use_fine_H1, df_target);
end
fprintf('Loaded. Experimental frequency step = %.3f Hz\n\n', SC.df);

if ~use_fine_H1 && SC.df > 0.2
    fprintf('Note: df = %.2f Hz is coarse for Mode 1. Flip use_fine_H1 = true if Mode 1 looks smeared.\n\n', SC.df);
end

%% 3. Compare both models against experiment across all modes and resistors
att_exp_dB  = zeros(n_modes, n_R);
att_zsc_dB  = zeros(n_modes, n_R);
att_zoc_dB  = zeros(n_modes, n_R);
att_exp_pct = zeros(n_modes, n_R);
att_zsc_pct = zeros(n_modes, n_R);
att_zoc_pct = zeros(n_modes, n_R);

% Colors readable on both light and dark MATLAB themes
col_exp = [0.15, 0.78, 0.35];  % Green  (measured)
col_zsc = [0.20, 0.55, 1.00];  % Blue   (model with raw Zeta_SC)
col_zoc = [0.95, 0.30, 0.30];  % Red    (model with raw Zeta_OC)
col_ref = [0.60, 0.60, 0.60];  % Gray   (measured SC reference)

fig1 = figure('Name', 'Figure 1: SC & OC (Exp vs Zeta_SC vs Zeta_OC)');
fig2 = figure('Name', 'Figure 2: Resistive Loads (Exp vs Zeta_SC vs Zeta_OC)');

fprintf('=== PEAK ATTENUATION vs SC (Experiment vs BOTH Raw Candidates) ===\n');
fprintf('Mode | R (kOhm) |  Exp dB | Z_SC dB | Z_OC dB | Exp %% | Z_SC %% | Z_OC %% | Closer\n');
fprintf('-----+----------+---------+---------+---------+-------+--------+--------+---------\n');

for i = 1:n_modes
    % Narrow window around mode i (single-mode SDOF assumption)
    half_span = max(4, 0.04 * f_SC(i));
    f_lo = f_SC(i) - half_span;
    f_hi = f_OC(i) + half_span;

    f_mod = linspace(f_lo, f_hi, 3000)';
    w_mod = 2 * pi * f_mod;

    % Measured SC and OC slices (both normalized by the single SC exp peak)
    idx_sc = (SC.f >= f_lo) & (SC.f <= f_hi);
    idx_oc = (OC.f >= f_lo) & (OC.f <= f_hi);
    fsc_w  = SC.f(idx_sc);  msc_w = abs(SC.dF(idx_sc));
    foc_w  = OC.f(idx_oc);  moc_w = abs(OC.dF(idx_oc));
    pk_sc_exp = max(msc_w);

    % Analytical structural operators for Candidate A (Zeta_SC) and B (Zeta_OC)
    A_sc = -w_mod.^2 + 2*1i*Z_sc(i)*w_sc(i)*w_mod + w_sc(i)^2;
    A_oc = -w_mod.^2 + 2*1i*Z_oc(i)*w_sc(i)*w_mod + w_sc(i)^2;

    dF_sc_A = 1 ./ A_sc;
    dF_oc_A = 1 ./ (A_sc + ki(i)^2 * w_sc(i)^2);
    pk_sc_A = max(abs(dF_sc_A));

    dF_sc_B = 1 ./ A_oc;
    dF_oc_B = 1 ./ (A_oc + ki(i)^2 * w_sc(i)^2);
    pk_sc_B = max(abs(dF_sc_B));

    % --- Figure 1: Left = SC, Right = OC (each shows Exp + Zeta_SC + Zeta_OC) ---
    figure(fig1);
    ax1 = subplot(n_modes, 2, 2*i - 1);
    semilogy(fsc_w, msc_w / pk_sc_exp, '-o', 'Color', col_exp, 'MarkerSize', 3, ...
             'LineWidth', 1.2, 'DisplayName', 'Experiment');
    hold on;
    semilogy(f_mod, abs(dF_sc_A) / pk_sc_A, '--', 'Color', col_zsc, ...
             'LineWidth', 1.5, 'DisplayName', 'Model (Zeta\_SC)');
    semilogy(f_mod, abs(dF_sc_B) / pk_sc_B, ':', 'Color', col_zoc, ...
             'LineWidth', 1.8, 'DisplayName', 'Model (Zeta\_OC)');
    grid on;
    ylabel('Norm. |d/F| (-)');
    title(sprintf('Mode %d - SC (Z_{SC}=%.4f, Z_{OC}=%.4f)', i, Z_sc(i), Z_oc(i)));
    if i == 1, legend('Location', 'best'); end
    if i == n_modes, xlabel('Frequency (Hz)'); end
    hold off;

    ax2 = subplot(n_modes, 2, 2*i);
    semilogy(foc_w, moc_w / pk_sc_exp, '-o', 'Color', col_exp, 'MarkerSize', 3, ...
             'LineWidth', 1.2, 'DisplayName', 'Experiment');
    hold on;
    semilogy(f_mod, abs(dF_oc_A) / pk_sc_A, '--', 'Color', col_zsc, ...
             'LineWidth', 1.5, 'DisplayName', 'Model (Zeta\_SC)');
    semilogy(f_mod, abs(dF_oc_B) / pk_sc_B, ':', 'Color', col_zoc, ...
             'LineWidth', 1.8, 'DisplayName', 'Model (Zeta\_OC)');
    grid on;
    title(sprintf('Mode %d - OC (Z_{SC}=%.4f, Z_{OC}=%.4f)', i, Z_sc(i), Z_oc(i)));
    if i == n_modes, xlabel('Frequency (Hz)'); end
    hold off;
    linkaxes([ax1, ax2], 'y');  % Keeps SC and OC vertical scales identical

    % --- Figure 2: One clean subplot per (Mode, Resistor) pair ---
    figure(fig2);
    for k = 1:n_R
        R_val = R_vals(k);

        idx_r = (R_exp{k}.f >= f_lo) & (R_exp{k}.f <= f_hi);
        fr_w  = R_exp{k}.f(idx_r);
        mr_w  = abs(R_exp{k}.dF(idx_r));
        pk_r_exp = max(mr_w);

        % Coupled resistive FRF for BOTH candidates
        tau_w   = 1i * R_val * w_mod * C_pi(i);
        dF_r_A  = (1 + tau_w) ./ (A_sc .* (1 + tau_w) + tau_w * ki(i)^2 * w_sc(i)^2);
        dF_r_B  = (1 + tau_w) ./ (A_oc .* (1 + tau_w) + tau_w * ki(i)^2 * w_sc(i)^2);
        pk_r_A  = max(abs(dF_r_A));
        pk_r_B  = max(abs(dF_r_B));

        % Attenuation relative to each curve's own SC peak (honest drop)
        att_exp_dB(i, k)  = 20 * log10(pk_r_exp / pk_sc_exp);
        att_zsc_dB(i, k)  = 20 * log10(pk_r_A   / pk_sc_A);
        att_zoc_dB(i, k)  = 20 * log10(pk_r_B   / pk_sc_B);

        att_exp_pct(i, k) = (1 - pk_r_exp / pk_sc_exp) * 100;
        att_zsc_pct(i, k) = (1 - pk_r_A   / pk_sc_A)   * 100;
        att_zoc_pct(i, k) = (1 - pk_r_B   / pk_sc_B)   * 100;

        err_sc = abs(att_zsc_dB(i, k) - att_exp_dB(i, k));
        err_oc = abs(att_zoc_dB(i, k) - att_exp_dB(i, k));
        if abs(err_sc - err_oc) < 0.05
            closer = 'Tie';
        elseif err_sc < err_oc
            closer = 'Zeta_SC';
        else
            closer = 'Zeta_OC';
        end

        fprintf('  %d  | %8.1f | %7.2f | %7.2f | %7.2f | %5.1f | %6.1f | %6.1f | %s\n', ...
                i, R_val/1e3, att_exp_dB(i,k), att_zsc_dB(i,k), att_zoc_dB(i,k), ...
                att_exp_pct(i,k), att_zsc_pct(i,k), att_zoc_pct(i,k), closer);

        subplot(n_modes, n_R, (i - 1) * n_R + k);
        semilogy(fsc_w, msc_w / pk_sc_exp, '-', 'Color', col_ref, ...
                 'LineWidth', 0.9, 'DisplayName', 'SC exp (ref)');
        hold on;
        semilogy(fr_w, mr_w / pk_sc_exp, '-o', 'Color', col_exp, 'MarkerSize', 2.5, ...
                 'LineWidth', 1.2, 'DisplayName', 'R exp');
        semilogy(f_mod, abs(dF_r_A) / pk_sc_A, '--', 'Color', col_zsc, ...
                 'LineWidth', 1.4, 'DisplayName', 'Model (Zeta\_SC)');
        semilogy(f_mod, abs(dF_r_B) / pk_sc_B, ':', 'Color', col_zoc, ...
                 'LineWidth', 1.8, 'DisplayName', 'Model (Zeta\_OC)');
        grid on;
        title(sprintf('Mode %d | R = %.1f k\\Omega', i, R_val/1e3));
        if k == 1, ylabel('Norm. |d/F| (-)'); end
        if i == n_modes, xlabel('Frequency (Hz)'); end
        if i == 1 && k == 1, legend('Location', 'best', 'FontSize', 7); end
        hold off;
    end
end
figure(fig2);
sgtitle('Resistive Load FRFs: Experiment vs Zeta_{SC} (dashed) vs Zeta_{OC} (dotted)');

%% 4. Figure 3: 3-bar attenuation comparison (Exp | Zeta_SC | Zeta_OC)
figure('Name', 'Figure 3: Peak Attenuation (Exp vs Zeta_SC vs Zeta_OC)');
R_labels = arrayfun(@(r) sprintf('%.1f k\\Omega', r/1e3), R_vals, 'UniformOutput', false);

for i = 1:n_modes
    subplot(1, n_modes, i);
    b = bar(1:n_R, [att_exp_dB(i,:)', att_zsc_dB(i,:)', att_zoc_dB(i,:)']);
    b(1).FaceColor = col_exp;
    b(2).FaceColor = col_zsc;
    b(3).FaceColor = col_zoc;
    grid on;
    set(gca, 'XTick', 1:n_R, 'XTickLabel', R_labels);
    ylabel('Attenuation vs SC (dB)');
    title(sprintf('Mode %d (k = %.3f)', i, ki(i)));
    legend('Experiment', 'Model (Zeta\_SC)', 'Model (Zeta\_OC)', 'Location', 'best');
end
sgtitle('Peak |d/F| Attenuation vs SC (more negative = stronger drop)');

%% Local helper: load H1 velocity FRF (or recompute fine H1) and convert to d/F
function out = load_dF_exp(filepath, use_fine_H1, df_target)
    if ~use_fine_H1
        vars = {'Data1_H1_vel_Real', 'Data1_H1_vel_Imag', 'Data1_X_H1_vel_Imag'};
        S = load(filepath, vars{:});
        f = double(S.Data1_X_H1_vel_Imag(:));
        H = double(S.Data1_H1_vel_Real(:)) + 1i * double(S.Data1_H1_vel_Imag(:));
    else
        vars = {'Data1_Current', 'Data1_Velocity', 'Sample_rate'};
        S = load(filepath, vars{:});
        fs = double(S.Sample_rate);
        x  = double(S.Data1_Current(:));
        y  = double(S.Data1_Velocity(:));

        N = min(length(x), length(y));
        x = x(1:N) - mean(x(1:N));
        y = y(1:N) - mean(y(1:N));

        nfft = round(fs / df_target);
        if N < 3 * nfft
            nfft = floor(N / 3);
        end
        win      = hann(nfft, 'periodic');
        noverlap = round(0.5 * nfft);
        [H, f]   = tfestimate(x, y, win, noverlap, nfft, fs);
    end

    dF = H ./ (1i * 2 * pi * f);
    dF(f == 0) = NaN;

    out.f  = f;
    out.dF = dF;
    out.df = f(2) - f(1);
end