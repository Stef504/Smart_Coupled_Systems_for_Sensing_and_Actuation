%% Capacitor charging: measurement vs theory (Part C)
% Put this script in the repo root (same folder as Project.m and FindTau.m).
% The .mat files are read from the Data/ folder.
% Works with both export formats:
%   - full export  : Data1_time_AI_Bminus4_V, Data1_AI_Bminus4_V (+ current channel)
%   - repo export  : Data1_time_V, Data1_V (voltage only)
clc; clear all; close all;

dataDir = 'Data';                 % folder with the .mat files
files   = {'10uF','50uF','100uF','220uF'};
C       = [10 50 100 220]*1e-6;   % F, storage capacitors
f       = 28.5;                   % Hz, excitation frequency
Cp      = 38e-9;                  % F, piezo capacitance (mode 1)

Req    = 1/(4*f*Cp);              % ohm, equivalent resistance (about 230.8 kOhm)
tau_th = Req*C;                   % s, theoretical time constant: C_store/(4 f Cp)

res = zeros(numel(files), 8);     % results table
figure('Color','w');

for k = 1:numel(files)
    S = load(fullfile(dataDir, [files{k} '.mat']));

    % --- read time and capacitor voltage (whichever format the file has) ---
    if isfield(S, 'Data1_AI_Bminus4_V')
        t = S.Data1_time_AI_Bminus4_V;   V = double(S.Data1_AI_Bminus4_V);
    else
        t = S.Data1_time_V;              V = double(S.Data1_V);
    end
    t  = t(:);  V = V(:);
    fs = round(1/median(diff(t)));       % sampling frequency (Hz)

    % --- start of the charging ---
    if isfield(S, 'Data1_AI_Bminus2_Current')
        % full export: the excitation current rises when the vibration starts
        I  = double(S.Data1_AI_Bminus2_Current);
        I0 = I - median(I(1:2*fs));
        t0 = t(find(abs(I0) > 0.2*max(abs(I0)), 1));
    else
        % repo export (voltage only): the voltage starts rising above the initial offset
        V0b = mean(V(t < 1));
        t0  = t(find(V > V0b + 0.05, 1));
    end

    % --- initial offset and final voltage ---
    Vbase = mean(V(t < t0-0.5));
    Vend  = mean(V(end-fs:end));
    Vinf  = Vend - Vbase;

    % --- data from the start onwards, downsampled to about 200 Hz ---
    step = max(1, round(fs/200));
    sel  = t >= t0;
    ts   = t(sel) - t0;   Vs = V(sel) - Vbase;
    ts   = ts(1:step:end); Vs = Vs(1:step:end);

    % --- 1) measured tau: time to reach 63.2% of the final voltage ---
    tau63 = ts(find(Vs >= 0.632*Vinf, 1));

    % --- 2) tau from exponential fit (V_inf free, window starting at 0.1 s) ---
    m = ts >= 0.1;  u = ts(m) - ts(find(m,1));  Vf = Vs(m);
    X   = @(tau) [ones(size(u)), -exp(-u/tau)];
    sse = @(tau) sum((Vf - X(tau)*(X(tau)\Vf)).^2);
    tau_fit = fminbnd(sse, u(end)/1000, 10*u(end));

    % --- 3) theoretical curves ---
    V_exp = Vinf*(1 - exp(-ts/tau_th(k)));            % exponential (standard-interface formula)
    slope = Vinf/tau_th(k);                           % initial slope (= linear charging)
    V_lin = min(slope*ts, Vinf);

    % --- 4) energy and average power (Part C of the guidelines) ---
    i2 = find(Vs >= 0.95*Vinf, 1);                    % "almost charged" = 95% of V_inf
    t2 = ts(i2);
    E  = @(Vv) 0.5*C(k)*Vv.^2;                        % J
    P_avg = (E(Vs(i2)) - E(Vs(1))) / (t2 - ts(1));    % W, between t1 = 0 and t2

    res(k,:) = [C(k)*1e6, tau_th(k), tau63, tau_fit, Vinf, E(Vinf)*1e3, t2, P_avg*1e6];

    subplot(2,2,k);
    plot(ts, Vs, 'y', 'LineWidth', 1.5); hold on;
    plot(ts, V_exp, 'r--', 'LineWidth', 1.5);
    plot(ts, V_lin, 'b:',  'LineWidth', 1.5);
    grid on; xlabel('Time from start (s)'); ylabel('V_{cap} (V)');
    title(sprintf('%s: \\tau_{th} = %.1f s, \\tau_{63} = %.1f s', files{k}, tau_th(k), tau63));
    legend('Measured', 'Theoretical exponential', 'Linear charging (initial slope)', 'Location', 'southeast');
    xlim([0 min(ts(end), 5*tau_th(k))]);
end

%% Summary table
T = array2table(res, 'VariableNames', ...
    {'C_uF','tau_theory_s','tau_63pct_s','tau_fit_s','Vinf_V','E_final_mJ','t95_s','P_avg_uW'});
disp(T);
