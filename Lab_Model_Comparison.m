% Manual tuning of zeta: overlay + attenuation. Change Zeta, run, look, repeat.
clear; clc; close all;
run('experimental_data.m');


R     = [0, 46640, 142390, 434400, 1e12];   % SC, three resistors, OC (model)
files = {'ShortCircuit','R_46640','R_142390','R_434400','OpenCircuit'};
names = {'SC','46.6 k\Omega','142 k\Omega','434 k\Omega','OC'};
cols  = lines(5);

for n = 1:5
    S = load(['Exports/' files{n} '.mat'], 'Data1_X_H1_vel_Imag', ...
             'Data1_H1_vel_Real', 'Data1_H1_vel_Imag');
    E(n).f = double(S.Data1_X_H1_vel_Imag(:));
    E(n).m = abs(double(S.Data1_H1_vel_Real(:)) + 1i*double(S.Data1_H1_vel_Imag(:)));
end

% Run 1: Zeta = Zeta_SC(:);   Run 2: Zeta = Zeta_OC(:);
% Then adjust by eye, e.g. Zeta(1) = 1.1*Zeta(1);
Zeta = Zeta_SC(:);

att_exp = zeros(3,3);  att_mod = zeros(3,3);   % rows: modes, columns: resistors

for i = 1:3
    wsc  = 2*pi*f_SC_Hz(i);
    k2   = (f_OC_Hz(i)/f_SC_Hz(i))^2 - 1;
    C    = C_pi_nF(i);                          % value is in Farads
    half = max(4, 0.04*f_SC_Hz(i));
    lo   = f_SC_Hz(i) - half;  hi = f_OC_Hz(i) + half;

    f = linspace(lo, hi, 5000)';  w = 2*pi*f;
    A = wsc^2 - w.^2 + 2i*Zeta(i)*wsc*w;

    figure('Name', sprintf('Mode %d overlay', i)); hold on; grid on;
    pk_exp = zeros(1,5);  pk_mod = zeros(1,5);
    for n = 1:5
        D = 1 + 1i*R(n)*w*C;
        M = abs(1i*w.*D ./ (A.*D + 1i*R(n)*w*k2*wsc^2*C));   % velocity/force
        idx = E(n).f >= lo & E(n).f <= hi;
        pk_exp(n) = max(E(n).m(idx));
        pk_mod(n) = max(M);
        if n == 1, ref_mod = pk_mod(1); ref_exp = pk_exp(1); end
        plot(E(n).f(idx), E(n).m(idx)/ref_exp, '--o', 'Color', cols(n,:), ...
             'MarkerSize', 3, 'DisplayName', [names{n} ' exp']);
        plot(f, M/ref_mod, '-', 'Color', cols(n,:), 'LineWidth', 1.3, ...
             'DisplayName', [names{n} ' model']);
    end
    set(gca, 'YScale', 'log'); xlim([lo hi]);
    xlabel('Frequency (Hz)'); ylabel('|v/F| normalized to SC peak');
    title(sprintf('Mode %d, \\zeta = %.5f', i, Zeta(i)));
    legend('Location', 'best');

    att_exp(i,:) = pk_exp(2:4)/pk_exp(1);
    att_mod(i,:) = pk_mod(2:4)/pk_mod(1);
end

% Attenuation relative to SC (negative dB and positive % mean less vibration)
dB_exp  = 20*log10(att_exp);   dB_mod  = 20*log10(att_mod);
pct_exp = 100*(1 - att_exp);   pct_mod = 100*(1 - att_mod);

fprintf('Zeta = [%.5f; %.5f; %.5f]\n\n', Zeta(1), Zeta(2), Zeta(3));

fprintf('Mode | R (kOhm) | exp dB | model dB | exp %% | model %%\n');
for i = 1:3
    for k = 1:3
        fprintf('  %d  | %8.1f | %6.2f | %8.2f | %5.1f | %6.1f\n', i, R(k+1)/1e3, ...
                dB_exp(i,k), dB_mod(i,k), pct_exp(i,k), pct_mod(i,k));
    end
end

figure('Name', 'Attenuation: experiment vs model');
for i = 1:3
    subplot(2,3,i);
    bar([dB_exp(i,:)' dB_mod(i,:)']); grid on;
    set(gca, 'XTickLabel', names(2:4));
    title(sprintf('Mode %d', i)); ylabel('dB re SC');
    if i == 1, legend('exp','model','Location','best'); end
    subplot(2,3,i+3);
    bar([pct_exp(i,:)' pct_mod(i,:)']); grid on;
    set(gca, 'XTickLabel', names(2:4)); ylabel('Attenuation (%)');
end