%% This script is for choosing the damping value

clf;clc;clf, clear all;


run('experimental_data.m');
load("Exports/R_46640.mat");

% Base parameters
n_bending_modes =3;

%rad/s
nf_oc_rad = f_OC_Hz * 2 * pi;
nf_sc_rad = f_SC_Hz * 2 * pi;

w = linspace(0, max(nf_oc_rad, [], 'all')*1.2, 50000)';


a_FRF = zeros(length(w), 1); 
a_FRF_single = zeros(length(w), n_bending_modes);
a_FRF_sc = zeros(size(w));
a_FRF_oc = zeros(size(w));
h_FRF_oc = zeros(size(w));
R_FRF_oc = zeros(size(w));
v_FRF_sc = zeros(size(w));
v_FRF_oc = zeros(size(w));

R = logspace(0, 12, 10000);

% resistances selected looking at figure3
R_selected = [0, 46640, 142390,434400]; % [Ohm]
%R_selected = 142390;
% small, first peak, valley, second peak


% Preallocate arrays for peak values and peak frequencies
max_peaks = zeros(size(R));
max_freqs = zeros(size(R));


%% COUPLING FACTOR calculate ki for each mode

ki=zeros(n_bending_modes,1);

for i = 1:n_bending_modes
    ki(i,1)=sqrt((nf_oc_rad(i)^2 -nf_sc_rad(i)^2)/nf_sc_rad(i)^2); 
end

disp("electro-mechanical coupling coefficient for each mode: " + ki);



%% Plot the FRF of the system in short and open circuit for displacement/force
%  phi(x)-> modal behaviour of the tip of the beam = 1

% Open-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_oc_rad(i)^2-w.^2) + 1i*(2*Zeta_OC(i)*nf_oc_rad(i)*w));
    a_FRF_oc = a_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_sc_rad(i)^2-w.^2) + 1i*(2*Zeta_SC(i)*nf_sc_rad(i)*w));
    a_FRF_sc = a_FRF_sc + num./den;
end

%% Plotting D/F with Resistive Loads & Attenuation 
% short circuit and R=0 will be identical, then we have a max attenuation
% for the R in the valley

figure(1);
plot(w, abs(a_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;

%% 1. Full-Spectrum Plot + Mode-by-Mode Attenuation Table for Selected R
% Plotting D/F with Resistive Loads & Attenuation (All Modes)

% Split spectrum at midpoints between consecutive modes
mid_freqs = (nf_sc_rad(1:end-1) + nf_oc_rad(2:end)) / 2;
w_bounds  = [0; mid_freqs(:); max(w)];

for k = 1:length(R_selected)
    R_val = R_selected(k);
    d_FRF_temp_SC = zeros(size(w));
    d_FRF_temp_OC = zeros(size(w));
    
    for i = 1:n_bending_modes
        num = 1 + 1i * R_val * w * C_pi_nF(i);

        % compute with Zeta_sc
        A_SC = -w.^2 + 2*1i*Zeta_SC(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        den  = A_SC .* (1 + 1i*R_val*w*C_pi_nF(i)) + 1i*R_val*w * (ki(i)^2) * (nf_sc_rad(i)^2) * C_pi_nF(i);
        d_FRF_temp_SC = d_FRF_temp_SC + num./den;

        % compute with Zeta_oc
        A_OC = -w.^2 + 2*1i*Zeta_OC(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        den  = A_OC .* (1 + 1i*R_val*w*C_pi_nF(i)) + 1i*R_val*w * (ki(i)^2) * (nf_sc_rad(i)^2) * C_pi_nF(i);
        d_FRF_temp_OC = d_FRF_temp_OC + num./den;
    end
    
    % Plot full spectrum (solid = Zeta_SC, dashed = Zeta_OC)
    plot(w, abs(d_FRF_temp_SC), '-', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('R = %.0f k\\Omega (\\zeta_{SC})', R_val/1e3));
    plot(w, abs(d_FRF_temp_OC), '--', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('R = %.0f k\\Omega (\\zeta_{OC})', R_val/1e3));

    % Attenuation & difference across all 3 modes
    fprintf('\nR = %7.0f Ohm:\n', R_val);
    for i = 1:n_bending_modes
        idx = (w >= w_bounds(i)) & (w <= w_bounds(i+1));
        
        peak_sc_i = max(abs(a_FRF_sc(idx)));
        peak_oc_i = max(abs(a_FRF_oc(idx)));
        %attenuation defined by the difference between d/f resistive and
        %d/f
        att_SC    = 20 * log10(max(abs(d_FRF_temp_SC(idx))) / peak_sc_i);
        att_OC    = 20 * log10(max(abs(d_FRF_temp_OC(idx))) / peak_oc_i);
        
        fprintf('  Mode %d -> Att_SC = %6.2f dB | Att_OC = %6.2f dB \n', i, att_SC, att_OC);
    end
end

% Attenuation & difference across all 3 modes
fprintf('\nR = %7.0f Ohm:\n', R_val);
for i = 1:n_bending_modes
    idx = (w >= w_bounds(i)) & (w <= w_bounds(i+1));
    
    peak_sc_i = max(abs(a_FRF_sc(idx)));
    peak_oc_i = max(abs(a_FRF_oc(idx)));
    %attenuation defined by the difference between d/f resistive and
    %d/f
    att_SC    = 20 * log10(max(abs(Data1_H1_vel_Imag(idx))) / peak_sc_i);
    att_OC    = 20 * log10(max(abs(Data1_H1_vel_Imag(idx))) / peak_oc_i);
    
    fprintf('  Mode %d -> Att_SC = %6.2f dB | Att_OC = %6.2f dB \n', i, att_SC, att_OC);
end

hold on
plot(Data1_X_H1_vel_Imag,Data1_H1_vel_Imag);


set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('d/F FRF: attenuation of R (\zeta_{SC} solid vs. \zeta_{OC} dashed)');
grid on;
legend('show', 'Location', 'best'); 
hold off;