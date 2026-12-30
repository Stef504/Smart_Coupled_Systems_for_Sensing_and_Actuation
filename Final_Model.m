% REQUESTS
% PART A
% 1) FRF displacement/force FIGURE1 and Voltage/force FIGURE4
% 2) natural frequencies -> ALREADY PROVIDED
% 3) modal damping -> ALREADY PROVIDED
% 4) coupling K -> computed

% PART B
% 1) FRF displacement/force and attenuation with the considered resistive loads FIGURE5
% 2) FRF Voltage/force with the resistive loads FIGURE4
% 3) Maximum power as a function of the resistive load FIGURE3
% 4) Maximum voltage as a function of the resistive load FIGURE2

clear all, clear,clc;


run('experimental_data.m')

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
 R_selected = [46640, 142390,434400 ]; % [Ohm]
% small, first peak, valley, second peak


% Preallocate arrays for peak values and peak frequencies
max_peaks = zeros(size(R));
max_freqs = zeros(size(R));


%% Plot the FRF of the system in short and open circuit for displacement/force
%  phi(x)-> modal behaviour of the tip of the beam = 1

% Open-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_oc_rad(i)^2-w.^2) + 1i*(2*Zeta(i)*nf_oc_rad(i)*w));
    a_FRF_oc = a_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_sc_rad(i)^2-w.^2) + 1i*(2*Zeta(i)*nf_sc_rad(i)*w));
    a_FRF_sc = a_FRF_sc + num./den;
end

%% Plot FRF of system with velocity/force

% Open-Circuit FRF 
for i = 1:3
    num = 1i*w;
    den = ((nf_oc_rad(i)^2-w.^2) + 1i*(2*Zeta(i)*nf_oc_rad(i)*w));
    v_FRF_oc = v_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:3
    num = 1i*w;
    den = ((nf_sc_rad(i)^2-w.^2) + 1i*(2*Zeta(i)*nf_sc_rad(i)*w));
    v_FRF_sc = v_FRF_sc + num./den;
end



% Plotting D/F
figure(1);
plot(w, abs(a_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;
plot(w, abs(a_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open-Circuit');

% Formatting
set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('d/F FRF: Short vs. Open Circuit ');
grid on;
legend('show'); 
hold off;


figure(6);
plot(w, abs(v_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;
plot(w, abs(v_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open-Circuit');

% Formatting
set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (Velocity/N)');
title('v/F FRF: Short vs. Open Circuit');
grid on;
legend('show'); 
hold off;




%% COUPLING FACTOR calculate ki for each mode

ki=zeros(n_bending_modes,1);

for i = 1:n_bending_modes
    ki(i,1)=sqrt((nf_oc_rad(i)^2 -nf_sc_rad(i)^2)/nf_sc_rad(i)^2); 
end

disp("electro-mechanical coupling coefficient for each mode: " + ki);



%% Plot the FRF of the system in short and open circuit for voltage/force

% Open-Circuit FRF 
for i = 1:n_bending_modes
    num = -nf_sc_rad(i)*ki(i);
    den = (-w.^2 + (2*Zeta(i)*nf_sc_rad(i)*w)*1i + nf_sc_rad(i)^2+ ki(i)^2*nf_sc_rad(i)^2)*sqrt(C_pi_nF(i));
    h_FRF_oc = h_FRF_oc + num./den;
end

% Short-Circuit FRF 
% There is no F/V for short-circuit because V=0

%% Plot the FRF of the system in for resistance load for V/F

% To select the best val of R we optimize for frequencies around mode 1
% so that we do not risk taking a max value that belongs to another mode

idx_m1 = (w >= 0.85 * nf_sc_rad(1)) & (w <= 1.15 * nf_sc_rad(1));
w_m1   = w(idx_m1);

% Open-Circuit FRF formula

for j = 1:length(R)
    R_FRF_oc = zeros(size(w)); % Reset FRF for each resistance
    
    % frequency response given a value of R (using 3 modes)
    for i = 1:n_bending_modes
        num = -1i * R(j) * w * nf_sc_rad(i) * ki(i) * sqrt(C_pi_nF(i));
        A   = -w.^2 + 2*1i*Zeta(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        den = A .* (1 + 1i*R(j)*w*C_pi_nF(i)) + 1i*R(j)*w * (ki(i)^2) * (nf_sc_rad(i)^2) * C_pi_nF(i); 
        
        R_FRF_oc = R_FRF_oc + num./den;
    end
    % Find maximum magnitude of FRF and corresponding frequency for each R
    % used in the surroundings of 1st nat. freq
    [max_peaks(j), idx_local] = max(abs(R_FRF_oc(idx_m1)));
    max_freqs(j) = w_m1(idx_local);
    
end

%% Plotting R vs Vmax from each FRF where we find the max peak corresponding to the resistances we used
% description: R->0 short circuit V= 0| R grows and also V | we reach a max
% value in open circuit at R infinite

figure(2);
% plot(R,max_peaks,'LineWidth', 1.5);
semilogx(R, max_peaks, 'LineWidth', 1.5);

xlabel('Resistance (Ohms)');
ylabel('Voltage/Force (V/N)');
title('Resistance vs Max Voltage for each Resistance');
grid on;
legend('show'); 
hold off;


%% Plotting P vs R, where P = V^2/R medium val
% p dissipated on R 
% P=0 at the extrema because V=0(sc) or I = 0(oc)
% central valley -> max damping, the beam is almost stopped
% higher peaks correspond to w1sc and w1sc where the beam vibrates more

P_norm = 0.5 * (max_peaks.^2) ./ R;

% [P_max, idx_opt] = max(P_norm);
% R_opt = R(idx_opt);
% 
% disp("Optimal Resistance R_opt (Ohms): " + R_opt);
% disp("Maximum Normalized Power (W/N^2): " + P_max);

% Voltage rises with R, so looking at or above R_c skips the low-V peak
% and selects the high-V peak to the right of the valley.
R_c = 1 / (nf_sc_rad(1) * C_pi_nF(1));
idx_high = R >= R_c;
R_high = R(idx_high);
P_high = P_norm(idx_high);
V_high = max_peaks(idx_high);

[P_max, idx_local] = max(P_high);
R_opt = R_high(idx_local);
V_opt = V_high(idx_local);

disp("Optimal Resistance R_opt (Ohms): " + R_opt);
disp("Maximum Normalized Power (W/N^2): " + P_max);
disp("Voltage/Force at R_opt (V/N): " + V_opt);

figure(3);
%semilogx(R,P_norm,'LineWidth', 1.5);

semilogx(R, P_norm, 'LineWidth', 1.5, 'DisplayName', 'Model');
hold on;
P_sel = interp1(log10(R), P_norm, log10(R_selected));
semilogx(R_selected, P_sel, 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r', 'DisplayName', 'R selected');
xlim([1, 1e9]);   
legend('show');
xlabel('Resistance (Ohms)');
ylabel('Power (W)');
title('Power vs Resistance');
grid on;
hold off;


%% Plotting V/F open circuit (no close circuit) and FRF with Resistive Load
% selected looking at the power graph

figure(4);
plot(w, abs(h_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open Circuit');

% Plotting Resistance V/F -> last value used for R= 10000ohm so it will
% look like open circuit
hold on;

for k = 1:length(R_selected)
    R_val = R_selected(k);
    R_FRF_temp = zeros(size(w)); % Reset della curva per ciascuna resistenza scelta
    
    for i = 1:n_bending_modes
        num = -1i * R_val * w * nf_sc_rad(i) * ki(i) * sqrt(C_pi_nF(i));
        A   = -w.^2 + 2*1i*Zeta(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        den = A .* (1 + 1i*R_val*w*C_pi_nF(i)) + 1i*R_val*w * (ki(i)^2) * (nf_sc_rad(i)^2) * C_pi_nF(i);
        
        R_FRF_temp = R_FRF_temp + num./den;
    end

    
    plot(w, abs(R_FRF_temp), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('R = %.0f k\\Omega', R_val/1e3));
end

set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (V/N)');
title('V/F FRF: Open Circuit and Resistive Circuit');
grid on;
legend('show'); 
hold off;

%% Plotting D/F with Resistive Loads & Attenuation 
% short circuit and R=0 will be identical, then we have a max attenuation
% for the R in the valley

figure(5);
plot(w, abs(a_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;

% Picco di riferimento del Modo 1 in Short-Circuit per calcolare l'attenuazione
peak_sc_m1 = max(abs(a_FRF_sc(idx_m1)));

for k = 1:length(R_selected)
    R_val = R_selected(k);
    d_FRF_temp = zeros(size(w)); % Reset della curva D/F per ciascuna resistenza scelta
    
    for i = 1:n_bending_modes
        num = 1 + 1i * R_val * w * C_pi_nF(i);
        A   = -w.^2 + 2*1i*Zeta(i)*nf_sc_rad(i)*w + nf_sc_rad(i)^2;
        den = A .* (1 + 1i*R_val*w*C_pi_nF(i)) + 1i*R_val*w * (ki(i)^2) * (nf_sc_rad(i)^2) * C_pi_nF(i);
        
        d_FRF_temp = d_FRF_temp + num./den;
    end
    
    % Calcolo il picco sul Modo 1 e l'attenuazione in dB rispetto allo Short-Circuit
    peak_R_m1 = max(abs(d_FRF_temp(idx_m1)));
    attenuation_dB = 20 * log10(peak_R_m1 / peak_sc_m1);
    
    fprintf('R = %7.0f Ohm -> Peak |D/F| = %.4e m/N | Attenuation vs SC = %.2f dB\n', ...
            R_val, peak_R_m1, attenuation_dB);
    
    plot(w, abs(d_FRF_temp), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('R = %.0f k\\Omega (%.1f dB)', R_val/1e3, attenuation_dB));
end

legend('show', 'Location', 'best');
set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('d/F FRF: attenuation of R');
grid on;
legend('show'); 
hold off;

%% Plot resultes
% fprintf("Ideal resistance is %.f ohm\n", R_opt);
% fprintf("Max voltage/force : %.2f V/N\n", max_voltage);
% fprintf("Frequency at maximum voltage/force: %.2f rad/s\n", max_freq);
% fprintf("Maximum power: %.2f W/N\n", pow);