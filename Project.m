%clf;clc;clf, clear all;

run('artificial_data.m')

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
% R_1 = 754376; %Ohms
% R_2 = 818448;
R = logspace(0, 6, 10000);

% Preallocate arrays for peak values and peak frequencies
max_peaks = zeros(size(R));
max_freqs = zeros(size(R));

%% Plot the FRF of the system in short and open circuit for displacement/force

% Open-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_oc_rad(i)^2-w.^2) + 1i*(2*C_pi_nF(i)*nf_oc_rad(i)*w));
    a_FRF_oc = a_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:3
    num = 1;
    den = ((nf_sc_rad(i)^2-w.^2) + 1i*(2*C_pi_nF(i)*nf_sc_rad(i)*w));
    a_FRF_sc = a_FRF_sc + num./den;
end

%% calculate ki for each mode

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

% Open-Circuit FRF 
 for j = 1:length(R)
    for i = 1:n_bending_modes
        num = -R(j)*w*nf_sc_rad(i)*ki(i)*sqrt(C_pi_nF(i));
        A = -w.^2 + 2*Zeta(i)*nf_sc_rad(i)*w*1i + nf_sc_rad(i)^2;
        den = (A.*(1 + R(j)*w*C_pi_nF(i)) + R(j)*w*ki(i)^2*nf_sc_rad(i)^2*C_pi_nF(i));
        R_FRF_oc = R_FRF_oc + num./den;

        % Find global maximum magnitude and corresponding frequency
        [max_peaks(j), idx] = max(abs(R_FRF_oc));
        max_freqs(j) = w(idx);
    end
end
 % for i = 1:n_bending_modes
 %        num = -R_2*w*nf_sc_rad(i)*ki(i)*sqrt(C_pi_nF(i));
 %        den = (1 + R_2*w*C_pi_nF(i)).*(-w.^2 + 2*Zeta(i)*nf_sc_rad(i)*w*1i + nf_sc_rad(i)^2) + R_2*w*nf_sc_rad(i)^2*ki(i)^2*C_pi_nF(i);
 %        R_FRF_oc = R_FRF_oc + num./den;
 % end

%% Plotting
figure(1);
plot(w, abs(a_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;
plot(w, abs(a_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open-Circuit');


% Formatting
set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('d/F FRF: Short vs. Open Circuit vs. Tuned');
grid on;
legend('show'); 
hold off;

%% Plotting V/F

figure(2);
plot(w, abs(h_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open Circuit');

%% Plotting Resistance V/F

hold on;
plot(w, abs(R_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Resistive Circuit');


set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (V/N)');
title('V/F FRF: Open Circuit and Resistive Circuit');
grid on;
legend('show'); 
hold off;

%% Plotting R vs Vmax from each FRF where we find the max peak corresponding to the resistances we used

figure(3);
plot(R,max_peaks,'LineWidth', 1.5);

xlabel('Resistance (Ohms)');
ylabel('Voltage/Force (V/N)');
title('Resistance vs Max Voltage for each Resistance');
grid on;
legend('show'); 
hold off;

%% Plotting P vs R, where P = V^2/R
figure(4);
plot(R,max_peaks.^2./R,'LineWidth', 1.5);

xlabel('Resistance (Ohms)');
ylabel('Power (W)');
title('Power vs Resistance');
grid on;
hold off;
