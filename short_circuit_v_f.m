clf;clc;clf, clear all;

run('experimental_data.m');
% load("Exports/OpenCircuit.mat");
% load("Exports/ShortCircuit.mat");
% load("Exports/R_434400.mat");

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
%% Plot the FRF of the system in short and open circuit for displacement/force changed to velocity/force
%  phi(x)-> modal behaviour of the tip of the beam = 1

% Open-Circuit FRF 
for i = 1:3
    num = 1j*w;
    den = ((nf_oc_rad(i)^2-w.^2) + 1i*(2*Zeta_OC(i)*nf_oc_rad(i)*w));
    a_FRF_oc = a_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:3
    num = 1j*w;
    den = ((nf_sc_rad(i)^2-w.^2) + 1i*(2*Zeta_SC(i)*nf_sc_rad(i)*w));
    a_FRF_sc = a_FRF_sc + num./den;
end

%% Experimental from velocity/force 

% Open Circuit
load("Exports/OpenCircuit.mat");
ex_FRF_oc_  = (Data1_H1_vel_Real + 1i*Data1_H1_vel_Imag);


% Normalization

idx_span = (Data1_X_H1_vel_Imag > min(w./(2*pi))) & (Data1_X_H1_vel_Imag <= max(w./(2*pi)));

peak_num_oc = max(abs(a_FRF_oc));
peak_num_sc = max(abs(a_FRF_sc));
peak_exp_oc = max(abs(ex_FRF_oc_(idx_span)));


%% Loading Short Circuit
load("Exports/ShortCircuit.mat");
ex_FRF_sc_  = (Data1_H1_vel_Real + 1i*Data1_H1_vel_Imag);

% Normalization

idx_span = (Data1_X_H1_vel_Imag > min(w./(2*pi))) & (Data1_X_H1_vel_Imag <= max(w./(2*pi)));
peak_exp_sc = max(abs(ex_FRF_oc_(idx_span)));

%% Loading Optimal R
load("Exports/R_142390.mat");
ex_FRF_R_  = (Data1_H1_vel_Real + 1i*Data1_H1_vel_Imag);

% Normalization

idx_span = (Data1_X_H1_vel_Imag > min(w./(2*pi))) & (Data1_X_H1_vel_Imag <= max(w./(2*pi)));
peak_exp_R = max(abs(ex_FRF_oc_(idx_span)));



%% Plots
plot(w./(2*pi), abs(a_FRF_oc)/peak_num_oc, 'LineWidth', 1.5, 'DisplayName', 'numerical Value OC');
hold on 
plot(w./(2*pi), abs(a_FRF_sc)/peak_num_sc, 'LineWidth', 1.5, 'DisplayName', 'numerical Value SC');
hold on
plot(Data1_X_H1_vel_Imag, abs(ex_FRF_oc_)/peak_exp_oc, 'LineWidth', 1.5, 'DisplayName', 'Experimental Value OC');
hold on
plot(Data1_X_H1_vel_Imag, abs(ex_FRF_sc_)/peak_exp_sc, 'LineWidth', 1.5, 'DisplayName', 'Experimental Value SC');
hold on
plot(Data1_X_H1_vel_Imag, abs(ex_FRF_R_)/peak_exp_R, 'LineWidth', 1.5, 'DisplayName', 'Experimental Value R');


set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude ((m/s)/N)');
title('Velocity/Force with Experimental values');
grid on;
legend('show', 'Location', 'best'); 
hold off;