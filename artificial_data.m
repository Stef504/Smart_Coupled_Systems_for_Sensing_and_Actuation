%% This is the baseline for the theory model

% Define column vectors from the image
BendingMode = [1; 2; 3];
f_SC_Hz     = [32.48; 154.09; 437.67];   % \omega_{i,SC} / (2*pi) [Hz]
f_OC_Hz     = [33.40; 154.53; 440.05];   % \omega_{i,OC} / (2*pi) [Hz]
Zeta        = [4.2e-3; 7.2e-3; 1.7e-3];  % \zeta_i
C_pi_nF     = [40.0e-9; 39.3e-9; 38.6e-9];        % C_{pi} [nF]

% Create the MATLAB table
data = table(BendingMode, f_SC_Hz, f_OC_Hz, Zeta, C_pi_nF, ...
    'VariableNames', {'BendingMode', 'f_SC_Hz', 'f_OC_Hz', 'Zeta', 'C_pi_nF'});

% Display table
disp(data);