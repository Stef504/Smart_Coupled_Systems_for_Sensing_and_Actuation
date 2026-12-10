% Define column vectors from the image
BendingMode = [1; 2; 3];
f_SC_Hz     = [28.40; 140.40; 416.40];   % \omega_{i,SC} / (2*pi) [Hz]
f_OC_Hz     = [28.80; 140.40; 420.00];   % \omega_{i,OC} / (2*pi) [Hz]
Zeta        = [4.2e-3; 7.2e-3; 1.7e-3];  % \zeta_i
C_pi_nF     = [38.0e-9; 38.0e-9; 37.43e-9];        % C_{pi} [nF]

% Create the MATLAB table
data = table(BendingMode, f_SC_Hz, f_OC_Hz, Zeta, C_pi_nF, ...
    'VariableNames', {'BendingMode', 'f_SC_Hz', 'f_OC_Hz', 'Zeta', 'C_pi_nF'});

% Display table
disp(data);