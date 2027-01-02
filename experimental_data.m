%% These have the results from the experimental test

% Define column vectors from the image
BendingMode = [1; 2; 3];
f_SC_Hz     = [28.25; 140.21; 416.08];   % \omega_{i,SC} / (2*pi) [Hz]
f_OC_Hz     = [28.935; 140.31; 419.66];   % \omega_{i,OC} / (2*pi) [Hz]

%zerta_SC from experimental data
Zeta_SC     = [6.2e-3; 4.5e-3; 3.9e-3];  % \zeta_i

%Zeta_OC from experimental data
Zeta_OC     = [5.5e-3; 4.3e-3; 2.4e-3];

%Zeta value given for the starting point of the theoretical model.
%Zeta        = [4.2e-3; 7.2e-3; 1.7e-3];  % \zeta_i

% Final Zeta found after conducting trial and error of theoretical vs experimental graphs. 
Zeta   = [1.3e-2;4.5e-3; 3.9e-3];  % \zeta_i

C_pi_nF     = [38.0e-9; 38.0e-9; 37.43e-9];        % C_{pi} [nF]

% Create the MATLAB table
% data = table(BendingMode, f_SC_Hz, f_OC_Hz, Zeta_SC, Zeta_OC, C_pi_nF, ...
%     'VariableNames', {'BendingMode', 'f_SC_Hz', 'f_OC_Hz', 'Zeta_SC','Zeta_OC', 'C_pi_nF'});
data = table(BendingMode, f_SC_Hz, f_OC_Hz, Zeta, C_pi_nF, ...
    'VariableNames', {'BendingMode', 'f_SC_Hz', 'f_OC_Hz', 'Zeta', 'C_pi_nF'});

% Display table
disp(data);

%uncertainity in cable to patch, and in calculation
%giving attenuation that gives us closer to experimental one

%check the attenuation on all three modes , and change accordingly
%checking is model fits the experiment. 
%expect to see the change of optimal resistance value

%broad band and then for optimal resistance we take one mode, ambient
%vibration doesnt do braod brand while as in cars it can. so depends on
%mechanical system and application. 

%Aquire for longer time to obtain a cleaner curve 
%the cross power we keep the physical part and average the noise, in order
%to reduce the noise we have. 6 unknown (natural frequency and damping)
%plus the constant which is related to the residuals so the professor
%changed the approach completely to better fit the graphs. 
%used to identify/ charaterise the structure. because if the model fits the
%experiment we can tune accordingly
