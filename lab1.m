clf;clc;clf, clear all;

load('Data_tot.mat')

% Base parameters
j = 35; % measurment point
k = 60; % forcing point

%rad/s
nf_oc_rad = nf_oc * 2 * pi;
nf_sc_rad = nf_sc * 2 * pi;

w = linspace(0, max(nf_oc_rad, [], 'all')*1.2, 50000)';


a_FRF = zeros(length(w), 1); 
a_FRF_single = zeros(length(w), 4);
a_FRF_sc = zeros(size(w));
a_FRF_oc = zeros(size(w));
a_FRF_tuned = zeros(size(w));
a_FRF_tuned_resonant = zeros(size(w));



for i = 1:4
   num = (PHI(j,i)*PHI(k,i));
   den = ((nf_sc_rad(1,i)^2-w.^2) + 1i*(2*csi_tot(1,i)*nf_sc_rad(1,i)*w));
   a_FRF_single(:,i) = num ./ den;
   a_FRF = a_FRF + a_FRF_single(:,i);
   
end


figure(1);
% 2. Plot the final result outside the loop
plot(w,abs(a_FRF), 'LineWidth', 1.5);
hold on;
plot(w,abs(a_FRF_single), '--');
% 3. Set standard FRF formatting
set(gca, 'YScale', 'log'); % FRFs require a logarithmic Y-axis
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('System 1 FRF, sum of the modes');
legend('Sum','Mode 1','Mode 2','Mode 3', 'Mode 4','Location','best');
hold off;
grid on;

%% Plot the FRF of the system in short and open circuit on the same figure

% Open-Circuit FRF 
for i = 1:4
    num = (PHI(j,i)*PHI(k,i));
    den = ((nf_oc_rad(1,i)^2-w.^2) + 1i*(2*csi_tot(1,i)*nf_oc_rad(1,i)*w));
    a_FRF_oc = a_FRF_oc + num./den;
end

% Short-Circuit FRF 
for i = 1:4
    num = (PHI(j,i)*PHI(k,i));
    den = ((nf_sc_rad(1,i)^2-w.^2) + 1i*(2*csi_tot(1,i)*nf_sc_rad(1,i)*w));
    a_FRF_sc = a_FRF_sc + num./den;
end



%% calculate ki for each mode

ki=zeros(4,1);

for i = 1:4
    ki(i,1)=sqrt((nf_oc(1,i)^2 -nf_sc(1,i)^2)/nf_sc(1,i)^2);
end

disp("electro-mechanical coupling coefficient for each mode: " + ki);

%% For each mode of the system (one at time):
% • Tune a resistive shunt
% • Tune a resonant shunt
% • Plot the controlled FRF, the SC FRF and the OC FRF on the same graph


%choice of mode to tune
tune_mode = 1;


for i= 1:4 
    modal_mass_modifier = PHI(j,i) * PHI(k,i);

    if i == tune_mode
        %obtain values for FRF and tau
        wi = nf_sc_rad(1,tune_mode);
        damping = csi_tot(1,tune_mode);
        wi_oc = nf_oc_rad(1,tune_mode);
        k_co = ki(tune_mode);

        % define tau
        tau = 1/(wi*sqrt(1 + (k_co^2)/2));

        %define the Tuned SDOF FRF
        numerator = (1 + 1i*w*tau);
        demoninator = (wi^2 - w.^2*(1 + 2*tau*damping*wi) + 1i*w.*(tau*wi_oc^2 + 2*damping*wi -tau*w.^2));

        % coming from 
        a_FRF_tuned = a_FRF_tuned + (modal_mass_modifier * (numerator ./ demoninator));
    else
    den = ((nf_sc_rad(1,i)^2-w.^2) + 1i*(2*csi_tot(1,i)*nf_sc_rad(1,i)*w));
    a_FRF_tuned = a_FRF_tuned + (modal_mass_modifier ./den);
    end

end


%Resonant Shunt:
for i = 1:4
    modal_mass_modifier = PHI(j,i) * PHI(k,i);
    
    if i == tune_mode
        %obtain values for FRF and tau
        wi = nf_sc_rad(1,tune_mode);
        damping = csi_tot(1,tune_mode);
        wi_oc = nf_oc_rad(1,tune_mode);
        k_co = ki(tune_mode);
        cpi = cpi_tot(tune_mode);
        
        % Taken from Series Connection
        we_opt = wi_oc; 
        xie_opt = (sqrt(3)/2) * sqrt((wi_oc^2 - wi^2)/(wi_oc^2 + wi^2));
       
        %  L and R for 
        L = 1 / ((we_opt^2) * cpi);
        R = (2 * xie_opt) / (we_opt * cpi);
        
        % 3. Apply Resonant FRF equation
        num_resn = -w.^2 + we_opt^2 + 1i*2*xie_opt*we_opt*w;
        den_resn = w.^4 - w.^2.*(we_opt^2 + 4*damping*xie_opt*wi*we_opt + wi_oc^2) + 1i*w.*(2*xie_opt*we_opt*(wi_oc^2 - w.^2) + 2*damping*wi*(we_opt^2 - w.^2)) + (wi^2 * we_opt^2);
                  
        a_FRF_tuned_resonant = a_FRF_tuned_resonant + (modal_mass_modifier * (num_resn ./ den_resn));
        
    else
       
        den_sc = (nf_sc_rad(1,i)^2 - w.^2) + 1i*(2*csi_tot(1,i)*nf_sc_rad(1,i)*w);
        a_FRF_tuned_resonant = a_FRF_tuned_resonant + (modal_mass_modifier ./ den_sc);
    end
end

% Plotting
figure(2);
plot(w, abs(a_FRF_sc), 'LineWidth', 1.5, 'DisplayName', 'Short-Circuit');
hold on;
plot(w, abs(a_FRF_oc), 'LineWidth', 1.5, 'DisplayName', 'Open-Circuit');
hold on;
plot(w, abs(a_FRF_tuned_resonant), 'LineWidth', 1.5, 'DisplayName', 'Tuned Resonant');
hold on;
plot(w, abs(a_FRF_tuned), 'LineWidth', 1.5, 'DisplayName', 'Tuned Resitive');

% Formatting
set(gca, 'YScale', 'log'); 
xlabel('Frequency (rad/s)');
ylabel('Magnitude (m/N)');
title('System 1 FRF: Short vs. Open Circuit vs. Tuned');
grid on;
legend('show'); 
hold off;

