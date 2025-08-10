%% Initialization
clear; clc; close all;
StartupPlotting();

%% MATERIAL & GEOMETRIC PROPERTIES
% Material properties
E_s   = 69e9;        % Young's modulus of substrate (Pa)
rho_s = 2700;        % Density of substrate (kg/m^3)
E_p   = 62.1e9;      % Young's modulus of PZT (Pa)
rho_p = 7800;        % Density of PZT (kg/m^3)
n     = E_p / E_s;   % Constant ratio (PZT to substrate modulus)

I = eye(4);          % 4x4 Identity matrix (used later in matrix operations)

% Geometric properties
l_total = 50e-3;     % Total cantilever length (m)
b_w     = 5e-3;      % Width of piezo and substrate (m)
t       = 0.5e-3;    % Thickness of substrate & piezo (m)


% Cross-sectional areas and composite mass per unit length
A_p   = b_w * t;
A_s   = b_w * t;
m_comp = rho_s * A_s + rho_p * A_p;

% Neutral axis locations (for moment of inertia calculations)
y_bar = ((t^2 * b_w) + (t^2 * n * b_w) + (2*t*t*n*b_w)) / (2*(t*b_w + t*n*b_w));

% Second moments of area for different sections
I_ps = (b_w * t^3) / 12 + (b_w * t * ((y_bar - t/2)^2));   % Substrate section
I_pp = (b_w * t^3) / 12 + (b_w * t * ((t + t/2 - y_bar)^2)); % PZT section
I_ss = (b_w * t^3) / 12;                                       % Substrate only

% Equivalent flexural rigidity
EI_comp = E_s * I_ps + E_p * I_pp;
EI_s    = E_s * I_ss;

t_pc    = 1.5*t - y_bar;

%% TIP MASS PROPERTIES
rho_tip = 2700;      % Density of tip mass (kg/m^3)
L_tip   = 5e-3;      % Tip mass length (m)
b_tip   = 5e-3;      % Tip mass width (m)
t_tip   = 5e-3;      % Tip mass thickness (m)

m_tip = rho_tip * L_tip * b_tip * t_tip;   % Tip mass (kg)
I_G   = (b_tip * t_tip^3) / 12;            % Tip mass moment of inertia
d     = L_tip / 2;                         % Offset distance (assumed to be half-length)

%% FREQUENCY COMPUTATION SETTINGS
% Vary PZT layer length from 0 to full cantilever length
l_pzt_values = linspace(0, l_total, 50);
num_points   = numel(l_pzt_values);

% Preallocate arrays for resonant frequency results (in Hz)
freq_clampedEnd     = zeros(1, num_points);
freq_freeEnd        = zeros(1, num_points);
freq_clamped_tipmass = zeros(1, num_points);
freq_free_tipmass    = zeros(1, num_points);

% Root-finding initial guess (in rad/s)
omega_guess = 500;

%% COMPUTE RESONANT FREQUENCIES VIA TRANSFER MATRIX METHOD
for idx = 1:num_points
    l_pzt = l_pzt_values(idx);      % Current PZT layer length
    l_s   = l_total - l_pzt;          % Remaining substrate length

    % Define function handles for different configurations:
    % Order 1: U_overall = U_s * U_p (PZT coincident with clamped end)
    % Order 2: U_overall = U_p * U_s (PZT coincident with free end)
    % Order 3: Same as order 1 with tip mass effect included
    % Order 4: Same as order 2 with tip mass effect included
    f1 = @(omega) computeDeterminantOptimised(omega, l_pzt, l_s, m_comp, EI_comp, EI_s, rho_s, A_s, I, m_tip, I_G, d, 1);
    f2 = @(omega) computeDeterminantOptimised(omega, l_pzt, l_s, m_comp, EI_comp, EI_s, rho_s, A_s, I, m_tip, I_G, d, 2);
    f3 = @(omega) computeDeterminantOptimised(omega, l_pzt, l_s, m_comp, EI_comp, EI_s, rho_s, A_s, I, m_tip, I_G, d, 3);
    f4 = @(omega) computeDeterminantOptimised(omega, l_pzt, l_s, m_comp, EI_comp, EI_s, rho_s, A_s, I, m_tip, I_G, d, 4);

    % Find roots (resonant frequencies) using fzero
    omega_res1 = fzero(f1, omega_guess);
    omega_res2 = fzero(f2, omega_guess);
    omega_res3 = fzero(f3, omega_guess);
    omega_res4 = fzero(f4, omega_guess);

    % Store computed frequencies (convert rad/s to Hz)
    freq_clampedEnd(idx)     = omega_res1 / (2*pi);
    freq_freeEnd(idx)        = omega_res2 / (2*pi);
    freq_clamped_tipmass(idx) = omega_res3 / (2*pi);
    freq_free_tipmass(idx)    = omega_res4 / (2*pi);
end

%% PLOT RESONANT FREQUENCY RESULTS
figure(1)
hold on
plot(l_pzt_values * 1e3, freq_clampedEnd, 'Marker', 'x', 'DisplayName', 'Clamped (PZT)')
plot(l_pzt_values * 1e3, freq_freeEnd, 'Marker', 'x', 'DisplayName', 'Free (PZT)')
plot(l_pzt_values * 1e3, freq_clamped_tipmass, 'Marker', 'x', 'DisplayName', 'Clamped (Tip)')
plot(l_pzt_values * 1e3, freq_free_tipmass, 'Marker', 'x', 'DisplayName', 'Free (Tip)')
xlabel('Length of PZT [mm]')
ylabel('Resonant Frequency [Hz]')
ylim([50 400])
FormatNice();
legend('Location', 'northwest','FontSize',10,'Box','off')

%% LOCAL FUNCTION: Compute Determinant Optimised
function [determinant, beta_1] = computeDeterminantOptimised(omega, l_pzt, l_s, m_comp, EI_comp, EI_s, rho_s, A_s, I, m_tip, I_G, d, order)
% Compute beta parameters for piezo and substrate sections
beta_1 = sqrt(omega) * l_pzt * (m_comp/EI_comp)^(0.25);
beta_2 = sqrt(omega) * l_s   * ((rho_s * A_s)/EI_s)^(0.25);

% Substrate section coefficients
C0s = (cosh(beta_2) + cos(beta_2)) / 2;
C1s = (sinh(beta_2) + sin(beta_2)) / (2*beta_2);
C2s = (cosh(beta_2) - cos(beta_2)) / (2*beta_2^2);
C3s = (sinh(beta_2) - sin(beta_2)) / (2*beta_2^3);

% Piezoelectric section coefficients
C0p = (cosh(beta_1) + cos(beta_1)) / 2;
C1p = (sinh(beta_1) + sin(beta_1)) / (2*beta_1);
C2p = (cosh(beta_1) - cos(beta_1)) / (2*beta_1^2);
C3p = (sinh(beta_1) - sin(beta_1)) / (2*beta_1^3);

% Transfer matrix for substrate section
U_s = [ C0s,             -l_s * C1s,         -((l_s^2 * C2s)/EI_s),      -((l_s^3 * C3s)/EI_s);
    -((beta_2^4 * C3s)/l_s),  C0s,       (l_s * C1s)/EI_s,           (l_s^2 * C2s)/EI_s;
    -((EI_s * beta_2^4 * C2s)/(l_s^2)), (EI_s * beta_2^4 * C3s)/l_s, C0s,       l_s * C1s;
    -((EI_s * beta_2^4 * C1s)/(l_s^3)), (EI_s * beta_2^4 * C2s)/(l_s^2), (beta_2^4 * C3s)/l_s, C0s ];

% Transfer matrix for piezoelectric section
U_p = [ C0p,             -l_pzt * C1p,         -((l_pzt^2 * C2p)/EI_comp),  -((l_pzt^3 * C3p)/EI_comp);
    -((beta_1^4 * C3p)/l_pzt), C0p,         (l_pzt * C1p)/EI_comp,       (l_pzt^2 * C2p)/EI_comp;
    -((EI_comp * beta_1^4 * C2p)/(l_pzt^2)), (EI_comp * beta_1^4 * C3p)/l_pzt, C0p, l_pzt * C1p;
    -((EI_comp * beta_1^4 * C1p)/(l_pzt^3)), (EI_comp * beta_1^4 * C2p)/(l_pzt^2), (beta_1^4 * C3p)/l_pzt, C0p ];

% % Transfer matrix for tip mass
% U_tm = [ 1, 0, 0, 0;
%     0, 1, 0, 0;
%     m_tip*d, -(I_G + (m_tip*d^2)), 1, 0;
%     -m_tip, m_tip*d, 0, 1 ];

% Transfer matrix for tip mass
U_tm = [ 1, 0, 0, 0;
    0, 1, 0, 0;
    omega^2*m_tip*d, -(I_G + (omega^2*m_tip*d^2)), 1, 0;
    -(m_tip*(omega^2)), omega^2*m_tip*d, 0, 1 ];


% Determine overall transfer matrix based on order and PZT length
if order == 1
    if l_pzt == 50e-3
        U_overall = U_p;
    elseif l_pzt == 0
        U_overall = U_s;
    else
        U_overall = U_s * U_p;
    end
elseif order == 2
    if l_pzt == 50e-3
        U_overall = U_p;
    elseif l_pzt == 0
        U_overall = U_s;
    else
        U_overall = U_p * U_s;
    end
elseif order == 3
    if l_pzt == 50e-3
        U_overall = U_tm * U_p;
    elseif l_pzt == 0
        U_overall = U_tm * U_s;
    else
        U_overall = U_tm * I * U_s * I * U_p;
    end
elseif order == 4
    if l_pzt == 50e-3
        U_overall = U_tm * U_p;
    elseif l_pzt == 0
        U_overall = U_tm * U_s;
    else
        U_overall = U_tm * I * U_p * I * U_s;
    end
end

% Extract 2x2 submatrix (rows 3-4, columns 3-4) and compute its determinant
determinant = det(U_overall(3:4, 3:4));
end

%% COUPLED ELECTROMECHANICAL MODEL FOR FULL LENGTH PIEZO
% Compute dynamic parameters based on the last computed clamped-end frequency
omega_n = freq_clampedEnd(end) * (2*pi);
beta_1  = sqrt(omega_n) * (m_comp/EI_comp)^(1/4);
beta_test = sqrt(omega_n) * l_pzt * (m_comp/EI_comp)^(1/4);

%% USER-DEFINED PARAMETERS FOR MODE SHAPE
l_pzt_user   = 50e-3;  % Length of PZT layer (m)
N            = 50;     % Number of elements (discretization)
l_elem = l_total / N;  % Length of one element

%% MODE SHAPE VIA TRANSFER MATRIX METHOD (TMM)
% Compute transfer matrices for each element and propagate the state vector along the beam.
T_i_all = cell(1, N);   % Cell array to store individual element matrices
T_total = eye(4);       % Initialize overall transfer matrix as identity

for i = 1:N
    x = i * l_elem;  % Position along the beam (m)

    if x <= l_pzt_user
        % Element within the PZT+substrate region
        beta = sqrt(omega_n) * l_elem * (m_comp/EI_comp)^(1/4);
        C0 = (cosh(beta) + cos(beta)) / 2;
        C1 = (sinh(beta) + sin(beta)) / (2 * beta);
        C2 = (cosh(beta) - cos(beta)) / (2 * beta^2);
        C3 = (sinh(beta) - sin(beta)) / (2 * beta^3);

        T_i = [ C0, -l_elem * C1, -((l_elem^2 * C2)/EI_comp), -((l_elem^3 * C3)/EI_comp);
            -((beta^4 * C3)/l_elem), C0, (l_elem * C1)/EI_comp, (l_elem^2 * C2)/EI_comp;
            -((EI_comp * beta^4 * C2)/(l_elem^2)), (EI_comp * beta^4 * C3)/l_elem, C0, l_elem * C1;
            -((EI_comp * beta^4 * C1)/(l_elem^3)), (EI_comp * beta^4 * C2)/(l_elem^2), (beta^4 * C3)/l_elem, C0 ];
    else
        % Element is substrate-only
        beta = sqrt(omega_n) * l_elem * ((rho_s * A_s)/EI_s)^(1/4);
        C0 = (cosh(beta) + cos(beta)) / 2;
        C1 = (sinh(beta) + sin(beta)) / (2 * beta);
        C2 = (cosh(beta) - cos(beta)) / (2 * beta^2);
        C3 = (sinh(beta) - sin(beta)) / (2 * beta^3);
        T_i = [ C0, -l_elem * C1, -((l_elem^2 * C2)/EI_s), -((l_elem^3 * C3)/EI_s);
            -((beta^4 * C3)/l_elem), C0, (l_elem * C1)/EI_s, (l_elem^2 * C2)/EI_s;
            -((EI_s * beta^4 * C2)/(l_elem^2)), (EI_s * beta^4 * C3)/l_elem, C0, l_elem * C1;
            -((EI_s * beta^4 * C1)/(l_elem^3)), (EI_s * beta^4 * C2)/(l_elem^2), (beta^4 * C3)/l_elem, C0 ];
    end
    T_i_all{i} = T_i;
    % Multiply to update overall transfer matrix (note order: T_total = T_i * T_total)
    T_total = T_i * T_total;
end

%% DETERMINE INITIAL CONDITIONS AT THE CLAMPED END
% For a clamped end: [displacement; slope; moment; shear] = [0; 0; M0; V0]
% At the free end, the moment and shear must be zero.
% Extract the 2x2 submatrix (rows 3-4, columns 3-4) from T_total.
D = T_total(3:4, 3:4);
null_vec = null(D);  % Find null space of D
% Scale the null vector so that the clamped-end shear force is 1.
scale_factor = 1 / null_vec(2);
z0 = [0; 0; null_vec(1) * scale_factor; null_vec(2) * scale_factor];

%% PROPAGATE THE STATE VECTOR ALONG THE BEAM
% State vector z = [displacement; slope; moment; shear]
states = zeros(4, N+1);
states(:,1) = z0;
for i = 1:N
    T_i = T_i_all{i};
    states(:, i+1) = T_i * states(:, i);
end

% Extract displacement and slope from the state vector
x_positions = linspace(0, l_total, N+1);
displacement = states(1, :);
slope        = states(2, :);
moment       = states(3, :); 
shear        = states(4, :);

% Define mass per unit length function using Heaviside functions (for variable cross-section)
x1 = 0;          % Distance from clamp to start of PZT layer
x2 = 50e-3;      % Length of PZT layer
x3 = 0;          % Distance from end of PZT to free end
%m_x = @(x) (rho_s * A_s + rho_p * A_p * (heaviside(x - x1) - heaviside(x - x1 - x2)));

% Compute normalization constant A using numerical integration (trapz)
%A = trapz(x_positions, (displacement.^2) .* m_x(x_positions))
A = (trapz(x_positions, displacement.^2)) * m_comp;
% Normalize mode shape (displacement) and its derivative (slope)
displacement_norm = displacement / sqrt(A);
slope_norm        = slope / sqrt(A);

%% PLOT MODE SHAPE
% figure(3)
% plot(x_positions, slope);
% ylabel('Slope [rad]');
% xlabel('Displacement [m]');
% FormatNice();
% %
figure;
plot(x_positions,displacement_norm)
xlabel('Position Along Beam [m]');
ylabel('Normalised Displacement [-]');
FormatNice()
% %
% figure(5)
% plot(x_positions,slope_norm);
% FormatNice()

%% COUPLING CONSTANTS & ELECTROMECHANICAL PARAMETERS
e33S  = 1.549e-8;
d31   = -180e-12;
hc = t + t - y_bar;
hb = t - y_bar;
Cp    = (e33S * b_w * x2) / t;
e     = ((-E_p * b_w * d31) / (2*t)) * (((t+t-y_bar)^2) - ((t-y_bar)^2));
e_test = -((E_p * b_w * d31) / (2*t)) * ((hc^2) - (hb^2));
gamma1 = 0.01;


% Electromechanical coupling parameters
R1   = e * (slope_norm(end) - slope_norm(1));
phi1 = -((E_p * d31 * t_pc * b_w) / Cp) * (slope_norm(end) - slope_norm(1)) ;
Q1   = -0.5 * trapz(x_positions, (m_comp*displacement_norm));


%% FREQUENCY SWEEP & VOLTAGE RESPONSE COMPUTATION
omega_values = linspace(100, 350, 2501) * (2*pi);  % Frequency range in rad/s


% Define load cases and labels
Rload_values = [Inf, 0];
case_names   = {'Open (R$_{load} = \infty$)', 'Closed (R$_{load} = 0$)'};

% Preallocate storage
V_response = zeros(length(omega_values), length(Rload_values));
w_tip      = zeros(length(omega_values), length(Rload_values));
V_plot     = zeros(length(omega_values), length(Rload_values));

for j = 1:length(Rload_values)
    Rload = Rload_values(j);
    
    for i = 1:length(omega_values)
        omega = omega_values(i);


        % Compute terms from the voltage response equation (Equation 2.44)
        denom1 = (R1 * phi1 * 1i * omega) / ((omega_n^2 - omega^2) + (2 * gamma1 * omega_n * omega * 1i));
        denom2 = (1i * omega) + (1 / (Cp * Rload));
        denominator = denom1 + denom2;
        numerator   = (Q1 * phi1 * 1i * omega) / ((omega_n^2 - omega^2) + (2*gamma1 * omega_n * omega * 1i));
        
        % Voltage response magnitude
        V_complex = numerator / denominator;
        V_response(i,j) = V_complex;
        V_plot(i,j) = abs(V_complex);

        
        % Tip displacement

        eta1 = (Q1 - R1*V_complex) / ((omega_n^2 - omega^2) + 1i*(2*gamma1*omega_n*omega));
        W1_tip        = displacement_norm(end);
        w_tip_complex = W1_tip * eta1;
        w_tip(i,j)    = abs(w_tip_complex);
    end
end



%% PLOT VOLTAGE RESPONSE

COMSOL_table = readtable('COMSOL_Voltage_Data.csv');
COMSOL_data = table2array(COMSOL_table);
COMSOL_freq3 = COMSOL_data(6:end,1);
COMSOL_voltage3 = COMSOL_data(6:end,2);



% Plot voltage responses
figure;
hold on
for j = 1:length(Rload_values)
    plot(omega_values/(2*pi), V_plot(:,j), 'DisplayName', case_names{j});
end
xlabel('Excitation Frequency [Hz]')
ylabel('Voltage Output [V]')
legend('Location','best')
FormatNice()

figure;
hold on
plot(omega_values/(2*pi), V_plot(:,1), 'DisplayName', 'MATLAB');
%plot(COMSOL_freq2,COMSOL_voltage2,'DisplayName','COMSOL')
plot(COMSOL_freq3,COMSOL_voltage3,'DisplayName','COMSOL')
xlabel('Excitation Frequency [Hz]')
ylabel('Voltage Output [V]')
legend('Location','best')
FormatNice()

% Plot tip displacements
figure
hold on
for j = 1:length(Rload_values)
    plot(omega_values/(2*pi), 1e3 * w_tip(:,j), 'DisplayName', case_names{j});
end
xlabel('Excitation Frequency [Hz]')
ylabel('Tip Displacement [mm]')
legend('Location','best')
FormatNice()

omega_shift = omega_n * (1 + ((R1 * phi1)/(omega_n^2 - 2*gamma1^2)))^0.5

omega_shift = omega_shift / (2*pi)
