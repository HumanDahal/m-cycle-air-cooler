
clc; clear; close all;

%% ========================================================================
%  GEOMETRY PARAMETERS
%  ========================================================================

% Channel dimensions
L_channel = 0.46;              % Channel length [m] (46 cm)
W_channel = 0.31;               % Channel width [m] (31 cm) - depth into page
gap = 0.004;                    % Channel gap [m] (4 mm)
t_sheet = 0.000254;              % Aluminum sheet thickness [m] (0.254 mm)

% Channel counts
N_dry = 30;                      % Number of dry channels (product air)
N_wet = 31;                      % Number of wet channels (working air)

% Heat exchanger dimensions
H_hx = 0.23;                     % Total HX width [m] (23 cm)

fprintf('=========================================================\n');
fprintf('INDIRECT EVAPORATIVE COOLER - M-CYCLE\n');
fprintf('=========================================================\n');
fprintf('Channel length: %.2f m (%.0f cm)\n', L_channel, L_channel*100);
fprintf('Channel width: %.2f m (%.0f cm)\n', W_channel, W_channel*100);
fprintf('Channel gap: %.1f mm\n', gap*1000);
fprintf('Sheet thickness: %.3f mm (aluminum)\n', t_sheet*1000);
fprintf('Product channels (dry): %d, Working channels (wet): %d\n', N_dry, N_wet);

%% ========================================================================
%  GRID SETUP
%  ========================================================================
Nx = 60;                        % Grid points along length
Ny = 60;                        % Grid points along height
dx = L_channel/(Nx-1);           % Grid spacing in x [m]
dy = L_channel/(Ny-1);           % Grid spacing in y [m]

%% ========================================================================
%  AREA CALCULATIONS
%  ========================================================================
A_flow_one = gap * W_channel;                    % Flow area per channel [m²]
A_flow_dry = N_dry * A_flow_one;                  % Total dry (product) flow area [m²]
A_flow_wet = N_wet * A_flow_one;                  % Total wet (working) flow area [m²]
A_s_total = (N_dry + N_wet) * 2 * L_channel * W_channel;  % Total surface area [m²]
A_s_per_length = (N_dry + N_wet) * 2 * W_channel;          % Surface area per meter [m²/m]

%% ========================================================================
%  AIR PROPERTIES
%  ========================================================================
rho = 1.18;                    % Density [kg/m³]
cp = 1006;                     % Specific heat [J/kg·K]
mu = 1.85e-5;                  % Dynamic viscosity [kg/m·s]
k_air = 0.026;                 % Thermal conductivity of air [W/m·K]
h_fg = 2.45e6;                 % Latent heat of vaporization [J/kg]
Le = 0.9;                      % Lewis number
Pr = mu * cp / k_air;          % Prandtl number

% Aluminum sheet properties
k_al = 205;                    % Thermal conductivity of aluminum [W/m·K]

%% ========================================================================
%  INLET CONDITIONS
%  ========================================================================
T_in = 308;                     % Inlet temperature: 35°C [K] (both streams)
T_wb_in = 296;                  % Wet bulb temperature: 23°C [K]
Tdp_in = 289;                   % Dew point: 16°C [K]
W_in = 0.012;                   % Inlet humidity ratio [kg_v/kg_da]

% Power consumption
P_pump = 8;                     % Pump power [W]
P_fan = 20;                     % Fan power [W]
P_total = P_pump + P_fan;        % Total parasitic power [W]

%% ========================================================================
%  HYDRAULIC AND THERMAL CALCULATIONS
%  ========================================================================
Dh = 2 * gap * W_channel / (gap + W_channel);  % Hydraulic diameter
h_air = 7.54 * k_air / Dh;                      % Air-side heat transfer coeff
h_mass = h_air / (rho * cp * Le^(2/3));          % Mass transfer coefficient
R_wall = t_sheet / k_al;                         % Wall conduction resistance
U_overall = 1 / (1/h_air + R_wall + 1/h_air);    % Overall heat transfer coeff

%% ========================================================================
%  WORKING TO PRODUCT AIR RATIO (M-CYCLE CHARACTERISTIC)
%  ========================================================================
% In M-cycle, typically 30-50% of air is used as working air
working_ratio = 0.4;             % Fraction of inlet air used in wet channels

%% ========================================================================
%  SATURATION HUMIDITY FUNCTION
%  ========================================================================
get_ws = @(T) 0.62198 * 610.78 * exp(17.27 * (T - 273.15) ./ ...
    ((T - 273.15) + 237.3)) ./ (101325 - 610.78 * ...
    exp(17.27 * (T - 273.15) ./ ((T - 273.15) + 237.3)));

%% ========================================================================
%  VELOCITY CASES TO ANALYZE
%  ========================================================================
velocities = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5];  % Air velocities [m/s]
n_cases = length(velocities);

% Preallocate results arrays
T_product_out = zeros(n_cases, 1);
T_working_out = zeros(n_cases, 1);
W_working_out = zeros(n_cases, 1);
eps_wb = zeros(n_cases, 1);
eps_dp = zeros(n_cases, 1);
Q_total = zeros(n_cases, 1);
COP = zeros(n_cases, 1);
Re_results = zeros(n_cases, 1);
NTU_results = zeros(n_cases, 1);
deltaW = zeros(n_cases, 1);

% Store full fields for the middle velocity
mid_idx = ceil(n_cases/2);
u_mid = velocities(mid_idx);
T_product_store = [];
T_working_store = [];
W_working_store = [];

%% ========================================================================
%  MAIN SIMULATION LOOP
%  ========================================================================
fprintf('\n');
fprintf('=========================================================\n');
fprintf('M-CYCLE SIMULATION FOR DIFFERENT VELOCITIES\n');
fprintf('=========================================================\n');
fprintf('Working air ratio: %.1f (%.0f%% of inlet)\n', working_ratio, working_ratio*100);

for v_idx = 1:n_cases
    u = velocities(v_idx);
    
    % In M-cycle, both streams enter at same velocity but different flow rates
    u_product = u;                  % Product air velocity
    u_working = u;                   % Working air velocity
    
    % Mass flow rates (working air is fraction of total)
    m_dot_product = rho * A_flow_dry * u_product;
    m_dot_working = rho * A_flow_wet * u_working * working_ratio;
    
    % Heat capacity rates
    C_product = m_dot_product * cp;
    C_working = m_dot_working * cp;
    
    fprintf('\n----- Velocity: %.1f m/s -----\n', u);
    fprintf('  Product flow: %.3f kg/s, Working flow: %.3f kg/s\n', ...
        m_dot_product, m_dot_working);
    
    %% Reynolds number and NTU
    Re = rho * u * Dh / mu;
    UA = U_overall * A_s_total;
    NTU_val = UA / C_product;
    
    Re_results(v_idx) = Re;
    NTU_results(v_idx) = NTU_val;
    
    % Distributed coefficients
    UA_dx = U_overall * A_s_per_length;
    hm_dx = h_mass * A_s_per_length;
    
    %% Initialize solution fields
    T_product = ones(Ny, Nx) * T_in;        % Product air (dry channels)
    T_working = ones(Ny, Nx) * T_in;         % Working air (wet channels)
    W_working = ones(Ny, Nx) * W_in;         % Working air humidity
    
    % Boundary conditions
    T_product(:, 1) = T_in;                   % Product inlet at x=0
    T_working(1, :) = T_in;                    % Working inlet at y=0
    W_working(1, :) = W_in;                    % Working humidity at y=0
    
    %% Numerical solution for M-Cycle
    omega = 0.2;  % Lower under-relaxation for stability
    
    for i = 2:Nx
        for j = 2:Ny
            % Get upwind values
            T_prod_up = T_product(j, i-1);
            T_work_up = T_working(j-1, i-1);
            W_up = W_working(j-1, i-1);
            
            % Saturation humidity at working channel surface
            Ws = get_ws(T_work_up);
            
            %-----------------------------------------------------------------
            % 1. Update product air temperature (x-direction)
            %    Product air is cooled sensibly by working air
            %-----------------------------------------------------------------
            dT_sensible = (UA_dx * dx / C_product) * (T_prod_up - T_work_up);
            T_prod_new = T_prod_up - dT_sensible;
            T_product(j, i) = (1 - omega) * T_product(j, i-1) + omega * T_prod_new;
            
            %-----------------------------------------------------------------
            % 2. Update working air humidity (y-direction)
            %    Working air gains moisture from evaporation
            %-----------------------------------------------------------------
            dW = (hm_dx * dy / m_dot_working) * (Ws - W_up);
            W_new = W_up + dW;
            W_new = max(0, min(W_new, Ws));  % Physical bounds
            W_working(j, i) = (1 - omega) * W_working(j-1, i) + omega * W_new;
            
            %-----------------------------------------------------------------
            % 3. Update working air temperature (y-direction)
            %    Working air gains sensible heat and loses latent heat
            %-----------------------------------------------------------------
            dW_actual = W_working(j, i) - W_up;
            dT_sensible_work = (UA_dx * dy / C_working) * (T_prod_up - T_work_up);
            dT_latent = -(h_fg / cp) * dW_actual;
            
            T_work_new = T_work_up + dT_sensible_work + dT_latent;
            T_work_new = min(T_work_new, T_prod_up);  % Physical bound
            T_work_new = max(T_work_new, Tdp_in);      % Can't go below dew point
            
            T_working(j, i) = (1 - omega) * T_working(j-1, i) + omega * T_work_new;
        end
    end
    
    %% Store full fields for middle velocity
    if v_idx == mid_idx
        T_product_store = T_product;
        T_working_store = T_working;
        W_working_store = W_working;
    end
    
    %% Calculate performance
    T_prod_outlet = mean(T_product(:, end));
    T_work_outlet = mean(T_working(end, :));
    W_work_outlet = mean(W_working(end, :));
    
    % Cooling capacity (only product air is cooled)
    Q_sensible = m_dot_product * cp * (T_in - T_prod_outlet);
    Q_latent = 0;  % No latent cooling in product air for indirect cooler
    Q_total_val = Q_sensible;
    
    % Effectiveness (based on wet bulb and dew point)
    eps_wb_val = (T_in - T_prod_outlet) / (T_in - T_wb_in);
    eps_dp_val = (T_in - T_prod_outlet) / (T_in - Tdp_in);
    
    COP_val = Q_total_val / P_total;
    
    %% Store results
    T_product_out(v_idx) = T_prod_outlet - 273.15;
    T_working_out(v_idx) = T_work_outlet - 273.15;
    W_working_out(v_idx) = W_work_outlet * 1000;
    eps_wb(v_idx) = eps_wb_val;
    eps_dp(v_idx) = eps_dp_val;
    Q_total(v_idx) = Q_total_val;
    COP(v_idx) = COP_val;
    deltaW(v_idx) = (W_work_outlet - W_in) * 1000;  % Moisture gain in working air
    
    %% Display
    fprintf('  Re = %.0f, NTU = %.2f\n', Re, NTU_val);
    fprintf('  Product outlet: %.1f°C\n', T_prod_outlet-273.15);
    fprintf('  Working outlet: %.1f°C, %.1f g/kg\n', T_work_outlet-273.15, W_work_outlet*1000);
    fprintf('  ε_wb = %.3f, ε_dp = %.3f\n', eps_wb_val, eps_dp_val);
    fprintf('  Cooling = %.1f W, COP = %.2f\n', Q_total_val, COP_val);
end

%% ========================================================================
%  RESULTS TABLE
%  ========================================================================
fprintf('\n');
fprintf('=========================================================\n');
fprintf('                    M-CYCLE RESULTS SUMMARY\n');
fprintf('=========================================================\n');
fprintf('\n%-8s %-10s %-10s %-10s %-10s %-10s %-10s %-8s\n', ...
    'Vel', 'T_prod', 'T_work', 'W_work', 'ε_wb', 'ε_dp', 'Q_total', 'COP');
fprintf('%-8s %-10s %-10s %-10s %-10s %-10s %-10s %-8s\n', ...
    '(m/s)', '(°C)', '(°C)', '(g/kg)', '', '', '(W)', '');

for v_idx = 1:n_cases
    fprintf('%-8.1f %-10.1f %-10.1f %-10.1f %-10.3f %-10.3f %-10.1f %-8.2f\n', ...
        velocities(v_idx), T_product_out(v_idx), T_working_out(v_idx), ...
        W_working_out(v_idx), eps_wb(v_idx), eps_dp(v_idx), ...
        Q_total(v_idx), COP(v_idx));
end

%% ========================================================================
%  FIGURE 1: Temperature Analysis
%  ========================================================================
figure('Position', [50, 50, 1600, 900]);

% Plot 1.1: Product and Working Outlet Temperatures
subplot(2,4,1);
plot(velocities, T_product_out, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
hold on;
plot(velocities, T_working_out, 'rs-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Air Velocity (m/s)', 'FontSize', 11);
ylabel('Temperature (°C)', 'FontSize', 11);
title('Outlet Temperatures', 'FontSize', 12, 'FontWeight', 'bold');
legend('Product Air', 'Working Air', 'Location', 'best');
grid on;

% Plot 1.2: Temperature Drop
subplot(2,4,2);
temp_drop = T_in - 273.15 - T_product_out;
plot(velocities, temp_drop, 'go-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g');
xlabel('Air Velocity (m/s)', 'FontSize', 11);
ylabel('Temperature Drop (°C)', 'FontSize', 11);
title('Product Air Cooling', 'FontSize', 12, 'FontWeight', 'bold');
grid on;

% Plot 1.3: Temperature Profiles
subplot(2,4,3);
x_pos = linspace(0, L_channel, Nx);
y_pos = linspace(0, L_channel, Ny);
plot(x_pos, mean(T_product_store,1)-273.15, 'b-', 'LineWidth', 2);
hold on;
plot(y_pos, mean(T_working_store,2)-273.15, 'r--', 'LineWidth', 2);
xlabel('Channel Length (m)', 'FontSize', 11);
ylabel('Temperature (°C)', 'FontSize', 11);
title(sprintf('Temperature Profiles at %.1f m/s', u_mid), 'FontSize', 12, 'FontWeight', 'bold');
legend('Product', 'Working', 'Location', 'best');
grid on;

% Plot 1.4: Product Temperature Contour
subplot(2,4,4);
contourf(linspace(0, L_channel, Nx), linspace(0, L_channel, Ny), T_product_store-273.15, 15);
colorbar;
xlabel('Length (m)', 'FontSize', 11);
ylabel('Height (m)', 'FontSize', 11);
title(sprintf('Product Temp Contour (%.1f m/s) °C', u_mid), 'FontSize', 12, 'FontWeight', 'bold');
axis equal tight;

%% ========================================================================
%  FIGURE 1 (Continued): Working Air Analysis
%  ========================================================================
% Plot 1.5: Working Air Humidity
subplot(2,4,5);
plot(velocities, W_working_out, 'mo-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'm');
xlabel('Air Velocity (m/s)', 'FontSize', 11);
ylabel('Outlet Humidity (g/kg)', 'FontSize', 11);
title('Working Air Humidity', 'FontSize', 12, 'FontWeight', 'bold');
grid on;

% Plot 1.6: Moisture Gain in Working Air
subplot(2,4,6);
plot(velocities, deltaW, 'co-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'c');
xlabel('Air Velocity (m/s)', 'FontSize', 11);
ylabel('Moisture Gain (g/kg)', 'FontSize', 11);
title('Working Air Moisture Gain', 'FontSize', 12, 'FontWeight', 'bold');
grid on;

% Plot 1.7: Working Air Humidity Profile
subplot(2,4,7);
plot(y_pos, mean(W_working_store,2)*1000, 'g-', 'LineWidth', 2);
xlabel('Working Channel Length (m)', 'FontSize', 11);
ylabel('Humidity (g/kg)', 'FontSize', 11);
title(sprintf('Working Air Humidity Profile', u_mid), 'FontSize', 12, 'FontWeight', 'bold');
grid on;

% Plot 1.8: Working Air Temperature Contour
subplot(2,4,8);
contourf(linspace(0, L_channel, Nx), linspace(0, L_channel, Ny), T_working_store-273.15, 15);
colorbar;
xlabel('Length (m)', 'FontSize', 11);
ylabel('Height (m)', 'FontSize', 11);
title(sprintf('Working Temp Contour (%.1f m/s) °C', u_mid), 'FontSize', 12, 'FontWeight', 'bold');
axis equal tight;

sgtitle('M-CYCLE INDIRECT EVAPORATIVE COOLER - TEMPERATURE ANALYSIS', 'FontSize', 14, 'FontWeight', 'bold');

%% ========================================================================
%  FIGURE 2: Performance Metrics
%  ========================================================================
figure('Position', [100, 100, 1600, 900]);

% Plot 2.1: COP vs Velocity
subplot(2,3,1);
plot(velocities, COP, 'ks-', 'LineWidth', 2.5, 'MarkerSize', 10, 'MarkerFaceColor', 'k');
xlabel('Air Velocity (m/s)', 'FontSize', 12);
ylabel('COP', 'FontSize', 12);
title('Coefficient of Performance', 'FontSize', 13, 'FontWeight', 'bold');
grid on;

% Plot 2.2: Cooling Capacity
subplot(2,3,2);
bar(velocities, Q_total, 'b');
xlabel('Air Velocity (m/s)', 'FontSize', 12);
ylabel('Cooling Capacity (W)', 'FontSize', 12);
title('Product Air Cooling', 'FontSize', 13, 'FontWeight', 'bold');
grid on;

% Plot 2.3: Effectiveness
subplot(2,3,3);
plot(velocities, eps_wb, 'ro-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hold on;
plot(velocities, eps_dp, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
xlabel('Air Velocity (m/s)', 'FontSize', 12);
ylabel('Effectiveness', 'FontSize', 12);
title('Effectiveness', 'FontSize', 13, 'FontWeight', 'bold');
legend('Wet-bulb (ε_{wb})', 'Dew-point (ε_{dp})', 'Location', 'best');
grid on;

% Plot 2.4: NTU and Reynolds
subplot(2,3,4);
yyaxis left;
plot(velocities, NTU_results, 'b-', 'LineWidth', 2);
ylabel('NTU', 'FontSize', 12);
yyaxis right;
plot(velocities, Re_results, 'r--', 'LineWidth', 2);
ylabel('Reynolds Number', 'FontSize', 12);
xlabel('Air Velocity (m/s)', 'FontSize', 12);
title('NTU and Reynolds Number', 'FontSize', 13, 'FontWeight', 'bold');
legend('NTU', 'Re', 'Location', 'best');
grid on;

% Plot 2.5: Working vs Product Temperature
subplot(2,3,5);
scatter(T_product_out, T_working_out, 100, velocities, 'filled');
xlabel('Product Outlet Temperature (°C)', 'FontSize', 12);
ylabel('Working Outlet Temperature (°C)', 'FontSize', 12);
title('Working vs Product Temperature', 'FontSize', 13, 'FontWeight', 'bold');
colorbar;
colormap(gca, 'jet');
caxis([min(velocities), max(velocities)]);
grid on;

% Plot 2.6: Summary
subplot(2,3,6);
axis off;
text(0.1, 0.9, 'M-CYCLE PERFORMANCE', 'FontSize', 14, 'FontWeight', 'bold');
text(0.1, 0.75, sprintf('At %.1f m/s:', u_mid), 'FontSize', 12, 'FontWeight', 'bold');
text(0.1, 0.6, sprintf('Product outlet: %.1f°C', T_product_out(mid_idx)), 'FontSize', 11);
text(0.1, 0.5, sprintf('Working outlet: %.1f°C', T_working_out(mid_idx)), 'FontSize', 11);
text(0.1, 0.4, sprintf('Working humidity: %.1f g/kg', W_working_out(mid_idx)), 'FontSize', 11);
text(0.1, 0.3, sprintf('ε_wb: %.3f, ε_dp: %.3f', eps_wb(mid_idx), eps_dp(mid_idx)), 'FontSize', 11);
text(0.1, 0.2, sprintf('Cooling: %.0f W', Q_total(mid_idx)), 'FontSize', 11);
text(0.1, 0.1, sprintf('COP: %.2f', COP(mid_idx)), 'FontSize', 11);

sgtitle('M-CYCLE INDIRECT EVAPORATIVE COOLER - PERFORMANCE METRICS', 'FontSize', 14, 'FontWeight', 'bold');

%% ========================================================================
%  FIGURE 3: Psychrometric Analysis
%  ========================================================================
figure('Position', [150, 150, 1400, 600]);

% Plot 3.1: Psychrometric Chart
subplot(1,2,1);
T_range = linspace(280, 315, 100);
W_sat_range = arrayfun(@(T) get_ws(T) * 1000, T_range);
plot(T_range - 273.15, W_sat_range, 'k-', 'LineWidth', 2);
hold on;

% Plot inlet
plot(T_in - 273.15, W_in * 1000, 'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r');

% Plot working air outlet points (they gain moisture and cool)
for v_idx = 1:n_cases
    plot(T_working_out(v_idx), W_working_out(v_idx), 's', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
    text(T_working_out(v_idx)+0.5, W_working_out(v_idx), sprintf('%.1f m/s', velocities(v_idx)), 'FontSize', 8);
end

% Plot product air outlet points (they cool without moisture change)
for v_idx = 1:n_cases
    plot(T_product_out(v_idx), W_in * 1000, 'd', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
end

xlabel('Temperature (°C)', 'FontSize', 12);
ylabel('Humidity Ratio (g/kg)', 'FontSize', 12);
title('Psychrometric Process', 'FontSize', 13, 'FontWeight', 'bold');
legend('Saturation', 'Inlet', 'Working outlet', 'Product outlet', 'Location', 'best');
grid on;

% Plot 3.2: Temperature-Humidity Relationship
subplot(1,2,2);
yyaxis left;
plot(velocities, T_product_out, 'b-', 'LineWidth', 2);
ylabel('Product Temperature (°C)', 'FontSize', 12);
yyaxis right;
plot(velocities, W_working_out, 'r--', 'LineWidth', 2);
ylabel('Working Humidity (g/kg)', 'FontSize', 12);
xlabel('Air Velocity (m/s)', 'FontSize', 12);
title('Product Cooling vs Working Humidity', 'FontSize', 13, 'FontWeight', 'bold');
legend('T_{product}', 'W_{working}', 'Location', 'best');
grid on;

sgtitle('M-CYCLE - PSYCHROMETRIC ANALYSIS', 'FontSize', 14, 'FontWeight', 'bold');

%% ========================================================================
%  FINAL OUTPUT
%  ========================================================================
fprintf('\n');
fprintf('=========================================================\n');
fprintf('                    SIMULATION COMPLETE\n');
fprintf('=========================================================\n');
fprintf('M-Cycle Indirect Evaporative Cooler\n');
fprintf('Geometry: %.0fcm length, %.0fcm width, %d product/%d working channels\n', ...
    L_channel*100, W_channel*100, N_dry, N_wet);
fprintf('Working air ratio: %.1f (%.0f%% of inlet)\n', working_ratio, working_ratio*100);
fprintf('Aluminum sheets: %.3f mm thickness\n', t_sheet*1000);
fprintf('Pump: %.0f W, Fan: %.0f W, Total: %.0f W\n', P_pump, P_fan, P_total);
fprintf('\nKey differences from standard IEC:\n');
fprintf('  • Working air is taken from product air stream\n');
fprintf('  • Product air cools without humidity change\n');
fprintf('  • Working air absorbs moisture and cools further\n');
fprintf('  • Lower outlet temperatures possible (approaching dew point)\n');
fprintf('=========================================================\n');
