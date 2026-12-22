% Pressurized PEM Water Electrolyzer and H2 Buffer Plant Model
% 4 parallel 12 MW stacks (1,200 series cells each, 2,500 cm^2 active area)
% feeding a steady 48.40 mol/s H2 outlet via a 30-150 bar isothermal tank.

clear;
clc;
close all;

%% 1. Plant, Thermal, Buffer, and Membrane Parameters
cells_per_stack = 1200;     % cells wired in series per stack [-]
cell_area_cm2   = 2500;     % active area per cell [cm^2]
R_gas           = 8.314;    % universal gas constant [J/(mol*K)]
faraday_const   = 96485;    % Faraday constant [C/mol]
U_thermoneutral = 1.481;    % thermoneutral cell voltage [V]

% Lumped thermal parameters for one stack
stack_heat_cap  = 4.5e6;    % stack thermal capacitance C_th [J/K]
water_cp        = 4184;     % specific heat of cooling water [J/(kg*K)]
T_water_in_K    = 298.15;   % cooling water inlet temperature [K]
ambient_UA      = 650;      % ambient heat loss conductance U_loss*A_ext [W/K]
T_ambient_K     = 293.15;   % ambient room temperature [K]

% Isothermal pressurized H2 buffer tank limits
T_tank_K        = 313.15;   % buffer gas temperature [K]
p_tank_min_bar  = 30.0;     % minimum operating pressure [bar]
p_tank_max_bar  = 150.0;    % maximum operating pressure [bar]

% Candidate membranes: M1 (Nafion 117), M2 (Nafion 115), M3 (thin reinforced)
membrane_names  = {'M1', 'M2', 'M3'};
thickness_cm    = [178e-4, 127e-4, 50e-4];   % converted from um to cm (1 um = 1e-4 cm)
hydration_list  = [22, 20, 18];              % membrane hydration lambda [-]
T_max_K         = [85, 80, 75] + 273.15;     % maximum safe stack temperature [K]

thick_M1 = thickness_cm(1);
hydr_M1  = hydration_list(1);

%% 2. Part (a): Polarization Curves, Peak LHV Efficiency, and Loss Breakdown (M1)
i_sweep_Acm2 = linspace(0.05, 2.5, 300);
T_sweep_K    = [323.15, 338.15, 353.15];

fig1 = figure('Name', 'Fig 1 - Polarization Curves (M1)');
hold on;
grid on;

fig2 = figure('Name', 'Fig 2 - LHV Efficiency and Peaks (M1)');
hold on;
grid on;

for k = 1:length(T_sweep_K)
    T_now = T_sweep_K(k);
    [U_cell, ~, ~, ~, ~, eta_lhv] = pem_cell_model(i_sweep_Acm2, T_now, thick_M1, hydr_M1);

    % fminbnd only minimizes, so negate eta_LHV to find the interior maximum
    neg_eta_lhv = @(i_try) -get_eta_lhv(i_try, T_now, thick_M1, hydr_M1);
    i_opt       = fminbnd(neg_eta_lhv, 0.05, 2.5);
    [~, ~, ~, ~, eta_F_opt, eta_lhv_opt] = pem_cell_model(i_opt, T_now, thick_M1, hydr_M1);

    fprintf('Part a | M1 | T = %.2f K | i_opt = %.4f A/cm^2 | eta_F = %.4f | eta_LHV,max = %.2f%%\n', ...
        T_now, i_opt, eta_F_opt, 100 * eta_lhv_opt);

    curve_label = sprintf('%.2f K', T_now);

    figure(fig1);
    plot(i_sweep_Acm2, U_cell, 'LineWidth', 1.5, 'DisplayName', curve_label);

    figure(fig2);
    plot(i_sweep_Acm2, 100 * eta_lhv, 'LineWidth', 1.5, 'DisplayName', curve_label);
    plot(i_opt, 100 * eta_lhv_opt, 'ko', 'MarkerFaceColor', 'r', ...
        'MarkerSize', 6, 'HandleVisibility', 'off');
end

figure(fig1);
xlabel('Current density i [A/cm^2]');
ylabel('Cell voltage U_{cell} [V]');
title('Cell Voltage vs. Current Density (Membrane M1)');
legend('Location', 'northwest');

figure(fig2);
xlabel('Current density i [A/cm^2]');
ylabel('LHV efficiency \eta_{LHV} [%]');
title('LHV Efficiency and Peak Points (Membrane M1)');
legend('Location', 'northeast');

% Figure 3: Stacked voltage contributions at 353.15 K (M1)
[~, eta_an_353, eta_cat_353, eta_ohm_353] = ...
    pem_cell_model(i_sweep_Acm2, 353.15, thick_M1, hydr_M1);
U_rev_353 = (1.229 - 8.5e-4 * (353.15 - 298.15)) + ...
    (R_gas * 353.15 / (2 * faraday_const)) * log(30.0 * sqrt(1.0));

figure('Name', 'Fig 3 - Voltage Loss Breakdown at 353.15 K (M1)');
area(i_sweep_Acm2, [repmat(U_rev_353, size(i_sweep_Acm2))', eta_an_353', eta_cat_353', eta_ohm_353']);
grid on;
xlabel('Current density i [A/cm^2]');
ylabel('Cell voltage contribution [V]');
title('Voltage Loss Breakdown at 353.15 K (Membrane M1)');
legend('U_{rev}', '\eta_{act,an}', '\eta_{act,cat}', '\eta_{ohm}', ...
    'Location', 'northwest');

%% 3. Part (b): Closed-Loop PI Thermal Control (40% -> 95% of 12 MW, M1)
dt_step_s  = 1.0;             % forward Euler step size [s]
time_step  = 0:dt_step_s:1200;

T_stack_K  = 338.15;          % initial stack temperature [K]
T_target_K = 348.15;          % controller setpoint [K]
Kp_gain    = 4.0;             % proportional gain [kg/(s*K)]
Ki_gain    = 0.02;            % integral gain [kg/(s^2*K)]
error_sum  = 0.0;             % integral error state [K*s]

T_history  = zeros(size(time_step));
i_history  = zeros(size(time_step));

for k = 1:length(time_step)
    if time_step(k) < 50
        P_stack_target = 0.40 * 12e6;
    else
        P_stack_target = 0.95 * 12e6;
    end

    % Algebraic power balance P_stack(i, T) = P_target solved inside [0.1, 2.2] A/cm^2
    i_now = find_current_density(P_stack_target, T_stack_K, thick_M1, hydr_M1, ...
        cells_per_stack, cell_area_cm2);
    U_now = pem_cell_model(i_now, T_stack_K, thick_M1, hydr_M1);

    T_history(k) = T_stack_K;
    i_history(k) = i_now;

    % Reverse-acting plant: e = T - T_set so positive gains open cooling valve when hot
    temp_error      = T_stack_K - T_target_K;
    m_water_raw     = Kp_gain * temp_error + Ki_gain * error_sum;
    m_water_clamped = min(max(m_water_raw, 0), 25);   % actuator bounds: 0 to 25 kg/s

    % Conditional integration (clamping anti-windup) freezes integral when saturated
    if m_water_clamped == m_water_raw
        error_sum = error_sum + temp_error * dt_step_s;
    end

    % Lumped stack energy balance updated with forward Euler
    Q_heat_gen  = cells_per_stack * (U_now - U_thermoneutral) * i_now * cell_area_cm2;
    Q_cooling   = m_water_clamped * water_cp * (T_stack_K - T_water_in_K);
    Q_room_loss = ambient_UA * (T_stack_K - T_ambient_K);
    dT_dt       = (Q_heat_gen - Q_cooling - Q_room_loss) / stack_heat_cap;

    T_stack_K = T_stack_K + dT_dt * dt_step_s;
    T_stack_K = min(max(T_stack_K, 323.15), T_max_K(1));
end

figure('Name', 'Fig 4 - Stack Temperature Step Response');
plot(time_step, T_history, 'LineWidth', 1.5);
hold on;
yline(T_target_K, '--k', 'T_{set} = 348.15 K');
yline(T_max_K(1), ':r', 'T_{max,M1} = 358.15 K');
grid on;
xlabel('Time t [s]');
ylabel('Stack temperature T [K]');
title('PI Cooling Response to 40% -> 95% Load Step (M1)');

figure('Name', 'Fig 5 - T-i Operating Trajectory');
plot(T_history, i_history, 'LineWidth', 1.5);
hold on;
plot(T_history(1), i_history(1), 'go', 'MarkerFaceColor', 'g');
plot(T_history(end), i_history(end), 'rs', 'MarkerFaceColor', 'r');
xline(T_max_K(1), ':r', 'T_{max,M1}');
grid on;
xlabel('Stack temperature T [K]');
ylabel('Current density i [A/cm^2]');
title('Stack Operating Path in the T-i Plane (M1)');
legend('Trajectory', 'Start', 'End', 'Location', 'best');

%% 4. Part (c): 24-Hour Schedule and Real-Gas Buffer Sizing (Equal 4-Stack Share)
num_stacks     = 4;       % four parallel 12 MW stacks
demand_mol_s   = 48.40;   % constant H2 outlet flow rate [mol/s]

dt_day_s       = 60;                        % 1-minute resolution [s]
time_day_s     = 0:dt_day_s:(24 * 3600);
hours          = time_day_s / 3600;

% Scheduled 24-hour electrical input per stack [W]
P_base_W       = 5.6e6 + 2.2e6 * sin(2 * pi * (hours - 2) / 24) + 1.1e6 * cos(2 * pi * hours / 7.5);
P_midday_W     = 3.8e6 * max(0, sin(pi * (hours - 6) / 12)).^1.4;
P_per_stack_W  = min(max(P_base_W + P_midday_W, 0.8e6), 14.0e6);

% Exact antiderivative of dp / (p * Z(p)) for Z(p) = 1 + 6.0e-4 * p (p in bar)
phi = @(p) log(p ./ (1 + 6.0e-4 * p));

p_tank_all = zeros(length(membrane_names), length(time_day_s));

for m = 1:length(membrane_names)
    d_cm = thickness_cm(m);
    lam  = hydration_list(m);
    T_op = min(348.15, T_max_K(m) - 2);   % maintain at least 2 K thermal margin

    h2_gen_mol_s = zeros(size(time_day_s));
    P_used_W     = zeros(size(time_day_s));

    for k = 1:length(time_day_s)
        i_k = find_current_density(P_per_stack_W(k), T_op, d_cm, lam, ...
            cells_per_stack, cell_area_cm2);
        [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);
        h2_gen_mol_s(k) = num_stacks * eta_F_k * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
        P_used_W(k)     = num_stacks * cells_per_stack * U_k * i_k * cell_area_cm2;
    end

    % Cumulative molar swing fixes minimum volume spanning [30, 150] bar
    net_mol_s = h2_gen_mol_s(1:end-1) - demand_mol_s;
    cum_mol   = [0, cumsum(net_mol_s * dt_day_s)];
    mol_swing = max(cum_mol) - min(cum_mol);

    V_tank_min = (R_gas * T_tank_K * mol_swing) / (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));
    phi_start  = phi(p_tank_min_bar) - (R_gas * T_tank_K * min(cum_mol)) / (V_tank_min * 1e5);
    p_start    = exp(phi_start) / (1 - 6.0e-4 * exp(phi_start));

    % Specific energy consumption [kWh/kg H2] with M_H2 = 2.016e-3 kg/mol
    total_kWh = trapz(time_day_s, P_used_W) / 3.6e6;
    total_kg  = trapz(time_day_s, h2_gen_mol_s) * 2.016e-3;
    sec_kWhkg = total_kWh / total_kg;

    fprintf('Part c | %s | mean n_gen = %.2f mol/s | V_buf* = %.1f m^3 | p0* = %.1f bar | SEC = %.2f kWh/kg\n', ...
        membrane_names{m}, mean(h2_gen_mol_s), V_tank_min, p_start, sec_kWhkg);

    phi_profile      = phi(p_tank_min_bar) + (R_gas * T_tank_K * (cum_mol - min(cum_mol))) / (V_tank_min * 1e5);
    p_tank_all(m, :) = exp(phi_profile) ./ (1 - 6.0e-4 * exp(phi_profile));
end

figure('Name', 'Fig 6 - 24h Buffer Pressure Profile (M1, M2, M3)');
hold on;
for m = 1:length(membrane_names)
    plot(hours, p_tank_all(m, :), 'LineWidth', 1.4, 'DisplayName', membrane_names{m});
end
yline(p_tank_min_bar, '--k', 'p_{min} = 30 bar', 'HandleVisibility', 'off');
yline(p_tank_max_bar, ':r', 'p_{max} = 150 bar', 'HandleVisibility', 'off');
grid on;
xlabel('Time [h]');
ylabel('Buffer pressure p_{buf} [bar]');
title('24-Hour Buffer Tank Pressure (M1, M2, and M3)');
legend('Location', 'best');

%% 5. Parallel 4-Stack Staging, Buffer SoC_H2, and Economic/Safety KPIs
P_rated_W     = 12e6;     % rated power per stack [W]
elec_eur_kWh  = 0.08;     % baseline electricity price [EUR/kWh]
stack_eur_kW  = 1200;     % baseline stack CAPEX [EUR/kW]
tank_eur_m3   = 600;      % baseline 150-bar vessel CAPEX [EUR/m^3]
crf_per_yr    = 0.10;     % capital recovery factor [1/yr]

Z_real        = @(p) 1 + 6.0e-4 * p;
moles_at_p    = @(p, V) (p * 1e5 * V) ./ (Z_real(p) * R_gas * T_tank_K);

soc_percent   = zeros(length(membrane_names), length(time_day_s));
active_stacks = zeros(1, length(time_day_s));

for m = 1:length(membrane_names)
    d_cm = thickness_cm(m);
    lam  = hydration_list(m);
    T_op = min(348.15, T_max_K(m) - 2);

    h2_gen_stg  = zeros(size(time_day_s));
    P_used_stg  = zeros(size(time_day_s));
    cross_ratio = zeros(size(time_day_s));   % i_cross / i = 1 - eta_F [-]

    for k = 1:length(time_day_s)
        P_plant_W  = num_stacks * P_per_stack_W(k);
        n_on       = min(num_stacks, max(1, ceil(P_plant_W / P_rated_W)));
        P_active_W = P_plant_W / n_on;

        if m == 1
            active_stacks(k) = n_on;
        end

        i_k = find_current_density(P_active_W, T_op, d_cm, lam, ...
            cells_per_stack, cell_area_cm2);
        [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);

        cross_ratio(k) = 1 - eta_F_k;
        h2_gen_stg(k)  = n_on * eta_F_k * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
        P_used_stg(k)  = n_on * cells_per_stack * U_k * i_k * cell_area_cm2;
    end

    net_mol = h2_gen_stg(1:end-1) - demand_mol_s;
    cum_m   = [0, cumsum(net_mol * dt_day_s)];
    swing_m = max(cum_m) - min(cum_m);

    V_staged  = (R_gas * T_tank_K * swing_m) / (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));
    phi_0     = phi(p_tank_min_bar) - (R_gas * T_tank_K * min(cum_m)) / (V_staged * 1e5);
    phi_curve = phi_0 + (R_gas * T_tank_K * cum_m) / (V_staged * 1e5);
    p_curve   = exp(phi_curve) ./ (1 - 6.0e-4 * exp(phi_curve));

    % Real-gas State of Charge: 0% at 30 bar, 100% at 150 bar
    n_min = moles_at_p(p_tank_min_bar, V_staged);
    n_max = moles_at_p(p_tank_max_bar, V_staged);
    soc_percent(m, :) = 100 * (moles_at_p(p_curve, V_staged) - n_min) ./ (n_max - n_min);

    autonomy_h = (n_max - n_min) / (demand_mol_s * 3600);

    day_kWh  = trapz(time_day_s, P_used_stg) / 3.6e6;
    day_kg   = trapz(time_day_s, h2_gen_stg) * 2.016e-3;
    sec_stg  = day_kWh / day_kg;
    yr_kg    = 365 * day_kg;
    yr_capex = crf_per_yr * (num_stacks * (P_rated_W / 1e3) * stack_eur_kW + V_staged * tank_eur_m3);
    lcoh_eur = sec_stg * elec_eur_kWh + yr_capex / yr_kg;

    fprintf(['Upgrade | %s | V_stg = %.1f m^3 | Autonomy = %.1f h | ', ...
        'Max i_cross/i = %.2f%% | SEC = %.2f kWh/kg | LCOH = %.2f EUR/kg\n'], ...
        membrane_names{m}, V_staged, autonomy_h, 100 * max(cross_ratio), sec_stg, lcoh_eur);
end

figure('Name', 'Fig 7 - Buffer SoC_H2 and Parallel Stack Staging');
subplot(2, 1, 1);
hold on;
for m = 1:length(membrane_names)
    plot(hours, soc_percent(m, :), 'LineWidth', 1.4, 'DisplayName', membrane_names{m});
end
yline(10, '--k', '10% reserve', 'HandleVisibility', 'off');
yline(90, ':r', '90% ceiling', 'HandleVisibility', 'off');
grid on;
ylabel('SoC_{H2} [%]');
title('Buffer Hydrogen State of Charge (0% = 30 bar, 100% = 150 bar)');
legend('Location', 'best');

subplot(2, 1, 2);
stairs(hours, active_stacks, 'LineWidth', 1.6);
grid on;
ylim([0.5, 4.5]);
yticks(1:4);
xlabel('Time [h]');
ylabel('Active stacks [-]');
title('Parallel Stack Staging Across 4 x 12 MW Trains');

%% 6. Switching Threshold Sweep P_sw (Equal vs. Staging on Fig 8a and Fig 8b)
P_switch_grid = linspace(4e6, 12e6, 41);
cross_cap     = 0.02;     % operational safety limit: i_cross / i <= 2.0%

lcoh_sweep    = zeros(length(membrane_names), length(P_switch_grid));
cross_sweep   = zeros(length(membrane_names), length(P_switch_grid));
lcoh_equal    = zeros(1, length(membrane_names));
cross_equal   = zeros(1, length(membrane_names));
best_idx_list = zeros(1, length(membrane_names));

for m = 1:length(membrane_names)
    d_cm = thickness_cm(m);
    lam  = hydration_list(m);
    T_op = min(348.15, T_max_K(m) - 2);

    % Equal 4-stack baseline over 24 h
    n_gen_eq  = zeros(size(time_day_s));
    P_used_eq = zeros(size(time_day_s));
    r_eq      = zeros(size(time_day_s));
    for k = 1:length(time_day_s)
        i_k = find_current_density(P_per_stack_W(k), T_op, d_cm, lam, ...
            cells_per_stack, cell_area_cm2);
        [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);
        r_eq(k)      = 1 - eta_F_k;
        n_gen_eq(k)  = num_stacks * eta_F_k * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
        P_used_eq(k) = num_stacks * cells_per_stack * U_k * i_k * cell_area_cm2;
    end
    cum_eq         = [0, cumsum((n_gen_eq(1:end-1) - demand_mol_s) * dt_day_s)];
    V_eq           = (R_gas * T_tank_K * (max(cum_eq) - min(cum_eq))) / ...
                     (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));
    day_kg_eq      = trapz(time_day_s, n_gen_eq) * 2.016e-3;
    sec_eq         = (trapz(time_day_s, P_used_eq) / 3.6e6) / day_kg_eq;
    cap_eq         = crf_per_yr * (num_stacks * (P_rated_W / 1e3) * stack_eur_kW + V_eq * tank_eur_m3);
    lcoh_equal(m)  = sec_eq * elec_eur_kWh + cap_eq / (365 * day_kg_eq);
    cross_equal(m) = max(r_eq);

    % Sweep switching threshold from 4 MW to 12 MW per stack
    for s = 1:length(P_switch_grid)
        P_sw     = P_switch_grid(s);
        n_gen_s  = zeros(size(time_day_s));
        P_used_s = zeros(size(time_day_s));
        r_cross  = zeros(size(time_day_s));

        for k = 1:length(time_day_s)
            P_plant_W  = num_stacks * P_per_stack_W(k);
            n_on       = min(num_stacks, max(1, ceil(P_plant_W / P_sw)));
            P_active_W = P_plant_W / n_on;

            i_k = find_current_density(P_active_W, T_op, d_cm, lam, ...
                cells_per_stack, cell_area_cm2);
            [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);

            r_cross(k)  = 1 - eta_F_k;
            n_gen_s(k)  = n_on * eta_F_k * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
            P_used_s(k) = n_on * cells_per_stack * U_k * i_k * cell_area_cm2;
        end

        cum_m  = [0, cumsum((n_gen_s(1:end-1) - demand_mol_s) * dt_day_s)];
        V_s    = (R_gas * T_tank_K * (max(cum_m) - min(cum_m))) / ...
                 (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));
        day_kg = trapz(time_day_s, n_gen_s) * 2.016e-3;
        sec_s  = (trapz(time_day_s, P_used_s) / 3.6e6) / day_kg;
        yr_cap = crf_per_yr * (num_stacks * (P_rated_W / 1e3) * stack_eur_kW + V_s * tank_eur_m3);

        lcoh_sweep(m, s)  = sec_s * elec_eur_kWh + yr_cap / (365 * day_kg);
        cross_sweep(m, s) = max(r_cross);
    end

    feasible_idx     = find(cross_sweep(m, :) <= cross_cap);
    [~, rel_idx]     = min(lcoh_sweep(m, feasible_idx));
    best_idx_list(m) = feasible_idx(rel_idx);

    fprintf('Opt P_sw | %s | P_sw* = %.2f MW | Min LCOH = %.2f EUR/kg | Max i_cross/i = %.2f%%\n', ...
        membrane_names{m}, P_switch_grid(best_idx_list(m)) / 1e6, ...
        lcoh_sweep(m, best_idx_list(m)), 100 * cross_sweep(m, best_idx_list(m)));
end

plot_colors = lines(length(membrane_names));

figure('Name', 'Fig 8a - LCOH: Equal vs Staging (M1, M2, M3)');
hold on;
grid on;
for m = 1:length(membrane_names)
    col = plot_colors(m, :);
    plot(P_switch_grid / 1e6, lcoh_sweep(m, :), '-', 'Color', col, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%s Staging (1-4 on)', membrane_names{m}));
    yline(lcoh_equal(m), '--', 'Color', col, 'LineWidth', 1.3, ...
        'DisplayName', sprintf('%s Equal (all 4 on)', membrane_names{m}));
    b = best_idx_list(m);
    plot(P_switch_grid(b) / 1e6, lcoh_sweep(m, b), 'ro', 'MarkerFaceColor', 'r', ...
        'MarkerSize', 7, 'HandleVisibility', 'off');
end
xline(12.0, ':k', 'Fixed 12 MW staging', 'HandleVisibility', 'off');
xlabel('Stack turn-on threshold P_{sw} [MW per stack]');
ylabel('LCOH [EUR/kg H_2]');
title('Figure 8a: Hydrogen Cost — Equal vs. Staging (Red dot = P_{sw}^*)');
legend('Location', 'northwest', 'NumColumns', 2);

figure('Name', 'Fig 8b - Crossover Safety: Equal vs Staging (M1, M2, M3)');
hold on;
grid on;
for m = 1:length(membrane_names)
    col = plot_colors(m, :);
    plot(P_switch_grid / 1e6, 100 * cross_sweep(m, :), '-', 'Color', col, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%s Staging (1-4 on)', membrane_names{m}));
    yline(100 * cross_equal(m), '--', 'Color', col, 'LineWidth', 1.3, ...
        'DisplayName', sprintf('%s Equal (all 4 on)', membrane_names{m}));
    b = best_idx_list(m);
    plot(P_switch_grid(b) / 1e6, 100 * cross_sweep(m, b), 'ro', 'MarkerFaceColor', 'r', ...
        'MarkerSize', 7, 'HandleVisibility', 'off');
end
yline(100 * cross_cap, '-.r', '2.0% safety cap', 'HandleVisibility', 'off');
xline(12.0, ':k', 'Fixed 12 MW staging', 'HandleVisibility', 'off');
xlabel('Stack turn-on threshold P_{sw} [MW per stack]');
ylabel('Peak crossover ratio Max i_{cross}/i [%]');
title('Figure 8b: Crossover Safety — Equal vs. Staging (Red dot = P_{sw}^*)');
legend('Location', 'east', 'NumColumns', 2);

%% 7. System A (1-25 bar + External Compressor) vs. System B (30 bar + Booster)
p_sysA_bar   = [1, 2, 5, 10, 15, 20, 25];
eta_stage    = 0.70;         % per-stage isentropic efficiency [-]
gamma_H2     = 1.41;         % H2 heat capacity ratio [-]
molar_mass   = 2.016e-3;     % H2 molar mass [kg/mol]
T_suction_K  = 313.15;       % compressor inlet gas temperature [K]
comp_eur_kW  = 1500;         % base 2-stage compressor CAPEX [EUR/kW]

T_sysA       = 348.15;
opex_sysA    = zeros(size(p_sysA_bar));
capex_sysA   = zeros(size(p_sysA_bar));
eta_iso_sysA = zeros(size(p_sysA_bar));
stages_sysA  = zeros(size(p_sysA_bar));
cross_sysA   = zeros(size(p_sysA_bar));

for idx = 1:length(p_sysA_bar)
    p_cathode = p_sysA_bar(idx);
    n_stages  = max(1, ceil(log(p_tank_max_bar / p_cathode) / log(3.2)));
    stages_sysA(idx) = n_stages;

    % Solve power balance directly including Nernst pressure shift relative to 30 bar
    dU_nernst = (R_gas * T_sysA / (2 * faraday_const)) * log(p_cathode / 30.0);
    n_gen_A   = zeros(size(time_day_s));
    P_stk_A   = zeros(size(time_day_s));
    r_cross_A = zeros(size(time_day_s));

    for k = 1:length(time_day_s)
        P_plant_W  = num_stacks * P_per_stack_W(k);
        n_on       = min(num_stacks, max(1, ceil(P_plant_W / P_rated_W)));
        P_active_W = P_plant_W / n_on;

        power_err = @(i) cells_per_stack * (pem_cell_model(i, T_sysA, thick_M1, hydr_M1) + dU_nernst) * i * cell_area_cm2 - P_active_W;
        if power_err(0.1) >= 0
            i_k = 0.1;
        elseif power_err(2.2) <= 0
            i_k = 2.2;
        else
            i_k = fzero(power_err, [0.1, 2.2]);
        end

        [U_30, ~, ~, ~, eta_F_30] = pem_cell_model(i_k, T_sysA, thick_M1, hydr_M1);
        U_k   = U_30 + dU_nernst;
        r_k   = (1 - eta_F_30) * (p_cathode / 30.0);   % linear Henry-law crossover scaling
        eta_F = max(0.05, 1 - r_k);

        r_cross_A(k) = r_k;
        n_gen_A(k)   = n_on * eta_F * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
        P_stk_A(k)   = n_on * cells_per_stack * U_k * i_k * cell_area_cm2;
    end

    w_iso_J_mol       = R_gas * T_suction_K * log(p_tank_max_bar / p_cathode);
    stage_ratio       = (p_tank_max_bar / p_cathode)^(1 / n_stages);
    w_actual_J_mol    = n_stages * (gamma_H2 / (gamma_H2 - 1)) * ...
        R_gas * T_suction_K * (stage_ratio^((gamma_H2 - 1) / gamma_H2) - 1) / eta_stage;
    eta_iso_sysA(idx) = 100 * (w_iso_J_mol / w_actual_J_mol);

    sec_comp        = (w_actual_J_mol / molar_mass) / 3.6e6;
    day_kg          = trapz(time_day_s, n_gen_A) * molar_mass;
    sec_stack       = (trapz(time_day_s, P_stk_A) / 3.6e6) / day_kg;
    opex_sysA(idx)  = (sec_stack + sec_comp) * elec_eur_kWh;

    stack_p_factor  = 0.91 + 0.003 * p_cathode;
    stage_factor    = 1 + 0.25 * (n_stages - 2);
    P_comp_peak_kW  = max(n_gen_A) * w_actual_J_mol / 1e3;
    cum_m           = [0, cumsum((n_gen_A(1:end-1) - demand_mol_s) * dt_day_s)];
    V_A             = (R_gas * T_tank_K * (max(cum_m) - min(cum_m))) / ...
                      (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));

    yr_cap          = crf_per_yr * (num_stacks * (P_rated_W / 1e3) * stack_eur_kW * stack_p_factor + ...
                                    V_A * tank_eur_m3 + P_comp_peak_kW * comp_eur_kW * stage_factor);
    capex_sysA(idx) = yr_cap / (365 * day_kg);
    cross_sysA(idx) = 100 * max(r_cross_A);

    fprintf('System A | p_H2 = %2d bar | Stages = %d | eta_iso = %.1f%% | OPEX = %.2f | CAPEX = %.2f | Total = %.2f | Max i_cross/i = %.2f%%\n', ...
        p_cathode, n_stages, eta_iso_sysA(idx), opex_sysA(idx), capex_sysA(idx), ...
        opex_sysA(idx) + capex_sysA(idx), cross_sysA(idx));
end

% Figure 9A: System A sweep (1 to 25 bar stack + external multi-stage compressor)
figure('Name', 'Fig 9A - System A (1-25 bar): Cost, Efficiency, Stages & i_cross');

subplot(2, 2, 1);
p_labels = string(p_sysA_bar) + " bar";
bar(categorical(p_labels, p_labels), [opex_sysA', capex_sysA'], 'stacked');
grid on;
ylabel('Cost [EUR/kg H_2]');
title('System A: OPEX vs. CAPEX');
legend('OPEX (Stack + Comp.)', 'CAPEX (Stack + Tank + Comp.)', 'Location', 'northeast');

subplot(2, 2, 2);
plot(p_sysA_bar, eta_iso_sysA, '-o', 'LineWidth', 1.7);
grid on;
xlabel('Stack pressure p_{H2} [bar]');
ylabel('\eta_{iso} [%]');
title('System A: Effective Compression Efficiency');

subplot(2, 2, 3);
stairs(p_sysA_bar, stages_sysA, '-s', 'LineWidth', 1.7);
grid on;
ylim([0, 6]);
yticks(1:5);
xlabel('Stack pressure p_{H2} [bar]');
ylabel('Stages [-]');
title('System A: External Compressor Stages');

subplot(2, 2, 4);
plot(p_sysA_bar, cross_sysA, '-d', 'LineWidth', 1.7);
yline(2.0, '--r', '2.0% cap', 'LabelVerticalAlignment', 'bottom');
grid on;
xlabel('Stack pressure p_{H2} [bar]');
ylabel('Max i_{cross}/i [%]');
title('System A: Peak Crossover Ratio');

% System B: Fixed 30 bar cathode stack + 30 -> 150 bar booster (M1, M2, M3)
p_sysB_bar   = 30.0;
stages_sysB  = max(1, ceil(log(p_tank_max_bar / p_sysB_bar) / log(3.2)));
w_iso_B      = R_gas * T_suction_K * log(p_tank_max_bar / p_sysB_bar);
stage_ratioB = (p_tank_max_bar / p_sysB_bar)^(1 / stages_sysB);
w_actual_B   = stages_sysB * (gamma_H2 / (gamma_H2 - 1)) * ...
    R_gas * T_suction_K * (stage_ratioB^((gamma_H2 - 1) / gamma_H2) - 1) / eta_stage;
eta_iso_sysB = 100 * (w_iso_B / w_actual_B);
sec_booster  = (w_actual_B / molar_mass) / 3.6e6;

opex_sysB    = zeros(1, length(membrane_names));
capex_sysB   = zeros(1, length(membrane_names));
cross_sysB   = zeros(1, length(membrane_names));

for m = 1:length(membrane_names)
    d_cm = thickness_cm(m);
    lam  = hydration_list(m);
    T_op = min(348.15, T_max_K(m) - 2);

    n_gen_B   = zeros(size(time_day_s));
    P_stk_B   = zeros(size(time_day_s));
    r_cross_B = zeros(size(time_day_s));

    for k = 1:length(time_day_s)
        P_plant_W  = num_stacks * P_per_stack_W(k);
        n_on       = min(num_stacks, max(1, ceil(P_plant_W / P_rated_W)));
        i_k        = find_current_density(P_plant_W / n_on, T_op, d_cm, lam, ...
                         cells_per_stack, cell_area_cm2);
        [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);

        r_cross_B(k) = 1 - eta_F_k;
        n_gen_B(k)   = n_on * eta_F_k * cells_per_stack * i_k * cell_area_cm2 / (2 * faraday_const);
        P_stk_B(k)   = n_on * cells_per_stack * U_k * i_k * cell_area_cm2;
    end

    day_kg        = trapz(time_day_s, n_gen_B) * molar_mass;
    sec_stack     = (trapz(time_day_s, P_stk_B) / 3.6e6) / day_kg;
    opex_sysB(m)  = (sec_stack + sec_booster) * elec_eur_kWh;

    P_comp_peak_kW = max(n_gen_B) * w_actual_B / 1e3;
    cum_m          = [0, cumsum((n_gen_B(1:end-1) - demand_mol_s) * dt_day_s)];
    V_B            = (R_gas * T_tank_K * (max(cum_m) - min(cum_m))) / ...
                     (1e5 * (phi(p_tank_max_bar) - phi(p_tank_min_bar)));
    yr_cap         = crf_per_yr * (num_stacks * (P_rated_W / 1e3) * stack_eur_kW + ...
                                   V_B * tank_eur_m3 + P_comp_peak_kW * comp_eur_kW);
    capex_sysB(m)  = yr_cap / (365 * day_kg);
    cross_sysB(m)  = 100 * max(r_cross_B);

    fprintf('System B | %s (30 bar) | Stages = %d | eta_iso = %.1f%% | OPEX = %.2f | CAPEX = %.2f | Total = %.2f | Max i_cross/i = %.2f%%\n', ...
        membrane_names{m}, stages_sysB, eta_iso_sysB, opex_sysB(m), capex_sysB(m), ...
        opex_sysB(m) + capex_sysB(m), cross_sysB(m));
end

% Figure 9B: System B (Fixed 30 bar cathode stack + 30 -> 150 bar booster)
figure('Name', 'Fig 9B - System B (30 bar): Cost, Efficiency, Stages & i_cross');

subplot(2, 2, 1);
bar(categorical(membrane_names), [opex_sysB', capex_sysB'], 'stacked');
grid on;
ylabel('Cost [EUR/kg H_2]');
title('System B (30 bar): OPEX vs. CAPEX');
legend('OPEX (Stack + Booster)', 'CAPEX (Stack + Tank + Booster)', 'Location', 'northeast');

subplot(2, 2, 2);
bar(categorical(membrane_names), repmat(eta_iso_sysB, 1, 3));
grid on;
ylim([0, 100]);
ylabel('\eta_{iso} [%]');
title('System B: Booster Isothermal Efficiency');

subplot(2, 2, 3);
bar(categorical(membrane_names), repmat(stages_sysB, 1, 3));
grid on;
ylim([0, 6]);
yticks(1:5);
ylabel('Stages [-]');
title('System B: Booster Stages (30 -> 150 bar)');

subplot(2, 2, 4);
bar(categorical(membrane_names), cross_sysB);
yline(2.0, '--r', '2.0% cap', 'LabelVerticalAlignment', 'bottom');
grid on;
ylabel('Max i_{cross}/i [%]');
title('System B: Peak Crossover Ratio');

%% Local helper functions (MATLAB requires all local functions at the end)
function eta_lhv = get_eta_lhv(i, T, delta_cm, lambda_mem)
    % Single-output wrapper so fminbnd can optimize eta_LHV directly
    [~, ~, ~, ~, ~, eta_lhv] = pem_cell_model(i, T, delta_cm, lambda_mem);
end

function i_sol = find_current_density(P_target_W, T, delta_cm, lambda_mem, n_cells, area_cm2)
    % Solves N_cell * U_cell(i, T) * i * A_cell = P_target_W within [0.1, 2.2] A/cm^2
    power_residual = @(i) n_cells * pem_cell_model(i, T, delta_cm, lambda_mem) * i * area_cm2 - P_target_W;
    if power_residual(0.1) >= 0
        i_sol = 0.1;
    elseif power_residual(2.2) <= 0
        i_sol = 2.2;
    else
        i_sol = fzero(power_residual, [0.1, 2.2]);
    end
end

function [U_cell, eta_an, eta_cat, eta_ohm, eta_F, eta_LHV] = ...
    pem_cell_model(i, T, delta_cm, lambda_mem)
    % Single-cell PEM electrochemistry: Nernst, Butler-Volmer, Springer ohmic, and crossover
    R_gas       = 8.314;
    F_const     = 96485;
    T_ref       = 353.15;
    U_LHV       = 1.253;
    alpha_an    = 0.5;
    alpha_cat   = 1.0;
    i0_an_ref   = 1.0e-7;
    i0_cat_ref  = 1.0e-3;
    E_act_an    = 65000;
    E_act_cat   = 25000;
    i_cross_ref = 0.012;
    E_cross     = 22000;
    p_H2_bar    = 30.0;
    p_O2_bar    = 1.0;

    % 1) Reversible Nernst voltage (unit liquid water activity)
    U0    = 1.229 - 8.5e-4 * (T - 298.15);
    U_rev = U0 + (R_gas * T / (2 * F_const)) .* log(p_H2_bar * sqrt(p_O2_bar));

    % 2) Symmetric Butler-Volmer activation losses with Arrhenius exchange current density
    i0_an   = i0_an_ref  * exp(-(E_act_an  / R_gas) * (1 ./ T - 1 / T_ref));
    i0_cat  = i0_cat_ref * exp(-(E_act_cat / R_gas) * (1 ./ T - 1 / T_ref));
    eta_an  = (R_gas * T ./ (alpha_an  * F_const)) .* asinh(i ./ (2 * i0_an));
    eta_cat = (R_gas * T ./ (alpha_cat * F_const)) .* asinh(i ./ (2 * i0_cat));

    % 3) Membrane protonic ohmic drop (Springer conductivity correlation)
    sigma   = (0.005139 * lambda_mem - 0.00326) .* exp(1268 * (1 / 303.15 - 1 ./ T));
    eta_ohm = i .* delta_cm ./ sigma;
    U_cell  = U_rev + eta_an + eta_cat + eta_ohm;

    % 4) Diffusive H2 crossover loss, Faraday efficiency, and LHV efficiency
    i_cross = i_cross_ref * exp(-(E_cross / R_gas) * (1 ./ T - 1 / T_ref));
    eta_F   = 1 - i_cross ./ i;
    eta_LHV = eta_F .* U_LHV ./ U_cell;
end
