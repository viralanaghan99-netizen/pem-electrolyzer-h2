% Standalone dynamic PEM water electrolyzer and H2 buffer model (Parts a, b, and c)
% Designed to supply steady H2 make-up flow (48.40 mol/s) to a 3-bed NH3 loop.
clear; clc; close all;

%% 1. Stack, thermal, and buffer parameters
N_cell    = 1200;    % cells connected in series per stack [-]
A_cell    = 2500;    % active area per cell [cm^2]
R_gas     = 8.314;   % universal gas constant [J/(mol*K)]
F_const   = 96485;   % Faraday constant [C/mol]
U_tn      = 1.481;   % thermoneutral voltage [V]

C_th      = 4.5e6;   % lumped stack heat capacity [J/K]
cp_w      = 4184;    % specific heat capacity of cooling water [J/(kg*K)]
T_cw_in   = 298.15;  % cooling water inlet temperature [K]
UA_loss   = 650;     % heat loss coefficient to ambient air [W/K]
T_amb     = 293.15;  % ambient temperature [K]

T_buf     = 313.15;  % isothermal buffer tank temperature [K]
p_buf_min = 30.0;    % minimum operating tank pressure [bar]
p_buf_max = 150.0;   % maximum operating tank pressure [bar]

% Candidate membranes: M1 (Nafion 117), M2 (Nafion 115), M3 (thin reinforced)
mem_names  = {'M1', 'M2', 'M3'};
delta_list = [178e-4, 127e-4, 50e-4];   % thickness [cm]
lam_list   = [22, 20, 18];              % hydration number [-]
Tmax_list  = [85, 80, 75] + 273.15;     % maximum safe temperature [K]

%% 2. Part a) Polarization curve, peak LHV efficiency, and voltage breakdown (M1)
i_grid = linspace(0.05, 2.5, 300);
T_list = [323.15, 338.15, 353.15];

delta_M1 = delta_list(1);
lam_M1   = lam_list(1);

fig1 = figure('Name', 'Fig 1 - Polarization Curves (M1)');
fig2 = figure('Name', 'Fig 2 - LHV Efficiency and Maxima (M1)');

for k = 1:length(T_list)
    T_now = T_list(k);
    [U_cell, ~, ~, ~, ~, eta_lhv] = pem_cell_model(i_grid, T_now, delta_M1, lam_M1);

    % fminbnd only minimizes, so negate eta_LHV to locate the peak
    neg_eta = @(i_try) -get_eta_lhv(i_try, T_now, delta_M1, lam_M1);
    i_opt = fminbnd(neg_eta, 0.05, 2.5);
    [~, ~, ~, ~, eta_F_opt, eta_lhv_opt] = pem_cell_model(i_opt, T_now, delta_M1, lam_M1);

    fprintf('Part a | T = %.2f K | i_opt = %.4f A/cm^2 | eta_F = %.4f | eta_LHV,max = %.2f%%\n', ...
        T_now, i_opt, eta_F_opt, 100 * eta_lhv_opt);

    figure(fig1);
    hold on;
    plot(i_grid, U_cell, 'LineWidth', 1.5);

    figure(fig2);
    hold on;
    plot(i_grid, 100 * eta_lhv, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('%.2f K', T_now));
    plot(i_opt, 100 * eta_lhv_opt, 'ko', 'MarkerFaceColor', 'r', ...
        'HandleVisibility', 'off');
end

figure(fig1);
grid on;
xlabel('Current density i [A/cm^2]');
ylabel('Cell voltage U_{cell} [V]');
legend('323.15 K', '338.15 K', '353.15 K', 'Location', 'northwest');

figure(fig2);
grid on;
xlabel('Current density i [A/cm^2]');
ylabel('LHV efficiency \eta_{LHV} [%]');
legend('Location', 'northeast');

% Figure 3: Stacked voltage loss breakdown at 353.15 K (Membrane M1)
[~, eta_an_353, eta_cat_353, eta_ohm_353] = ...
    pem_cell_model(i_grid, 353.15, delta_M1, lam_M1);
U_rev_353 = (1.229 - 8.5e-4 * (353.15 - 298.15)) + ...
    (R_gas * 353.15 / (2 * F_const)) * log(30.0 * sqrt(1.0));

figure('Name', 'Fig 3 - Voltage Loss Breakdown (353.15 K)');
area(i_grid, [repmat(U_rev_353, size(i_grid))', eta_an_353', eta_cat_353', eta_ohm_353']);
grid on;
xlabel('Current density i [A/cm^2]');
ylabel('Cell voltage contribution [V]');
legend('U_{rev}', '\eta_{act,an}', '\eta_{act,cat}', '\eta_{ohm}', 'Location', 'northwest');

%% 3. Part b) Closed-loop PI cooling step test (40% -> 95% of 12 MW, M1)
dt = 1.0;
t_step = 0:dt:1200;

T = 338.15;        % starting stack temperature [K]
T_set = 348.15;    % controller setpoint [K]
Kp = 4.0;          % proportional gain [kg/(s*K)]
Ki = 0.02;         % integral gain [kg/(s^2*K)]
err_sum = 0.0;

T_hist = zeros(size(t_step));
i_hist = zeros(size(t_step));

for k = 1:length(t_step)
    if t_step(k) < 50
        P_in = 0.40 * 12e6;
    else
        P_in = 0.95 * 12e6;
    end

    % Solve for current density matching stack power to P_in
    i_now = find_current_density(P_in, T, delta_M1, lam_M1, N_cell, A_cell);
    U_now = pem_cell_model(i_now, T, delta_M1, lam_M1);

    T_hist(k) = T;
    i_hist(k) = i_now;

    % PI controller with clamping anti-windup (valve range: 0 to 25 kg/s)
    err = T - T_set;
    m_cw_unsat = Kp * err + Ki * err_sum;
    m_cw = min(max(m_cw_unsat, 0), 25);
    if m_cw == m_cw_unsat
        err_sum = err_sum + err * dt;
    end

    % Unsteady stack heat balance updated with forward Euler
    Q_gen  = N_cell * (U_now - U_tn) * i_now * A_cell;
    Q_cool = m_cw * cp_w * (T - T_cw_in);
    Q_loss = UA_loss * (T - T_amb);
    dT_dt  = (Q_gen - Q_cool - Q_loss) / C_th;

    T = T + dT_dt * dt;
    T = min(max(T, 323.15), Tmax_list(1));
end

% Figure 4: Stack temperature step response
figure('Name', 'Fig 4 - Stack Temperature Step Response');
plot(t_step, T_hist, 'LineWidth', 1.5);
hold on;
yline(T_set, '--k', 'T_{set} = 348.15 K');
yline(Tmax_list(1), ':r', 'T_{max,M1} = 358.15 K');
grid on;
xlabel('Time t [s]');
ylabel('Stack temperature T [K]');

% Figure 5: T-i operating trajectory vs. T_max,M1
figure('Name', 'Fig 5 - T-i Operating Trajectory');
plot(T_hist, i_hist, 'LineWidth', 1.5);
hold on;
plot(T_hist(1), i_hist(1), 'go', 'MarkerFaceColor', 'g');
plot(T_hist(end), i_hist(end), 'rs', 'MarkerFaceColor', 'r');
xline(Tmax_list(1), ':r', 'T_{max,M1}');
grid on;
xlabel('Stack temperature T [K]');
ylabel('Current density i [A/cm^2]');
legend('Trajectory', 'Start', 'End', 'Location', 'best');

%% 4. Part c) 24-hour wind/PV profile and buffer sizing (M1, M2, M3)
n_stacks = 4;
n_demand = 48.40;   % steady fresh H2 make-up demand of downstream NH3 loop [mol/s]

dt_day = 60;                           % 1-minute step [s]
t_day  = 0:dt_day:(24 * 3600);
hours  = t_day / 3600;

P_wind = 5.6e6 + 2.2e6 * sin(2 * pi * (hours - 2) / 24) + 1.1e6 * cos(2 * pi * hours / 7.5);
P_pv   = 3.8e6 * max(0, sin(pi * (hours - 6) / 12)).^1.4;
P_av   = min(max(P_wind + P_pv, 0.8e6), 14.0e6);

% Integral of dp / (p * Z(p)) where Z(p) = 1 + 6e-4 * p
phi = @(p) log(p ./ (1 + 6.0e-4 * p));

for m = 1:length(mem_names)
    d_cm = delta_list(m);
    lam  = lam_list(m);
    T_op = min(348.15, Tmax_list(m) - 2);

    n_gen  = zeros(size(t_day));
    P_used = zeros(size(t_day));

    for k = 1:length(t_day)
        i_k = find_current_density(P_av(k), T_op, d_cm, lam, N_cell, A_cell);
        [U_k, ~, ~, ~, eta_F_k] = pem_cell_model(i_k, T_op, d_cm, lam);
        n_gen(k)  = n_stacks * eta_F_k * N_cell * i_k * A_cell / (2 * F_const);
        P_used(k) = n_stacks * N_cell * U_k * i_k * A_cell;
    end

    % Running molar balance sets the required tank volume between 30 and 150 bar
    net_mol_s = n_gen(1:end-1) - n_demand;
    cum_mol   = [0, cumsum(net_mol_s * dt_day)];
    mol_swing = max(cum_mol) - min(cum_mol);

    V_buf_min = (R_gas * T_buf * mol_swing) / (1e5 * (phi(p_buf_max) - phi(p_buf_min)));
    phi_start = phi(p_buf_min) - (R_gas * T_buf * min(cum_mol)) / (V_buf_min * 1e5);
    p_start   = exp(phi_start) / (1 - 6.0e-4 * exp(phi_start));

    % Specific energy consumption [kWh / kg H2], using M_H2 = 2.016e-3 kg/mol
    total_kWh = trapz(t_day, P_used) / 3.6e6;
    total_kg  = trapz(t_day, n_gen) * 2.016e-3;
    sec_val   = total_kWh / total_kg;

    fprintf('Part c | %s | mean n_gen = %.2f mol/s | V_buf* = %.1f m^3 | p0* = %.1f bar | SEC = %.2f kWh/kg\n', ...
        mem_names{m}, mean(n_gen), V_buf_min, p_start, sec_val);

    % Store 24-hour buffer pressure profile for Membrane M1 (Figure 6)
    if m == 1
        phi_M1 = phi(p_buf_min) + (R_gas * T_buf * (cum_mol - min(cum_mol))) / (V_buf_min * 1e5);
        p_buf_M1 = exp(phi_M1) ./ (1 - 6.0e-4 * exp(phi_M1));
    end
end

% Figure 6: 24-hour buffer pressure profile for Membrane M1
figure('Name', 'Fig 6 - 24h Buffer Pressure Profile (M1)');
plot(hours, p_buf_M1, 'LineWidth', 1.5);
hold on;
yline(p_buf_min, '--k', 'p_{min} = 30 bar');
yline(p_buf_max, ':r', 'p_{max} = 150 bar');
grid on;
xlabel('Time [h]');
ylabel('Buffer pressure p_{buf} [bar]');

%% Local functions (MATLAB requires all local functions at the end of the file)
function eta_lhv = get_eta_lhv(i, T, d_cm, lam)
    [~, ~, ~, ~, ~, eta_lhv] = pem_cell_model(i, T, d_cm, lam);
end

function i_sol = find_current_density(P_target, T, d_cm, lam, N_cell, A_cell)
    % Find i in [0.1, 2.2] A/cm^2 where stack power equals P_target
    power_diff = @(i) N_cell * pem_cell_model(i, T, d_cm, lam) * i * A_cell - P_target;
    if power_diff(0.1) >= 0
        i_sol = 0.1;
    elseif power_diff(2.2) <= 0
        i_sol = 2.2;
    else
        i_sol = fzero(power_diff, [0.1, 2.2]);
    end
end

function [U_cell, eta_an, eta_cat, eta_ohm, eta_F, eta_LHV] = ...
    pem_cell_model(i, T, delta_cm, lambda_mem)
    % Single-cell PEM voltage, crossover Faraday efficiency, and LHV efficiency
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
    p_H2        = 30.0;
    p_O2        = 1.0;

    % Reversible Nernst voltage
    U0    = 1.229 - 8.5e-4 * (T - 298.15);
    U_rev = U0 + (R_gas * T / (2 * F_const)) .* log(p_H2 * sqrt(p_O2));

    % Anode and cathode activation losses
    i0_an   = i0_an_ref  * exp(-(E_act_an  / R_gas) * (1 ./ T - 1 / T_ref));
    i0_cat  = i0_cat_ref * exp(-(E_act_cat / R_gas) * (1 ./ T - 1 / T_ref));
    eta_an  = (R_gas * T ./ (alpha_an  * F_const)) .* asinh(i ./ (2 * i0_an));
    eta_cat = (R_gas * T ./ (alpha_cat * F_const)) .* asinh(i ./ (2 * i0_cat));

    % Proton conductivity (Springer correlation) and ohmic voltage drop
    sigma   = (0.005139 * lambda_mem - 0.00326) .* exp(1268 * (1 / 303.15 - 1 ./ T));
    eta_ohm = i .* delta_cm ./ sigma;
    U_cell  = U_rev + eta_an + eta_cat + eta_ohm;

    % Hydrogen crossover loss and resulting LHV efficiency
    i_cross = i_cross_ref * exp(-(E_cross / R_gas) * (1 ./ T - 1 / T_ref));
    eta_F   = 1 - i_cross ./ i;
    eta_LHV = eta_F .* U_LHV ./ U_cell;
end
