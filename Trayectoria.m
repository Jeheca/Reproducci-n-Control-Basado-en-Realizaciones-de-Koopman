%% =========================================================================
%  SEGUIMIENTO DE TRAYECTORIA EN FORMA DE "M" - K-MPC LINEAL (PÉNDULO)
% =========================================================================
clear; clc; close all;
import casadi.*;

% --- 1. PARÁMETROS FÍSICOS Y DINÁMICA REAL ---
g = 9.81;  
L = 1.0;    
m = 1.0;    
b = 0.1;   
T = 0.05;   % Paso de muestreo Ts [s]

% Dinámica continua no lineal del péndulo real: x = [theta; theta_dot]
f_real = @(x, u) [x(2); ...
                  (u - b*x(2) - m*g*L*sin(x(1))) / (m*L^2)];

% Observables de estado z(x) (n_z = 4)
psi_z = @(x) [x(1,:); ...
              x(2,:); ...
              sin(x(1,:)); ...
              cos(x(1,:))];

% --- 2. IDENTIFICACIÓN EDMD LINEAL DESDE DATOS ---
rng(42);
num_traj = 120;
pasos_traj = 25;
X_p = []; X_q = []; U_d = [];

for tr = 1:num_traj
    xk = [rand*2*pi - pi; (rand - 0.5)*8];
    for k = 1:pasos_traj
        uk = rand*14 - 7;
        % Integración RK4 de la planta real
        k1 = f_real(xk, uk);
        k2 = f_real(xk + 0.5*T*k1, uk);
        k3 = f_real(xk + 0.5*T*k2, uk);
        k4 = f_real(xk + T*k3, uk);
        xk_next = xk + (T/6)*(k1 + 2*k2 + 2*k3 + k4);
        
        X_p = [X_p, xk];
        X_q = [X_q, xk_next];
        U_d = [U_d, uk];
        xk = xk_next;
    end
end

Z_p = psi_z(X_p); % (4 x K)
Z_q = psi_z(X_q); % (4 x K)

% Regresión lineal por mínimos cuadrados: Z_q ≈ A * Z_p + B * U_d
Phi_lin = [Z_p; U_d];
AB = Z_q * pinv(Phi_lin);

n_z = size(Z_p, 1);
n_u = size(U_d, 1);
A_lin = AB(:, 1:n_z);
B_lin = AB(:, n_z+1:n_z+n_u);

% Modelo lineal discreto de Koopman en el espacio levantado
z_sym = SX.sym('z', n_z);
u_sym = SX.sym('u', n_u);
z_next_lin = A_lin * z_sym + B_lin * u_sym;
f_koopman_lin = Function('f_koopman_lin', {z_sym, u_sym}, {z_next_lin});

% --- 3. GENERACIÓN DE LA TRAYECTORIA DE REFERENCIA "M" ---
t_sim = 20; % Tiempo total de simulación [s]
t_vec = 0:T:t_sim;
n_puntos = length(t_vec);

% Perfil de referencia en coordenadas cartesianas X (amplitud controlada < L)
frec = 0.2; 
x_m = 0.6 * sin(2*pi*frec*t_vec) - 0.25 * sin(6*pi*frec*t_vec); 

% Transformación a ángulo theta_ref(t) y levantamiento al espacio z_ref(t)
theta_ref_traj = asin(x_m / L);
theta_dot_ref_traj = [diff(theta_ref_traj)/T, 0];
X_ref_total = [theta_ref_traj; theta_dot_ref_traj];
Z_ref_total = psi_z(X_ref_total); % (4 x n_puntos)

% --- 4. FORMULACIÓN DEL K-MPC EN CASADI CON HORIZONTE DINÁMICO ---
N = 20; % Horizonte de predicción
U_opt = SX.sym('U', n_u, N);
Z_opt = SX.sym('Z', n_z, N+1);

% Vector de parámetros: [z_actual; z_ref(1); z_ref(2); ... ; z_ref(N)]
P_par = SX.sym('P', n_z + n_z * N); 

Q_z = diag([2500, 30, 400, 400]); 
R_u = 0.005;

obj = 0;
g_cons = Z_opt(:,1) - P_par(1:n_z); 

for k = 1:N
    zk = Z_opt(:,k);
    uk = U_opt(:,k);
    
    % Extraer referencia específica para el paso k del horizonte
    idx_ref = n_z + (k-1)*n_z + 1 : n_z + k*n_z;
    zref_k = P_par(idx_ref);
    
    obj = obj + (zk - zref_k)' * Q_z * (zk - zref_k) + uk' * R_u * uk;
    
    zk_next = Z_opt(:,k+1);
    zk_pred = f_koopman_lin(zk, uk);
    g_cons = [g_cons; zk_next - zk_pred];
end

OPT_vars = [reshape(Z_opt, n_z*(N+1), 1); reshape(U_opt, n_u*N, 1)];
nlp_prob = struct('f', obj, 'x', OPT_vars, 'g', g_cons, 'p', P_par);

opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.ipopt.acceptable_tol = 1e-8;
solver = nlpsol('solver', 'ipopt', nlp_prob, opts);

% Restricciones y límites
args = struct;
args.lbg = zeros(n_z*(N+1), 1);
args.ubg = zeros(n_z*(N+1), 1);

n_dec = n_z*(N+1) + n_u*N;
args.lbx = -inf(n_dec, 1);
args.ubx =  inf(n_dec, 1);

idx_u = n_z*(N+1) + 1;
args.lbx(idx_u:end) = -25; % Límites de torque [N*m]
args.ubx(idx_u:end) =  25;
args.x0  = zeros(n_dec, 1);

% --- 5. SIMULACIÓN EN LAZO CERRADO Y ANIMACIÓN ---
x0 = [theta_ref_traj(1); 0]; 
t0 = 0;

hist_t = [];
hist_x = [];
hist_u = [];
trayec_x = [];
trayec_y = [];

fig_anim = figure('Name', 'K-MPC Lineal - Seguimiento Trayectoria M', 'Position', [100 120 950 450]);

subplot(1,2,1);
hold on; grid on; axis([-1.3 1.3 -1.3 1.3]); axis square;
plot(x_m, -L*cos(asin(x_m/L)), 'g--', 'LineWidth', 1.8); % Trayectoria nominal "M"
cuerda = plot([0 0], [0 -L], 'k-', 'LineWidth', 2.5);
masa = plot(0, -L, 'ro', 'MarkerSize', 14, 'MarkerFaceColor', 'r');
trazo_real = plot(0, -L, 'b-', 'LineWidth', 1.5);
title('Animación K-MPC: Trazo de la "M"');
xlabel('Posición X [m]'); ylabel('Posición Y [m]');
legend('Referencia M', 'Péndulo', '', 'Trazo Real', 'Location', 'SouthWest');

subplot(1,2,2);
h_ang = plot(0, 0, 'b-', 'LineWidth', 1.6); hold on;
h_ref = plot(t_vec, theta_ref_traj*180/pi, 'g--', 'LineWidth', 1.5);
grid on; xlim([0 t_sim]); ylim([-70 70]);
title('Ángulo \theta(t) vs Referencia');
xlabel('Tiempo [s]'); ylabel('\theta [grados]');
legend('\theta Real', '\theta Referencia');

for step = 1:(n_puntos - N)
    z0_val = psi_z(x0);
    
    % Construir el vector de observables de referencia futuros en el horizonte
    z_ref_horizonte = [];
    for k = 1:N
        z_ref_horizonte = [z_ref_horizonte; Z_ref_total(:, step + k)];
    end
    
    args.p = [z0_val; z_ref_horizonte];
    
    sol = solver('x0', args.x0, 'p', args.p, ...
                 'lbg', args.lbg, 'ubg', args.ubg, ...
                 'lbx', args.lbx, 'ubx', args.ubx);
    
    sol_vec = full(sol.x);
    u_res = reshape(sol_vec(idx_u:end), n_u, N);
    u_apli = u_res(1,1);
    
    % Avanzar simulación de la planta continua mediante RK4
    [t0, x0] = shift_rk4(T, t0, x0, u_apli, f_real);
    
    posX = L * sin(x0(1));
    posY = -L * cos(x0(1));
    
    hist_t = [hist_t, t0];
    hist_x = [hist_x, x0];
    hist_u = [hist_u, u_apli];
    trayec_x = [trayec_x, posX];
    trayec_y = [trayec_y, posY];
    
    % Actualización de la visualización en vivo
    set(cuerda, 'XData', [0 posX], 'YData', [0 posY]);
    set(masa,   'XData', posX, 'YData', posY);
    set(trazo_real, 'XData', trayec_x, 'YData', trayec_y);
    set(h_ang,  'XData', hist_t, 'YData', hist_x(1,:)*180/pi);
    drawnow limitrate;
    
    args.x0 = sol_vec;
end

% --- 6. GRÁFICAS FINALES DE EVALUACIÓN ---
figure('Name', 'Evaluación K-MPC Lineal - Trayectoria M', 'Position', [150 150 800 480]);
subplot(2,1,1);
plot(hist_t, hist_x(1,:)*180/pi, 'b-', 'LineWidth', 1.6); hold on;
plot(hist_t, theta_ref_traj(1:length(hist_t))*180/pi, 'r--', 'LineWidth', 1.4);
grid on; ylabel('\theta [deg]');
title('K-MPC Lineal: Seguimiento de la Trayectoria "M"');
legend('\theta Real', '\theta Referencia');

subplot(2,1,2);
plot(hist_t, hist_u, 'm-', 'LineWidth', 1.4);
grid on; ylabel('Torque [N·m]'); xlabel('Tiempo [s]');
title('Torque Aplicado');

% --- FUNCIÓN AUXILIAR RK4 ---
function [t_next, x_next] = shift_rk4(dt, t_curr, x_curr, u_val, f_dyn)
    k1 = f_dyn(x_curr, u_val);
    k2 = f_dyn(x_curr + 0.5*dt*k1, u_val);
    k3 = f_dyn(x_curr + 0.5*dt*k2, u_val);
    k4 = f_dyn(x_curr + dt*k3, u_val);
    x_next = x_curr + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
    t_next = t_curr + dt;
end