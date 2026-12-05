clear; clc; close all;
import casadi.*;

g = 9.81;  
L = 1.0;    
m = 1.0;    
b = 0.1;   
T = 0.05;   % Paso de muestreo Ts [s]

% Función real: x = [theta; theta_dot]
f_real = @(x, u) [x(2); ...
                  (u - b*x(2) - m*g*L*sin(x(1))) / (m*L^2)];

% Nota: Las primeras 2 componentes son [theta; theta_dot], así x = C * z
psi_z = @(x) [x(1,:); ...
              x(2,:); ...
              sin(x(1,:)); ...
              cos(x(1,:))];

C_mat = [1, 0, 0, 0; ...
         0, 1, 0, 0]; 

% EDMD LINEAL DESDE DATOS 
rng(42);
num_traj = 120;
pasos_traj = 25;
X_p = []; X_q = []; U_d = [];

for tr = 1:num_traj
    xk = [rand*2*pi - pi; (rand - 0.5)*8];
    for k = 1:pasos_traj
        uk = rand*14 - 7;
        % Integración RK4 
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
% Vector extendido lineal: [Z_p; U_d]
Phi_lin = [Z_p; U_d];
AB = Z_q * pinv(Phi_lin);

n_z = size(Z_p, 1);
n_u = size(U_d, 1);
A_lin = AB(:, 1:n_z);
B_lin = AB(:, n_z+1:n_z+n_u);

% Modelo lineal de Koopman en el espacio elevado
z_sym = SX.sym('z', n_z);
u_sym = SX.sym('u', n_u);
z_next_lin = A_lin * z_sym + B_lin * u_sym;
f_koopman_lin = Function('f_koopman_lin', {z_sym, u_sym}, {z_next_lin});

% FORMULACIÓN DEL MPC EN CASADI (SOBRE ESTADO ELEVADO z)
N = 20; % Horizonte de predicción
U_opt = SX.sym('U', n_u, N);
Z_opt = SX.sym('Z', n_z, N+1);
P_par = SX.sym('P', n_z + n_z); % [z_actual; z_ref]

% Pesos en el espacio de observables 
Q_z = diag([150, 15, 80, 80]);
R_u = 0.01;

obj = 0;
g_cons = Z_opt(:,1) - P_par(1:n_z); 

for k = 1:N
    zk = Z_opt(:,k);
    uk = U_opt(:,k);
    zref = P_par(n_z+1:end);
    
    obj = obj + (zk - zref)' * Q_z * (zk - zref) + uk' * R_u * uk;
    
    zk_next = Z_opt(:,k+1);
    zk_euler = f_koopman_lin(zk, uk);
    g_cons = [g_cons; zk_next - zk_euler];
end

OPT_vars = [reshape(Z_opt, n_z*(N+1), 1); reshape(U_opt, n_u*N, 1)];
nlp_prob = struct('f', obj, 'x', OPT_vars, 'g', g_cons, 'p', P_par);

opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.ipopt.acceptable_tol = 1e-8;
solver = nlpsol('solver', 'ipopt', nlp_prob, opts);

% Límites de variables y restricciones
args = struct;
args.lbg = zeros(n_z*(N+1), 1);
args.ubg = zeros(n_z*(N+1), 1);

args.lbx = [-inf(n_z*(N+1), 1); -8*ones(n_u*N, 1)];
args.ubx = [ inf(n_z*(N+1), 1);  8*ones(n_u*N, 1)];
args.x0  = zeros(n_z*(N+1) + n_u*N, 1);

% SIMULACIÓN EN LAZO CERRADO
x0 = [0; 0];       % Inicia colgando abajo
xs = [pi; 0];      % Objetivo: verticalmente arriba
z_ref_val = psi_z(xs);

t0 = 0;
mpciter = 0;
max_iter = 160;

hist_t = t0;
hist_x = x0;
hist_u = [];

fig_anim = figure('Name', 'K-MPC Lineal - Péndulo Simple', 'Position', [100 150 950 420]);
subplot(1,2,1);
hold on; grid on; axis([-1.5 1.5 -1.5 1.5]); axis square;
plot(0, L, 'g+', 'MarkerSize', 12, 'LineWidth', 2); % Marca posición arriba
cuerda = plot([0 0], [0 -L], 'k-', 'LineWidth', 2.5);
masa = plot(0, -L, 'ro', 'MarkerSize', 18, 'MarkerFaceColor', 'r');
title('Animación K-MPC (Lineal)');
xlabel('x [m]'); ylabel('y [m]');

subplot(1,2,2);
h_ang = plot(hist_t, hist_x(1,:)*180/pi, 'b-', 'LineWidth', 1.8); hold on;
yline(180, 'g--', 'LineWidth', 1.5);
grid on; ylim([-60 240]); xlim([0 max_iter*T]);
title('Trayectoria Angular \theta(t) [K-MPC]');
xlabel('Tiempo [s]'); ylabel('\theta [grados]');

while mpciter < max_iter
    z0_val = psi_z(x0);
    args.p = [z0_val; z_ref_val];
    
    sol = solver('x0', args.x0, 'p', args.p, ...
                 'lbg', args.lbg, 'ubg', args.ubg, ...
                 'lbx', args.lbx, 'ubx', args.ubx);
    
    sol_vec = full(sol.x);
    u_res = reshape(sol_vec(n_z*(N+1)+1:end), n_u, N);
    u_apli = u_res(:,1);
    
    % Avanza la dinámica real con RK4 y actualiza tiempo
    [t0, x0] = shift_rk4(T, t0, x0, u_apli, f_real);
    
    hist_t = [hist_t, t0];
    hist_x = [hist_x, x0];
    hist_u = [hist_u, u_apli];
    
    % Actualiza animación y gráfica en vivo
    posX = L * sin(x0(1));
    posY = -L * cos(x0(1));
    set(cuerda, 'XData', [0 posX], 'YData', [0 posY]);
    set(masa,   'XData', posX, 'YData', posY);
    set(h_ang,  'XData', hist_t, 'YData', hist_x(1,:)*180/pi);
    drawnow limitrate;
    
    mpciter = mpciter + 1;
    args.x0 = sol_vec;
end

% --- 5. GRÁFICAS FINALES DE COMPARACIÓN ---
figure('Name', 'Resultados K-MPC (Lineal)', 'Position', [150 100 800 500]);
subplot(2,1,1);
plot(hist_t, hist_x(1,:)*180/pi, 'b-', 'LineWidth', 1.8); hold on;
yline(180, 'r--', 'LineWidth', 1.5, 'Label', 'Referencia (180°)');
grid on; ylabel('\theta [deg]');
title('K-MPC Lineal: Ángulo \theta(t) vs Tiempo');

subplot(2,1,2);
plot(hist_t(1:end-1), hist_u, 'm-', 'LineWidth', 1.5);
grid on; ylabel('Torque u [N·m]'); xlabel('Tiempo [s]');
title('K-MPC Lineal: Señal de Control Aplicada');

% --- FUNCIÓN AUXILIAR RK4 ---
function [t_next, x_next] = shift_rk4(dt, t_curr, x_curr, u_val, f_dyn)
    k1 = f_dyn(x_curr, u_val);
    k2 = f_dyn(x_curr + 0.5*dt*k1, u_val);
    k3 = f_dyn(x_curr + 0.5*dt*k2, u_val);
    k4 = f_dyn(x_curr + dt*k3, u_val);
    x_next = x_curr + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
    t_next = t_curr + dt;
end