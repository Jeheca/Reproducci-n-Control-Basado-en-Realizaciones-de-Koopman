
import casadi.*;


modelo_base   = 'bilineal';   % 'bilineal' | 'lineal' (ambos probados)
archivo_datos = 'datos_koopman_2eslabones.mat';

T = 0.05; N = 40; u_max = 35;
lambda_reg = 1e-4;
alpha_d    = 0.05;          % filtro de la perturbación (0.05 y 0.1 funcionaron)
t_hold     = 2.0;           % [s] tiempo que debe sostenerse arriba
tol_meta   = 1e-2;          % [rad]
max_iter_sim = 400;

m1 = 1; m2 = 1; l1 = 1; l2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
f_real = @(x, u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);

% Funciona igual con números (4 x K) y con variables simbólicas de CasADi
psi_z = @(x) [x(1,:); ...
              x(2,:); ...
              x(3,:); ...
              x(4,:); ...
              sin(x(1,:)); ...
              cos(x(1,:)); ...
              sin(x(2,:)); ...
              cos(x(2,:))];

Q_z  = diag([1500, 1500, 40, 40, 300, 300, 300, 300]);
Q_f  = 8 * Q_z;
R    = diag([0.05, 0.05]);
R_du = diag([0.2, 0.2]);

xs = [pi; 0; 0; 0];
z_ref = psi_z(xs);

% CARGAR DATOS E IDENTIFICAR 
if ~isfile(archivo_datos)
    error('No se encontró %s. Corre primero generar_datos_expertos.m', archivo_datos);
end
S = load(archivo_datos, 'D');  D = S.D;
fprintf('Datos cargados: %d muestras\n', size(D.Xp, 2));

Zp = psi_z(D.Xp); Zq = psi_z(D.Xq); Ud = D.U;
n_z = size(Zp, 1); n_u = size(Ud, 1); n_x = 4;

Phi = [Zp; Ud];
if strcmp(modelo_base, 'bilineal')
    Zu = zeros(n_z*n_u, size(Zp, 2));
    for i = 1:n_u
        Zu((i-1)*n_z+1:i*n_z, :) = Ud(i,:) .* Zp;
    end
    Phi = [Phi; Zu];
end
AB = (Zq * Phi') / (Phi * Phi' + lambda_reg * eye(size(Phi, 1)));
A = AB(:, 1:n_z);
B = AB(:, n_z+1:n_z+n_u);
H = {};
if strcmp(modelo_base, 'bilineal')
    for i = 1:n_u
        H{i} = AB(:, n_z + n_u + (i-1)*n_z + (1:n_z));
    end
end
C = [eye(n_x), zeros(n_x, n_z - n_x)];

% PREDICTOR NO LINEAL x -> psi(x) -> Koopman -> x ---
x_sym = SX.sym('x', n_x);
u_sym = SX.sym('u', n_u);
z_sym = psi_z(x_sym);
z_next = A*z_sym + B*u_sym;
for i = 1:numel(H)
    z_next = z_next + u_sym(i) * (H{i} * z_sym);
end
f_koop = Function('f_koop', {x_sym, u_sym}, {C * z_next});

% K-NMPC 
X = SX.sym('X', n_x, N+1);
U = SX.sym('U', n_u, N);
P = SX.sym('P', n_x + n_u + n_x);   % [x0; u_prev; d]
x0_p = P(1:n_x); up_p = P(n_x+1:n_x+n_u); d_p = P(n_x+n_u+1:end);

obj = 0;
g_c = X(:,1) - x0_p;
for k = 1:N
    xk = X(:,k); uk = U(:,k);
    ek = psi_z(xk) - z_ref;                 % el costo se mide en observables
    obj = obj + ek' * Q_z * ek + uk' * R * uk;
    if k == 1, du = uk - up_p; else, du = uk - U(:,k-1); end
    obj = obj + du' * R_du * du;
    g_c = [g_c; X(:,k+1) - (f_koop(xk, uk) + d_p)];
end
eN = psi_z(X(:,N+1)) - z_ref;
obj = obj + eN' * Q_f * eN;

w = [reshape(X, n_x*(N+1), 1); reshape(U, n_u*N, 1)];
opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.ipopt.acceptable_tol = 1e-8;
opts.print_time = 0;
solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', g_c, 'p', P), opts);

n_w = numel(w);
idx_u = n_x*(N+1) + 1;
lbg = zeros(n_x*(N+1), 1); ubg = lbg;
lbx = -inf(n_w, 1); ubx = inf(n_w, 1);
lbx(idx_u:end) = -u_max;
ubx(idx_u:end) =  u_max;

% SIMULACIÓN EN LAZO CERRADO 
x0 = [0; 0; 0; 0];
u_prev = zeros(n_u, 1); d = zeros(n_x, 1); x_prev = [];
w0 = [repmat(x0, N+1, 1); zeros(n_u*N, 1)];

t0 = 0; mpciter = 0; cont_meta = 0; n_hold = round(t_hold/T); t_llegada = NaN;
hist_t = t0; hist_x = x0; hist_u = []; hist_ts = [];

figure('Name', 'K-NMPC Koopman - Robot 2 Eslabones');
hold on; grid on;
limit = l1 + l2 + 0.2;
axis([-limit limit -limit limit]); axis square;
plot(0, l1 + l2, 'g+', 'MarkerSize', 12, 'LineWidth', 2);
brazo1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);
brazo2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);
codo  = plot(0, 0, 'ko', 'MarkerFaceColor', 'r');
punta = plot(0, 0, 'ro', 'MarkerFaceColor', 'k');
title(['K-NMPC (Koopman ', modelo_base, ' + re-lifting) hacia la Vertical']);

while mpciter < max_iter_sim && cont_meta < n_hold
    % Perturbación: error de predicción del paso anterior, filtrado
    if ~isempty(x_prev)
        e_pred = x0 - full(f_koop(x_prev, u_prev));
        d = (1 - alpha_d)*d + alpha_d*e_pred;
    end
    x_prev = x0;

    tic;
    sol = solver('x0', w0, 'p', [x0; u_prev; d], ...
                 'lbg', lbg, 'ubg', ubg, 'lbx', lbx, 'ubx', ubx);
    hist_ts(end+1) = toc;

    w_sol = full(sol.x);
    Xs = reshape(w_sol(1:n_x*(N+1)), n_x, N+1);
    Us = reshape(w_sol(idx_u:end), n_u, N);

    u_prev = Us(:,1);
    [~, x0] = shift_rk4_local(T, t0, x0, u_prev, f_real);
    t0 = t0 + T;
    if any(~isfinite(x0)) || any(abs(x0(3:4)) > 50)
        fprintf('Simulación detenida: velocidades fuera de rango\n');
        break;
    end

    hist_t = [hist_t, t0]; hist_x = [hist_x, x0]; hist_u = [hist_u, u_prev];

    if norm(x0(1:2) - xs(1:2)) < tol_meta
        cont_meta = cont_meta + 1;
        if cont_meta == 1, t_llegada = t0; end
    else
        cont_meta = 0;
    end

    posX1 = l1 * sin(x0(1));            posY1 = -l1 * cos(x0(1));
    posX2 = posX1 + l2*sin(x0(1)+x0(2)); posY2 = posY1 - l2*cos(x0(1)+x0(2));
    set(brazo1, 'XData', [0 posX1], 'YData', [0 posY1]);
    set(brazo2, 'XData', [posX1 posX2], 'YData', [posY1 posY2]);
    set(codo,  'XData', posX1, 'YData', posY1);
    set(punta, 'XData', posX2, 'YData', posY2);
    drawnow;

    mpciter = mpciter + 1;
    w0 = [reshape([Xs(:,2:end), Xs(:,end)], n_x*(N+1), 1); ...
          reshape([Us(:,2:end), Us(:,end)], n_u*N, 1)];
end

fprintf('[K-NMPC %s] t = %.2f s | Final: q1 = %.2f°, q2 = %.2f°\n', ...
        modelo_base, t0, x0(1)*180/pi, x0(2)*180/pi);
if cont_meta >= n_hold
    fprintf('Llegó a la vertical en t = %.2f s y se sostuvo %.1f s\n', t_llegada, t_hold);
else
    fprintf('No se sostuvo en la vertical dentro de la tolerancia\n');
end
fprintf('Tiempo de cómputo por paso: media %.1f ms, máx %.1f ms\n', ...
        1e3*mean(hist_ts), 1e3*max(hist_ts));

% 5. GRÁFICAS 
figure('Name', 'Trayectorias K-NMPC');
subplot(3,1,1);
plot(hist_t, hist_x(1,:)*180/pi, 'b-', 'LineWidth', 1.6); hold on;
plot(hist_t, hist_x(2,:)*180/pi, 'r-', 'LineWidth', 1.6);
yline(180, 'k--', 'LineWidth', 1.2);
grid on; ylabel('Ángulo [deg]'); legend('q1 (Hombro)', 'q2 (Codo)', 'Ref q1=180°');
title(['K-NMPC (', modelo_base, '): Trayectorias Articulares']);

subplot(3,1,2);
stairs(hist_t(1:end-1), hist_u(1,:), 'b-', 'LineWidth', 1.4); hold on;
stairs(hist_t(1:end-1), hist_u(2,:), 'r-', 'LineWidth', 1.4);
grid on; ylabel('Torque [N·m]'); legend('\tau_1', '\tau_2');
title('Torques Aplicados');

subplot(3,1,3);
plot(hist_t(1:end-1), 1e3*hist_ts, 'k-', 'LineWidth', 1.2);
grid on; ylabel('t_{solve} [ms]'); xlabel('Tiempo [s]');
title('Tiempo de cómputo por paso');

% =========================================================================
%  FUNCIONES LOCALES
% =========================================================================
function [t_next, x_next] = shift_rk4_local(dt, t_curr, x_curr, u_val, f_dyn)
    k1 = f_dyn(x_curr, u_val);
    k2 = f_dyn(x_curr + 0.5*dt*k1, u_val);
    k3 = f_dyn(x_curr + 0.5*dt*k2, u_val);
    k4 = f_dyn(x_curr + dt*k3, u_val);
    x_next = x_curr + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
    t_next = t_curr + dt;
end

function dx = dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g)
    q1 = x(1); q2 = x(2); dq1 = x(3); dq2 = x(4);
    s1 = sin(q1); s2 = sin(q2); c2 = cos(q2); s12 = sin(q1 + q2);

    h1 = m1*lc1^2 + m2*(l1^2 + lc2^2 + 2*l1*lc2*c2) + I1 + I2;
    h2 = m2*(lc2^2 + l1*lc2*c2) + I2;
    h3 = m2*lc2^2 + I2;
    M = [h1, h2; h2, h3];

    phi2 = m2*l1*lc2*s2;
    C_mat = [-2*phi2*dq2, -phi2*dq2;
              phi2*dq1,    0];

    g1 = (m1*lc1 + m2*l1)*g*s1 + m2*lc2*g*s12;
    g2 = m2*lc2*g*s12;
    G_vec = [g1; g2];

    accel = M \ (u - C_mat*[dq1; dq2] - G_vec);
    dx = [dq1; dq2; accel(1); accel(2)];
end