
clear all; close all; clc;
import casadi.*;


forma  = 'M';  % 'rectangulo' | 'M'
modelo = 'bilineal';      % 'lineal' | 'bilineal'
codo   = 1;             % +1 o -1: rama de la cinemática inversa
archivo_datos = sprintf('datos_trayectoria_%s.mat', forma);

T = 0.05; N = 20; u_max = 35;
lambda_reg = 1e-4;
alpha_d = 0.15;         % filtro de la perturbación

m1 = 1; m2 = 1; l1 = 1; l2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
f_real = @(x, u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);
punta  = @(x) [l1*sin(x(1)) + l2*sin(x(1)+x(2)); -l1*cos(x(1)) - l2*cos(x(1)+x(2))];

psi_z = @(x) [x(1,:); ...
              x(2,:); ...
              x(3,:); ...
              x(4,:); ...
              sin(x(1,:)); ...
              cos(x(1,:)); ...
              sin(x(2,:)); ...
              cos(x(2,:))];

Q_z  = diag([5000, 5000, 40, 40, 300, 300, 300, 300]);
R    = diag([0.05, 0.05]);
R_du = diag([0.2, 0.2]);


tray = trayectoria_referencia(forma, T, codo, l1, l2);
X_ref = [tray.q; tray.dq];               % 4 x n
Z_ref = psi_z(X_ref);                    % 8 x n
n_ref = size(Z_ref, 2);

% DATOS E IDENTIFICACIÓN 
if ~isfile(archivo_datos)
    error('No se encontró %s. Corre primero generar_datos_trayectoria.m', archivo_datos);
end
S = load(archivo_datos, 'D'); D = S.D;
Zp = psi_z(D.Xp); Zq = psi_z(D.Xq); Ud = D.U;
n_z = size(Zp, 1); n_u = size(Ud, 1);

Phi = [Zp; Ud];
if strcmp(modelo, 'bilineal')
    Zu = zeros(n_z*n_u, size(Zp, 2));
    for i = 1:n_u
        Zu((i-1)*n_z+1:i*n_z, :) = Ud(i,:) .* Zp;
    end
    Phi = [Phi; Zu];
end
AB = (Zq * Phi') / (Phi * Phi' + lambda_reg * eye(size(Phi, 1)));
A = AB(:, 1:n_z); B = AB(:, n_z+1:n_z+n_u);
H = {};
if strcmp(modelo, 'bilineal')
    for i = 1:n_u
        H{i} = AB(:, n_z + n_u + (i-1)*n_z + (1:n_z));
    end
end
fprintf('Modelo %s identificado con %d muestras\n', modelo, size(D.Xp, 2));

z_s = SX.sym('z', n_z); u_s = SX.sym('u', n_u);
zn = A*z_s + B*u_s;
for i = 1:numel(H)
    zn = zn + u_s(i) * (H{i} * z_s);
end
f_model = Function('f_model', {z_s, u_s}, {zn});

% MPC CON REFERENCIA QUE CAMBIA EN EL HORIZONTE 
Z = SX.sym('Z', n_z, N+1);
U = SX.sym('U', n_u, N);
P = SX.sym('P', n_z + n_z*N + n_u + n_z);   % [z0; zref_1..zref_N; u_prev; d]
z0_p   = P(1:n_z);
Zr_p   = reshape(P(n_z+1 : n_z+n_z*N), n_z, N);
up_p   = P(n_z+n_z*N+1 : n_z+n_z*N+n_u);
d_p    = P(n_z+n_z*N+n_u+1 : end);

obj = 0;
g_c = Z(:,1) - z0_p;
for k = 1:N
    uk = U(:,k);
    g_c = [g_c; Z(:,k+1) - (f_model(Z(:,k), uk) + d_p)];
    ek = Z(:,k+1) - Zr_p(:,k);              % error del estado predicho k+1
    obj = obj + ek' * Q_z * ek + uk' * R * uk;
    if k == 1, du = uk - up_p; else, du = uk - U(:,k-1); end
    obj = obj + du' * R_du * du;
end

w = [reshape(Z, n_z*(N+1), 1); reshape(U, n_u*N, 1)];
opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.ipopt.acceptable_tol = 1e-8;
opts.print_time = 0;
solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', g_c, 'p', P), opts);

n_w = numel(w); idx_u = n_z*(N+1) + 1;
lbg = zeros(n_z*(N+1), 1); ubg = lbg;
lbx = -inf(n_w, 1); ubx = inf(n_w, 1);
lbx(idx_u:end) = -u_max; ubx(idx_u:end) = u_max;

% SIMULACIÓN 
x = [0; 0; 0; 0];
u_prev = zeros(n_u, 1); d = zeros(n_z, 1); z_prev = [];
w0 = [repmat(psi_z(x), N+1, 1); zeros(n_u*N, 1)];
n_pasos = round(tray.TF / T);

hist_t = zeros(1, n_pasos); hist_x = zeros(4, n_pasos); hist_u = zeros(2, n_pasos);
hist_p = zeros(2, n_pasos); hist_pref = zeros(2, n_pasos); hist_ts = zeros(1, n_pasos);

figure('Name', ['Dibujo: ', forma, ' (', modelo, ')']);
hold on; grid on; axis equal;
limit = l1 + l2 + 0.2; axis([-limit limit -limit limit]);
plot(tray.p(1,:), tray.p(2,:), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
trazo  = plot(nan, nan, 'm-', 'LineWidth', 2);
brazo1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);
brazo2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);
codo_h = plot(0, 0, 'ko', 'MarkerFaceColor', 'r');
pref_h = plot(0, 0, 'g+', 'MarkerSize', 12, 'LineWidth', 2);
title(['K-MPC ', modelo, ' dibujando: ', forma]);

for it = 1:n_pasos
    z0 = psi_z(x);
    if ~isempty(z_prev)
        e_pred = z0 - full(f_model(z_prev, u_prev));
        d = (1 - alpha_d)*d + alpha_d*e_pred;
    end
    z_prev = z0;

    idx = min(it + (1:N), n_ref);         % referencia de los próximos N pasos
    Zr  = Z_ref(:, idx);

    tic;
    sol = solver('x0', w0, 'p', [z0; Zr(:); u_prev; d], ...
                 'lbg', lbg, 'ubg', ubg, 'lbx', lbx, 'ubx', ubx);
    hist_ts(it) = toc;

    w_sol = full(sol.x);
    Zs = reshape(w_sol(1:n_z*(N+1)), n_z, N+1);
    Us = reshape(w_sol(idx_u:end), n_u, N);

    u_prev = Us(:,1);
    x = rk4(f_real, T, x, u_prev);
    if any(~isfinite(x)) || any(abs(x(3:4)) > 50)
        fprintf('Simulación detenida en t = %.2f s: velocidades fuera de rango\n', it*T);
        n_pasos = it - 1; break;
    end

    hist_t(it) = it*T; hist_x(:,it) = x; hist_u(:,it) = u_prev;
    hist_p(:,it) = punta(x); hist_pref(:,it) = tray.pos(it*T);

    X1 = l1*sin(x(1)); Y1 = -l1*cos(x(1));
    set(brazo1, 'XData', [0 X1], 'YData', [0 Y1]);
    set(brazo2, 'XData', [X1 hist_p(1,it)], 'YData', [Y1 hist_p(2,it)]);
    set(codo_h, 'XData', X1, 'YData', Y1);
    set(pref_h, 'XData', hist_pref(1,it), 'YData', hist_pref(2,it));
    set(trazo,  'XData', hist_p(1,1:it), 'YData', hist_p(2,1:it));
    drawnow limitrate;

    w0 = [reshape([Zs(:,2:end), Zs(:,end)], n_z*(N+1), 1); ...
          reshape([Us(:,2:end), Us(:,end)], n_u*N, 1)];
end

% MÉTRICAS 
hist_t = hist_t(1:n_pasos); hist_x = hist_x(:,1:n_pasos); hist_u = hist_u(:,1:n_pasos);
hist_p = hist_p(:,1:n_pasos); hist_pref = hist_pref(:,1:n_pasos); hist_ts = hist_ts(1:n_pasos);
en_figura = hist_t >= tray.t_aprox;
err = vecnorm(hist_p - hist_pref);
fprintf('[%s | %s | codo %+d] Error de la punta sobre la figura: medio %.2f cm, máx %.2f cm\n', ...
        modelo, forma, codo, 100*mean(err(en_figura)), 100*max(err(en_figura)));
fprintf('Tiempo de cómputo por paso: media %.1f ms, máx %.1f ms\n', ...
        1e3*mean(hist_ts), 1e3*max(hist_ts));

% GRÁFICAS
figure('Name', 'Resultados del dibujo');
subplot(2,2,[1 3]);
plot(tray.p(1,:), tray.p(2,:), 'k--', 'LineWidth', 1.2); hold on;
plot(hist_p(1,:), hist_p(2,:), 'm-', 'LineWidth', 1.6);
axis equal; grid on; xlabel('x [m]'); ylabel('y [m]');
legend('Referencia', 'Punta'); title(['Trazo: ', forma, ' (', modelo, ')']);

subplot(2,2,2);
plot(hist_t, 100*err, 'k-', 'LineWidth', 1.2); hold on;
xline(tray.t_aprox, 'b--');
grid on; ylabel('Error punta [cm]'); title('Error de seguimiento');

subplot(2,2,4);
stairs(hist_t, hist_u(1,:), 'b-', 'LineWidth', 1.2); hold on;
stairs(hist_t, hist_u(2,:), 'r-', 'LineWidth', 1.2);
grid on; xlabel('Tiempo [s]'); ylabel('Torque [N·m]'); legend('\tau_1', '\tau_2');
title('Torques');

% =========================================================================
function xn = rk4(f, dt, x, u)
    k1 = f(x, u);
    k2 = f(x + 0.5*dt*k1, u);
    k3 = f(x + 0.5*dt*k2, u);
    k4 = f(x + dt*k3, u);
    xn = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end

function dx = dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g)
    q1 = x(1); q2 = x(2); dq1 = x(3); dq2 = x(4);
    s1 = sin(q1); s2 = sin(q2); c2 = cos(q2); s12 = sin(q1 + q2);
    h1 = m1*lc1^2 + m2*(l1^2 + lc2^2 + 2*l1*lc2*c2) + I1 + I2;
    h2 = m2*(lc2^2 + l1*lc2*c2) + I2;
    h3 = m2*lc2^2 + I2;
    M = [h1, h2; h2, h3];
    phi2 = m2*l1*lc2*s2;
    C_mat = [-2*phi2*dq2, -phi2*dq2; phi2*dq1, 0];
    g1 = (m1*lc1 + m2*l1)*g*s1 + m2*lc2*g*s12;
    g2 = m2*lc2*g*s12;
    accel = M \ (u - C_mat*[dq1; dq2] - [g1; g2]);
    dx = [dq1; dq2; accel(1); accel(2)];
end
