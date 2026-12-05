
clear all; close all; clc;
import casadi.*;


modelo            = 'bilineal';
archivo_datos     = 'datos_koopman_2eslabones.mat';
usar_datos_guardados = true;   % true: carga archivo_datos si existe
n_refinamientos   = 0;         % iteraciones de reidentificación en lazo cerrado
                               % (si se cargan datos, se puede poner 0 o 1)
corridas_por_ref  = 5;         % corridas del MPC por iteración
pasos_por_corrida = 200;       % 10 s por corrida
ruido_explor      = 5;         % [N·m] desviación del ruido de exploración

cfg = struct;
cfg.m1 = 1; cfg.m2 = 1; cfg.l1 = 1; cfg.l2 = 1;
cfg.T       = 0.05;
cfg.N       = 40;
cfg.u_max   = 35;
cfg.lambda  = 1e-4;
cfg.alpha_d = 0.05;     % filtro de la perturbación (con bilineal 0.1 llegó a diverger)
cfg.t_hold  = 2.0;      % [s] tiempo que debe sostenerse arriba
cfg.tol     = 1e-2;     % [rad]
cfg.xs      = [pi; 0; 0; 0];
cfg.Q       = diag([1500, 1500, 40, 40, 300, 300, 300, 300]);
cfg.Qf      = 8 * cfg.Q;
cfg.R       = diag([0.05, 0.05]);
cfg.R_du    = diag([0.2, 0.2]);

lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
cfg.f_real = @(x, u) dyn_2links(x, u, cfg.m1, cfg.m2, cfg.l1, cfg.l2, lc1, lc2, I1, I2, g);

cfg.psi_z = @(x) [x(1,:); ...
                  x(2,:); ...
                  x(3,:); ...
                  x(4,:); ...
                  sin(x(1,:)); ...
                  cos(x(1,:)); ...
                  sin(x(2,:)); ...
                  cos(x(2,:))];

% DATOS
rng(1);
if usar_datos_guardados && isfile(archivo_datos)
    S = load(archivo_datos, 'D');
    D = S.D;
    fprintf('Datos cargados de %s: %d muestras\n', archivo_datos, size(D.Xp, 2));
else
    D_glob = recolectar_aleatorio(cfg, 400, 40, 10, ...
        @() [rand*2*pi - pi; rand*2*pi - pi; (rand-0.5)*6; (rand-0.5)*6]);
    D_top  = recolectar_aleatorio(cfg, 300, 20, 6, ...
        @() cfg.xs + [(2*rand(2,1)-1)*0.6; (2*rand(2,1)-1)*1.0]);
    D = unir_datos(D_glob, D_top);
    fprintf('Datos iniciales generados: %d muestras\n', size(D.Xp, 2));
end
mdl = identificar(D, cfg, modelo);

% REFINAMIENTO EN LAZO CERRADO
op_explor = struct('n_pasos', pasos_por_corrida, 'ruido', ruido_explor, ...
                   'offset', false, 'animar', false, 'v_corte', 15, 'parar', false);
for r = 1:n_refinamientos
    ctrl = construir_mpc(mdl, cfg);
    for c = 1:corridas_por_ref
        [h, Dn] = correr_mpc(ctrl, cfg, [0; 0; 0; 0], op_explor);
        D = unir_datos(D, Dn);
    end
    mdl = identificar(D, cfg, modelo);
    fprintf('Refinamiento %d/%d: %d muestras | última corrida termina en q1 = %.1f°, q2 = %.1f°\n', ...
            r, n_refinamientos, size(D.Xp, 2), h.x(1,end)*180/pi, h.x(2,end)*180/pi);
end

% Se guardan los datos (estados, no observables) para reutilizarlos:
% sirven igual si después se cambian observables o se pasa a lineal.
save(archivo_datos, 'D');
fprintf('Datos guardados en %s (%d muestras)\n', archivo_datos, size(D.Xp, 2));

% CORRIDA FINAL 
ctrl = construir_mpc(mdl, cfg);
op_final = struct('n_pasos', 400, 'ruido', 0, 'offset', true, ...
                  'animar', true, 'v_corte', 50, 'parar', true);
hist = correr_mpc(ctrl, cfg, [0; 0; 0; 0], op_final);

xf = hist.x(:, end);
fprintf('\n[K-MPC %s] t = %.2f s | Final: q1 = %.2f°, q2 = %.2f°\n', ...
        modelo, hist.t(end), xf(1)*180/pi, xf(2)*180/pi);
if hist.sostenido
    fprintf('Llegó a la vertical en t = %.2f s y se sostuvo %.1f s\n', hist.t_llegada, cfg.t_hold);
elseif hist.divergio
    fprintf('La simulación se detuvo: velocidades fuera de rango\n');
else
    fprintf('No se sostuvo en la vertical dentro de la tolerancia\n');
end
fprintf('Tiempo de cómputo por paso: media %.1f ms, máx %.1f ms\n', ...
        1e3*mean(hist.ts), 1e3*max(hist.ts));

% GRÁFICAS 
figure('Name', ['Trayectorias K-MPC ', modelo]);
subplot(3,1,1);
plot(hist.t, hist.x(1,:)*180/pi, 'b-', 'LineWidth', 1.6); hold on;
plot(hist.t, hist.x(2,:)*180/pi, 'r-', 'LineWidth', 1.6);
yline(180, 'k--', 'LineWidth', 1.2);
grid on; ylabel('Ángulo [deg]'); legend('q1 (Hombro)', 'q2 (Codo)', 'Ref q1=180°');
title(['K-MPC ', modelo, ': Trayectorias Articulares']);

subplot(3,1,2);
stairs(hist.t(1:end-1), hist.u(1,:), 'b-', 'LineWidth', 1.4); hold on;
stairs(hist.t(1:end-1), hist.u(2,:), 'r-', 'LineWidth', 1.4);
grid on; ylabel('Torque [N·m]'); legend('\tau_1', '\tau_2');
title('Torques Aplicados');

subplot(3,1,3);
plot(hist.t(1:end-1), 1e3*hist.ts, 'k-', 'LineWidth', 1.2);
grid on; ylabel('t_{solve} [ms]'); xlabel('Tiempo [s]');
title('Tiempo de cómputo por paso');

% =========================================================================
%  FUNCIONES LOCALES
% =========================================================================
function D = recolectar_aleatorio(cfg, n_traj, pasos, v_max, x0_fun)
    Xp = zeros(4, n_traj*pasos); Xq = Xp; U = zeros(2, n_traj*pasos); cnt = 0;
    for tr = 1:n_traj
        xk = x0_fun();
        for k = 1:pasos
            uk = (2*rand(2,1) - 1) * cfg.u_max;
            [~, xn] = shift_rk4_local(cfg.T, 0, xk, uk, cfg.f_real);
            if any(abs(xn(3:4)) > v_max), break; end
            cnt = cnt + 1;
            Xp(:,cnt) = xk; Xq(:,cnt) = xn; U(:,cnt) = uk;
            xk = xn;
        end
    end
    D.Xp = Xp(:,1:cnt); D.Xq = Xq(:,1:cnt); D.U = U(:,1:cnt);
end

function D = unir_datos(D1, D2)
    D.Xp = [D1.Xp, D2.Xp]; D.Xq = [D1.Xq, D2.Xq]; D.U = [D1.U, D2.U];
end

function mdl = identificar(D, cfg, tipo)
    Zp = cfg.psi_z(D.Xp); Zq = cfg.psi_z(D.Xq); U = D.U;
    n_z = size(Zp, 1); n_u = size(U, 1);
    Phi = [Zp; U];
    if strcmp(tipo, 'bilineal')
        Zu = zeros(n_z*n_u, size(Zp, 2));
        for i = 1:n_u
            Zu((i-1)*n_z+1:i*n_z, :) = U(i,:) .* Zp;
        end
        Phi = [Phi; Zu];
    end
    AB = (Zq * Phi') / (Phi * Phi' + cfg.lambda * eye(size(Phi, 1)));
    mdl.tipo = tipo;
    mdl.A = AB(:, 1:n_z);
    mdl.B = AB(:, n_z+1:n_z+n_u);
    mdl.H = {};
    if strcmp(tipo, 'bilineal')
        for i = 1:n_u
            mdl.H{i} = AB(:, n_z + n_u + (i-1)*n_z + (1:n_z));
        end
    end
end

function ctrl = construir_mpc(mdl, cfg)
    import casadi.*
    n_z = size(mdl.A, 1); n_u = size(mdl.B, 2); N = cfg.N;

    z = SX.sym('z', n_z); u = SX.sym('u', n_u);
    zn = mdl.A*z + mdl.B*u;
    if strcmp(mdl.tipo, 'bilineal')
        for i = 1:n_u
            zn = zn + u(i) * (mdl.H{i} * z);
        end
    end
    f_model = Function('f_model', {z, u}, {zn});

    U = SX.sym('U', n_u, N);
    Z = SX.sym('Z', n_z, N+1);
    P = SX.sym('P', 2*n_z + n_u + n_z);   % [z0; z_ref; u_prev; d]
    z0 = P(1:n_z); zr = P(n_z+1:2*n_z);
    up = P(2*n_z+1:2*n_z+n_u); d = P(2*n_z+n_u+1:end);

    obj = 0;
    g = Z(:,1) - z0;
    for k = 1:N
        zk = Z(:,k); uk = U(:,k);
        obj = obj + (zk - zr)' * cfg.Q * (zk - zr) + uk' * cfg.R * uk;
        if k == 1, du = uk - up; else, du = uk - U(:,k-1); end
        obj = obj + du' * cfg.R_du * du;
        g = [g; Z(:,k+1) - (f_model(zk, uk) + d)];
    end
    obj = obj + (Z(:,N+1) - zr)' * cfg.Qf * (Z(:,N+1) - zr);

    w = [reshape(Z, n_z*(N+1), 1); reshape(U, n_u*N, 1)];
    opts = struct;
    opts.ipopt.max_iter = 2000;
    opts.ipopt.print_level = 0;
    opts.ipopt.acceptable_tol = 1e-8;
    opts.print_time = 0;
    ctrl.solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', g, 'p', P), opts);
    ctrl.f_model = f_model;

    n_w = numel(w);
    ctrl.idx_u = n_z*(N+1) + 1;
    ctrl.lbg = zeros(n_z*(N+1), 1); ctrl.ubg = ctrl.lbg;
    ctrl.lbx = -inf(n_w, 1); ctrl.ubx = inf(n_w, 1);
    ctrl.lbx(ctrl.idx_u:end) = -cfg.u_max;
    ctrl.ubx(ctrl.idx_u:end) =  cfg.u_max;
    ctrl.n_z = n_z; ctrl.n_u = n_u; ctrl.N = N;
end

function [hist, datos] = correr_mpc(ctrl, cfg, x0, op)
    n_z = ctrl.n_z; n_u = ctrl.n_u; N = ctrl.N;
    z_ref = cfg.psi_z(cfg.xs);
    x = x0; u_prev = zeros(n_u, 1); d = zeros(n_z, 1); z_prev = [];
    w0 = [repmat(cfg.psi_z(x), N+1, 1); zeros(n_u*N, 1)];

    hist.t = 0; hist.x = x; hist.u = []; hist.ts = [];
    hist.t_llegada = NaN; hist.sostenido = false; hist.divergio = false;
    datos.Xp = zeros(4, op.n_pasos); datos.Xq = datos.Xp; datos.U = zeros(n_u, op.n_pasos);
    cnt = 0; cont_meta = 0; n_hold = round(cfg.t_hold / cfg.T);

    if op.animar, anim = crear_animacion(cfg); end

    for it = 1:op.n_pasos
        z0 = cfg.psi_z(x);
        % Estimación filtrada de la perturbación (error de predicción a 1 paso)
        if op.offset && ~isempty(z_prev)
            e_pred = z0 - full(ctrl.f_model(z_prev, u_prev));
            d = (1 - cfg.alpha_d)*d + cfg.alpha_d*e_pred;
        end
        z_prev = z0;

        tic;
        sol = ctrl.solver('x0', w0, 'p', [z0; z_ref; u_prev; d], ...
                          'lbg', ctrl.lbg, 'ubg', ctrl.ubg, ...
                          'lbx', ctrl.lbx, 'ubx', ctrl.ubx);
        hist.ts(end+1) = toc;

        w = full(sol.x);
        Zs = reshape(w(1:n_z*(N+1)), n_z, N+1);
        Us = reshape(w(ctrl.idx_u:end), n_u, N);

        u = min(max(Us(:,1) + op.ruido*randn(n_u, 1), -cfg.u_max), cfg.u_max);
        [~, xn] = shift_rk4_local(cfg.T, 0, x, u, cfg.f_real);
        if any(~isfinite(xn)) || any(abs(xn(3:4)) > op.v_corte)
            hist.divergio = true;
            break;
        end

        cnt = cnt + 1;
        datos.Xp(:,cnt) = x; datos.Xq(:,cnt) = xn; datos.U(:,cnt) = u;
        x = xn; u_prev = u;

        hist.t(end+1) = hist.t(end) + cfg.T;
        hist.x(:,end+1) = x;
        hist.u(:,end+1) = u;

        if norm(x(1:2) - cfg.xs(1:2)) < cfg.tol
            cont_meta = cont_meta + 1;
            if cont_meta == 1, hist.t_llegada = hist.t(end); end
        else
            cont_meta = 0;
        end

        if op.animar, actualizar_animacion(anim, x, cfg); end

        if op.parar && cont_meta >= n_hold
            hist.sostenido = true;
            break;
        end

        w0 = [reshape([Zs(:,2:end), Zs(:,end)], n_z*(N+1), 1); ...
              reshape([Us(:,2:end), Us(:,end)], n_u*N, 1)];
    end
    datos.Xp = datos.Xp(:,1:cnt); datos.Xq = datos.Xq(:,1:cnt); datos.U = datos.U(:,1:cnt);
end

function anim = crear_animacion(cfg)
    figure('Name', 'K-MPC Koopman - Robot 2 Eslabones');
    hold on; grid on;
    limit = cfg.l1 + cfg.l2 + 0.2;
    axis([-limit limit -limit limit]); axis square;
    plot(0, cfg.l1 + cfg.l2, 'g+', 'MarkerSize', 12, 'LineWidth', 2);
    anim.b1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);
    anim.b2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);
    anim.codo  = plot(0, 0, 'ko', 'MarkerFaceColor', 'r');
    anim.punta = plot(0, 0, 'ro', 'MarkerFaceColor', 'k');
    title('K-MPC Koopman hacia la Vertical');
end

function actualizar_animacion(anim, x, cfg)
    X1 = cfg.l1 * sin(x(1));          Y1 = -cfg.l1 * cos(x(1));
    X2 = X1 + cfg.l2 * sin(x(1)+x(2)); Y2 = Y1 - cfg.l2 * cos(x(1)+x(2));
    set(anim.b1, 'XData', [0 X1], 'YData', [0 Y1]);
    set(anim.b2, 'XData', [X1 X2], 'YData', [Y1 Y2]);
    set(anim.codo,  'XData', X1, 'YData', Y1);
    set(anim.punta, 'XData', X2, 'YData', Y2);
    drawnow;
end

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