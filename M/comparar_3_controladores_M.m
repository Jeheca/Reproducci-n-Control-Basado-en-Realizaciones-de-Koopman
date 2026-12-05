%% =========================================================================
%  TRES CONTROLADORES DE KOOPMAN DIBUJANDO LA M DE BLOQUE
%  Robot de 2 eslabones con entrada de torque
%
%  1. K-MPC lineal "como el artículo" (SIN AYUDAS):
%       - costo sobre la POSICIÓN DE LA PUNTA (incluida como observable)
%       - SIN corrección de offset
%       - horizonte de 10 pasos, QP con quadprog
%  2. K-BMPC bilineal con CasADi/IPOPT (nuestra versión):
%       - sigue la referencia en ángulos (cinemática inversa)
%       - con corrección de offset d
%       - problema bilineal completo (sin congelar z0)
%  3. K-NMPC con re-lifting (nuestra versión):
%       - x -> psi(x) -> Koopman -> x en cada paso del horizonte
%       - cinemática inversa + corrección de offset, CasADi/IPOPT
%
%  Datos: globales (torques aleatorios) + demostraciones de un PD con ruido
%  cerca de la M. El bilineal necesita las demostraciones para funcionar.
%
%  Necesita: referencia_M_bloque.mat, CasADi y Optimization Toolbox.
% =========================================================================
clear all; close all; clc;
import casadi.*;

% --- 0. CONFIGURACIÓN ---
semilla_datos = 1;      % semilla de los datos de entrenamiento
codo = 1;               % +1 (recomendado) o -1
correr = [true, true, true];   % [lineal sin ayudas, bilineal CasADi, K-NMPC]

animar_al_final = true; % anima cada controlador en su propia ventana
velocidad_anim  = 2;    % 1 = tiempo real
guardar_gif     = false;% true: guarda un GIF por controlador
paso_gif        = 2;

% Controladores 2 y 3 (nuestra versión)
cfg.T = 0.05; cfg.N = 20; cfg.u_max = 35;
cfg.lambda  = 1e-4;
cfg.alpha_d = 0.15;
cfg.qd = [5000, 5000, 40, 40, 300, 300, 300, 300];
cfg.R = 0.05; cfg.R_du = 0.2;

% Controlador 1 (como el artículo)
cfg.N_art        = 10;    % horizonte del artículo
cfg.w_punta      = 1000;  % peso del error de la punta [1/m^2]
cfg.w_vel_art    = 1;     % peso pequeño sobre las velocidades
cfg.terminal_art = 10;    % peso terminal = 10 x el de cada paso (como el artículo: 100 vs 10)

% Datos
opd.n_glob = 400; opd.pasos_glob = 40; opd.v_max_glob = 10;
opd.n_demo = 40;  opd.v_max_demo = 15;
opd.Kp = [60; 40]; opd.Kd = [12; 8]; opd.var_gan = 0.3;
opd.ruido = 5; opd.escala_t = [0.8, 1.3]; opd.desplaz = 0.15;

% --- 1. ROBOT ---
m1 = 1; m2 = 1; l1 = 1; l2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
cfg.l1 = l1; cfg.l2 = l2;
cfg.f_real = @(x, u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);
cfg.punta  = @(x) [l1*sin(x(1)) + l2*sin(x(1)+x(2)); -l1*cos(x(1)) - l2*cos(x(1)+x(2))];
cfg.x0 = [0; 0; 0; 0];  % brazo colgado en reposo
cfg.animar = false;

% Observables de los controladores 2 y 3 (8 observables)
cfg.psi_z = @(x) [x(1,:); x(2,:); x(3,:); x(4,:); ...
                  sin(x(1,:)); cos(x(1,:)); sin(x(2,:)); cos(x(2,:))];
cfg.psi_e = @(x) [cfg.psi_z(x); ones(1, size(x,2))];

% Observables del controlador 1: los mismos 8 + la posición de la punta
% (en el artículo la punta es parte del estado medido, así que el costo
% sobre la punta es lineal en z)
cfg_art = cfg;
cfg_art.psi_z = @(x) [cfg.psi_z(x); ...
                      l1*sin(x(1,:)) + l2*sin(x(1,:)+x(2,:)); ...
                      -l1*cos(x(1,:)) - l2*cos(x(1,:)+x(2,:))];
cfg_art.psi_e = @(x) [cfg_art.psi_z(x); ones(1, size(x,2))];

% --- 2. REFERENCIA ---
tray = trayectoria_referencia('blockM', cfg.T, codo, l1, l2);
cfg.tray = tray; cfg.X_ref = [tray.q; tray.dq]; cfg.n_pasos = round(tray.TF / cfg.T);
cfg_art.tray = cfg.tray; cfg_art.X_ref = cfg.X_ref; cfg_art.n_pasos = cfg.n_pasos;

% --- 3. DATOS: GLOBALES + DEMOSTRACIONES ---
[D, info] = generar_datos(cfg, tray, opd, semilla_datos);
fprintf('Datos (semilla %d): %d globales + %d demostraciones = %d transiciones\n', ...
        semilla_datos, info.n_glob, info.n_demo, size(D.Xp, 2));

Pg = posicion_punta(D.Xp(:, 1:info.n_glob), l1, l2);
Pd = posicion_punta(D.Xp(:, info.n_glob+1:end), l1, l2);
figure('Name', 'Cobertura de datos');
plot(Pg(1,:), Pg(2,:), '.', 'Color', [0.75 0.75 0.75]); hold on;
plot(Pd(1,:), Pd(2,:), 'r.', 'MarkerSize', 4);
plot(tray.p(1,:), tray.p(2,:), 'k-', 'LineWidth', 2);
axis equal; grid on; axis([-2.2 2.2 -2.2 2.2]);
legend('Globales', 'Demostraciones', 'Referencia'); title('Posiciones de la punta en los datos');

% --- 4. IDENTIFICACIÓN ---
mdl_art = identificar(D, cfg_art, 'lineal', false);    % lineal con la punta como observable
mdl_bil = identificar(D, cfg,     'bilineal', false);  % bilineal (8 observables)
mdl_lin = identificar(D, cfg,     'lineal', false);    % lineal base del K-NMPC

% --- 5. CONTROLADORES ---
nombres = {'K-MPC lineal (sin ayudas, como el artículo)', ...
           'K-BMPC bilineal (CasADi/IPOPT)', 'K-NMPC (re-lifting)'};
res = cell(1, 3);
if correr(1), res{1} = correr_lineal_articulo(mdl_art, cfg_art, nombres{1}); end
if correr(2), res{2} = correr_bil_casadi(mdl_bil, cfg, nombres{2}); end
if correr(3), res{3} = correr_knmpc(mdl_lin, cfg, nombres{3}); end
idx = find(correr);

% --- 6. TABLA: ARTÍCULO VS ESTA SIMULACIÓN ---
orig_e = [74.3, 2.03, 1.92];  orig_t = [6.11, 9.6, 1160];   % Fig. 4 del artículo
fprintf('\n%-46s %12s %12s %12s %12s  %s\n', 'Controlador', 'e_art[cm]', 'e_aquí[cm]', 't_art[ms]', 't_aquí[ms]', 'Estado');
for j = idx
    r = res{j};
    if strcmp(r.estado, 'OK')
        est = 'OK'; e_txt = sprintf('%12.2f', r.e_med);
    else
        est = sprintf('DIVERGE en t = %.2f s (error hasta ahí)', r.n*cfg.T); e_txt = sprintf('%12.2f', r.e_parcial);
    end
    fprintf('%-46s %12.2f %s %12.2f %12.1f  %s\n', nombres{j}, orig_e(j), e_txt, orig_t(j), r.t_med, est);
end
fprintf('(Alcance: artículo 0.99 m, este brazo 2 m. Error en %% del alcance = e[cm] / alcance[m].)\n');
save(sprintf('resultados_3controladores_sem%d_codo%+d.mat', semilla_datos, codo), 'res', 'nombres', 'cfg');

% --- 7. GRÁFICAS ---
figure('Name', 'Trazos', 'Position', [40 100 330*numel(idx) 360]);
for k = 1:numel(idx)
    j = idx(k); r = res{j};
    subplot(1, numel(idx), k);
    plot(tray.p(1,:), tray.p(2,:), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 2); hold on;
    plot(r.p(1,:), r.p(2,:), 'm-', 'LineWidth', 1.4);
    plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
    axis equal; grid on; axis([-0.3 2.0 -2.1 0.2]);
    if strcmp(r.estado, 'OK')
        st = sprintf('e_{med} = %.2f cm', r.e_med);
    else
        st = sprintf('DIVERGE en t = %.1f s', r.n*cfg.T);
    end
    title({nombres{j}, st}, 'FontSize', 9);
end

e_bar = cellfun(@(r) r.e_parcial, res(idx)); t_bar = cellfun(@(r) r.t_med, res(idx));
figure('Name', 'Métricas (como la Fig. 4)');
xb = 1:numel(idx);
yyaxis left;  bar(xb - 0.18, e_bar, 0.35); set(gca, 'YScale', 'log'); ylabel('Error medio [cm]');
text(xb - 0.18, e_bar, compose('%.2f', e_bar), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
yyaxis right; bar(xb + 0.18, t_bar, 0.35); set(gca, 'YScale', 'log'); ylabel('Tiempo medio por paso [ms]');
text(xb + 0.18, t_bar, compose('%.1f', t_bar), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
yline(1e3*cfg.T, '--', 'T_s = 50 ms');
etiquetas = {'K-MPC (sin ayudas)', 'K-BMPC (CasADi)', 'K-NMPC'};
set(gca, 'XTick', xb, 'XTickLabel', etiquetas(idx)); grid on;
title('Error medio y tiempo de cómputo (si diverge: error hasta divergir)');

figure('Name', 'Error en el tiempo');
hold on;
for j = idx, plot(res{j}.t, 100*res{j}.err, 'LineWidth', 1.2); end
xline(tray.t_aprox, 'k--'); grid on; xlabel('Tiempo [s]'); ylabel('Error de la punta [cm]');
legend(nombres(idx), 'Location', 'northeast'); title('Error de seguimiento');

% --- 8. ANIMACIONES ---
if animar_al_final
    for j = idx
        archivo_gif = sprintf('anim3_%d.gif', j);
        animar_controlador(res{j}, nombres{j}, cfg, velocidad_anim, true, guardar_gif, archivo_gif, paso_gif);
    end
end

% =========================================================================
%  K-MPC LINEAL "COMO EL ARTÍCULO" (sin cinemática inversa ni offset)
% =========================================================================
function r = correr_lineal_articulo(mdl, cfg, nombre)
    % Costo sobre la posición de la punta (observables 9 y 10), sin
    % corrección de offset. El modelo es lineal, así que las matrices de
    % predicción son constantes y se calculan una sola vez.
    A = mdl.A; B = mdl.B; n = size(A,1); m = size(B,2);
    N = cfg.N_art; mN = m*N;
    qd = zeros(1, n); qd(3:4) = cfg.w_vel_art; qd(9:10) = cfg.w_punta;
    Wk = diag(sqrt(qd));
    Wq = kron(eye(N), Wk);
    Wq(end-n+1:end, end-n+1:end) = sqrt(cfg.terminal_art) * Wk;   % peso terminal
    Dm = eye(mN) - diag(ones(mN-m, 1), -m);
    lb = -cfg.u_max*ones(mN,1); ub = cfg.u_max*ones(mN,1);
    opts = optimoptions('quadprog', 'Display', 'off');

    Phi = zeros(n*N, n); Gam = zeros(n*N, mN); Tm = eye(n); Gp = zeros(n, mN);
    for k = 1:N
        Tm = A*Tm;
        G = A*Gp; G(:, m*(k-1)+(1:m)) = G(:, m*(k-1)+(1:m)) + B; Gp = G;
        Phi(n*(k-1)+(1:n), :) = Tm; Gam(n*(k-1)+(1:n), :) = G;
    end
    Am = [Wq*Gam; sqrt(cfg.R)*eye(mN); sqrt(cfg.R_du)*Dm];
    Hq = Am'*Am; Hq = (Hq + Hq')/2;

    x = cfg.x0; u_prev = zeros(m,1);
    r = iniciar_resultados(cfg);
    for it = 1:cfg.n_pasos
        z0 = cfg.psi_e(x);
        Zr = zeros(n, N);
        Zr(9:10, :) = cfg.tray.p(:, it + (1:N));   % referencia: solo la punta
        tic;
        bv = [Wq*(Zr(:) - Phi*z0); zeros(mN,1); sqrt(cfg.R_du)*[u_prev; zeros(mN-m,1)]];
        Us = quadprog(2*Hq, -2*Am'*bv, [], [], [], [], lb, ub, [], opts);
        r.ts(it) = toc;
        u = Us(1:m);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        u_prev = u;
    end
    r = cerrar_resultados(r, cfg, nombre);
end


% =========================================================================
%  DATOS
% =========================================================================
function [D, info] = generar_datos(cfg, tray, op, semilla)
    % Transiciones (x_k, u_k, x_{k+1}): datos globales + demostraciones de un PD
    rng(semilla);
    T = cfg.T; u_max = cfg.u_max;
    pasos_demo = round(tray.TF / T) + 20;
    Xp = zeros(4, op.n_glob*op.pasos_glob + op.n_demo*pasos_demo); Xq = Xp;
    U = zeros(2, size(Xp, 2)); cnt = 0;

    % A) Globales: estado inicial y torques aleatorios
    for ep = 1:op.n_glob
        x = [rand*2*pi - pi; rand*2*pi - pi; (rand-0.5)*6; (rand-0.5)*6];
        for k = 1:op.pasos_glob
            u = (2*rand(2,1) - 1) * u_max;
            xn = rk4(cfg.f_real, T, x, u);
            if any(abs(xn(3:4)) > op.v_max_glob), break; end
            cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
        end
    end
    info.n_glob = cnt;

    % B) Demostraciones: PD siguiendo la figura con variaciones y ruido
    for ep = 1:op.n_demo
        Kp  = op.Kp * (1 + op.var_gan*(2*rand - 1));
        Kd  = op.Kd * (1 + op.var_gan*(2*rand - 1));
        cd  = sign(rand - 0.5);
        sc  = op.escala_t(1) + rand*diff(op.escala_t);
        off = (2*rand(2,1) - 1) * op.desplaz;
        x = [(2*rand(2,1)-1)*0.3; (2*rand(2,1)-1)*0.5];
        q1_prev = [];
        for k = 1:pasos_demo
            q_ref = tray.ik(tray.pos((k-1)*T*sc) + off, cd, q1_prev);
            q1_prev = q_ref(1);
            u = Kp .* (q_ref - x(1:2)) - Kd .* x(3:4) + op.ruido*randn(2,1);
            u = min(max(u, -u_max), u_max);
            xn = rk4(cfg.f_real, T, x, u);
            if any(~isfinite(xn)) || any(abs(xn(3:4)) > op.v_max_demo), break; end
            cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
        end
    end
    info.n_demo = cnt - info.n_glob;
    D.Xp = Xp(:,1:cnt); D.Xq = Xq(:,1:cnt); D.U = U(:,1:cnt);
end

function P = posicion_punta(X, l1, l2)
    P = [l1*sin(X(1,:)) + l2*sin(X(1,:)+X(2,:)); -l1*cos(X(1,:)) - l2*cos(X(1,:)+X(2,:))];
end

function e = error_prediccion(mdl, Dv, cfg, h)
    % Error medio de la punta tras h pasos en lazo abierto, normalizado por el
    % error de la respuesta cero (suponer que la punta no se mueve).
    K = size(Dv.Xp, 2); err = []; err0 = [];
    for j = 1:3:K-h
        if h > 1 && any(vecnorm(Dv.Xq(:, j:j+h-2) - Dv.Xp(:, j+1:j+h-1)) > 1e-9)
            continue;                              % el tramo no es continuo
        end
        z = cfg.psi_e(Dv.Xp(:, j));
        for i = 0:h-1
            z = paso_modelo(mdl, z, Dv.U(:, j+i));
        end
        p_real = cfg.punta(Dv.Xq(:, j+h-1));
        err(end+1)  = norm(cfg.punta(z(1:4)) - p_real);
        err0(end+1) = norm(cfg.punta(Dv.Xp(:, j)) - p_real);
    end
    e = mean(err) / mean(err0);
end

function s = si_no(c)
    if c, s = 'Sí'; else, s = 'No'; end
end

% =========================================================================
%  TRAYECTORIA DE REFERENCIA
% =========================================================================
function tray = trayectoria_referencia(forma, T, codo, l1, l2)
    % forma: 'blockM' (M del artículo), 'rectangulo' o 'M' (M simple)
    inicio = [0; -2];
    switch lower(forma)
        case 'rectangulo'
            a = [-1; 0.5]; b = [-1; 1.3]; c = [1; 1.3]; d = [1; 0.5];
            tray = desde_waypoints([inicio, a, a, b, c, d, a, a], [3, 0.5, 1.5, 3, 1.5, 3, 1]);
        case 'm'
            P0 = [-1; 0.5]; P1 = [-1; 1.5]; P2 = [0; 0.9]; P3 = [1; 1.5]; P4 = [1; 0.5];
            tray = desde_waypoints([inicio, P0, P0, P1, P2, P3, P4, P4], [3, 0.5, 2, 2, 2, 2, 1]);
        case 'blockm'
            S = load('referencia_M_bloque.mat', 't', 'p');
            ts = S.t(:)'; ps = S.p;
            tray.TF = ts(end);
            tray.t_aprox = 1.25;   % los primeros 25 pasos son la aproximación
            tray.pos = @(t) interpolar_muestras(t, ts, ps);
        otherwise
            error('Forma desconocida: %s', forma);
    end
    tray.ik = @(p, cd, q1_prev) ik_2eslabones(p, cd, q1_prev, l1, l2);
    n = round(tray.TF / T) + 60;
    tray.t = (0:n-1) * T; tray.p = zeros(2, n); tray.q = zeros(2, n);
    q1_prev = [];
    for i = 1:n
        tray.p(:,i) = tray.pos(tray.t(i));
        tray.q(:,i) = ik_2eslabones(tray.p(:,i), codo, q1_prev, l1, l2);
        q1_prev = tray.q(1,i);
    end
    tray.dq = gradient(tray.q, T);
end

function tray = desde_waypoints(wps, tseg)
    tt = [0, cumsum(tseg)];
    tray.TF = tt(end); tray.t_aprox = tseg(1) + tseg(2);
    tray.pos = @(t) interpolar_waypoints(t, tt, wps);
end

function p = interpolar_waypoints(t, tt, wps)
    if t >= tt(end), p = wps(:, end); return; end
    i = find(t >= tt(1:end-1), 1, 'last');
    s = (t - tt(i)) / (tt(i+1) - tt(i));
    p = wps(:, i) + s * (wps(:, i+1) - wps(:, i));
end

function p = interpolar_muestras(t, ts, ps)
    if t >= ts(end), p = ps(:, end);
    elseif t <= ts(1), p = ps(:, 1);
    else, p = interp1(ts, ps', t)';
    end
end

function q = ik_2eslabones(p, codo, q1_prev, l1, l2)
    x = p(1); y = p(2);
    D = min(max((x^2 + y^2 - l1^2 - l2^2) / (2*l1*l2), -1), 1);
    q2 = codo * acos(D);
    q1 = atan2(y, x) - atan2(l2*sin(q2), l1 + l2*cos(q2)) + pi/2;
    if ~isempty(q1_prev), q1 = q1_prev + angle(exp(1i*(q1 - q1_prev))); end
    q = [q1; q2];
end

% =========================================================================
%  ANIMACIÓN INDIVIDUAL (reproduce una corrida ya calculada)
% =========================================================================
function animar_controlador(r, nombre, cfg, velocidad, en_ventana, guardar_gif, archivo_gif, paso_gif)
    % Anima un controlador: péndulo, trazo de la punta y referencia.
    % en_ventana = true abre la animación en una ventana aparte (necesario en
    % Live Scripts, donde las figuras incrustadas no se animan).
    if en_ventana
        fig = figure('Name', ['Animación: ', nombre], 'Color', 'w', ...
                     'Position', [100 100 560 560], 'Visible', 'on');
    else
        fig = figure('Name', ['Animación: ', nombre], 'Color', 'w', 'Position', [100 100 560 560]);
    end
    ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
    lim = cfg.l1 + cfg.l2 + 0.15;
    axis(ax, [-lim lim -lim lim]);
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]');
    plot(ax, cfg.tray.p(1,:), cfg.tray.p(2,:), '--', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.2);
    h_trazo = plot(ax, nan, nan, 'm-', 'LineWidth', 2);
    h_b1 = plot(ax, [0 0], [0 0], 'b-', 'LineWidth', 4);
    h_b2 = plot(ax, [0 0], [0 0], 'r-', 'LineWidth', 4);
    plot(ax, 0, 0, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    h_codo  = plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7);
    h_punta = plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'm', 'MarkerSize', 7);
    h_ref   = plot(ax, 0, 0, 'g+', 'MarkerSize', 14, 'LineWidth', 2);
    h_tit = title(ax, {nombre, 't = 0.00 s'});

    k_aprox = ceil(cfg.tray.t_aprox / cfg.T);
    n_frames = r.n + 10;                          % unos cuadros extra al final
    primer_gif = true;

    for k = 1:n_frames
        t0 = tic;
        kk = min(k, r.n);                         % si divergió, se queda en el último paso válido
        if kk >= 1
            x = r.x(:, kk);
            X1 = cfg.l1*sin(x(1)); Y1 = -cfg.l1*cos(x(1));
            set(h_b1, 'XData', [0 X1], 'YData', [0 Y1]);
            set(h_b2, 'XData', [X1 r.p(1,kk)], 'YData', [Y1 r.p(2,kk)]);
            set(h_codo,  'XData', X1, 'YData', Y1);
            set(h_punta, 'XData', r.p(1,kk), 'YData', r.p(2,kk));
            set(h_trazo, 'XData', r.p(1,1:kk), 'YData', r.p(2,1:kk));
            pr = cfg.tray.pos(kk*cfg.T);
            set(h_ref, 'XData', pr(1), 'YData', pr(2));
            if k > r.n && strcmp(r.estado, 'DIVERGE')
                set(h_tit, 'String', {nombre, sprintf('DIVERGIÓ en t = %.2f s', r.n*cfg.T)}, 'Color', 'r');
            elseif kk > k_aprox
                e = 100*mean(r.err(k_aprox:kk));
                set(h_tit, 'String', {nombre, sprintf('t = %.2f s   |   error medio: %.2f cm', kk*cfg.T, e)});
            else
                set(h_tit, 'String', {nombre, sprintf('t = %.2f s   (aproximación)', kk*cfg.T)});
            end
        end
        drawnow;

        if guardar_gif && (mod(k-1, paso_gif) == 0 || k == n_frames)
            [im, mapa] = rgb2ind(frame2im(getframe(fig)), 128);
            if primer_gif
                imwrite(im, mapa, archivo_gif, 'gif', 'LoopCount', Inf, 'DelayTime', paso_gif*cfg.T/velocidad);
                primer_gif = false;
            else
                imwrite(im, mapa, archivo_gif, 'gif', 'WriteMode', 'append', 'DelayTime', paso_gif*cfg.T/velocidad);
            end
        else
            pause(max(0, cfg.T/velocidad - toc(t0)));   % aproximadamente tiempo real
        end
    end
    if guardar_gif
        fprintf('GIF guardado: %s\n', archivo_gif);
    end
end

% =========================================================================
%  IDENTIFICACIÓN
% =========================================================================
function mdl = identificar(D, cfg, tipo, escalar)
    % Modelo resultante en el estado extendido ze = [z; 1]:
    %   ze+ = A ze + B u + sum_i u_i H_i ze
    Zp = cfg.psi_z(D.Xp); Zq = cfg.psi_z(D.Xq); U = D.U;
    n = size(Zp, 1); m = size(U, 1);
    bil = strcmp(tipo, 'bilineal');

    if escalar
        lo = min([Zp, Zq], [], 2); hi = max([Zp, Zq], [], 2);
        cz = (hi + lo)/2; sz = max((hi - lo)/2, 1e-9);
        cu = (max(U,[],2) + min(U,[],2))/2; su = (max(U,[],2) - min(U,[],2))/2;
        Ze = [(Zp - cz)./sz; ones(1, size(Zp,2))];   % + observable constante
        Zqs = (Zq - cz)./sz; Us = (U - cu)./su;
    else
        cz = zeros(n,1); sz = ones(n,1); cu = zeros(m,1); su = ones(m,1);
        Ze = Zp; Zqs = Zq; Us = U;
    end
    ne = size(Ze, 1);

    Phi = [Ze; Us];
    if bil
        for i = 1:m, Phi = [Phi; Us(i,:) .* Ze]; end
    end
    W = (Zqs * Phi') / (Phi * Phi' + cfg.lambda * eye(size(Phi, 1)));

    f = @(z, u) evaluar(W, z, u, cz, sz, cu, su, escalar, bil, ne, m);

    % Coeficientes en unidades originales (el modelo es afín-bilineal,
    % así que basta evaluarlo en puntos base)
    c0 = f(zeros(n,1), zeros(m,1));
    A = zeros(n+1); B = zeros(n+1, m); H = {zeros(n+1), zeros(n+1)};
    A(1:n, n+1) = c0; A(n+1, n+1) = 1;
    for j = 1:n
        e = zeros(n,1); e(j) = 1;
        A(1:n, j) = f(e, zeros(m,1)) - c0;
    end
    for i = 1:m
        ei = zeros(m,1); ei(i) = 1;
        B(1:n, i) = f(zeros(n,1), ei) - c0;
        for j = 1:n
            e = zeros(n,1); e(j) = 1;
            H{i}(1:n, j) = f(e, ei) - f(e, zeros(m,1)) - B(1:n, i) - c0;
        end
    end
    mdl.A = A; mdl.B = B; mdl.H = H; mdl.tipo = tipo;
end

function zn = evaluar(W, z, u, cz, sz, cu, su, escalar, bil, ne, m)
    zs = (z - cz)./sz; us = (u - cu)./su;
    if escalar, zs = [zs; 1]; end
    zn = W(:, 1:ne)*zs + W(:, ne+1:ne+m)*us;
    if bil
        for i = 1:m
            zn = zn + us(i) * (W(:, ne+m+(i-1)*ne+(1:ne)) * zs);
        end
    end
    zn = zn.*sz + cz;
end

function zn = paso_modelo(mdl, z, u)
    zn = mdl.A*z + mdl.B*u;
    for i = 1:numel(u)
        zn = zn + u(i) * (mdl.H{i} * z);
    end
end

% =========================================================================
%  K-MPC / K-BMPC COMO QP CONDENSADO
% =========================================================================
function r = correr_qp(mdl, modo, n_iter, cfg, nombre)
    A = mdl.A; B = mdl.B; H = mdl.H;
    n = size(A,1); m = size(B,2); N = cfg.N; mN = m*N;
    Wq = kron(eye(N), diag(sqrt([cfg.qd, 0])));     % la constante no se penaliza
    Dm = eye(mN) - diag(ones(mN-m, 1), -m);
    lb = -cfg.u_max*ones(mN,1); ub = cfg.u_max*ones(mN,1);
    opts = optimoptions('quadprog', 'Display', 'off');

    x = cfg.x0; u_prev = zeros(m,1); d = zeros(n,1); z_prev = [];
    Us = zeros(mN, 1);
    r = iniciar_resultados(cfg);
    if cfg.animar, anim = crear_animacion(cfg, nombre); end

    for it = 1:cfg.n_pasos
        z0 = cfg.psi_e(x);
        if ~isempty(z_prev)
            d = (1 - cfg.alpha_d)*d + cfg.alpha_d*(z0 - paso_modelo(mdl, z_prev, u_prev));
            d(end) = 0;
        end
        z_prev = z0;
        Zr = cfg.psi_e(cfg.X_ref(:, it + (1:N)));     % referencia en el horizonte

        tic;
        for s = 1:n_iter
            % puntos de linealización del término bilineal
            Zb = repmat(z0, 1, N);                    % 'z0': congelado
            if strcmp(modo, 'iter') && s > 1          % 'iter': trayectoria predicha
                Zb(:,1) = z0;
                for k = 1:N-1
                    Zb(:,k+1) = paso_modelo(mdl, Zb(:,k), Us(m*(k-1)+(1:m))) + d;
                end
            end
            % matrices de predicción: Z = Phi z0 + Gam U + cc
            Phi = zeros(n*N, n); Gam = zeros(n*N, mN); cc = zeros(n*N, 1);
            Tm = eye(n); ca = zeros(n,1); Gp = zeros(n, mN);
            for k = 1:N
                Bk = B;
                for i = 1:m, Bk(:,i) = Bk(:,i) + H{i}*Zb(:,k); end
                Tm = A*Tm; ca = A*ca + d;
                G = A*Gp; G(:, m*(k-1)+(1:m)) = G(:, m*(k-1)+(1:m)) + Bk; Gp = G;
                Phi(n*(k-1)+(1:n), :) = Tm; Gam(n*(k-1)+(1:n), :) = G; cc(n*(k-1)+(1:n)) = ca;
            end
            % mínimos cuadrados con cotas -> QP
            Am = [Wq*Gam; sqrt(cfg.R)*eye(mN); sqrt(cfg.R_du)*Dm];
            bv = [Wq*(Zr(:) - Phi*z0 - cc); zeros(mN,1); sqrt(cfg.R_du)*[u_prev; zeros(mN-m,1)]];
            Hq = Am'*Am; Hq = (Hq + Hq')/2;
            Us = quadprog(2*Hq, -2*Am'*bv, [], [], [], [], lb, ub, [], opts);
        end
        r.ts(it) = toc;

        u = Us(1:m);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        if cfg.animar, actualizar_animacion(anim, x, r.p(:,1:it), cfg, it); end
        u_prev = u;
        Us = [Us(m+1:end); Us(end-m+1:end)];
    end
    r = cerrar_resultados(r, cfg, nombre);
end

% =========================================================================
%  K-NMPC CON RE-LIFTING (CasADi + IPOPT)
% =========================================================================
function r = correr_knmpc(mdl, cfg, nombre)
    import casadi.*
    N = cfg.N; nx = 4; m = size(mdl.B, 2);
    xs = SX.sym('x', nx); us = SX.sym('u', m);
    ze = cfg.psi_e(xs);
    zn = mdl.A*ze + mdl.B*us;
    for i = 1:m, zn = zn + us(i)*(mdl.H{i}*ze); end
    F = Function('F', {xs, us}, {zn(1:nx)});       % x+ = C (modelo Koopman)

    Q = diag(cfg.qd);
    X = SX.sym('X', nx, N+1); U = SX.sym('U', m, N);
    P = SX.sym('P', nx + nx*N + m + nx);           % [x0; Xref; u_prev; d]
    x0p = P(1:nx); Xr = reshape(P(nx+1:nx+nx*N), nx, N);
    upp = P(nx+nx*N+1:nx+nx*N+m); dp = P(nx+nx*N+m+1:end);

    obj = 0; gc = X(:,1) - x0p;
    for k = 1:N
        uk = U(:,k);
        gc = [gc; X(:,k+1) - (F(X(:,k), uk) + dp)];
        e = cfg.psi_z(X(:,k+1)) - cfg.psi_z(Xr(:,k));
        obj = obj + e'*Q*e + cfg.R*(uk'*uk);
        if k == 1, du = uk - upp; else, du = uk - U(:,k-1); end
        obj = obj + cfg.R_du*(du'*du);
    end
    w = [reshape(X, nx*(N+1), 1); reshape(U, m*N, 1)];
    opts = struct; opts.ipopt.print_level = 0; opts.print_time = 0; opts.ipopt.max_iter = 500;
    solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', gc, 'p', P), opts);
    iu = nx*(N+1) + 1; nw = numel(w);
    lbx = -inf(nw,1); ubx = inf(nw,1); lbx(iu:end) = -cfg.u_max; ubx(iu:end) = cfg.u_max;
    lbg = zeros(nx*(N+1), 1);

    x = cfg.x0; u_prev = zeros(m,1); d = zeros(nx,1); x_prev = [];
    w0 = [repmat(x, N+1, 1); zeros(m*N, 1)];
    r = iniciar_resultados(cfg);
    if cfg.animar, anim = crear_animacion(cfg, nombre); end

    for it = 1:cfg.n_pasos
        if ~isempty(x_prev)
            d = (1 - cfg.alpha_d)*d + cfg.alpha_d*(x - full(F(x_prev, u_prev)));
        end
        x_prev = x;
        Xref = cfg.X_ref(:, it + (1:N));

        tic;
        sol = solver('x0', w0, 'p', [x; Xref(:); u_prev; d], ...
                     'lbg', lbg, 'ubg', lbg, 'lbx', lbx, 'ubx', ubx);
        r.ts(it) = toc;
        ws = full(sol.x);
        Xs = reshape(ws(1:iu-1), nx, N+1); Uo = reshape(ws(iu:end), m, N);

        u = Uo(:,1);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        if cfg.animar, actualizar_animacion(anim, x, r.p(:,1:it), cfg, it); end
        u_prev = u;
        w0 = [reshape([Xs(:,2:end), Xs(:,end)], [], 1); reshape([Uo(:,2:end), Uo(:,end)], [], 1)];
    end
    r = cerrar_resultados(r, cfg, nombre);
end

% =========================================================================
%  K-BMPC BILINEAL COMPLETO (CasADi + IPOPT, sin aproximar el término u*z)
% =========================================================================
function r = correr_bil_casadi(mdl, cfg, nombre)
    % Mismo modelo, costo y restricciones que el QP bilineal, pero IPOPT
    % resuelve el problema tal cual (no convexo por los productos u_i*H_i*z).
    % Es el límite al que tiende el QP iterado con muchas iteraciones.
    import casadi.*
    A = mdl.A; B = mdl.B; H = mdl.H;
    n = size(A,1); m = size(B,2); N = cfg.N;
    Q = diag([cfg.qd, 0]);                         % la constante no se penaliza

    z_s = SX.sym('z', n); u_s = SX.sym('u', m);
    zn = A*z_s + B*u_s;
    for i = 1:m, zn = zn + u_s(i)*(H{i}*z_s); end
    f_mod = Function('f_mod', {z_s, u_s}, {zn});

    Z = SX.sym('Z', n, N+1); U = SX.sym('U', m, N);
    P = SX.sym('P', n + n*N + m + n);              % [z0; Zref; u_prev; d]
    z0p = P(1:n); Zr = reshape(P(n+1:n+n*N), n, N);
    upp = P(n+n*N+1:n+n*N+m); dp = P(n+n*N+m+1:end);

    obj = 0; gc = Z(:,1) - z0p;
    for k = 1:N
        uk = U(:,k);
        gc = [gc; Z(:,k+1) - (f_mod(Z(:,k), uk) + dp)];
        e = Z(:,k+1) - Zr(:,k);
        obj = obj + e'*Q*e + cfg.R*(uk'*uk);
        if k == 1, du = uk - upp; else, du = uk - U(:,k-1); end
        obj = obj + cfg.R_du*(du'*du);
    end
    w = [reshape(Z, n*(N+1), 1); reshape(U, m*N, 1)];
    opts = struct; opts.ipopt.print_level = 0; opts.print_time = 0; opts.ipopt.max_iter = 500;
    solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', gc, 'p', P), opts);
    iu = n*(N+1) + 1; nw = numel(w);
    lbx = -inf(nw,1); ubx = inf(nw,1); lbx(iu:end) = -cfg.u_max; ubx(iu:end) = cfg.u_max;
    lbg = zeros(n*(N+1), 1);

    x = cfg.x0; u_prev = zeros(m,1); d = zeros(n,1); z_prev = [];
    w0 = [repmat(cfg.psi_e(x), N+1, 1); zeros(m*N, 1)];
    r = iniciar_resultados(cfg);
    r.fallos_ipopt = 0;
    if cfg.animar, anim = crear_animacion(cfg, nombre); end

    for it = 1:cfg.n_pasos
        z0 = cfg.psi_e(x);
        if ~isempty(z_prev)
            d = (1 - cfg.alpha_d)*d + cfg.alpha_d*(z0 - paso_modelo(mdl, z_prev, u_prev));
            d(end) = 0;
        end
        z_prev = z0;
        Zref = cfg.psi_e(cfg.X_ref(:, it + (1:N)));

        tic;
        sol = solver('x0', w0, 'p', [z0; Zref(:); u_prev; d], ...
                     'lbg', lbg, 'ubg', lbg, 'lbx', lbx, 'ubx', ubx);
        r.ts(it) = toc;
        if ~solver.stats().success, r.fallos_ipopt = r.fallos_ipopt + 1; end
        ws = full(sol.x);
        Zs = reshape(ws(1:iu-1), n, N+1); Uo = reshape(ws(iu:end), m, N);

        u = Uo(:,1);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        if cfg.animar, actualizar_animacion(anim, x, r.p(:,1:it), cfg, it); end
        u_prev = u;
        w0 = [reshape([Zs(:,2:end), Zs(:,end)], [], 1); reshape([Uo(:,2:end), Uo(:,end)], [], 1)];
    end
    r = cerrar_resultados(r, cfg, nombre);
    fprintf('   (IPOPT no convergió en %d de %d pasos)\n', r.fallos_ipopt, r.n);
end

% =========================================================================
%  UTILIDADES COMUNES
% =========================================================================
function r = iniciar_resultados(cfg)
    n = cfg.n_pasos;
    r.t = (1:n)*cfg.T; r.x = nan(4,n); r.u = nan(2,n);
    r.p = nan(2,n); r.pref = nan(2,n); r.ts = nan(1,n); r.n = n; r.estado = 'OK';
end

function [x, r, seguir] = registrar_paso(x, u, it, cfg, r)
    x = rk4(cfg.f_real, cfg.T, x, u);
    seguir = all(isfinite(x)) && all(abs(x(3:4)) <= 50);
    if ~seguir
        r.estado = 'DIVERGE'; r.n = it - 1;
        return;
    end
    r.x(:,it) = x; r.u(:,it) = u;
    r.p(:,it) = cfg.punta(x); r.pref(:,it) = cfg.tray.pos(it*cfg.T);
end

function r = cerrar_resultados(r, cfg, nombre)
    k = 1:r.n;
    r.t = r.t(k); r.x = r.x(:,k); r.u = r.u(:,k); r.p = r.p(:,k); r.pref = r.pref(:,k); r.ts = r.ts(k);
    r.err = vecnorm(r.p - r.pref);
    en_figura = r.t >= cfg.tray.t_aprox;
    if any(en_figura)
        r.e_parcial = 100*mean(r.err(en_figura)); r.e_max = 100*max(r.err(en_figura));
    else
        r.e_parcial = NaN; r.e_max = NaN;
    end
    if strcmp(r.estado, 'OK'), r.e_med = r.e_parcial; else, r.e_med = NaN; end
    r.t_med = 1e3*mean(r.ts, 'omitnan');
    if strcmp(r.estado, 'OK')
        fprintf('%s: e_med = %.2f cm, e_max = %.2f cm, %.1f ms/paso\n', nombre, r.e_med, r.e_max, r.t_med);
    else
        fprintf('%s: DIVERGIÓ en t = %.2f s (error medio hasta ahí: %.1f cm), %.1f ms/paso\n', ...
                nombre, r.n*cfg.T, r.e_parcial, r.t_med);
    end
end

function anim = crear_animacion(cfg, nombre)
    figure('Name', nombre); hold on; grid on; axis equal;
    lim = cfg.l1 + cfg.l2 + 0.2; axis([-lim lim -lim lim]);
    plot(cfg.tray.p(1,:), cfg.tray.p(2,:), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2);
    anim.trazo = plot(nan, nan, 'm-', 'LineWidth', 2);
    anim.b1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);
    anim.b2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);
    anim.ref = plot(0, 0, 'g+', 'MarkerSize', 12, 'LineWidth', 2);
    title(nombre);
end

function actualizar_animacion(anim, x, trazo, cfg, it)
    X1 = cfg.l1*sin(x(1)); Y1 = -cfg.l1*cos(x(1)); p = cfg.punta(x);
    pr = cfg.tray.pos(it*cfg.T);
    set(anim.b1, 'XData', [0 X1], 'YData', [0 Y1]);
    set(anim.b2, 'XData', [X1 p(1)], 'YData', [Y1 p(2)]);
    set(anim.ref, 'XData', pr(1), 'YData', pr(2));
    set(anim.trazo, 'XData', trazo(1,:), 'YData', trazo(2,:));
    drawnow limitrate;
end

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
