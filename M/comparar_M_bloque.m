%  COMPARACIÓN K-MPC / K-BMPC / K-NMPC 
%  Referencia: la M de bloque de Bruder et al. (2021), tomada de su
%  repositorio (roahmlab/koopman-realizations) y escalada a este brazo.


clear all; close all; clc;
import casadi.*;


forma   = 'blockM';
codo    = 1;            
escalar_datos = false;  %[-1,1]
iter_bilineal = 8;    
correr = [true, true, true, true, true];   %  [lineal QP, bilineal QP, bilineal QP iter, K-NMPC, bilineal CasADi]
animar = true;        
animacion_final = false;
velocidad_anim  = 1;    
guardar_video   = false;
archivo_video   = 'animacion_M_bloque.mp4';

archivo_datos = sprintf('datos_trayectoria_%s.mat', forma);

cfg.T = 0.05; 
cfg.N = 20;
cfg.u_max = 35;
cfg.lambda = 1e-4;
cfg.alpha_d = 0.15;
cfg.qd = [5000, 5000, 40, 40, 300, 300, 300, 300];  % pesos de la matriz Q:[q1, q2, dq1, dq2, sin(q1), cos(q1), sin(q2), cos(q2)]
cfg.R = 0.05;     % esfuerzo de control
cfg.R_du = 0.2;   % cambio brusco de torque
cfg.l1 = 1;
cfg.l2 = 1;

m1 = 1; m2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;   % condiciones iniciales del brazo

cfg.f_real = @(x, u) dyn_2links(x, u, m1, m2, cfg.l1, cfg.l2, lc1, lc2, I1, I2, g);   
cfg.punta  = @(x) [cfg.l1*sin(x(1)) + cfg.l2*sin(x(1)+x(2)); ...
                   -cfg.l1*cos(x(1)) - cfg.l2*cos(x(1)+x(2))];

cfg.psi_z = @(x) [x(1,:); ...
                  x(2,:); ...
                  x(3,:); ...
                  x(4,:); ...
                  sin(x(1,:)); ...
                  cos(x(1,:)); ...
                  sin(x(2,:)); ...
                  cos(x(2,:))];               % vector de 8 observables continuos.
cfg.psi_e = @(x) [cfg.psi_z(x); ones(1, size(x,2))];   % estado extendido [z; 1]

cfg.animar = animar;

% Referencia de datos
tray = trayectoria_referencia(forma, cfg.T, codo, cfg.l1, cfg.l2);
cfg.tray  = tray;
cfg.X_ref = [tray.q; tray.dq];
cfg.n_pasos = round(tray.TF / cfg.T);

if ~isfile(archivo_datos)
    error('No se encontró %s. Corre primero generar_datos_trayectoria.m con forma = ''%s''', ...
          archivo_datos, forma);
end
S = load(archivo_datos, 'D'); D = S.D;
fprintf('Datos: %d muestras | escalado: %d | codo: %+d\n', size(D.Xp,2), escalar_datos, codo);

mdl_lin = identificar(D, cfg, 'lineal',   escalar_datos);
mdl_bil = identificar(D, cfg, 'bilineal', escalar_datos);

% CORRIDAS
nombres = {'K-MPC lineal (QP)', 'K-BMPC bilineal (QP, z0 fijo)', ...
           sprintf('K-BMPC bilineal (QP, %d iter.)', iter_bilineal), 'K-NMPC (re-lifting)', ...
           'K-BMPC bilineal (CasADi/IPOPT)'};
res = cell(1, 5);
if correr(1), res{1} = correr_qp(mdl_lin, 'lineal', 1, cfg, nombres{1}); end
if correr(2), res{2} = correr_qp(mdl_bil, 'z0', 1, cfg, nombres{2}); end
if correr(3), res{3} = correr_qp(mdl_bil, 'iter', iter_bilineal, cfg, nombres{3}); end
if correr(4), res{4} = correr_knmpc(mdl_lin, cfg, nombres{4}); end
if correr(5), res{5} = correr_bil_casadi(mdl_bil, cfg, nombres{5}); end

% TABLA DE RESULTADOS
fprintf('\n%-34s %10s %10s %12s %10s\n', 'Controlador', 'e_med[cm]', 'e_max[cm]', 't_paso[ms]', 'Estado');
for i = find(correr)
    r = res{i};
    fprintf('%-34s %10.2f %10.2f %12.1f %10s\n', nombres{i}, r.e_med, r.e_max, r.t_med, r.estado);
end
save(sprintf('resultados_%s_codo%+d_esc%d.mat', forma, codo, escalar_datos), 'res', 'nombres', 'cfg');

% GRÁFICAS COMPARATIVAS
idx = find(correr);
figure('Name', 'Comparación: trazos', 'Position', [50 100 300*numel(idx) 340]);
for j = 1:numel(idx)
    r = res{idx(j)};
    subplot(1, numel(idx), j);
    plot(tray.p(1,:), tray.p(2,:), '--', 'Color', [0.6 0.6 0.6]); hold on;
    plot(r.p(1,:), r.p(2,:), 'm-', 'LineWidth', 1.4);
    plot(0, 0, 'ko', 'MarkerFaceColor', 'k');
    axis equal; grid on; axis([-0.5 2.1 -2.1 0.5]);
    title({nombres{idx(j)}, sprintf('e_{med} = %.2f cm, e_{máx} = %.1f cm', r.e_med, r.e_max)}, 'FontSize', 9);
end

figure('Name', 'Comparación: error y torques');
subplot(2,1,1); hold on;
for j = idx, plot(res{j}.t, 100*res{j}.err, 'LineWidth', 1.2); end
xline(tray.t_aprox, 'k--'); grid on; ylabel('Error de la punta [cm]');
legend(nombres(idx), 'Location', 'northeast'); title('Error de seguimiento');
subplot(2,1,2); hold on;
for j = idx, plot(res{j}.t, 1e3*res{j}.ts, 'LineWidth', 1.2); end
grid on; ylabel('t_{paso} [ms]'); xlabel('Tiempo [s]'); title('Tiempo de cómputo por paso');

figure('Name', 'Precisión vs costo computacional');
hold on; grid on;
for j = idx
    if ~isnan(res{j}.e_med)
        plot(res{j}.t_med, res{j}.e_med, 'o', 'MarkerSize', 9, 'LineWidth', 1.5);
        text(res{j}.t_med, res{j}.e_med, ['  ', nombres{j}], 'FontSize', 8);
    end
end
set(gca, 'XScale', 'log');
xlabel('Tiempo medio de cómputo por paso [ms] (escala log)');
ylabel('Error medio de la punta [cm]');
title('Precisión vs costo computacional');


%  ANIMACIÓN COMPARATIVA 
if animacion_final
    animar_comparacion(res, idx, nombres, cfg, velocidad_anim, guardar_video, archivo_video);
end

function animar_comparacion(res, idx, nombres, cfg, velocidad, guardar, archivo)
    nc = numel(idx);
    fig = figure('Name', 'Animación: dibujando la M', 'Color', 'w', ...
                 'Position', [40 120 330*nc 400]);
    lim = cfg.l1 + cfg.l2 + 0.15;
    h = struct([]);
    for j = 1:nc
        r = res{idx(j)};
        ax = subplot(1, nc, j); hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
        axis(ax, [-lim lim -lim lim]);
        plot(ax, cfg.tray.p(1,:), cfg.tray.p(2,:), '--', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.2);
        h(j).trazo = plot(ax, nan, nan, 'm-', 'LineWidth', 2);
        h(j).b1 = plot(ax, [0 0], [0 0], 'b-', 'LineWidth', 4);
        h(j).b2 = plot(ax, [0 0], [0 0], 'r-', 'LineWidth', 4);
        plot(ax, 0, 0, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
        h(j).codo  = plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 6);
        h(j).punta = plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'm', 'MarkerSize', 6);
        h(j).ref   = plot(ax, 0, 0, 'g+', 'MarkerSize', 12, 'LineWidth', 2);
        h(j).tit = title(ax, nombres{idx(j)}, 'FontSize', 9);
        h(j).r = r;
    end
    h_t = sgtitle(fig, 't = 0.00 s');

    if guardar
        vw = VideoWriter(archivo, 'MPEG-4');
        vw.FrameRate = round(1/cfg.T);
        open(vw);
    end

    n_max = cfg.n_pasos;
    for k = 1:n_max
        t0 = tic;
        for j = 1:nc
            r = h(j).r;
            kk = min(k, r.n);                   
            if kk < 1, continue; end
            x = r.x(:, kk);
            X1 = cfg.l1*sin(x(1)); Y1 = -cfg.l1*cos(x(1));
            set(h(j).b1, 'XData', [0 X1], 'YData', [0 Y1]);
            set(h(j).b2, 'XData', [X1 r.p(1,kk)], 'YData', [Y1 r.p(2,kk)]);
            set(h(j).codo,  'XData', X1, 'YData', Y1);
            set(h(j).punta, 'XData', r.p(1,kk), 'YData', r.p(2,kk));
            set(h(j).trazo, 'XData', r.p(1,1:kk), 'YData', r.p(2,1:kk));
            pr = cfg.tray.pos(k*cfg.T);
            set(h(j).ref, 'XData', pr(1), 'YData', pr(2));
            if k == r.n + 1 && strcmp(r.estado, 'DIVERGE')
                set(h(j).tit, 'String', {nombres{idx(j)}, 'DIVERGIÓ'}, 'Color', 'r');
            elseif k > cfg.tray.t_aprox/cfg.T && k <= r.n
                e = 100*mean(r.err(ceil(cfg.tray.t_aprox/cfg.T):kk));
                set(h(j).tit, 'String', {nombres{idx(j)}, sprintf('error medio: %.2f cm', e)});
            end
        end
        set(h_t, 'String', sprintf('t = %.2f s', k*cfg.T));
        drawnow;
        if guardar
            writeVideo(vw, getframe(fig));
        else
            pause(max(0, cfg.T/velocidad - toc(t0)));  
        end
    end
    if guardar
        close(vw);
        fprintf('Video guardado en %s\n', archivo);
    end
end


%  IDENTIFICACIÓN
function mdl = identificar(D, cfg, tipo, escalar)
    % Modelo resultante en el estado extendido ze = [z; 1]: ze+ = A ze + B u + sum_i u_i H_i ze
    Zp = cfg.psi_z(D.Xp);
    Zq = cfg.psi_z(D.Xq); 
    U = D.U;
    n = size(Zp, 1);
    m = size(U, 1);

    bil = strcmp(tipo, 'bilineal');

    if escalar
        lo = min([Zp, Zq], [], 2);
        hi = max([Zp, Zq], [], 2);
        cz = (hi + lo)/2; sz = max((hi - lo)/2, 1e-9);
        cu = (max(U,[],2) + min(U,[],2))/2; 
        su = (max(U,[],2) - min(U,[],2))/2;
        Ze = [(Zp - cz)./sz; ones(1, size(Zp,2))];   
        Zqs = (Zq - cz)./sz; Us = (U - cu)./su;
    else
        cz = zeros(n,1); 
        sz = ones(n,1); 
        cu = zeros(m,1);
        su = ones(m,1);
        Ze = Zp; Zqs = Zq; Us = U;
    end
    ne = size(Ze, 1); %dimensión espacio

    % matriz de regreso phi
    Phi = [Ze; Us]; %lineal: [Z,U]
    if bil
        for i = 1:m, Phi = [Phi; Us(i,:) .* Ze]; end %bilineal: [Z,U,U1*Z,U2*Z]
    end

    %matriz de pesos
    W = (Zqs * Phi') / (Phi * Phi' + cfg.lambda * eye(size(Phi, 1)));

    f = @(z, u) evaluar(W, z, u, cz, sz, cu, su, escalar, bil, ne, m); %descalar

    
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
    zs = (z - cz)./sz;    us = (u - cu)./su; %escala
    if escalar, zs = [zs; 1]; end
    zn = W(:, 1:ne)*zs + W(:, ne+1:ne+m)*us; % W*estados + W*entradas
    if bil
        for i = 1:m
            zn = zn + us(i) * (W(:, ne+m+(i-1)*ne+(1:ne)) * zs); % suma productos cruzados
        end
    end
    zn = zn.*sz + cz; %desescala
end

function zn = paso_modelo(mdl, z, u)
% Zk+1 = Azk + Buk + u1(H1Zk) + u2(H2Zk)
    zn = mdl.A*z + mdl.B*u;
    for i = 1:numel(u)
        zn = zn + u(i) * (mdl.H{i} * z);
    end
end


% K-MPC / K-BMPC COMO QP
function r = correr_qp(mdl, modo, n_iter, cfg, nombre)
    A = mdl.A;    B = mdl.B;    H = mdl.H;  % matrices
    n = size(A,1);    % estado
    m = size(B,2);    % entrada
    N = cfg.N;        % horizonte
    mN = m*N;

    Wq = kron(eye(N), diag(sqrt([cfg.qd, 0])));  %producto de Kronecker
    
    Dm = eye(mN) - diag(ones(mN-m, 1), -m); %penalizar cambios torques

    lb = -cfg.u_max*ones(mN,1); ub = cfg.u_max*ones(mN,1); %limites torques
    
    opts = optimoptions('quadprog', 'Display', 'off');

    %inicialización
    x = zeros(4,1);
    u_prev = zeros(m,1); 
    d = zeros(n,1); z_prev = []; %disturbios
    Us = zeros(mN, 1); 
    r = iniciar_resultados(cfg);
    if cfg.animar, anim = crear_animacion(cfg, nombre); end

    for it = 1:cfg.n_pasos
        z0 = cfg.psi_e(x);
        % absorbiendo errores de fricción
        if ~isempty(z_prev)
            d = (1 - cfg.alpha_d)*d + cfg.alpha_d*(z0 - paso_modelo(mdl, z_prev, u_prev));
            d(end) = 0;
        end

        z_prev = z0;
        Zr = cfg.psi_e(cfg.X_ref(:, it + (1:N)));  % x -> N

        % condensación del QP
        tic;
        for s = 1:n_iter
            Zb = repmat(z0, 1, N);   % 'z0': congelado
            if strcmp(modo, 'iter') && s > 1    
                Zb(:,1) = z0;
                for k = 1:N-1
                    Zb(:,k+1) = paso_modelo(mdl, Zb(:,k), Us(m*(k-1)+(1:m))) + d;
                end
            end

            % matrices de predicción: Z = Phi z0 + Gam U + cc
            Phi = zeros(n*N, n);
            Gam = zeros(n*N, mN);
            cc = zeros(n*N, 1);
            Tm = eye(n); ca = zeros(n,1); Gp = zeros(n, mN);
            for k = 1:N
                Bk = B;
                for i = 1:m, Bk(:,i) = Bk(:,i) + H{i}*Zb(:,k); end
                Tm = A*Tm; ca = A*ca + d;
                G = A*Gp; 
                G(:, m*(k-1)+(1:m)) = G(:, m*(k-1)+(1:m)) + Bk;
                Gp = G;
                Phi(n*(k-1)+(1:n), :) = Tm; 
                Gam(n*(k-1)+(1:n), :) = G; 
                cc(n*(k-1)+(1:n)) = ca;
            end

            % mínimos cuadrados 
            Am = [Wq*Gam; sqrt(cfg.R)*eye(mN); sqrt(cfg.R_du)*Dm];
            bv = [Wq*(Zr(:) - Phi*z0 - cc); zeros(mN,1);
            sqrt(cfg.R_du)*[u_prev; zeros(mN-m,1)]];
            Hq = Am'*Am;
            Hq = (Hq + Hq')/2;
            Us = quadprog(2*Hq, -2*Am'*bv, [], [], [], [], lb, ub, [], opts);
        end
        r.ts(it) = toc; %tiempo computo

        u = Us(1:m);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        if cfg.animar, actualizar_animacion(anim, x, r.p(:,1:it), cfg, it); end
        u_prev = u;
        Us = [Us(m+1:end); Us(end-m+1:end)];
    end
    r = cerrar_resultados(r, cfg, nombre);
end


%  K-NMPC CON RE-LIFTING (CasADi + IPOPT)
function r = correr_knmpc(mdl, cfg, nombre)
    import casadi.*

    %condiciones iniciales
    N = cfg.N;  % horizonte
    nx = 4;     % estados
    m = size(mdl.B, 2); % torques
    xs = SX.sym('x', nx); 
    us = SX.sym('u', m);

    %re-lifting
    ze = cfg.psi_e(xs);
    zn = mdl.A*ze + mdl.B*us;
    for i = 1:m, zn = zn + us(i)*(mdl.H{i}*ze); end
    F = Function('F', {xs, us}, {zn(1:nx)}); % xk+1 = F(xk, uk)

    %formulación NLP
    Q = diag(cfg.qd);
    X = SX.sym('X', nx, N+1); U = SX.sym('U', m, N);
    P = SX.sym('P', nx + nx*N + m + nx); 

    x0p = P(1:nx); 
    Xr = reshape(P(nx+1:nx+nx*N), nx, N);
    upp = P(nx+nx*N+1:nx+nx*N+m); 
    dp = P(nx+nx*N+m+1:end);

    obj = 0; 
    gc = X(:,1) - x0p;
    for k = 1:N
        uk = U(:,k);
        gc = [gc; X(:,k+1) - (F(X(:,k), uk) + dp)]; % Xk+1 - (F(Xk,uk)+d) = 0
        e = cfg.psi_z(X(:,k+1)) - cfg.psi_z(Xr(:,k));
        obj = obj + e'*Q*e + cfg.R*(uk'*uk);
        if k == 1, du = uk - upp; else, du = uk - U(:,k-1); end
        obj = obj + cfg.R_du*(du'*du);
    end

    %solucionador IPOPT
    w = [reshape(X, nx*(N+1), 1); reshape(U, m*N, 1)]; %incognitas
    opts = struct; opts.ipopt.print_level = 0; opts.print_time = 0; opts.ipopt.max_iter = 500;
    solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', gc, 'p', P), opts);

    iu = nx*(N+1) + 1; nw = numel(w);
    lbx = -inf(nw,1); ubx = inf(nw,1); 
    lbx(iu:end) = -cfg.u_max; ubx(iu:end) = cfg.u_max;
    lbg = zeros(nx*(N+1), 1);

    %lazo cerrado
    %inicialización
    x = zeros(nx,1);
    u_prev = zeros(m,1);
    d = zeros(nx,1); 
    x_prev = [];
    w0 = [repmat(x, N+1, 1); %sol inicial
    zeros(m*N, 1)];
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
        Xs = reshape(ws(1:iu-1), nx, N+1); 
        Uo = reshape(ws(iu:end), m, N);

        u = Uo(:,1);
        [x, r, seguir] = registrar_paso(x, u, it, cfg, r);
        if ~seguir, break; end
        if cfg.animar, actualizar_animacion(anim, x, r.p(:,1:it), cfg, it); end
        u_prev = u;
        w0 = [reshape([Xs(:,2:end), Xs(:,end)], [], 1); reshape([Uo(:,2:end), Uo(:,end)], [], 1)];
    end
    r = cerrar_resultados(r, cfg, nombre);
end


%  K-BMPC BILINEAL CasADi
function r = correr_bil_casadi(mdl, cfg, nombre)   
    import casadi.*

    A = mdl.A; B = mdl.B; H = mdl.H;
    n = size(A,1); m = size(B,2); N = cfg.N;
    Q = diag([cfg.qd, 0]);  

    z_s = SX.sym('z', n); u_s = SX.sym('u', m); %variables casadi
    zn = A*z_s + B*u_s;
    for i = 1:m, zn = zn + u_s(i)*(H{i}*z_s); end %términos cruzados
    f_mod = Function('f_mod', {z_s, u_s}, {zn});

    %formulación NLP
    Z = SX.sym('Z', n, N+1); 
    U = SX.sym('U', m, N);
    P = SX.sym('P', n + n*N + m + n);  

    z0p = P(1:n); 
    Zr = reshape(P(n+1:n+n*N), n, N);
    upp = P(n+n*N+1:n+n*N+m);
    dp = P(n+n*N+m+1:end);

    obj = 0;
    gc = Z(:,1) - z0p;
    for k = 1:N
        uk = U(:,k);
        gc = [gc; Z(:,k+1) - (f_mod(Z(:,k), uk) + dp)]; % Xk+1 - (F(Xk,uk)+d) = 0
        e = Z(:,k+1) - Zr(:,k);
        obj = obj + e'*Q*e + cfg.R*(uk'*uk);
        if k == 1, du = uk - upp; else, du = uk - U(:,k-1); end
        obj = obj + cfg.R_du*(du'*du);
    end

    %configuración IPOPT
    w = [reshape(Z, n*(N+1), 1); reshape(U, m*N, 1)];
    opts = struct; opts.ipopt.print_level = 0; opts.print_time = 0; opts.ipopt.max_iter = 500;
    solver = nlpsol('solver', 'ipopt', struct('f', obj, 'x', w, 'g', gc, 'p', P), opts);

    iu = n*(N+1) + 1; nw = numel(w);
    lbx = -inf(nw,1); ubx = inf(nw,1); 
    lbx(iu:end) = -cfg.u_max; ubx(iu:end) = cfg.u_max;
    lbg = zeros(n*(N+1), 1);

    %lazo cerrado
    x = zeros(4,1); 
    u_prev = zeros(m,1);
    d = zeros(n,1); 
    z_prev = [];

    w0 = [repmat(cfg.psi_e(x), N+1, 1); zeros(m*N, 1)]; %estimación sol inicial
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
        Zs = reshape(ws(1:iu-1), n, N+1);
        Uo = reshape(ws(iu:end), m, N);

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

%  comunes
function r = iniciar_resultados(cfg)
%Prepara y preasigna la estructura de datos para que MATLAB
    n = cfg.n_pasos;
    r.t = (1:n)*cfg.T;
    r.x = nan(4,n);
    r.u = nan(2,n);
    r.p = nan(2,n); 
    r.pref = nan(2,n);
    r.ts = nan(1,n); 
    r.n = n; 
    r.estado = 'OK';
end

function [x, r, seguir] = registrar_paso(x, u, it, cfg, r)
%Ejecuta el paso dinámico en la planta física real
    x = rk4(cfg.f_real, cfg.T, x, u);
    seguir = all(isfinite(x)) && all(abs(x(3:4)) <= 50);
    if ~seguir
        r.estado = 'DIVERGE'; r.n = it - 1;
        return;
    end
    r.x(:,it) = x; r.u(:,it) = u;
    r.p(:,it) = cfg.punta(x); 
    r.pref(:,it) = cfg.tray.pos(it*cfg.T);
end

function r = cerrar_resultados(r, cfg, nombre)
%Procesa las series temporales al terminar la simulación
    k = 1:r.n;
    r.t = r.t(k); r.x = r.x(:,k); r.u = r.u(:,k); r.p = r.p(:,k); r.pref = r.pref(:,k); r.ts = r.ts(k);
    r.err = vecnorm(r.p - r.pref);  % e(t)
    en_figura = r.t >= cfg.tray.t_aprox; % descarta seg aprox

    if strcmp(r.estado, 'OK') && any(en_figura)
        r.e_med = 100*mean(r.err(en_figura)); r.e_max = 100*max(r.err(en_figura));
    else
        r.e_med = NaN; r.e_max = NaN;
    end
    r.t_med = 1e3*mean(r.ts, 'omitnan');
    fprintf('%s: e_med = %.2f cm, e_max = %.2f cm, %.1f ms/paso (%s)\n', ...
            nombre, r.e_med, r.e_max, r.t_med, r.estado);
end

function anim = crear_animacion(cfg, nombre)
%ventana gráfica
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
%anima mientras el MPC se ejecuta
    X1 = cfg.l1*sin(x(1)); Y1 = -cfg.l1*cos(x(1)); p = cfg.punta(x);
    pr = cfg.tray.pos(it*cfg.T);
    set(anim.b1, 'XData', [0 X1], 'YData', [0 Y1]);
    set(anim.b2, 'XData', [X1 p(1)], 'YData', [Y1 p(2)]);
    set(anim.ref, 'XData', pr(1), 'YData', pr(2));
    set(anim.trazo, 'XData', trazo(1,:), 'YData', trazo(2,:));
    drawnow limitrate;
end

function xn = rk4(f, dt, x, u)
%Integrador numérico de orden 4 para ecuaciones diferenciales ordinarias continuas
    %Evalua 4 pendientes intermedias
    k1 = f(x, u);
    k2 = f(x + 0.5*dt*k1, u);
    k3 = f(x + 0.5*dt*k2, u);
    k4 = f(x + dt*k3, u);
    %combina pendientes con pesos
    xn = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end

function dx = dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g)
%Modelo físico del robot de dos eslabones MCG
%bajo las ecuaciones dinámicas de Euler-Lagrange:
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
