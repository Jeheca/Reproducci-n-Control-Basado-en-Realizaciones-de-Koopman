%% =========================================================================
%  RÉPLICA DEL ARTÍCULO CON UN ROBOT DE 2 ESLABONES
%  Bruder, Fu y Vasudevan (2021), "Advantages of Bilinear Koopman
%  Realizations for the Modeling and Control of Systems With Unknown Dynamics"
%
%  Se replica el experimento de la M de bloque con las mismas reglas que el
%  artículo, SIN las ayudas de nuestra versión adaptada:
%    - Datos: SOLO datos globales (estado inicial y torques aleatorios).
%    - Costo: sobre la POSICIÓN DE LA PUNTA (no se usa cinemática inversa).
%    - Sin corrección de offset.
%    - Horizonte de 10 pasos (0.5 s), como el artículo.
%
%  Controladores:
%    1. K-MPC:  modelo de Koopman lineal   + QP (quadprog)
%    2. K-BMPC: modelo de Koopman bilineal + QP con z0 congelado
%               (exactamente el método de los autores)
%    3. K-BMPC: el mismo modelo bilineal + QP ITERADO (se re-linealiza
%               alrededor de la trayectoria predicha; extensión nuestra)
%    4. K-NMPC: modelo de Koopman con "re-lifting" + IPOPT (CasADi)
%
%  Versión 2: monomios de grado 3 (como los autores) y datos de VALIDACIÓN
%  cerca de la M (globales + demostraciones de un PD) para medir la
%  precisión de predicción de cada modelo, como la Fig. 2 del artículo.
%
%  Necesita: referencia_M_bloque.mat, CasADi y Optimization Toolbox.
% =========================================================================

clear; close all; clc;          % limpia variables, cierra figuras y limpia la consola
import casadi.*                 % hace disponibles las funciones de CasADi (SX, nlpsol, ...)

%% ---------------------------- 1. CONFIGURACIÓN ---------------------------
semilla = 1;                    % semilla del generador aleatorio (cambia los datos)
correr  = [true, true, true, true];   % [K-MPC, K-BMPC z0, K-BMPC iterado, K-NMPC]
n_iter_bil = 4;                 % iteraciones del QP bilineal iterado

% --- Datos de entrenamiento (solo globales) ---
n_episodios = 1500;             % episodios aleatorios (~8 600 transiciones; el artículo usa ~12 000)
pasos_ep    = 40;               % pasos máximos por episodio (40 x 0.05 s = 2 s)
v_max       = 10;               % [rad/s] si una velocidad supera esto, el episodio se corta

% --- Datos de validación (cerca de la M) ---
semilla_val = 1001;             % semilla distinta: datos que el modelo nunca vio
usar_demos_entrenamiento = false;   % true: entrena TAMBIÉN con demostraciones (ya no es como el artículo)
opd.n_glob = 400; opd.pasos_glob = 40; opd.v_max_glob = 10;   % parte global de la validación
opd.n_demo = 40;  opd.v_max_demo = 15;                        % demostraciones del PD
opd.Kp = [60; 40]; opd.Kd = [12; 8]; opd.var_gan = 0.3;       % ganancias del PD (variadas +-30%)
opd.ruido = 5; opd.escala_t = [0.8, 1.3]; opd.desplaz = 0.15; % ruido [N m], velocidad y desplazamiento de la M

% --- Observables ---
rho_lin_bil = 3;                % grado de los monomios para K-MPC y K-BMPC (3 -> 286 observables, como los autores)
rho_nmpc    = 1;                % grado para el K-NMPC (1 -> 10 observables, sin monomios)
lambda      = 1e-4;             % regularización de la regresión (ridge)

% --- MPC (iguales para los tres controladores) ---
cfg.T      = 0.05;              % periodo de muestreo [s] (igual al artículo)
cfg.N      = 10;                % horizonte de predicción [pasos] (igual al artículo)
cfg.u_max  = 35;                % límite de torque [N m]
cfg.w_punta = 1000;             % peso del error de posición de la punta [1/m^2]
cfg.w_vel  = 1;                 % peso pequeño sobre las velocidades (evita movimientos bruscos)
cfg.R      = 0.05;              % peso del torque
cfg.R_du   = 0.2;               % peso del cambio de torque entre pasos
cfg.w_term_nmpc = 10;           % el K-NMPC pesa 10 veces más el último paso del horizonte

% --- Animación ---
animar      = true;             % anima cada controlador en su propia ventana al final
velocidad   = 2;                % velocidad de reproducción (1 = tiempo real)

%% ------------------------------- 2. ROBOT --------------------------------
m1 = 1;  m2 = 1;                % masas de los eslabones [kg]
l1 = 1;  l2 = 1;                % longitudes [m] (alcance total: 2 m)
lc1 = 0.5; lc2 = 0.5;           % distancia de cada articulación al centro de masa [m]
I1 = 0.1;  I2 = 0.1;            % momentos de inercia [kg m^2]
g  = 9.81;                      % gravedad [m/s^2]

cfg.l1 = l1; cfg.l2 = l2;       % se guardan en cfg porque las funciones no ven las variables del script
cfg.f_real = @(x,u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);  % dinámica real dx/dt = f(x,u)
cfg.x0 = [0; 0; 0; 0];          % condición inicial: brazo colgado y en reposo (igual al artículo)

%% ---------------------------- 3. REFERENCIA -----------------------------
% La M de bloque del repositorio de los autores, escalada x2 (su brazo mide 1 m)
% y con el eje y hacia arriba. 301 puntos, uno cada 0.05 s (15 s en total).
S = load('referencia_M_bloque.mat', 'p');        % carga la matriz p (2 x 301) con las posiciones deseadas
cfg.n_pasos = size(S.p, 2) - 1;                  % 300 pasos de simulación
cfg.p_ref = [S.p, repmat(S.p(:,end), 1, cfg.N + 5)];  % se repite el último punto para que el horizonte no se salga
cfg.paso_aprox = 26;            % los primeros 25 pasos (1.25 s) son la aproximación desde colgado: no cuentan en el error

%% ------------------------- 4. DATOS (SOLO GLOBALES) ----------------------
% Cada muestra es una transición (x_k, u_k, x_{k+1}) simulada con la dinámica real.
D = datos_globales(cfg, n_episodios, pasos_ep, v_max, semilla);   % genera los datos
fprintf('Datos globales (semilla %d): %d transiciones\n', semilla, size(D.Xp,2));  % informa cuántas hay

% Datos de validación: globales + demostraciones del PD siguiendo la M
D_val = datos_con_demos(cfg, opd, semilla_val);
fprintf('Datos de validación (semilla %d): %d transiciones (globales + demostraciones)\n', ...
        semilla_val, size(D_val.Xp,2));
if usar_demos_entrenamiento                     % opcional: entrenar también con demostraciones
    D_dem = datos_con_demos(cfg, setfield(opd, 'n_glob', 0), semilla + 2000);   % solo demostraciones
    D.Xp = [D.Xp, D_dem.Xp];  D.Xq = [D.Xq, D_dem.Xq];  D.U = [D.U, D_dem.U];
    fprintf('Entrenamiento con demostraciones: %d transiciones en total\n', size(D.Xp,2));
end

P = posicion_punta(D.Xp, l1, l2);               % posición de la punta en cada muestra (solo para graficar)
Pv = posicion_punta(D_val.Xp, l1, l2);          % y en los datos de validación
figure('Name','Cobertura de datos');            % figura nueva
plot(P(1,:), P(2,:), '.', 'Color', [0.6 0.6 0.6]); hold on;       % puntos visitados por la punta (entrenamiento)
plot(Pv(1,:), Pv(2,:), 'b.', 'MarkerSize', 3);                    % datos de validación
plot(S.p(1,:), S.p(2,:), 'k-', 'LineWidth', 2);                   % la M deseada encima
axis equal; grid on; axis([-2.2 2.2 -2.2 2.2]);                   % ejes iguales y fijos
legend('Entrenamiento', 'Validación', 'Referencia'); title('Posiciones de la punta en los datos');

%% ------------------------- 5. OBSERVABLES -------------------------------
% Base de 10 observables: b(x) = [q1 q2 dq1 dq2 sin(q1) cos(q1) sin(q2) cos(q2) px py]
% (px, py) es la punta: en el artículo la punta es parte del estado medido,
% por eso el costo sobre la punta es LINEAL en z (son las filas 9 y 10).
% Con rho >= 2 se agregan todos los monomios de grado 2..rho de la base
% (escalada a [-1,1], como hacen los autores) y una constante 1.
L_lb = crear_levantamiento(D.Xp, rho_lin_bil, true, l1, l2);   % para K-MPC y K-BMPC (con constante)
L_nl = crear_levantamiento(D.Xp, rho_nmpc,   false, l1, l2);   % para K-NMPC (10 observables, sin constante)
fprintf('Observables: K-MPC/K-BMPC = %d, K-NMPC = %d\n', L_lb.n, L_nl.n);

%% ----------------------- 6. IDENTIFICACIÓN (EDMDc) ----------------------
Zp_lb = levantar(D.Xp, L_lb);  Zq_lb = levantar(D.Xq, L_lb);   % observables antes y después de cada transición
Zp_nl = levantar(D.Xp, L_nl);  Zq_nl = levantar(D.Xq, L_nl);

mdl_lin  = identificar(Zp_lb, Zq_lb, D.U, 'lineal',   lambda); % z+ = A z + B u
mdl_bil  = identificar(Zp_lb, Zq_lb, D.U, 'bilineal', lambda); % z+ = A z + B u + u1 H1 z + u2 H2 z
mdl_nmpc = identificar(Zp_nl, Zq_nl, D.U, 'lineal',   lambda); % modelo lineal que usa el K-NMPC con re-lifting

%% --------------- 6b. PRECISIÓN DE PREDICCIÓN (como la Fig. 2) -----------
% Desde estados de validación se simula cada modelo h pasos en lazo abierto
% con los torques reales y se compara la punta predicha con la real. El
% error se normaliza por el de la "respuesta cero" (suponer que no se mueve):
% 1 = tan malo como no predecir nada, 0 = perfecto.
hs = [1 5 10];                                  % horizontes a evaluar (10 = el horizonte del MPC)
Ep = zeros(3, numel(hs));
for j = 1:numel(hs)
    Ep(1,j) = error_prediccion(mdl_lin,  L_lb, D_val, hs(j), false);  % lineal (en el espacio levantado)
    Ep(2,j) = error_prediccion(mdl_bil,  L_lb, D_val, hs(j), false);  % bilineal
    Ep(3,j) = error_prediccion(mdl_nmpc, L_nl, D_val, hs(j), true);   % K-NMPC (con re-lifting)
end
tabla_pred = array2table(round(Ep,3), 'VariableNames', compose('h_%d', hs), ...
             'RowNames', {sprintf('Lineal (rho=%d)', rho_lin_bil), sprintf('Bilineal (rho=%d)', rho_lin_bil), ...
                          sprintf('Re-lifting (rho=%d)', rho_nmpc)});
disp('Error de predicción de la punta, normalizado (datos de validación cerca de la M):'); disp(tabla_pred);

%% ------------------------- 7. CONTROLADORES -----------------------------
nombres = {'K-MPC (lineal)', 'K-BMPC (bilineal, z0 congelado)', ...
           sprintf('K-BMPC (bilineal, QP %d iter.)', n_iter_bil), 'K-NMPC (re-lifting)'};
res = cell(1,4);                                                 % aquí se guardan los resultados
if correr(1), res{1} = correr_kmpc(mdl_lin, L_lb, cfg, nombres{1}, 1); end          % K-MPC
if correr(2), res{2} = correr_kmpc(mdl_bil, L_lb, cfg, nombres{2}, 1); end          % K-BMPC, 1 QP con z0
if correr(3), res{3} = correr_kmpc(mdl_bil, L_lb, cfg, nombres{3}, n_iter_bil); end % K-BMPC iterado
if correr(4), res{4} = correr_knmpc(mdl_nmpc, L_nl, cfg, nombres{4}); end           % K-NMPC
idx = find(correr);                                              % índices de los que se ejecutaron

%% ------------------- 8. TABLA: ARTÍCULO VS RÉPLICA ----------------------
orig_e = [74.3, 2.03, NaN, 1.92]; % error medio del artículo [cm] (Fig. 4); el iterado no está en el artículo
orig_t = [6.11, 9.6,  NaN, 1160]; % tiempo por paso del artículo [ms] (Fig. 4)
fprintf('\n%-34s %10s %12s %10s %12s   %s\n', 'Controlador', 'e_art[cm]', 'e_réplica[cm]', 't_art[ms]', 't_réplica[ms]', 'Estado');
for j = idx
    r = res{j};                                                   % resultados del controlador j
    if strcmp(r.estado, 'OK'), est = 'OK';                        % terminó la M
    else, est = sprintf('DIVERGE en t = %.2f s (error hasta ahí)', r.n*cfg.T); end
    fprintf('%-34s %10.2f %12.2f %10.2f %12.1f   %s\n', nombres{j}, orig_e(j), r.e_med, orig_t(j), r.t_med, est);
end
fprintf('Alcance: artículo 0.99 m, réplica 2 m. Error relativo [%% del alcance] = e[cm] / alcance[m].\n');

%% ----------------------------- 9. GRÁFICAS ------------------------------
figure('Name','Trazos (como la Fig. 3)', 'Position', [40 100 330*numel(idx) 360]);
for k = 1:numel(idx)
    r = res{idx(k)};                                              % resultados del controlador
    subplot(1, numel(idx), k);                                    % un panel por controlador
    plot(S.p(1,:), S.p(2,:), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 2); hold on;  % referencia
    plot(r.p(1,:), r.p(2,:), 'm-', 'LineWidth', 1.4);             % trazo real de la punta
    plot(0, 0, 'ks', 'MarkerFaceColor', 'k');                     % hombro
    axis equal; grid on; axis([-0.3 2.0 -2.1 0.2]);
    title({nombres{idx(k)}, sprintf('e_{med} = %.1f cm (%s)', r.e_med, r.estado)}, 'FontSize', 9);
end

figure('Name','Métricas (como la Fig. 4)');
e = cellfun(@(r) r.e_med, res(idx));  t = cellfun(@(r) r.t_med, res(idx));   % error y tiempo de cada uno
xb = 1:numel(idx);                                                % posiciones de las barras
yyaxis left;  bar(xb-0.18, e, 0.35); set(gca,'YScale','log'); ylabel('Error medio [cm]');
yyaxis right; bar(xb+0.18, t, 0.35); set(gca,'YScale','log'); ylabel('Tiempo por paso [ms]');
yline(1e3*cfg.T, '--', 'T_s = 50 ms');                            % línea del periodo de muestreo
etiquetas = {'K-MPC','K-BMPC z0','K-BMPC iter','K-NMPC'};
set(gca, 'XTick', xb, 'XTickLabel', etiquetas(idx)); grid on;
title('Error medio y tiempo de cómputo (si diverge: error hasta divergir)');

%% ----------------------------- 10. ANIMACIÓN ----------------------------
if animar
    for j = idx
        animar_controlador(res{j}, nombres{j}, cfg, velocidad);  % una ventana por controlador
    end
end

%% =========================================================================
%                            FUNCIONES LOCALES
%  (en MATLAB las funciones locales deben ir al final del script)
%% =========================================================================

function D = datos_globales(cfg, n_ep, pasos, v_max, semilla)
% Genera transiciones (x_k, u_k, x_{k+1}) con estado inicial y torques aleatorios.
    rng(semilla);                                   % fija la semilla para que los datos sean repetibles
    Xp = zeros(4, n_ep*pasos);                      % reserva memoria: estados antes de cada paso
    Xq = Xp;                                        % estados después de cada paso
    U  = zeros(2, n_ep*pasos);                      % torques aplicados
    cnt = 0;                                        % contador de transiciones guardadas
    for ep = 1:n_ep                                 % para cada episodio...
        x = [rand*2*pi - pi; rand*2*pi - pi; ...    % ángulos aleatorios en [-pi, pi]
             (rand-0.5)*6; (rand-0.5)*6];           % velocidades aleatorias en [-3, 3] rad/s
        for k = 1:pasos                             % ...y para cada paso del episodio
            u  = (2*rand(2,1) - 1) * cfg.u_max;     % torque aleatorio uniforme en [-35, 35]
            xn = rk4(cfg.f_real, cfg.T, x, u);      % simula 0.05 s con Runge-Kutta 4
            if any(abs(xn(3:4)) > v_max), break; end% si se dispara la velocidad, termina el episodio
            cnt = cnt + 1;                          % una transición más
            Xp(:,cnt) = x;  Xq(:,cnt) = xn;  U(:,cnt) = u;   % se guarda
            x = xn;                                 % el estado siguiente es el nuevo estado actual
        end
    end
    D.Xp = Xp(:,1:cnt);  D.Xq = Xq(:,1:cnt);  D.U = U(:,1:cnt);   % se recorta lo no usado
end

function D = datos_con_demos(cfg, op, semilla)
% Datos globales + demostraciones de un PD que sigue la M en ángulos (con
% cinemática inversa), con ruido, ganancias variables, la M un poco
% desplazada y a distinta velocidad. Se usan para VALIDAR (y opcionalmente
% para entrenar).
    rng(semilla);
    T = cfg.T;  t_ref = (0:size(cfg.p_ref,2)-1)*T;          % tiempos de la referencia
    pasos_demo = cfg.n_pasos + 20;
    Xp = zeros(4, op.n_glob*op.pasos_glob + op.n_demo*pasos_demo); Xq = Xp;
    U = zeros(2, size(Xp,2)); cnt = 0;
    for ep = 1:op.n_glob                                    % parte global (igual que datos_globales)
        x = [rand*2*pi - pi; rand*2*pi - pi; (rand-0.5)*6; (rand-0.5)*6];
        for k = 1:op.pasos_glob
            u = (2*rand(2,1) - 1) * cfg.u_max;
            xn = rk4(cfg.f_real, T, x, u);
            if any(abs(xn(3:4)) > op.v_max_glob), break; end
            cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
        end
    end
    for ep = 1:op.n_demo                                    % demostraciones
        Kp  = op.Kp * (1 + op.var_gan*(2*rand - 1));        % ganancias de este episodio
        Kd  = op.Kd * (1 + op.var_gan*(2*rand - 1));
        cd  = sign(rand - 0.5);                             % codo + o - al azar
        sc  = op.escala_t(1) + rand*diff(op.escala_t);      % más rápida o más lenta
        off = (2*rand(2,1) - 1) * op.desplaz;               % M desplazada
        x = [(2*rand(2,1)-1)*0.3; (2*rand(2,1)-1)*0.5];     % cerca de colgado
        q1_prev = [];
        for k = 1:pasos_demo
            tk = min((k-1)*T*sc, t_ref(end));               % instante de la referencia
            p_des = interp1(t_ref, cfg.p_ref', tk)' + off;  % punto deseado de la punta
            q_ref = ik_2eslabones(p_des, cd, q1_prev, cfg.l1, cfg.l2);   % ángulos deseados
            q1_prev = q_ref(1);
            u = Kp .* (q_ref - x(1:2)) - Kd .* x(3:4) + op.ruido*randn(2,1);  % PD + ruido
            u = min(max(u, -cfg.u_max), cfg.u_max);
            xn = rk4(cfg.f_real, T, x, u);
            if any(~isfinite(xn)) || any(abs(xn(3:4)) > op.v_max_demo), break; end
            cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
        end
    end
    D.Xp = Xp(:,1:cnt);  D.Xq = Xq(:,1:cnt);  D.U = U(:,1:cnt);
end

function q = ik_2eslabones(p, codo, q1_prev, l1, l2)
% Cinemática inversa (solo se usa para generar las demostraciones de validación).
    Dk = min(max((p(1)^2 + p(2)^2 - l1^2 - l2^2) / (2*l1*l2), -1), 1);
    q2 = codo * acos(Dk);
    q1 = atan2(p(2), p(1)) - atan2(l2*sin(q2), l1 + l2*cos(q2)) + pi/2;
    if ~isempty(q1_prev), q1 = q1_prev + angle(exp(1i*(q1 - q1_prev))); end
    q = [q1; q2];
end

function e = error_prediccion(mdl, L, Dv, h, relift)
% Error medio de la punta tras h pasos en lazo abierto, normalizado por el
% error de la respuesta cero. relift = true: en cada paso se vuelve a x y se
% recalcula psi(x) (como el K-NMPC); false: se avanza en el espacio levantado.
    K = size(Dv.Xp, 2);  err = [];  err0 = [];
    for j = 1:3:K-h
        if h > 1 && any(vecnorm(Dv.Xq(:, j:j+h-2) - Dv.Xp(:, j+1:j+h-1)) > 1e-9)
            continue;                                       % el tramo no es continuo
        end
        z = levantar(Dv.Xp(:,j), L);
        for i = 0:h-1
            u = Dv.U(:, j+i);
            zn = mdl.A*z + mdl.B*u + u(1)*(mdl.H{1}*z) + u(2)*(mdl.H{2}*z);
            if relift, z = levantar(zn(1:4), L); else, z = zn; end
        end
        p_pred = zn(9:10);                                  % punta predicha por el modelo (filas 9 y 10)
        p_real = posicion_punta(Dv.Xq(:, j+h-1), L.l1, L.l2);
        err(end+1)  = norm(p_pred - p_real);
        err0(end+1) = norm(posicion_punta(Dv.Xp(:,j), L.l1, L.l2) - p_real);
    end
    e = mean(err) / mean(err0);
end

function b = base10(x, l1, l2)
% Los 10 observables base. Funciona con matrices (4 x K) y con símbolos de CasADi.
    q1 = x(1,:);  q2 = x(2,:);                                  % ángulos
    b = [x(1,:); x(2,:); x(3,:); x(4,:); ...                    % el estado (q1, q2, dq1, dq2)
         sin(q1); cos(q1); sin(q2); cos(q2); ...                % senos y cosenos de los ángulos
         l1*sin(q1) + l2*sin(q1+q2); ...                        % px: coordenada x de la punta
         -l1*cos(q1) - l2*cos(q1+q2)];                          % py: coordenada y de la punta
end

function L = crear_levantamiento(X, rho, constante, l1, l2)
% Define el "levantamiento" z = psi(x): base + monomios hasta grado rho (+ constante).
    B = base10(X, l1, l2);                          % base evaluada en todos los datos
    lo = min(B, [], 2);  hi = max(B, [], 2);        % mínimo y máximo de cada observable base
    L.c = (hi + lo)/2;                              % centro de cada observable
    L.s = max((hi - lo)/2, 1e-9);                   % semiancho (para escalar a [-1, 1])
    L.combos = {};                                  % lista de monomios (índices de los factores)
    nb = size(B, 1);                                % 10 observables base
    for d = 2:rho                                   % para cada grado 2, 3, ...
        C = nchoosek(1:(nb+d-1), d) - (0:d-1);      % combinaciones con repetición (ej. [1 1], [1 2], ...)
        for i = 1:size(C,1)
            L.combos{end+1} = C(i,:);               % cada fila es un monomio: producto de esos observables
        end
    end
    L.constante = constante;                        % si se agrega el observable constante 1
    L.l1 = l1;  L.l2 = l2;
    L.n = nb + numel(L.combos) + constante;         % número total de observables
end

function Z = levantar(X, L)
% Calcula z = psi(x) para una o varias columnas de estado.
    B  = base10(X, L.l1, L.l2);                     % 10 observables base (filas 1..10; la punta en 9 y 10)
    Bs = (B - L.c) ./ L.s;                          % base escalada a [-1, 1] (solo para los monomios)
    Z  = B;                                         % los primeros observables son la base sin escalar
    for i = 1:numel(L.combos)                       % se agregan los monomios
        idx = L.combos{i};                          % índices de los factores, ej. [3 7]
        mon = Bs(idx(1),:);                         % primer factor
        for j = 2:numel(idx)
            mon = mon .* Bs(idx(j),:);              % producto con los demás factores
        end
        Z = [Z; mon];                               % nueva fila de observables
    end
    if L.constante
        Z = [Z; ones(1, size(X,2))];                % observable constante 1 (al final)
    end
end

function mdl = identificar(Zp, Zq, U, tipo, lambda)
% Regresión EDMDc: encuentra las matrices que mejor predicen z_{k+1}.
    n = size(Zp,1);  m = size(U,1);                 % número de observables y de entradas
    if strcmp(tipo, 'lineal')
        Phi = [Zp; U];                              % regresores: [z; u]
    else
        Phi = [Zp; U; U(1,:).*Zp; U(2,:).*Zp];      % regresores: [z; u; u1*z; u2*z]
    end
    W = (Zq*Phi') / (Phi*Phi' + lambda*eye(size(Phi,1)));   % mínimos cuadrados regularizados
    mdl.A = W(:, 1:n);                              % matriz A (n x n)
    mdl.B = W(:, n+1:n+m);                          % matriz B (n x 2)
    mdl.H = {zeros(n), zeros(n)};                   % términos bilineales (cero en el lineal)
    if strcmp(tipo, 'bilineal')
        mdl.H{1} = W(:, n+m+(1:n));                 % H1: cómo u1 interactúa con z
        mdl.H{2} = W(:, n+m+n+(1:n));               % H2: cómo u2 interactúa con z
    end
end

function r = correr_kmpc(mdl, L, cfg, nombre, n_iter)
% K-MPC y K-BMPC como un QP. En el bilineal, el término u*H*z se aproxima
% usando un z FIJO en cada paso del horizonte:
%   z+ = A z + B(zb_k) u,   con   B(zb_k) = B + [H1 zb_k, H2 zb_k]
%  - n_iter = 1: zb_k = z0 en todo el horizonte (método de los autores).
%  - n_iter > 1: después del primer QP, zb_k es la trayectoria que predijo
%    el QP anterior, y se vuelve a resolver (QP iterado / SQP).
% En el lineal H = 0, así que B(zb) = B y basta una iteración.
    A = mdl.A;  n = size(A,1);  m = 2;  N = cfg.N;  mN = m*N;
    qd = zeros(n,1);                                % pesos sobre cada observable
    qd(9:10) = cfg.w_punta;                         % la punta (px, py) es lo que importa
    qd(3:4)  = cfg.w_vel;                           % un poco de peso a las velocidades (referencia 0)
    Wq = kron(eye(N), diag(sqrt(qd)));              % raíz de los pesos para todo el horizonte
    Dm = eye(mN) - diag(ones(mN-m,1), -m);          % matriz de diferencias: u_k - u_{k-1}
    lb = -cfg.u_max*ones(mN,1);  ub = -lb;          % límites de torque en todo el horizonte
    opts = optimoptions('quadprog', 'Display', 'off');

    Apot = cell(N+1,1);  Apot{1} = eye(n);          % potencias de A: A^0, A^1, ..., A^N
    for k = 1:N, Apot{k+1} = A*Apot{k}; end
    Phi = cell2mat(Apot(2:end));                    % efecto del estado inicial: [A; A^2; ...; A^N]

    x = cfg.x0;  u_prev = zeros(m,1);               % estado y torque anterior al iniciar
    r = iniciar(cfg);                               % estructura de resultados vacía
    es_lineal = all(mdl.H{1}(:) == 0) && all(mdl.H{2}(:) == 0);
    if es_lineal, n_iter = 1; end                   % en el lineal iterar no cambia nada
    Us = zeros(mN, 1);                              % solución del QP (se reutiliza al iterar)
    for it = 1:cfg.n_pasos                          % lazo de control: un paso cada 0.05 s
        z0 = levantar(x, L);                        % 1) se levanta el estado medido
        Zr = zeros(n, N);                           % 2) referencia en el horizonte:
        Zr(9:10,:) = cfg.p_ref(:, it + (1:N));      %    solo la punta (el resto con peso 0, o 0 en las velocidades)
        tic;                                        % se mide el tiempo de resolver el MPC
        Zb = repmat(z0, 1, N);                      % 3) puntos de linealización: primero z0 en todo el horizonte
        for s = 1:n_iter
            if s > 1                                %    desde la 2.a iteración: trayectoria predicha
                for k = 1:N-1                       %    con el modelo bilineal y los torques del QP anterior
                    uk = Us(m*(k-1)+(1:m));
                    Zb(:,k+1) = A*Zb(:,k) + mdl.B*uk + uk(1)*(mdl.H{1}*Zb(:,k)) + uk(2)*(mdl.H{2}*Zb(:,k));
                end
            end
            Gam = zeros(n*N, mN);                   % 4) efecto de los torques sobre las predicciones
            for j = 1:N                             %    u_{j-1} actúa con B(zb_j) y se propaga con A
                Bj = mdl.B + [mdl.H{1}*Zb(:,j), mdl.H{2}*Zb(:,j)];   % B evaluada en el punto j
                for k = j:N                         %    afecta a z_j, z_{j+1}, ..., z_N
                    Gam(n*(k-1)+(1:n), m*(j-1)+(1:m)) = Apot{k-j+1} * Bj;
                end
            end
            Am = [Wq*Gam; sqrt(cfg.R)*eye(mN); sqrt(cfg.R_du)*Dm];             % 5) costo como mínimos cuadrados
            bv = [Wq*(Zr(:) - Phi*z0); zeros(mN,1); sqrt(cfg.R_du)*[u_prev; zeros(mN-m,1)]];
            Hq = Am'*Am;  Hq = (Hq + Hq')/2;        %    ||Am*U - bv||^2 = U'*Hq*U - 2*bv'*Am*U + cte
            Us = quadprog(2*Hq, -2*Am'*bv, [], [], [], [], lb, ub, [], opts);  % 6) se resuelve el QP
        end
        r.ts(it) = toc;
        u = Us(1:m);                                % 7) se aplica solo el primer torque
        [x, r, seguir] = registrar(x, u, it, cfg, r);   % 8) se simula el robot real y se guarda
        if ~seguir, break; end                      %    si divergió, se detiene
        u_prev = u;
        Us = [Us(m+1:end); Us(end-m+1:end)];        %    solución anterior desplazada un paso (para iterar)
    end
    r = cerrar(r, cfg, nombre);                     % calcula las métricas
end

function r = correr_knmpc(mdl, L, cfg, nombre)
% K-NMPC con re-lifting: en cada paso del horizonte se vuelve al estado
% físico x y se recalculan los observables, así el predictor es no lineal en x:
%   z_{k+1} = A psi(x_k) + B u_k ,   x_{k+1} = filas 1..4 de z_{k+1},   punta = filas 9..10
    import casadi.*
    N = cfg.N;
    xs = SX.sym('x', 4);  us = SX.sym('u', 2);      % variables simbólicas de estado y torque
    zn = mdl.A*levantar(xs, L) + mdl.B*us;          % predicción de Koopman a un paso
    F  = Function('F', {xs, us}, {zn});             % función CasADi: (x, u) -> z siguiente

    X = SX.sym('X', 4, N+1);                        % estados en el horizonte (variables de decisión)
    U = SX.sym('U', 2, N);                          % torques en el horizonte (variables de decisión)
    P = SX.sym('P', 4 + 2*N + 2);                   % parámetros: [x0; referencia de la punta; u_prev]
    x0p = P(1:4);  Pr = reshape(P(5:4+2*N), 2, N);  upp = P(5+2*N:end);

    obj = 0;  gc = X(:,1) - x0p;                    % restricción: el horizonte arranca en el estado medido
    for k = 1:N
        zk = F(X(:,k), U(:,k));                     % observables predichos un paso adelante
        gc = [gc; X(:,k+1) - zk(1:4)];              % re-lifting: el estado siguiente es parte de z
        w  = 1;  if k == N, w = cfg.w_term_nmpc; end% peso terminal
        ep = zk(9:10) - Pr(:,k);                    % error de la punta predicha por el modelo
        ev = zk(3:4);                               % velocidades predichas
        if k == 1, du = U(:,1) - upp; else, du = U(:,k) - U(:,k-1); end
        obj = obj + w*(cfg.w_punta*(ep'*ep) + cfg.w_vel*(ev'*ev)) ...
                  + cfg.R*(U(:,k)'*U(:,k)) + cfg.R_du*(du'*du);   % costo del paso k
    end
    w = [reshape(X, 4*(N+1), 1); reshape(U, 2*N, 1)];             % vector de decisión
    opts = struct('print_time', 0);  opts.ipopt.print_level = 0;  opts.ipopt.max_iter = 300;
    solver = nlpsol('solver', 'ipopt', struct('f',obj, 'x',w, 'g',gc, 'p',P), opts);  % problema no lineal
    iu = 4*(N+1) + 1;  nw = numel(w);               % índice donde empiezan los torques
    lbx = -inf(nw,1);  ubx = inf(nw,1);
    lbx(iu:end) = -cfg.u_max;  ubx(iu:end) = cfg.u_max;          % límites de torque
    lbg = zeros(4*(N+1), 1);                        % todas las restricciones son igualdades (= 0)

    x = cfg.x0;  u_prev = zeros(2,1);
    w0 = [repmat(x, N+1, 1); zeros(2*N, 1)];        % punto inicial para IPOPT
    r = iniciar(cfg);
    for it = 1:cfg.n_pasos
        pr = cfg.p_ref(:, it + (1:N));              % referencia de la punta en el horizonte
        tic;
        sol = solver('x0', w0, 'p', [x; pr(:); u_prev], ...
                     'lbx', lbx, 'ubx', ubx, 'lbg', lbg, 'ubg', lbg);   % resuelve el NMPC
        r.ts(it) = toc;
        ws = full(sol.x);                           % solución numérica
        Xs = reshape(ws(1:iu-1), 4, N+1);  Us = reshape(ws(iu:end), 2, N);
        u = Us(:,1);                                % primer torque
        [x, r, seguir] = registrar(x, u, it, cfg, r);
        if ~seguir, break; end
        u_prev = u;
        w0 = [reshape([Xs(:,2:end), Xs(:,end)], [], 1); ...       % arranque en caliente:
              reshape([Us(:,2:end), Us(:,end)], [], 1)];          % la solución anterior desplazada un paso
    end
    r = cerrar(r, cfg, nombre);
end

function r = iniciar(cfg)
% Estructura de resultados vacía.
    n = cfg.n_pasos;
    r.x = nan(4,n);  r.u = nan(2,n);  r.p = nan(2,n);  r.ts = nan(1,n);
    r.n = n;  r.estado = 'OK';
end

function [x, r, seguir] = registrar(x, u, it, cfg, r)
% Simula un paso del robot REAL con el torque elegido y guarda el resultado.
    x = rk4(cfg.f_real, cfg.T, x, u);               % la planta real (no el modelo)
    seguir = all(isfinite(x)) && all(abs(x(3:4)) <= 50);   % si |dq| > 50 rad/s se considera divergido
    if ~seguir, r.estado = 'DIVERGE'; r.n = it - 1; return; end
    r.x(:,it) = x;  r.u(:,it) = u;
    r.p(:,it) = posicion_punta(x, cfg.l1, cfg.l2);  % posición de la punta tras el paso
end

function r = cerrar(r, cfg, nombre)
% Recorta los resultados y calcula las métricas del artículo.
    k = 1:r.n;
    r.x = r.x(:,k);  r.u = r.u(:,k);  r.p = r.p(:,k);  r.ts = r.ts(k);
    r.err = vecnorm(r.p - cfg.p_ref(:, k+1));       % distancia punta real - punta deseada en cada paso
    ef = r.err(cfg.paso_aprox:end);                 % sin el tramo de aproximación
    if isempty(ef), ef = NaN; end
    r.e_med = 100*mean(ef);  r.e_max = 100*max(ef); % error medio y máximo [cm]
    r.t_med = 1e3*mean(r.ts, 'omitnan');            % tiempo medio por paso [ms]
    fprintf('%-34s error medio %.2f cm, máx %.1f cm, %.1f ms/paso (%s)\n', ...
            nombre, r.e_med, r.e_max, r.t_med, r.estado);
end

function animar_controlador(r, nombre, cfg, velocidad)
% Reproduce la corrida en una ventana: péndulo, trazo y referencia.
    figure('Name', ['Animación: ' nombre], 'Color', 'w', 'Visible', 'on', 'Position', [100 100 560 560]);
    ax = axes;  hold(ax,'on');  grid(ax,'on');  axis(ax,'equal');  axis(ax, [-2.15 2.15 -2.15 2.15]);
    plot(ax, cfg.p_ref(1,1:cfg.n_pasos+1), cfg.p_ref(2,1:cfg.n_pasos+1), '--', 'Color', [0.65 0.65 0.65]);
    hT = plot(ax, nan, nan, 'm-', 'LineWidth', 2);              % trazo de la punta
    h1 = plot(ax, [0 0], [0 0], 'b-', 'LineWidth', 4);          % eslabón 1
    h2 = plot(ax, [0 0], [0 0], 'r-', 'LineWidth', 4);          % eslabón 2
    hR = plot(ax, 0, 0, 'g+', 'MarkerSize', 14, 'LineWidth', 2);% punto de referencia
    plot(ax, 0, 0, 'ks', 'MarkerFaceColor', 'k');               % hombro
    hTit = title(ax, nombre);
    for k = 1:r.n
        t0 = tic;
        x = r.x(:,k);  X1 = cfg.l1*sin(x(1));  Y1 = -cfg.l1*cos(x(1));   % posición del codo
        set(h1, 'XData', [0 X1], 'YData', [0 Y1]);
        set(h2, 'XData', [X1 r.p(1,k)], 'YData', [Y1 r.p(2,k)]);
        set(hT, 'XData', r.p(1,1:k), 'YData', r.p(2,1:k));
        set(hR, 'XData', cfg.p_ref(1,k+1), 'YData', cfg.p_ref(2,k+1));
        set(hTit, 'String', {nombre, sprintf('t = %.2f s', k*cfg.T)});
        drawnow;
        pause(max(0, cfg.T/velocidad - toc(t0)));   % aproximadamente tiempo real
    end
    if strcmp(r.estado, 'DIVERGE')
        set(hTit, 'String', {nombre, sprintf('DIVERGIÓ en t = %.2f s', r.n*cfg.T)}, 'Color', 'r');
    end
end

function P = posicion_punta(X, l1, l2)
% Posición de la punta para una o varias columnas de estado.
    P = [l1*sin(X(1,:)) + l2*sin(X(1,:)+X(2,:)); -l1*cos(X(1,:)) - l2*cos(X(1,:)+X(2,:))];
end

function xn = rk4(f, dt, x, u)
% Integrador Runge-Kutta de 4.º orden (torque constante durante el paso).
    k1 = f(x, u);
    k2 = f(x + 0.5*dt*k1, u);
    k3 = f(x + 0.5*dt*k2, u);
    k4 = f(x + dt*k3, u);
    xn = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end

function dx = dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g)
% Dinámica del robot: M(q) ddq + C(q,dq) dq + G(q) = tau.
    q1 = x(1); q2 = x(2); dq1 = x(3); dq2 = x(4);
    h1 = m1*lc1^2 + m2*(l1^2 + lc2^2 + 2*l1*lc2*cos(q2)) + I1 + I2;  % elementos de la matriz de inercia
    h2 = m2*(lc2^2 + l1*lc2*cos(q2)) + I2;
    h3 = m2*lc2^2 + I2;
    M  = [h1, h2; h2, h3];                                          % matriz de inercia
    p2 = m2*l1*lc2*sin(q2);
    C  = [-2*p2*dq2, -p2*dq2; p2*dq1, 0];                           % Coriolis y centrífuga
    G  = [(m1*lc1 + m2*l1)*g*sin(q1) + m2*lc2*g*sin(q1+q2); ...     % gravedad
          m2*lc2*g*sin(q1+q2)];
    ddq = M \ (u - C*[dq1; dq2] - G);                               % aceleraciones angulares
    dx = [dq1; dq2; ddq];                                           % derivada del estado
end
