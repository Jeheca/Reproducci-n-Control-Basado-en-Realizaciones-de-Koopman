
clear all; close all; clc;


archivo_datos = 'datos_koopman_2eslabones.mat';
fusionar_con_existente = false;  

n_glob = 400;  pasos_glob = 40;  v_max_glob = 10;
n_top  = 300;  pasos_top  = 20;  v_max_top  = 6;
n_demo = 30;   pasos_demo = 160; v_max_demo = 15;

Kp_base   = [40; 24];   % ganancias del PD experto (hombro; codo)
Kd_base   = [10; 6];
var_gan   = 0.3;        % cada demostración usa ganancias base*(1 ± 0.3)
ruido_demo = 5;         % [N·m] ruido sumado al torque del experto

T = 0.05; u_max = 35;
xs = [pi; 0; 0; 0];
m1 = 1; m2 = 1; l1 = 1; l2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
f_real = @(x, u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);

rng(1);

% DATOS GLOBALES 
politica_aleatoria = @(x) (2*rand(2,1) - 1) * u_max;
D_glob = recolectar(f_real, T, u_max, n_glob, pasos_glob, v_max_glob, ...
    @() [rand*2*pi - pi; rand*2*pi - pi; (rand-0.5)*6; (rand-0.5)*6], ...
    @() politica_aleatoria);

% DATOS ALREDEDOR DE LA VERTICAL
D_top = recolectar(f_real, T, u_max, n_top, pasos_top, v_max_top, ...
    @() xs + [(2*rand(2,1)-1)*0.6; (2*rand(2,1)-1)*1.0], ...
    @() politica_aleatoria);

% PD SATURADO
crear_experto = @() crear_pd(Kp_base, Kd_base, var_gan, ruido_demo, xs);
D_demo = recolectar(f_real, T, u_max, n_demo, pasos_demo, v_max_demo, ...
    @() [(2*rand(2,1)-1)*0.5; (2*rand(2,1)-1)*1.0], ...
    crear_experto);

% UNIR Y GUARDAR
D = unir_datos(unir_datos(D_glob, D_top), D_demo);
if fusionar_con_existente && isfile(archivo_datos)
    S = load(archivo_datos, 'D');
    D = unir_datos(S.D, D);
end
save(archivo_datos, 'D');

fprintf('Globales: %d | Vertical: %d | Demostraciones: %d | Total: %d muestras\n', ...
        size(D_glob.Xp,2), size(D_top.Xp,2), size(D_demo.Xp,2), size(D.Xp,2));
fprintf('Guardado en %s\n', archivo_datos);

% --- COBERTURA DEL CONJUNTO DE DATOS ---
envolver = @(a) mod(a + pi, 2*pi) - pi;   % ángulo en [-pi, pi)
figure('Name', 'Cobertura de datos');
hold on; grid on;
plot(envolver(D_glob.Xp(1,:))*180/pi, envolver(D_glob.Xp(2,:))*180/pi, '.', 'Color', [0.7 0.7 0.7]);
plot(envolver(D_top.Xp(1,:))*180/pi,  envolver(D_top.Xp(2,:))*180/pi,  'b.');
plot(envolver(D_demo.Xp(1,:))*180/pi, envolver(D_demo.Xp(2,:))*180/pi, 'r.');
plot([-180 180], [0 0], 'k:'); plot(180, 0, 'g+', 'MarkerSize', 14, 'LineWidth', 2);
plot(-180, 0, 'g+', 'MarkerSize', 14, 'LineWidth', 2);
xlabel('q1 [deg] (\pm180 = vertical)'); ylabel('q2 [deg]');
legend('Globales', 'Vertical', 'Demostraciones', 'Location', 'bestoutside');
title('Estados visitados en el conjunto de datos');


%  FUNCIONES LOCALES
function D = recolectar(f_real, T, u_max, n_ep, pasos, v_max, x0_fun, crear_politica)
    % crear_politica() devuelve una función u = pol(x) para cada episodio
    Xp = zeros(4, n_ep*pasos); Xq = Xp; U = zeros(2, n_ep*pasos); cnt = 0;
    for ep = 1:n_ep
        x = x0_fun();
        pol = crear_politica();
        for k = 1:pasos
            u = min(max(pol(x), -u_max), u_max);
            xn = rk4(f_real, T, x, u);
            if any(~isfinite(xn)) || any(abs(xn(3:4)) > v_max), break; end
            cnt = cnt + 1;
            Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u;
            x = xn;
        end
    end
    D.Xp = Xp(:,1:cnt); D.Xq = Xq(:,1:cnt); D.U = U(:,1:cnt);
end

function pol = crear_pd(Kp_base, Kd_base, var_gan, ruido, xs)
    Kp = Kp_base * (1 + var_gan*(2*rand - 1));
    Kd = Kd_base * (1 + var_gan*(2*rand - 1));
    pol = @(x) Kp .* (xs(1:2) - x(1:2)) - Kd .* x(3:4) + ruido*randn(2,1);
end

function D = unir_datos(D1, D2)
    D.Xp = [D1.Xp, D2.Xp]; D.Xq = [D1.Xq, D2.Xq]; D.U = [D1.U, D2.U];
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
    C_mat = [-2*phi2*dq2, -phi2*dq2;
              phi2*dq1,    0];

    g1 = (m1*lc1 + m2*l1)*g*s1 + m2*lc2*g*s12;
    g2 = m2*lc2*g*s12;
    G_vec = [g1; g2];

    accel = M \ (u - C_mat*[dq1; dq2] - G_vec);
    dx = [dq1; dq2; accel(1); accel(2)];
end