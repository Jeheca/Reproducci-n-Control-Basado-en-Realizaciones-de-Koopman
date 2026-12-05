
clear all; close all; clc;


forma = 'M';          % 'rectangulo' | 'M'
archivo_datos = sprintf('datos_trayectoria_%s.mat', forma);

n_glob = 400; pasos_glob = 40; v_max_glob = 10;
n_demo = 40;  v_max_demo = 15;
Kp_base = [60; 40];  Kd_base = [12; 8];
var_gan = 0.3;         % ganancias base*(1 ± 0.3)
ruido_demo = 5;        % [N·m]
escala_t = [0.8, 1.3]; % la figura se recorre entre 0.8x y 1.3x de velocidad
desplaz  = 0.15;       % [m] desplazamiento aleatorio de la figura

T = 0.05; u_max = 35;
m1 = 1; m2 = 1; l1 = 1; l2 = 1; lc1 = 0.5; lc2 = 0.5; I1 = 0.1; I2 = 0.1; g = 9.81;
f_real = @(x, u) dyn_2links(x, u, m1, m2, l1, l2, lc1, lc2, I1, I2, g);

tray = trayectoria_referencia(forma, T, 1, l1, l2);
pasos_demo = round(tray.TF / T) + 20;

rng(1);

% DATOS GLOBALES 
D_glob = struct('Xp', [], 'Xq', [], 'U', []);
Xp = zeros(4, n_glob*pasos_glob); Xq = Xp; U = zeros(2, n_glob*pasos_glob); cnt = 0;
for ep = 1:n_glob
    x = [rand*2*pi - pi; rand*2*pi - pi; (rand-0.5)*6; (rand-0.5)*6];
    for k = 1:pasos_glob
        u = (2*rand(2,1) - 1) * u_max;
        xn = rk4(f_real, T, x, u);
        if any(abs(xn(3:4)) > v_max_glob), break; end
        cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
    end
end
D_glob.Xp = Xp(:,1:cnt); D_glob.Xq = Xq(:,1:cnt); D_glob.U = U(:,1:cnt);

% DEMOSTRACIONES: PD SIGUIENDO LA FIGURA
Xp = zeros(4, n_demo*pasos_demo); Xq = Xp; U = zeros(2, n_demo*pasos_demo); cnt = 0;
for ep = 1:n_demo
    Kp   = Kp_base * (1 + var_gan*(2*rand - 1));
    Kd   = Kd_base * (1 + var_gan*(2*rand - 1));
    codo = sign(rand - 0.5);                         % a veces codo +, a veces -
    sc   = escala_t(1) + rand*diff(escala_t);
    off  = (2*rand(2,1) - 1) * desplaz;
    x = [(2*rand(2,1)-1)*0.3; (2*rand(2,1)-1)*0.5];  % cerca de colgado
    q1_prev = [];
    for k = 1:pasos_demo
        q_ref = tray.ik(tray.pos((k-1)*T*sc) + off, codo, q1_prev);
        q1_prev = q_ref(1);
        u = Kp .* (q_ref - x(1:2)) - Kd .* x(3:4) + ruido_demo*randn(2,1);
        u = min(max(u, -u_max), u_max);
        xn = rk4(f_real, T, x, u);
        if any(~isfinite(xn)) || any(abs(xn(3:4)) > v_max_demo), break; end
        cnt = cnt + 1; Xp(:,cnt) = x; Xq(:,cnt) = xn; U(:,cnt) = u; x = xn;
    end
end
D_demo.Xp = Xp(:,1:cnt); D_demo.Xq = Xq(:,1:cnt); D_demo.U = U(:,1:cnt);

% UNIR Y GUARDAR
D.Xp = [D_glob.Xp, D_demo.Xp];
D.Xq = [D_glob.Xq, D_demo.Xq];
D.U  = [D_glob.U,  D_demo.U];
save(archivo_datos, 'D');
fprintf('Globales: %d | Demostraciones: %d | Total: %d muestras -> %s\n', ...
        size(D_glob.Xp,2), size(D_demo.Xp,2), size(D.Xp,2), archivo_datos);

% COBERTURA EN EL PLANO (posición de la punta) 
punta = @(X) [l1*sin(X(1,:)) + l2*sin(X(1,:)+X(2,:)); ...
              -l1*cos(X(1,:)) - l2*cos(X(1,:)+X(2,:))];
Pg = punta(D_glob.Xp); Pd = punta(D_demo.Xp);
figure('Name', 'Cobertura de datos (punta)');
hold on; grid on; axis equal; axis([-2.2 2.2 -2.2 2.2]);
plot(Pg(1,:), Pg(2,:), '.', 'Color', [0.75 0.75 0.75]);
plot(Pd(1,:), Pd(2,:), 'r.');
plot(tray.p(1,:), tray.p(2,:), 'k-', 'LineWidth', 2);
legend('Globales', 'Demostraciones', 'Figura deseada', 'Location', 'bestoutside');
title(['Datos alrededor de la figura: ', forma]);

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
