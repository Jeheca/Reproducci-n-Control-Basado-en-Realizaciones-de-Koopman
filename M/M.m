
clear; clc;

TF = 15.0;
T  = 0.05;
t  = 0:T:TF;
N_pts = length(t); % 301 puntos

% 1. Vértices del contorno de la "Block M" adaptada al brazo (alcance 2 m)
% Coordenadas cartesianas [x; y] del perímetro de la figura
vertices_M = [
    0.30, -0.35;   % Inicio esquina inferior izquierda
    0.30,  0.45;   % Pata izquierda exterior hacia arriba
    0.70,  0.45;   % Hombro superior izquierdo
    0.70,  0.15;   % Borde interior izquierdo
    0.90,  0.15;   % Valle central interior
    1.10,  0.15;   % Borde interior derecho
    1.10,  0.45;   % Hombro superior derecho
    1.50,  0.45;   % Pata derecha exterior arriba
    1.50, -0.35;   % Pata derecha exterior abajo
    1.25, -0.35;   % Base pata derecha exterior
    1.25, -0.05;   % Hueco interior derecho abajo
    1.05, -0.05;   % Hueco central
    1.05, -0.35;   % Base central
    0.75, -0.35;   % Base central izquierda
    0.75, -0.05;   % Hueco interior izquierdo abajo
    0.55, -0.05;   % Borde inferior izquierdo
    0.55, -0.35;   % Base pata izquierda exterior
    0.30, -0.35    % Cierre del ciclo
]';

% Centrar y escalar la letra en la zona de trabajo del brazo (y en [-1.4, -0.4])
p_figura_x = vertices_M(1, :);
p_figura_y = vertices_M(2, :) - 1.0; 

% 2. Muestreo temporal a lo largo del contorno (1.25 s a 15 s)
n_aprox = round(1.25 / T);         % 25 pasos para aproximación
n_trazo = N_pts - n_aprox;          % 276 pasos sobre el contorno

% Interpolación de la figura a velocidad constante
distancias = [0, cumsum(hypot(diff(p_figura_x), diff(p_figura_y)))];
s_fig = linspace(0, distancias(end), n_trazo);
px_trazo = interp1(distancias, p_figura_x, s_fig, 'pchip');
py_trazo = interp1(distancias, p_figura_y, s_fig, 'pchip');

% 3. Trayectoria de aproximación suave desde reposo colgado [0; -2]
px_aprox = linspace(0, px_trazo(1), n_aprox);
py_aprox = linspace(-2.0, py_trazo(1), n_aprox);

% 4. Vector final p = [x; y] de 2 x 301
p = [ [px_aprox, px_trazo]; ...
      [py_aprox, py_trazo] ];

fuente = 'Bruder et al. 2021, roahmlab/koopman-realizations, blockM adaptada';

% 5. Guardar el archivo .mat con formato nativo
save('referencia_M_bloque.mat', 't', 'p', 'fuente');
fprintf('Archivo "referencia_M_bloque.mat" generado exitosamente (%d puntos, %.2f s).\n', size(p,2), t(end));

% Verificación gráfica
figure('Name', 'Trayectoria Reconstruida: Block M');
plot(p(1, 1:n_aprox), p(2, 1:n_aprox), 'b--', 'LineWidth', 1.2); hold on; grid on;
plot(p(1, n_aprox+1:end), p(2, n_aprox+1:end), 'm-', 'LineWidth', 1.8);
plot(0, 0, 'ko', 'MarkerFaceColor', 'k');
plot(0, -2, 'ro', 'MarkerFaceColor', 'r');
axis equal; axis([-0.5 2.0 -2.2 0.5]);
legend('Aproximación (0 a 1.25s)', 'Contorno Block M (1.25 a 15s)', 'Hombro (0,0)', 'Inicio colgado');
title('Referencia Cartesiana p(t) de la punta');