% ================================
% PÉNDULO SIMPLE - SIMULACIÓN
% ================================

clear; clc; close all; % Limpia variables, consola y cierra figuras

% ================================
% 1. PARÁMETROS DEL SISTEMA
% ================================
m = 1;      % Masa del péndulo (kg)
l = 1;      % Longitud de la cuerda (m)
g = 9.81;   % Aceleración de la gravedad (m/s^2)
B = 0.1;    % Coeficiente de fricción (resistencia al movimiento)
T = 0;      % Torque externo aplicado (0 = sin fuerza externa)

% ================================
% 2. CONDICIONES INICIALES
% ================================
% x(1) = theta (ángulo)
% x(2) = omega (velocidad angular)

x0 = [30*pi/180; 0];
% 30*pi/180 → convierte 30 grados a radianes
% 0 → velocidad angular inicial (el péndulo empieza desde reposo)

% ================================
% 3. TIEMPO DE SIMULACIÓN
% ================================
tspan = [0 60];
% Simulación desde t = 0 hasta t = 60 segundos

% ================================
% 4. RESOLVER ECUACIÓN DIFERENCIAL
% ================================
% ode45 resuelve el sistema:
%
% x(1)' = x(2)  → velocidad angular
% x(2)' = (T - m*g*l*sin(x(1)) - B*x(2)) / (m*l^2)
%
% donde:
%   sin(x(1)) → efecto de la gravedad
%   B*x(2)    → fricción
%   T         → torque externo

[t, x] = ode45(@(t,x) [ ...
    x(2); ... % d(theta)/dt = omega
    (T - m*g*l*sin(x(1)) - B*x(2))/(m*l^2) ... % d(omega)/dt = aceleración angular
], tspan, x0);

% ================================
% 5. PROCESAR RESULTADOS
% ================================
theta_grados = x(:,1) * 180/pi;
% Convierte el ángulo de radianes a grados

omega = x(:,2);
% Velocidad angular (rad/s)

% ================================
% 6. GRAFICAR RESULTADOS
% ================================
figure;

plot(t, theta_grados, 'b-', 'LineWidth', 1.5);
% t → eje X (tiempo)
% theta_grados → eje Y (ángulo del péndulo)

grid on;
xlabel('Tiempo (s)');
ylabel('Ángulo (grados)');
title('Péndulo Simple');

% ================================
% INTERPRETACIÓN DE LA GRÁFICA
% ================================
% - La curva muestra cómo oscila el péndulo en el tiempo
% - Debido a la fricción (B = 0.1), la amplitud disminuye
% - Eventualmente el péndulo se detiene (equilibrio en 0°)
