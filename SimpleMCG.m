% PÉNDULO SIMPLE - MODELO DE MATRICES (M, C, G)

clear; clc; close all;

% 1. PARÁMETROS DEL SISTEMA
m = 1;      
l = 5;      
g = 9.81;   
b = 1;    % Fricción 
u = 0;      % Torque 

% 2. CONDICIONES INICIALES 
% x = [q; dq] -> [posición; velocidad]
x0 = [pi/6; 0]; 

% 3. TIEMPO DE SIMULACIÓN
tspan = [0 150];

% 4. SIMULACIÓN CON ODE45
[t, x] = ode45(@(t,x) pendulo_dinamica(t, x, m, l, g, b, u), tspan, x0);

% 5. GRAFICAR
figure;
subplot(2,1,1);
plot(t, x(:,1)*180/pi, 'LineWidth', 1.5); grid on;
ylabel('Ángulo (deg)'); title('Gráfica Velocidad y Ángulo');

subplot(2,1,2);
plot(t, x(:,2), 'r', 'LineWidth', 1.5); grid on;
ylabel('Velocidad (rad/s)'); xlabel('Tiempo (s)');

% FUNCIÓN DE DINÁMICA
function dxdt = pendulo_dinamica(t, x, m, l, g, b, u)
    
    q = x(1);    % ángulo (theta)
    dq = x(2);   % velocidad (omega)

    M = m * l^2; %M(q)   
    C = b;  % C(q, dq)
    G = m * g * l * sin(q); % G(q)
    
    % --- ESPACIO DE ESTADOS ---
    % La ecuación Simple: M*ddq + C*dq + G = u
       ddq = M \ (u - C*dq - G);
    
    % Retornamos la derivada del estado: [velocidad; aceleración]
    dxdt = [dq; ddq];
end

% Parámetros de la animación
L = 5; 
figure;
hold on; grid on;
axis([-5 5 -6 3]); 
axis square; title('Simulación Péndulo');

cuerda = plot([0 0], [0 0], 'k-', 'LineWidth', 2); 
masa = plot(0, 0, 'ro', 'MarkerSize', 20, 'MarkerFaceColor', 'r');

% Bucle de animación
for i = 1:length(t)
    posX = L * sin(x(i,1));
    posY = -L * cos(x(i,1));
    
    set(cuerda, 'XData', [0 posX], 'YData', [0 posY]);
    set(masa, 'XData', posX, 'YData', posY);
    
    drawnow;
end