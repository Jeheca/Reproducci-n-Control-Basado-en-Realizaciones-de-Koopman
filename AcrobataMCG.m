
% ACROBOT - MODELO DE MATRICES (M, C, G) - VERSIÓN CAÓTICA

clear; clc; close all;

% 1. PARÁMETROS 
p.m1 = 1; p.m2 = 1; 
p.l1 = 1; p.l2 = 1;
p.lc1 = 0.5; p.lc2 = 0.5; 
p.I1 = 0.1;  p.I2 = 0.1;  
p.g = 9.81;

% 2. CONDICIONES INICIALES 
% [q1; q2; dq1; dq2] 
x0 = [pi/2; 0; pi/8; 0]; 

% 3.TIEMPO 
tspan = [0 50]; 

% 4. SIMULACIÓN (u=0, caída libre)
u = 0; 
[t, x] = ode45(@(t,x) acrobot_dinamica(t, x, p, u), tspan, x0);

% 5. GRAFICAR ÁNGULOS
figure;
plot(t, x(:,1)*180/pi, 'b', t, x(:,2)*180/pi, 'r', 'LineWidth', 1.5);
grid on; legend('q1 (Hombro)', 'q2 (Codo)');
xlabel('Tiempo (s)'); ylabel('Ángulo (grados)');
title('Gráfica ángulo vs Tiempo del Acrobot');
axis([0 50 -1500 1500]); 

% FUNCIÓN 
function dxdt = acrobot_dinamica(t, x, p, u)
  
    q1 = x(1); q2 = x(2);
    dq1 = x(3); dq2 = x(4);
    dq = [dq1; dq2];
    
    s1 = sin(q1); c2 = cos(q2);
    s2 = sin(q2); s12 = sin(q1+q2);
    
    h1 = p.m1*p.lc1^2 + p.m2*(p.l1^2 + p.lc2^2 + 2*p.l1*p.lc2*c2) + p.I1 + p.I2;
    h2 = p.m2*(p.lc2^2 + p.l1*p.lc2*c2) + p.I2;
    h3 = p.m2*p.lc2^2 + p.I2;
    M = [h1, h2; 
         h2, h3];
    
    phi2 = p.m2*p.l1*p.lc2*s2;
    C = [-2*phi2*dq2, -phi2*dq2;
          phi2*dq1,    0];
      
    g1 = (p.m1*p.lc1 + p.m2*p.l1)*p.g*s1 + p.m2*p.lc2*p.g*s12;
    g2 = p.m2*p.lc2*p.g*s12;
    G = [g1; g2];
    
    B = [0; 1]; 
    Tau = B * u;
    
    ddq = M \ (Tau - C*dq  - G);
    
    dxdt = [dq; ddq];
end

% Simulación
L1 = 1; 
L2 = 1;

figure('Name', 'Simulación del Acróbata');
hold on; grid on;
% El rango debe ser L1 + L2 para que no se salga de la pantalla
limit = L1 + L2 + 0.5;
axis([-limit limit -limit limit]);
axis square;

brazo1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);  % Hombro a Codo
brazo2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);  %Codo a Punta
articulacion = plot(0, 0, 'ko', 'MarkerFaceColor', 'r');
punta = plot(0, 0, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'k');

% 3. Bucle de Animación
for i = 1:length(t)
    x1 = L1 * sin(x(i,1));
    y1 = -L1 * cos(x(i,1));

    x2 = x1 + L2 * sin(x(i,1) + x(i,2));
    y2 = y1 - L2 * cos(x(i,1) + x(i,2));
    
    set(brazo1, 'XData', [0 x1], 'YData', [0 y1]);
    set(brazo2, 'XData', [x1 x2], 'YData', [y1 y2]);
    set(articulacion, 'XData', x1, 'YData', y1);
    set(punta, 'XData', x2, 'YData', y2);
    
    drawnow;
end