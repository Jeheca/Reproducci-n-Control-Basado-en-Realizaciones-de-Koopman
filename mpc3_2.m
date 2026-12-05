clear all
close all
clc

x = [0, 45, 90, 135, 180];
y = [667, 661, 757, 871, 1210];


line_width = 1.5; 
fontsize_labels = 15;
set(0, 'DefaultAxesFontName', 'Times New Roman')
set(0, 'DefaultAxesFontSize', fontsize_labels)

import casadi.*;
m = SX.sym('m'); % Pendiente (slope)
c = SX.sym('c'); % Intersección (intercept)


obj = 0; 
for i = 1:length(x)
    obj = obj + (y(i) - (m*x(i) + c))^2; 
end

g = [];
p = [];
OPT_variables = [m, c];

nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', g, 'p', p); 

opts = struct;
opts.ipopt.max_iter = 1000; 
opts.ipopt.print_level = 0; 
opts.print_time = 0; 
opts.ipopt.acceptable_tol = 1e-8; 

solver = nlpsol('solver', 'ipopt', nlp_prob, opts); 

args = struct; 
args.lbx = -inf; 
args.ubx = inf;   
args.lbg = -inf;  
args.ubg = inf; 
args.p = [];
args.x0 = [0.5, 1]; 

sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p); 

x_sol = full(sol.x);
m_sol = x_sol(1);
c_sol = x_sol(2);
min_value = full(sol.f);

fprintf('Resultados finales:\n m = %.4f\n c = %.4f\n Costo mínimo = %.4f\n', m_sol, c_sol, min_value);

% VISUALIZACIÓN 1
figure(1)
plot(x, y, 'squareb', 'MarkerFaceColor', 'b', 'LineWidth', line_width); hold on
x_line = 0:1:180;
y_line = m_sol * x_line + c_sol;
plot(x_line, y_line, '-k', 'LineWidth', line_width);
xlabel('x')
ylabel('y')
grid on
legend('Data points', sprintf('y = %.2f \cdot x + %.2f', m_sol, c_sol))
title('Ajuste Lineal con CasADi')

% VISUALIZACIÓN 2
obj_fun = Function('obj_fun', {m, c}, {obj});

m_range = -1:0.2:6;      
c_range = 400:10:800; 

[mm, cc] = meshgrid(m_range, c_range);

obj_plot_data = zeros(size(mm));

% Evaluamos la función en cada punto de la malla
for n = 1:size(mm, 1)
    for k = 1:size(mm, 2)
        obj_plot_data(n, k) = full(obj_fun(mm(n, k), cc(n, k)));
    end
end

figure(2)
surf(mm, cc, obj_plot_data); hold on
% Dibujamos el punto óptimo encontrado por el solver en la superficie
plot3(m_sol, c_sol, min_value, 'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r')
xlabel('m')
ylabel('c')
zlabel('\phi')

box on
ax = gca;
ax.BoxStyle = 'full';
