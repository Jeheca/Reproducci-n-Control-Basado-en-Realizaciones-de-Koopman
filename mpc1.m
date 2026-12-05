% Añadir CasADi al path e importar
%addpath('C:\Users\Jehec\OneDrive\Documentos\casadi');
import casadi.*;

% Definir variables simbólicas
x = SX.sym('x'); % SX es el tipo de dato para matrices simbólicas
objective = x^2 - 6*x + 13; 

% Definir el problema NLP 
g = []; % Restricciones vacías
p = []; % Parámetros vacíos 
nlp_prob = struct('f', objective, 'x', x, 'g', g, 'p', p); 

% Configurar el solver (IPOPT)
opts = struct;
opts.ipopt.max_iter = 100; 
opts.ipopt.print_level = 0; 
opts.print_time = 0; 
opts.ipopt.acceptable_tol =1e-8; 
opts.ipopt.acceptable_obj_change_tol =1e-6;
solver = nlpsol('solver', 'ipopt', nlp_prob, opts); 

% Resolver
args = struct; % Límites no definidos 
args.lbx = -inf; 
args.ubx = inf;   
args.lbg = -inf;  
args.ubg = inf; 

args.p = [];
args.x0 = -0.5;  % Estimación inicial 

sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p); 
x_sol = full(sol.x)
min_value = full(sol.f)