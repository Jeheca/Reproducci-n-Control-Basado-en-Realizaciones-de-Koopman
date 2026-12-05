% Añadir CasADi al path e importar
%addpath('C:\Users\Jehec\OneDrive\Documentos\casadi');
import casadi.*;

% Definir variables simbólicas
x = SX.sym('x'); % SX es el tipo de dato para matrices simbólicas
obj = exp(0.2*x)*sin(x); 

% Definir el problema NLP 
g = []; % Restricciones vacías
p = []; % Parámetros vacíos 

OPT_variables = x;
nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', g, 'p', p); 

% Configurar el solver (IPOPT)
opts = struct;
opts.ipopt.max_iter = 1000; 
opts.ipopt.print_level = 3; 
opts.print_time = 0; 
opts.ipopt.acceptable_tol =1e-8; 
opts.ipopt.acceptable_obj_change_tol =1e-6;

solver = nlpsol('solver', 'ipopt', nlp_prob, opts); 

% Resolver
args = struct; 
args.lbx = 0; 
args.ubx = 4*pi;   
args.lbg = -inf;  
args.ubg = inf; 

args.p = [];
args.x0 = 4;  % Estimación inicial 

sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p); 
x_sol = full(sol.x)
min_value = full(sol.f)