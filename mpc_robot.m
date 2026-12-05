%addpath('C:\Users\Jehec\OneDrive\Documentos\casadi');
import casadi.*;

%Definición del modelo cinemático
T = 0.2; % Tiempo de muestreo 
N = 3;   % Horizonte de predicción 
rob_diam = 0.3;

v_max = 0.6; v_min = -v_max;
omega_max = pi/4; omega_min = -omega_max;

x = SX.sym('x'); y = SX.sym('y'); theta = SX.sym('theta');
states = [x; y; theta]; n_states = length(states);

v = SX.sym('v'); omega = SX.sym('omega');
controls = [v; omega]; n_controls = length(controls);

% Modelo: x_punto = f(x, u)
RHS = [v*cos(theta); v*sin(theta); omega];

f = Function('f', {states, controls}, {RHS});
U = SX.sym('U', n_controls, N);  
P = SX.sym('P', n_states + n_states);   

X = SX.sym('X', n_states, (N+1)); 

X(:,1) = P(1:3); %estado inicial
%estado igual al estado anterior mas delta T, por el lado derecho de la
%ecuacion cinematica
for k = 1:N
    st = X(:,k); con = U(:,k);
    f_value = f(st, con);
    st_next = st + T * f_value; 
    X(:,k+1) = st_next;
end

ff = Function('ff', {U,P}, {X});

obj = 0;
g = [];

Q = zeros(3,3);   Q(1,1) = 1;   Q(2,2) = 5;     Q(3,3) = 0.1; %son como ganancias
R = zeros(2,2);   R(1,1) = 0.5;   R(2,2) = 0.05; 

for k = 1:N
    st = X(:,k); con = U(:,k);
    obj = obj + (st - P(4:6))'*Q*(st - P(4:6)) + con'*R*con;
end

for k = 1:N+1
    g = [g; X(1,k)];
    g = [g; X(2,k)];
end

OPT_variables = reshape(U, 2*N, 1);
nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', g, 'p', P); 

opts = struct;
opts.ipopt.max_iter = 100; 
opts.ipopt.print_level = 0; 
opts.print_time = 0; 
opts.ipopt.acceptable_tol =1e-8; 
opts.ipopt.acceptable_obj_change_tol =1e-6;

solver = nlpsol('solver', 'ipopt', nlp_prob, opts); 

args = struct;    
args.lbg = -2;  
args.ubg = 2;

args.lbx(1:2:2*N-1,1) = v_min;  args.lbx(2:2:2*N,1) = omega_min; 
args.ubx(1:2:2*N-1,1) = v_max;  args.ubx(2:2:2*N,1) = omega_max; 

%bucle de simulación

t0 = 0;
x0 = [0 ; 0 ; 0.0];          % [x; y; theta]
xs = [1.5 ; 1.5 ; 0.0];      % Meta
xx(:,1) = x0;               
t(1) = t0;
u0 = zeros(N, 2);           
sim_tim = 20;              

mpciter = 0;
xx1 = [];                   
u_cl = [];


function [t0, x0, u0] = shift(T, t0, x0, u, f)
    st = x0;
    con = u(1, :)';          % Toma el primer control optimizado
    f_value = f(st, con);    % Calcula la derivada (cinemática)
    st = st + (T * f_value); % Integración de Euler para el siguiente estado
    x0 = full(st);           % Actualiza el estado actual del robot
    
    t0 = t0 + T;             % Avanza el tiempo de simulación
    
    % Prepara el siguiente u0 (desplaza la solución anterior para la siguiente semilla)
    u0 = [u(2:size(u, 1), :); u(size(u, 1), :)];
end

% Mientras no llegue a la meta y no pase el tiempo límite
while(norm((x0-xs), 2) > 1e-2 && mpciter < sim_tim / T)
    
    args.p = [x0; xs];       
    args.x0 = reshape(u0', 2*N, 1); 
    
    % Llamada al solver de CasADi
    sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p);
    
    u = reshape(full(sol.x)', 2, N)'; 
    ff_value = ff(u', args.p);
    xx1(:, 1:3, mpciter+1) = full(ff_value)';
    u_cl = [u_cl; u(1, :)];

    t(mpciter+1) = t0;
    [t0, x0, u0] = shift(T, t0, x0, u, f);
    xx(:, mpciter+2) = x0;
    mpciter = mpciter + 1;
end


