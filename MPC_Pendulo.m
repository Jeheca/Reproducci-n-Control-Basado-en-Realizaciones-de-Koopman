import casadi.*;

g = 9.81;
L = 1; 
m = 1; 
b = 0.1;

theta = SX.sym('theta');
theta_dot = SX.sym('theta_dot');
states = [theta; theta_dot];
n_states = length(states);
u = SX.sym('u');
n_controls = length(u);

M = m * L^2;
C = b; 
G = m * g * L * sin(theta);

rhs = [theta_dot; (1/M) * (u - C * theta_dot - G)];
f = Function('f', {states, u}, {rhs});

T = 0.05; 
N = 20;  
U = SX.sym('U', n_controls, N);      
X = SX.sym('X', n_states, N+1);      
P = SX.sym('P', n_states + n_states); 
obj = 0; 
constraints = [];  % g[]

Q = diag([100, 10]); 
R = 0.01;            

st = X(:,1);
constraints = [constraints; st - P(1:2)]; 

for k = 1:N
    st = X(:,k);  con = U(:,k);
    obj = obj + (st - P(3:4))' * Q * (st - P(3:4)) + con' * R * con;
    st_next = X(:,k+1);
    f_value = f(st, con);
    st_next_euler = st + (T * f_value);
    constraints = [constraints; st_next - st_next_euler]; 
end

OPT_variables = [reshape(X, n_states*(N+1), 1); reshape(U, n_controls*N, 1)];
nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', constraints, 'p', P);

opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0; 
opts.ipopt.acceptable_tol = 1e-8;
solver = nlpsol('solver', 'ipopt', nlp_prob, opts);

args = struct;
args.lbg(1:n_states*(N+1)) = 0; 
args.ubg(1:n_states*(N+1)) = 0;

args.lbx(1:n_states*(N+1)) = -inf;
args.ubx(1:n_states*(N+1)) = inf;

args.lbx(n_states*(N+1)+1:n_states*(N+1)+n_controls*N) = -5; 
args.ubx(n_states*(N+1)+1:n_states*(N+1)+n_controls*N) = 5; 

%Simulación
x0 = [0; 0];  
xs = [pi; 0];   
t0 = 0;
mpciter = 0;

args.x0 = zeros(n_states*(N+1) + n_controls*N, 1);

figure('Name', 'Control Péndulo Simple');
hold on; grid on; axis([-1.5 1.5 -1.5 1.5]); axis square;
cuerda = plot([0 0], [0 0], 'k-', 'LineWidth', 2);
masa = plot(0, 0, 'ro', 'MarkerSize', 20, 'MarkerFaceColor', 'r');

%bucle animación
while(norm((x0-xs), 2) > 1e-2 && mpciter < 200) 
    args.p = [x0; xs]; 
    sol = solver('x0', args.x0, 'p', args.p, 'lbg', args.lbg, 'ubg', args.ubg, 'lbx', args.lbx, 'ubx', args.ubx);
   
    u_res = reshape(full(sol.x(n_states*(N+1)+1:end))', n_controls, N)';
    
    [t0, x0] = shift_local(T, t0, x0, u_res, f);
    
    posX = L * sin(x0(1));
    posY = -L * cos(x0(1)); 
    set(cuerda, 'XData', [0 posX], 'YData', [0 posY]);
    set(masa, 'XData', posX, 'YData', posY);

    drawnow;
    
    mpciter = mpciter + 1;
    args.x0 = full(sol.x);
end

function [t0, x1] = shift_local(T, t0, x0, u, f)
    st = x0;
    con = u(1, :)';
    f_value = f(st, con);
    st = st + (T * f_value);
    x1 = full(st);
    t0 = t0 + T;
end