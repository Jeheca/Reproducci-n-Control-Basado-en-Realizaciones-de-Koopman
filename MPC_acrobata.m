clear all; close all; clc;
import casadi.*;

m1 = 1; m2 = 1; l1 = 1; l2 = 1;
lc1 = 0.5; lc2 = 0.5; 
I1 = 0.1;  I2 = 0.1;  
g = 9.81;

q1 = SX.sym('q1'); q2 = SX.sym('q2');
dq1 = SX.sym('dq1'); dq2 = SX.sym('dq2');
u = SX.sym('u');
states = [q1; q2; dq1; dq2];
n_states = length(states);
n_controls = length(u);

s1 = sin(q1); s2 = sin(q2); 
c2 = cos(q2); s12 = sin(q1 + q2);

h1 = m1*lc1^2 + m2*(l1^2 + lc2^2 + 2*l1*lc2*c2) + I1 + I2;
h2 = m2*(lc2^2 + l1*lc2*c2) + I2;
h3 = m2*lc2^2 + I2;
M = [h1, h2; h2, h3];

phi2 = m2*l1*lc2*s2;
C_mat = [-2*phi2*dq2, -phi2*dq2;
          phi2*dq1,    0];

g1 = (m1*lc1 + m2*l1)*g*s1 + m2*lc2*g*s12;
g2 = m2*lc2*g*s12;
G_vec = [g1; g2];

B = [0; 1]; 
accel = inv(M) * (B*u - C_mat*[dq1; dq2] - G_vec);

rhs = [dq1; dq2; accel(1); accel(2)];
f = Function('f', {states, u}, {rhs});

T = 0.05; 
N = 100;  

U = SX.sym('U', n_controls, N);      
X = SX.sym('X', n_states, N+1);      
P = SX.sym('P', n_states + n_states); 

obj = 0; 
constraints = [];  

Q = diag([1000, 1000, 10, 10]); 
R = 0.001;                     

st = X(:,1);
constraints = [constraints; st - P(1:4)];

for k = 1:N
    st = X(:,k);  con = U(:,k);
    
    obj = obj + (st - P(5:8))' * Q * (st - P(5:8)) + con' * R * con;
    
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

n_dec_vars = n_states*(N+1) + n_controls*N;
args.lbx(1:n_dec_vars) = -inf;
args.ubx(1:n_dec_vars) = inf;

idx_start_u = n_states*(N+1) + 1;
idx_end_u = n_dec_vars;

args.lbx(idx_start_u:idx_end_u) = -30; 
args.ubx(idx_start_u:idx_end_u) = 30;  

%simulacion
x0 = [0; 0; 0; 0];    
xs = [pi; 0; 0; 0];   
t0 = 0;
mpciter = 0;
args.x0 = zeros(n_states*(N+1) + n_controls*N, 1);

% Gráficos
figure('Name', 'MPC Acrobot');
hold on; grid on;
limit = l1 + l2 + 0.2;
axis([-limit limit -limit limit]); axis square;
brazo1 = plot([0 0], [0 0], 'b-', 'LineWidth', 3);
brazo2 = plot([0 0], [0 0], 'r-', 'LineWidth', 3);
codo = plot(0, 0, 'ko', 'MarkerFaceColor', 'r');
punta = plot(0, 0, 'ro', 'MarkerFaceColor', 'k');

% Bucle de Simulación
while(norm((x0(1:2)-xs(1:2)), 2) > 1e-1 && mpciter < 400) 
    args.p = [x0; xs]; 
    sol = solver('x0', args.x0, 'p', args.p, 'lbg', args.lbg, 'ubg', args.ubg, 'lbx', args.lbx, 'ubx', args.ubx);
    
    u_res = reshape(full(sol.x(n_states*(N+1)+1:end))', n_controls, N)';
    
    [t0, x0] = shift_local(T, t0, x0, u_res, f);
    
    posX1 = l1 * sin(x0(1));
    posY1 = -l1 * cos(x0(1));
    posX2 = posX1 + l2 * sin(x0(1) + x0(2));
    posY2 = posY1 - l2 * cos(x0(1) + x0(2));
    
    set(brazo1, 'XData', [0 posX1], 'YData', [0 posY1]);
    set(brazo2, 'XData', [posX1 posX2], 'YData', [posY1 posY2]);
    set(codo, 'XData', posX1, 'YData', posY1);
    set(punta, 'XData', posX2, 'YData', posY2);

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