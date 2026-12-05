% CasADi v3.4.5
% Asegúrate de que la ruta a CasADi sea la correcta en tu PC
addpath('C:\Users\Jehec\OneDrive\Documentos\casadi'); 
import casadi.*;

T = 0.2; % [s] Tiempo de muestreo
N = 3;   % Horizonte de predicción
rob_diam = 0.3;

% Límites de los actuadores
v_max = 0.6; v_min = -v_max;
omega_max = pi/4; omega_min = -omega_max;

% Definición de estados simbólicos
x = SX.sym('x'); y = SX.sym('y'); theta = SX.sym('theta');
states = [x; y; theta]; n_states = length(states);

% Definición de controles simbólicos
v = SX.sym('v'); omega = SX.sym('omega');
controls = [v; omega]; n_controls = length(controls);

% Lado derecho del sistema (r.h.s) - Modelo cinemático
rhs = [v*cos(theta); v*sin(theta); omega];
% Función de mapeo no lineal f(x,u)
f = Function('f', {states, controls}, {rhs}); 

% Variables de decisión (Decision variables)
U = SX.sym('U', n_controls, N);      % Controles sobre el horizonte
P = SX.sym('P', n_states + n_states); % Parámetros: [estado_inicial; estado_referencia]

% Vector que representa los estados sobre el problema de optimización
% En Multiple Shooting, X también es una variable simbólica de decisión
X = SX.sym('X', n_states, (N+1)); 

% Inicialización de la función objetivo y el vector de restricciones
obj = 0; 
g = [];  % Vector de restricciones

% Matrices de peso (Weighing matrices)
Q = zeros(3,3); Q(1,1) = 1; Q(2,2) = 5; Q(3,3) = 0.1; % Para los estados
R = zeros(2,2); R(1,1) = 0.5; R(2,2) = 0.05;         % Para los controles

% --- RESTRICCIONES DE CONDICIÓN INICIAL ---
st = X(:,1); 
g = [g; st - P(1:3)]; % El primer estado de la predicción DEBE ser el estado actual

% --- BUCLE PARA CONSTRUIR OBJETIVO Y RESTRICCIONES DINÁMICAS ---
for k = 1:N
    st = X(:,k);      % Estado actual en el paso k
    con = U(:,k);     % Control aplicado en el paso k
    
    % 1. Función Objetivo: Sumar costo de estado y costo de control
    obj = obj + (st - P(4:6))'*Q*(st - P(4:6)) + con'*R*con;
    
    % 2. Predicción del siguiente estado usando el modelo (Euler)
    st_next = X(:,k+1);          % El "siguiente estado" que el optimizador propone
    f_value = f(st, con);        % Derivada según la cinemática
    st_next_euler = st + (T * f_value); % El siguiente estado según la física
    
    % 3. Restricción de Continuidad (Gap Closing)
    % Obligamos a que el estado propuesto sea igual al calculado por la física
    g = [g; st_next - st_next_euler]; 
end

% --- ORGANIZACIÓN DE VARIABLES DE DECISIÓN ---
% Combinamos estados (X) y controles (U) en un solo vector columna
OPT_variables = [reshape(X, 3*(N+1), 1); reshape(U, 2*N, 1)];

% --- DEFINICIÓN DEL PROBLEMA NLP ---
nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', g, 'p', P);

% --- CONFIGURACIÓN DE OPCIONES DE IPOPT ---
opts = struct;
opts.ipopt.max_iter = 100;           % Máximo de iteraciones
opts.ipopt.print_level = 0;          % Nivel de detalle en consola (0 a 3)
opts.print_time = 0;                 % No imprimir tiempo de ejecución
opts.ipopt.acceptable_tol = 1e-8;    % Tolerancia aceptable
opts.ipopt.acceptable_obj_change_tol = 1e-6; % Cambio mínimo en la función objetivo

% --- CREACIÓN DEL SOLVER ---
solver = nlpsol('solver', 'ipopt', nlp_prob, opts);
args = struct;

% 1. Restricciones de Igualdad (Continuidad del modelo)
% En Multiple Shooting, los primeros 3*(N+1) elementos de g son las brechas 
% entre estados. Deben ser 0 para que la trayectoria sea físicamente posible.
args.lbg(1:3*(N+1)) = 0;  % Lower bound g
args.ubg(1:3*(N+1)) = 0;  % Upper bound g

% 2. Límites de los ESTADOS (Caja de movimiento del robot)
% Límites para x (se repite cada 3 posiciones en el vector)
args.lbx(1:3:3*(N+1),1) = -2;   % state x lower bound
args.ubx(1:3:3*(N+1),1) = 2;    % state x upper bound

% Límites para y
args.lbx(2:3:3*(N+1),1) = -2;   % state y lower bound
args.ubx(2:3:3*(N+1),1) = 2;    % state y upper bound

% Límites para theta (orientación) - Generalmente sin límites (-inf a inf)
args.lbx(3:3:3*(N+1),1) = -inf; % state theta lower bound
args.ubx(3:3:3*(N+1),1) = inf;  % state theta upper bound

% 3. Límites de los CONTROLES (Velocidades)
% Se aplican a la parte final del vector OPT_variables
args.lbx(3*(N+1)+1:2:3*(N+1)+2*N,1) = v_min;      % v lower bound
args.ubx(3*(N+1)+1:2:3*(N+1)+2*N,1) = v_max;      % v upper bound

args.lbx(3*(N+1)+2:2:3*(N+1)+2*N,1) = omega_min;  % omega lower bound
args.ubx(3*(N+1)+2:2:3*(N+1)+2*N,1) = omega_max;  % omega upper bound

% --- PARÁMETROS DEL BUCLE DE SIMULACIÓN ---
t0 = 0;
x0 = [0 ; 0 ; 0.0];    % Condición inicial real
xs = [1.5 ; 1.5 ; 0.0]; % Postura de referencia (Meta)

xx(:,1) = x0;          % Historial de estados reales
t(1) = t0;

u0 = zeros(N, 2);      % Semilla inicial para controles (N pasos)
% Semilla inicial para los estados (N+1 pasos)
X0 = repmat(x0, 1, N+1)'; 

sim_tim = 20;          % Tiempo máximo de simulación

% Inicialización de contadores e historiales
mpciter = 0;
xx1 = []; % Para guardar las trayectorias predichas
u_cl = []; % Historial de controles aplicados

% --- INICIO DEL MPC ---
while(norm((x0-xs), 2) > 1e-2 && mpciter < sim_tim / T)
    
    % 1. Configurar los parámetros [Estado_Actual; Estado_Referencia]
    args.p = [x0; xs]; 
    
    % 2. Configurar la semilla inicial (Initial Guess)
    % Combinamos la trayectoria previa (X0) y los controles previos (u0)
    args.x0 = [reshape(X0', 3*(N+1), 1); reshape(u0', 2*N, 1)];
    
    % 3. Llamar al Solver de CasADi
    sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, ...
                 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p);
    
    % 4. Extraer los CONTROLES de la solución (están después de los estados)
    u = reshape(full(sol.x(3*(N+1)+1:end))', 2, N)';
    
    % 5. Extraer la TRAYECTORIA de la solución (primeros elementos)
    xx1(:, 1:3, mpciter+1) = reshape(full(sol.x(1:3*(N+1)))', 3, N+1)';
    
    % 6. Guardar el historial del control aplicado (el primero de la secuencia)
    u_cl = [u_cl; u(1, :)];
    t(mpciter+1) = t0;
    
    % 7. Aplicar el control y desplazar la solución (Shift)
    [t0, x0, u0] = shift(T, t0, x0, u, f);
    
    % 8. Guardar la nueva posición real del robot
    xx(:, mpciter+2) = x0;
    
    % 9. Actualizar X0 (Trayectoria) para la semilla del siguiente paso
    X0 = reshape(full(sol.x(1:3*(N+1)))', 3, N+1)';
    X0 = [X0(2:end, :); X0(end, :)]; % Desplazamiento hacia adelante
    
    mpciter = mpciter + 1;
end

% Visualización final
Draw_MPC_point_stabilization_v1(t, xx, xx1, u_cl, xs, N, rob_diam)