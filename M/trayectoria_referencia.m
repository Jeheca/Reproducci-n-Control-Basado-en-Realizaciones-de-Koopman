
% Transforma una figura cartesiana geométrica (x, y)en las referencias articulares (q_1, q_2, dq_1, dq_2) que necesita el MPC.
% TRAYECTORIA_REFERENCIA  Referencia de la punta y su equivalente en ángulos.
%   forma : 'rectangulo' | 'M' | 'blockM'
%   Devuelve:
%     tray.TF       duración total [s]
%     tray.t_aprox  tiempo de aproximación desde la posición colgada [s]
%     tray.pos      función p = pos(t): posición deseada de la punta (2x1)
%     tray.ik       función q = ik(p, codo, q1_prev): cinemática inversa
%   Nota: ningún punto debe acercarse al hombro (0,0) ni salir del alcance
%   (distancia al origen < l1 + l2 = 2).

function tray = trayectoria_referencia(forma, T, codo, l1, l2)

    inicio = [0; -2];        
    switch lower(forma)
        case 'rectangulo'
            a = [-1; 0.5]; b = [-1; 1.3]; c = [1; 1.3]; d = [1; 0.5];
            tray = desde_waypoints([inicio, a, a, b, c, d, a, a], [3, 0.5, 1.5, 3, 1.5, 3, 1]);
        case 'm'
            P0 = [-1; 0.5]; P1 = [-1; 1.5]; P2 = [0; 0.9]; P3 = [1; 1.5]; P4 = [1; 0.5];
            tray = desde_waypoints([inicio, P0, P0, P1, P2, P3, P4, P4], [3, 0.5, 2, 2, 2, 2, 1]);
        case 'blockm'
            S = load('referencia_M_bloque.mat', 't', 'p');
            ts = S.t(:)';  
            ps = S.p;
            tray.TF = ts(end);
            tray.t_aprox = 1.25;
            tray.pos = @(t) interpolar_muestras(t, ts, ps);
        otherwise
            error('Forma desconocida: %s', forma);
    end

    tray.ik = @(p, cd, q1_prev) ik_2eslabones(p, cd, q1_prev, l1, l2); %función cinematica

    n = round(tray.TF / T) + 60;         
    tray.t  = (0:n-1) * T;
    tray.p  = zeros(2, n);
    tray.q  = zeros(2, n);
    q1_prev = [];    % inicializa la memoria del ángulo anterior

    for i = 1:n
        tray.p(:,i) = tray.pos(tray.t(i));
        tray.q(:,i) = ik_2eslabones(tray.p(:,i), codo, q1_prev, l1, l2);
        q1_prev = tray.q(1,i);
    end

    tray.dq = gradient(tray.q, T);   

end

function tray = desde_waypoints(wps, tseg)
    tt = [0, cumsum(tseg)];
    tray.TF = tt(end);
    tray.t_aprox = tseg(1) + tseg(2);
    tray.pos = @(t) interpolar_waypoints(t, tt, wps);
end

function p = interpolar_waypoints(t, tt, wps)
    if t >= tt(end)
        p = wps(:, end);
        return;
    end
    i = find(t >= tt(1:end-1), 1, 'last');
    s = (t - tt(i)) / (tt(i+1) - tt(i));
    p = wps(:, i) + s * (wps(:, i+1) - wps(:, i)); %y=mx+b
end

function p = interpolar_muestras(t, ts, ps)
    if t >= ts(end)
        p = ps(:, end);
    elseif t <= ts(1)
        p = ps(:, 1);
    else
        p = interp1(ts, ps', t)';
    end
end

function q = ik_2eslabones(p, codo, q1_prev, l1, l2)
    x = p(1); y = p(2);
    D  = (x^2 + y^2 - l1^2 - l2^2) / (2*l1*l2);   %ley del coseno
    D  = min(max(D, -1), 1);
    q2 = codo * acos(D);
    q1 = atan2(y, x) - atan2(l2*sin(q2), l1 + l2*cos(q2)) + pi/2;
    if ~isempty(q1_prev)                   % continuidad: sin saltos de 2*pi
        q1 = q1_prev + angle(exp(1i*(q1 - q1_prev))); %diferencia ángular más corta
    end
    q = [q1; q2];
end
