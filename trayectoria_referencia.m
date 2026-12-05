function tray = trayectoria_referencia(forma, T, codo, l1, l2)
% TRAYECTORIA_REFERENCIA  Referencia de la punta y su equivalente en ángulos.
%
%   tray = trayectoria_referencia(forma, T, codo, l1, l2)
%
%   forma : 'rectangulo' | 'M'
%   T     : periodo de muestreo [s]
%   codo  : +1 o -1 (rama de la cinemática inversa: codo a un lado u otro)
%
%   Devuelve:
%     tray.TF     duración total [s]
%     tray.t_aprox  tiempo de aproximación desde la posición colgada [s]
%     tray.pos    función p = pos(t) con la posición deseada de la punta (2x1)
%     tray.ik     función q = ik(p, codo, q1_prev) (cinemática inversa)
%     tray.t, tray.p, tray.q, tray.dq   referencia muestreada cada T
%
%   La trayectoria es una lista de puntos (waypoints) unidos por rectas,
%   con un tiempo por tramo. Para dibujar otra figura basta con agregar
%   un caso nuevo con sus puntos y tiempos.
%
%   OJO: ningún punto debe acercarse al hombro (0,0) ni salir del alcance
%   (distancia al origen < l1 + l2 = 2). Cerca del origen el brazo tiene
%   que doblarse por completo (q2 = ±180°) y el control se vuelve inestable.

    inicio = [0; -2];          % punta con el brazo colgado
    switch lower(forma)
        case 'rectangulo'
            a = [-1; 0.5]; b = [-1; 1.3]; c = [1; 1.3]; d = [1; 0.5];
            wps  = [inicio, a, a, b, c, d, a, a];
            tseg = [3, 0.5, 1.5, 3, 1.5, 3, 1];
        case 'm'
            P0 = [-1; 0.5]; P1 = [-1; 1.5]; P2 = [0; 0.9]; P3 = [1; 1.5]; P4 = [1; 0.5];
            wps  = [inicio, P0, P0, P1, P2, P3, P4, P4];
            tseg = [3, 0.5, 2, 2, 2, 2, 1];
        otherwise
            error('Forma desconocida: %s', forma);
    end

    tt = [0, cumsum(tseg)];
    tray.TF = tt(end);
    tray.t_aprox = tseg(1) + tseg(2);
    tray.pos = @(t) interpolar(t, tt, wps);
    tray.ik  = @(p, cd, q1_prev) ik_2eslabones(p, cd, q1_prev, l1, l2);

    n = round(tray.TF / T) + 60;           % margen para el horizonte del MPC
    tray.t  = (0:n-1) * T;
    tray.p  = zeros(2, n);
    tray.q  = zeros(2, n);
    q1_prev = [];
    for i = 1:n
        tray.p(:,i) = tray.pos(tray.t(i));
        tray.q(:,i) = ik_2eslabones(tray.p(:,i), codo, q1_prev, l1, l2);
        q1_prev = tray.q(1,i);
    end
    tray.dq = gradient(tray.q, T);         % velocidades articulares de referencia
end

function p = interpolar(t, tt, wps)
    if t >= tt(end)
        p = wps(:, end);
        return;
    end
    i = find(t >= tt(1:end-1), 1, 'last');
    s = (t - tt(i)) / (tt(i+1) - tt(i));
    p = wps(:, i) + s * (wps(:, i+1) - wps(:, i));
end

function q = ik_2eslabones(p, codo, q1_prev, l1, l2)
    % Convención del robot: punta = [l1 sin q1 + l2 sin(q1+q2);
    %                                -l1 cos q1 - l2 cos(q1+q2)]
    x = p(1); y = p(2);
    D  = (x^2 + y^2 - l1^2 - l2^2) / (2*l1*l2);
    D  = min(max(D, -1), 1);
    q2 = codo * acos(D);
    q1 = atan2(y, x) - atan2(l2*sin(q2), l1 + l2*cos(q2)) + pi/2;
    if ~isempty(q1_prev)                   % continuidad: sin saltos de 2*pi
        q1 = q1_prev + angle(exp(1i*(q1 - q1_prev)));
    end
    q = [q1; q2];
end
