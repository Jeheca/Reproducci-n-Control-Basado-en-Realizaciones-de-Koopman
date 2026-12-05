function archivo = crear_referencia_letra(letra, mostrar)
% CREAR_REFERENCIA_LETRA  Crea la trayectoria de referencia de una letra con
% el mismo formato que referencia_M_bloque.mat (variables t y p, un punto
% cada 0.05 s), para usarla en cualquiera de nuestros códigos.
%
%   archivo = crear_referencia_letra('D')        % crea referencia_D.mat
%   archivo = crear_referencia_letra('UD', true) % y además la grafica
%
%   Letras disponibles: N, L, U, Z, V, W, D (15 s, 301 puntos)
%                       UD (dos letras, 20 s, 401 puntos)
%
%   La letra se dibuja en la misma zona que la M de bloque (abajo a la
%   derecha del hombro), entre 0.58 y 1.88 m del hombro: lejos de las zonas
%   difíciles (brazo doblado del todo o estirado del todo).
%
%   Estructura del tiempo (igual que la M):
%     0 - 1.25 s : aproximación en línea recta desde la posición colgada
%     1.25 - 14.5 s : recorre la letra a velocidad constante
%     14.5 - 15 s : se queda quieta en el último punto

    if nargin < 2, mostrar = false; end

    % --- 1. Puntos de la letra en una caja normalizada [0,1] x [0,1] ---
    % Zona de trabajo por defecto (una letra) y duración total
    x0 = 0.5;  ancho = 0.9;          % x entre 0.5 y 1.4 m
    y0 = -1.25; alto = 0.95;         % y entre -1.25 y -0.3 m
    duracion = 15;                   % [s], igual que la M
    switch upper(letra)
        case 'N', pts = [0 0; 0 1; 1 0; 1 1];               % sube, diagonal, sube
        case 'L', pts = [0 1; 0 0; 1 0];                    % baja y a la derecha
        case 'U', pts = [0 1; 0 0; 1 0; 1 1];               % baja, derecha, sube
        case 'Z', pts = [0 1; 1 1; 0 0; 1 0];               % arriba, diagonal, abajo
        case 'V', pts = [0 1; 0.5 0; 1 1];                  % dos diagonales
        case 'W', pts = [0 1; 0.25 0; 0.5 0.6; 0.75 0; 1 1];% cuatro diagonales
        case 'D', pts = puntos_D(0, 1);                     % lado recto + curva
        case 'UD'
            % U a la izquierda y D a la derecha, más angostas para que quepan.
            % La U termina arriba a la derecha y la D empieza arriba a la
            % izquierda: el conector es un tramo corto horizontal arriba.
            pts = [puntos_U(0, 0.42); puntos_D(0.58, 0.42)];
            x0 = 0.5;  ancho = 1.05;     % x entre 0.5 y 1.55 m
            y0 = -1.05; alto = 0.7;      % y entre -1.05 y -0.35 m
            duracion = 20;               % recorrido más largo: 401 puntos
        otherwise
            error('Letra no disponible: %s (usa N, L, U, Z, V, W, D o UD)', letra);
    end

    % --- 2. Se lleva la caja a la zona de trabajo del brazo [m] ---
    W = [x0 + ancho*pts(:,1), y0 + alto*pts(:,2)]';   % 2 x n_puntos

    % --- 3. Tiempos ---
    T = 0.05;  t = 0:T:duracion;     % un punto cada 0.05 s
    t_aprox = 1.25;  t_fin = duracion - 0.5;   % fin de la aproximación y fin del trazo

    % Distancia acumulada a lo largo de la letra (para velocidad constante)
    seg = vecnorm(diff(W, 1, 2));            % largo de cada tramo
    s_acum = [0, cumsum(seg)];               % distancia recorrida en cada esquina
    largo = s_acum(end);

    inicio = [0; -2];                        % punta con el brazo colgado
    p = zeros(2, numel(t));
    for i = 1:numel(t)
        if t(i) <= t_aprox                   % aproximación en línea recta
            a = t(i) / t_aprox;
            p(:,i) = inicio + a*(W(:,1) - inicio);
        elseif t(i) <= t_fin                 % recorrido de la letra
            s = largo * (t(i) - t_aprox) / (t_fin - t_aprox);   % distancia recorrida
            p(:,i) = [interp1(s_acum, W(1,:), s); interp1(s_acum, W(2,:), s)];
        else                                 % quieta al final
            p(:,i) = W(:, end);
        end
    end

    % --- 4. Se guarda con el mismo formato que la M ---
    archivo = sprintf('referencia_%s.mat', upper(letra));
    fuente = sprintf('Letra %s generada con crear_referencia_letra.m', upper(letra));
    save(archivo, 't', 'p', 'fuente');
    fprintf('Guardado %s: velocidad de la punta %.2f m/s, a %.2f-%.2f m del hombro\n', ...
            archivo, largo/(t_fin - t_aprox), min(vecnorm(p(:,26:end))), max(vecnorm(p)));

    if mostrar
        figure('Name', ['Referencia ' upper(letra)]);
        plot(p(1,:), p(2,:), 'k.-'); hold on;
        plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
        plot(p(1,1), p(2,1), 'go', 'MarkerFaceColor', 'g');
        th = linspace(0, 2*pi, 200); plot(2*cos(th), 2*sin(th), 'r:');   % alcance máximo
        axis equal; grid on; axis([-2.2 2.2 -2.2 1]);
        legend('Referencia', 'Hombro', 'Inicio', 'Alcance máximo');
        title(['Letra ' upper(letra)]);
    end
end

function pts = puntos_U(x0, w)
% U en la caja [x0, x0+w] x [0, 1]: empieza arriba a la izquierda, termina arriba a la derecha.
    pts = [x0 1; x0 0; x0+w 0; x0+w 1];
end

function pts = puntos_D(x0, w)
% D en la caja [x0, x0+w] x [0, 1]: empieza arriba a la izquierda, baja por
% el lado recto, va a la derecha por abajo, sube por la curva y vuelve arriba.
    a  = w/2;                                  % semiancho de la curva
    xs = x0 + w - a;                           % donde empieza la curva
    th = linspace(-pi/2, pi/2, 25)';           % media elipse, de abajo hacia arriba
    curva = [xs + a*cos(th), 0.5 + 0.5*sin(th)];
    pts = [x0 1; x0 0; curva; x0 1];           % lado recto, curva y regreso al inicio
end
