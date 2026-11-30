%% PROYECTO 11 - Estabilización de colas de mensajería (RabbitMQ) bajo carga variable
%  Caso: Black Friday en un marketplace tipo Mercado Libre, con 3 tenants de Elius.
%  Temas numéricos: Regresión lineal (ecuaciones normales) + Sistemas de segundo orden.
%
%  Qué hace:
%   1) Lee el CSV de tráfico (tenant, hora, msgs_por_s) y pide parámetros por consola.
%   2) Estima la tasa de llegada lambda(t) = m*t + b por mínimos cuadrados (ciclos for).
%   3) Modela el buffer + autoescalador como  tau*q'' + (1+d)*q' + g*q = lambda - mu0
%      y busca el término derivativo d que evita desbordamiento (ciclos for).
%   4) Simula 24 h (Euler, dt = 1 s): API directa vs cola RabbitMQ vs cola + autoescalado.
%   5) Valida AL FINAL con funciones nativas (polyfit, ode45) y exporta resultados.js
%      para la página web.
%
%  Requisitos: MATLAB R2016b o superior (jsonencode, readtable). No usa fzero/lu/trapz/
%  polyfit como solución principal: solo para validar el error relativo porcentual.

clear; clc; close all;
fprintf('=== Proyecto 11: colas de mensajería bajo carga variable ===\n\n');

%% 1. Entradas (consola o valores por defecto: Enter para aceptar)
archivo = pedir_texto('Archivo CSV de tráfico', 'trafico_blackfriday.csv');
margen  = pedir_num('Horas antes del pico donde termina la ventana de regresión', 2);
rafaga  = pedir_num('Ráfaga de flash sale extra [msg/s] durante 30 min en la hora pico', 25);
tolband = pedir_num('Banda de asentamiento [%]', 2);
dt      = pedir_num('Paso de la simulación dt [s]', 1);

nombres = {'Electronica', 'Moda', 'Hogar'};
tp   = [10 14 20];            % hora del pico de cada tenant
mu0  = [250 150 100];         % capacidad base de procesamiento [msg/s]
Bmax = [1400 1300 1250];      % memoria máxima del buffer [mensajes]
tau  = [20 30 40];            % retraso de arranque de un worker [s]
g    = [0.20 0.15 0.10];      % ganancia del autoescalador por mensaje en cola [1/s]
fprintf('\nTenants: %s\n', strjoin(nombres, ', '));

T = readtable(archivo);
tenantcol = string(T.tenant);

dscan = 0:0.1:10;             % barrido del término derivativo d
tt    = 0:1:1200;             % malla de tiempo de la respuesta al escalón [s]
N     = round(24*3600/dt);    % pasos de la simulación diaria

S.config.archivo = archivo; S.config.margen_h = margen; S.config.rafaga = rafaga;
S.config.banda_pct = tolband; S.config.dt = dt;

for k = 1:numel(nombres)
    fprintf('\n--- Tenant %s ---\n', nombres{k});
    idx = strcmp(tenantcol, nombres{k});
    h   = T.hora(idx)';  lam = T.msgs_por_s(idx)';

    %% 2. Regresión lineal sobre la fase de subida
    ven = find(h <= tp(k) - margen);
    [m, b, R2] = regresion_lineal(h(ven), lam(ven));
    lamhat = m * tp(k) + b;                         % tasa estimada en el pico
    lampico = lam(find(h == tp(k), 1));             % valor medido en el pico
    errpico = abs(lamhat - lampico) / lampico * 100;
    fprintf('lambda(t) = %.3f*t + %.2f  (R2 = %.4f)\n', m, b, R2);
    fprintf('Pico estimado %.1f vs medido %.1f msg/s (error %.2f %%)\n', lamhat, lampico, errpico);

    %% 3. Modelo de segundo orden: tau*q'' + (1+d)*q' + g*q = F
    F  = lamhat - mu0(k);          % exceso de demanda sobre la capacidad
    yp = F / g(k);                 % cola de equilibrio
    zs = zeros(size(dscan)); pk = zs; ts = zs;
    mejor = 0;
    for j = 1:numel(dscan)
        bb = 1 + dscan(j);
        zs(j) = bb / (2 * sqrt(tau(k) * g(k)));
        y = respuesta_escalon(tau(k), bb, g(k), F, tt);
        pk(j) = maximo(y);
        ts(j) = asentamiento(tt, y, yp, tolband);
        if pk(j) <= Bmax(k) && (mejor == 0 || ts(j) < ts(mejor)); mejor = j; end
    end
    if mejor == 0; mejor = numel(dscan); fprintf('AVISO: ningún d evita superar Bmax; se usa el máximo.\n'); end
    dsel = dscan(mejor);
    fprintf('F = %.1f msg/s, yp = %.1f mensajes, Bmax = %d\n', F, yp, Bmax(k));
    fprintf('d elegido = %.1f -> zeta = %.2f, pico = %.0f, ts = %.0f s\n', dsel, zs(mejor), pk(mejor), ts(mejor));
    fprintf('Con d = 0 (sin derivativo): zeta = %.2f, pico = %.0f (%s)\n', zs(1), pk(1), ...
        ternario(pk(1) > Bmax(k), 'SUPERA Bmax: riesgo OOM', 'ok'));

    %% 4. Simulación de 24 h: API directa, cola fija, cola + autoescalado
    lamg = lambda_por_paso(h, lam, tp(k), rafaga, dt, N);
    sim_api   = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    1, dt);
    sim_cola  = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    2, dt);
    sim_a0    = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    3, dt);
    sim_asel  = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), dsel, 3, dt);
    fprintf('Mensajes perdidos  API: %.0f | cola fija: %.0f | auto d=0: %.0f | auto d=%.1f: %.0f\n', ...
        sim_api.perdidos, sim_cola.perdidos, sim_a0.perdidos, dsel, sim_asel.perdidos);
    fprintf('Espera máx. [s]    cola fija: %.1f | auto d=%.1f: %.1f\n', sim_cola.espera_max, dsel, sim_asel.espera_max);

    %% 5. Validación con funciones nativas (solo para el error relativo %)
    pf = polyfit(h(ven), lam(ven), 1);
    err_m = abs(m - pf(1)) / abs(pf(1)) * 100;  err_b = abs(b - pf(2)) / abs(pf(2)) * 100;
    bsel = 1 + dsel;
    fode = @(t, Y) [Y(2); (F - bsel * Y(2) - g(k) * Y(1)) / tau(k)];
    [to, Yo] = ode45(fode, [0 1200], [0; 0], odeset('RelTol', 1e-8, 'AbsTol', 1e-8));
    ya = respuesta_escalon(tau(k), bsel, g(k), F, to');
    err_ode = max(abs(ya' - Yo(:, 1))) / abs(yp) * 100;
    fprintf('Validación: error m = %.2e %%, error b = %.2e %%, error 2º orden vs ode45 = %.2e %%\n', err_m, err_b, err_ode);

    %% Resultados para la web
    S.tenants(k).nombre = nombres{k};
    S.tenants(k).hora = h;  S.tenants(k).lambda = lam;
    S.tenants(k).reg = struct('m', m, 'b', b, 'R2', R2, 'ventana_fin', tp(k) - margen, 'lambda_est', lamhat, ...
        'lambda_pico_real', lampico, 'error_pico_pct', errpico);
    S.tenants(k).modelo = struct('tp', tp(k), 'mu0', mu0(k), 'Bmax', Bmax(k), 'tau', tau(k), 'g', g(k), ...
        'F', F, 'yp', yp, 'd_sel', dsel, 'zeta_sel', zs(mejor), 'pico_sel', pk(mejor), 'ts_sel', ts(mejor));
    S.tenants(k).escaneo = struct('d', dscan, 'zeta', zs, 'pico', pk, 'ts', ts);
    S.tenants(k).sim = struct('t_min', sim_cola.t_min, 'lambda', sim_cola.lambda, ...
        'api', rmfield(sim_api, {'t_min', 'lambda'}), 'cola', rmfield(sim_cola, {'t_min', 'lambda'}), ...
        'auto0', rmfield(sim_a0, {'t_min', 'lambda'}), 'auto_sel', rmfield(sim_asel, {'t_min', 'lambda'}));
    S.tenants(k).validacion = struct('err_m_pct', err_m, 'err_b_pct', err_b, 'err_ode45_pct', err_ode);

    figure('Name', nombres{k}); 
    subplot(1, 3, 1); plot(h, lam, 'o', h, m*h + b, '-'); title('Regresión de \lambda(t)'); xlabel('hora'); ylabel('msg/s'); grid on;
    subplot(1, 3, 2); plot(tt, respuesta_escalon(tau(k), 1, g(k), F, tt), tt, respuesta_escalon(tau(k), bsel, g(k), F, tt)); 
    yline(Bmax(k), '--'); title('Respuesta al escalón: d=0 vs d elegido'); xlabel('s'); ylabel('cola'); grid on;
    subplot(1, 3, 3); plot(sim_cola.t_min / 60, sim_cola.q, sim_asel.t_min / 60, sim_asel.q); title('Cola en 24 h'); xlabel('hora'); grid on;
    legend('cola fija', 'autoescalada'); drawnow;
end

%% 6. Exportar para la página web
destino = 'resultados.js';
if exist(fullfile('..', 'web'), 'dir'); destino = fullfile('..', 'web', 'resultados.js'); end
fid = fopen(destino, 'w');
fprintf(fid, 'const RESULTADOS = %s;\n', jsonencode(S));
fclose(fid);
fprintf('\nListo: se escribió %s (abre web/index.html).\n', destino);

%% ===================== FUNCIONES LOCALES =====================
function s = pedir_texto(msg, def)
    s = input(sprintf('%s [%s]: ', msg, def), 's');
    if isempty(s); s = def; end
end

function v = pedir_num(msg, def)
    s = input(sprintf('%s [%g]: ', msg, def), 's');
    if isempty(s); v = def; else; v = str2double(s); end
    if isnan(v); v = def; end
end

function r = ternario(c, a, b)
    if c; r = a; else; r = b; end
end

function [m, b, R2] = regresion_lineal(x, y)
    % Ecuaciones normales con acumuladores explícitos
    n = numel(x); sx = 0; sy = 0; sxy = 0; sxx = 0;
    for i = 1:n
        sx = sx + x(i); sy = sy + y(i); sxy = sxy + x(i) * y(i); sxx = sxx + x(i)^2;
    end
    m = (n * sxy - sx * sy) / (n * sxx - sx^2);
    b = (sy - m * sx) / n;
    ybar = sy / n; sse = 0; sst = 0;
    for i = 1:n
        sse = sse + (y(i) - (m * x(i) + b))^2; sst = sst + (y(i) - ybar)^2;
    end
    R2 = 1 - sse / sst;
end

function y = respuesta_escalon(a, b, c, F, t)
    % Solución de a*y'' + b*y' + c*y = F con y(0) = 0, y'(0) = 0
    disc = b^2 - 4 * a * c;  yp = F / c;  z0 = -yp;
    tol = 1e-9 * (b^2 + 4 * abs(a * c));
    y = zeros(size(t));
    if disc > tol                                   % Caso I: sobreamortiguado
        r1 = (-b + sqrt(disc)) / (2 * a); r2 = (-b - sqrt(disc)) / (2 * a);
        C1 = (-r2 * z0) / (r1 - r2); C2 = (r1 * z0) / (r1 - r2);
        for i = 1:numel(t); y(i) = yp + C1 * exp(r1 * t(i)) + C2 * exp(r2 * t(i)); end
    elseif abs(disc) <= tol                         % Caso II: crítico
        r = -b / (2 * a); C1 = z0; C2 = -r * z0;
        for i = 1:numel(t); y(i) = yp + (C1 + C2 * t(i)) * exp(r * t(i)); end
    else                                            % Caso III: subamortiguado
        al = -b / (2 * a); be = sqrt(-disc) / (2 * a); C1 = z0; C2 = (-al * z0) / be;
        for i = 1:numel(t); y(i) = yp + exp(al * t(i)) * (C1 * cos(be * t(i)) + C2 * sin(be * t(i))); end
    end
end

function mx = maximo(y)
    mx = y(1);
    for i = 2:numel(y); if y(i) > mx; mx = y(i); end; end
end

function t_s = asentamiento(t, y, yp, banda)
    % Último instante en que la respuesta está fuera de la banda de +-banda % de yp
    t_s = 0;
    for i = 1:numel(t)
        if abs(y(i) - yp) > banda / 100 * abs(yp); t_s = t(i); end
    end
end

function lamg = lambda_por_paso(h, lam, tp, rafaga, dt, N)
    % Interpolación lineal explícita de lambda(t) en cada paso + ráfaga de 30 min en el pico
    lamg = zeros(1, N);  nh = numel(h);  j = 1;
    for i = 1:N
        hh = (i - 1) * dt / 3600;
        while j < nh - 1 && h(j + 1) <= hh; j = j + 1; end
        f = (hh - h(j)) / (h(j + 1) - h(j)); f = min(max(f, 0), 1);
        lamg(i) = lam(j) + f * (lam(j + 1) - lam(j));
        if hh >= tp && hh < tp + 0.5; lamg(i) = lamg(i) + rafaga; end
    end
end

function R = simular_dia(lamg, mu0, Bmax, tau, g, d, modo, dt)
    % modo 1: API directa (sin cola: el exceso se pierde)
    % modo 2: cola RabbitMQ con capacidad fija mu0 y buffer Bmax
    % modo 3: cola + autoescalador:  tau*mu' = mu0 + g*q + d*q' - mu,   q' = lambda - mu
    N = numel(lamg); paso = round(60 / dt); n = floor(N / paso);
    R.t_min = zeros(1, n); R.lambda = zeros(1, n); R.q = zeros(1, n); R.mu = zeros(1, n);
    q = 0; mu = mu0; perd = 0; qmax = 0; wmax = 0; k = 0;
    for i = 1:N
        lam = lamg(i);
        if modo == 1
            perd = perd + max(0, lam - mu0) * dt;
        elseif modo == 2
            q = max(q + (lam - mu0) * dt, 0);
            if q > Bmax; perd = perd + (q - Bmax); q = Bmax; end
            mu = mu0;
        else
            qd = lam - mu;
            mut = mu0 + g * q + d * qd;
            q = max(q + qd * dt, 0);
            mu = max(mu + (mut - mu) / tau * dt, 0);
            if q > Bmax; perd = perd + (q - Bmax); q = Bmax; end
        end
        if q > qmax; qmax = q; end
        w = q / max(mu, 1e-9); if w > wmax; wmax = w; end
        if mod(i, paso) == 0 && k < n
            k = k + 1; R.t_min(k) = i * dt / 60; R.lambda(k) = lam; R.q(k) = q; R.mu(k) = mu;
        end
    end
    R.perdidos = perd; R.q_max = qmax; R.espera_max = wmax;
end
