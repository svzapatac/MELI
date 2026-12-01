clear; clc; close all;
fprintf('=== Proyecto 11: colas de mensajería bajo carga variable ===\n\n');

archivo = pedir_texto('Archivo CSV de tráfico', 'trafico_blackfriday.csv');
margen  = pedir_num('Horas antes del pico donde termina la ventana de regresión', 2);
rafaga  = pedir_num('Ráfaga de flash sale extra [msg/s] durante 30 min en la hora pico', 25);
tolband = pedir_num('Banda de asentamiento [%]', 2);
dt      = pedir_num('Paso de la simulación dt [s]', 1);

nombres = {'Electronica', 'Moda', 'Hogar'};
tp   = pedir_vec('Hora del pico de cada tenant (Electronica Moda Hogar)', [10 14 20]);
mu0  = pedir_vec('Capacidad base mu0 [msg/s] por tenant', [250 150 100]);
Bmax = pedir_vec('Memoria maxima Bmax [mensajes] por tenant', [1400 1300 1250]);
tau  = pedir_vec('Retardo de arranque tau [s] por tenant', [20 30 40]);
g    = pedir_vec('Ganancia g del autoescalador por tenant', [0.20 0.15 0.10]);
fprintf('\nTenants: %s\n', strjoin(nombres, ', '));

T = readtable(archivo);
tenantcol = string(T.tenant);

dscan = 0:0.1:10;
tt    = 0:1:1200;
N     = round(24*3600/dt);

S.config.archivo = archivo; S.config.margen_h = margen; S.config.rafaga = rafaga;
S.config.banda_pct = tolband; S.config.dt = dt;

for k = 1:numel(nombres)
    fprintf('\n--- Tenant %s ---\n', nombres{k});
    idx = strcmp(tenantcol, nombres{k});
    h   = T.hora(idx)';  lam = T.msgs_por_s(idx)';

    ven = find(h <= tp(k) - margen);
    [m, b, R2] = regresion_lineal(h(ven), lam(ven));
    lamhat = m * tp(k) + b;  % Recta de regresion extrapolada: lambda(tp) = m*tp + b
    lampico = lam(find(h == tp(k), 1));
    errpico = abs(lamhat - lampico) / lampico * 100;  % error relativo  % Error relativo porcentual del pico estimado
    fprintf('lambda(t) = %.3f*t + %.2f  (R2 = %.4f)\n', m, b, R2);
    fprintf('Pico estimado %.1f vs medido %.1f msg/s (error %.2f %%)\n', lamhat, lampico, errpico);

    F  = lamhat - mu0(k);  % Exceso de demanda: F = lambda_est - mu0
    yp = F / g(k);  % Cola de equilibrio (solucion particular): yp = F/g
    zs = zeros(size(dscan)); pk = zs; ts = zs;
    mejor = 0;
    for j = 1:numel(dscan)
        bb = 1 + dscan(j);  % Coeficiente b de la ecuacion de 2do orden: b = 1 + d
        zs(j) = bb / (2 * sqrt(tau(k) * g(k)));  % Factor de amortiguamiento: zeta = (1+d)/(2*sqrt(tau*g))
        y = respuesta_escalon(tau(k), bb, g(k), F, tt);
        pk(j) = maximo(y);
        ts(j) = asentamiento(tt, y, yp, tolband);
        if pk(j) <= Bmax(k) && (mejor == 0 || ts(j) < ts(mejor)); mejor = j; end  % Criterio de seleccion: menor tiempo de asentamiento con pico <= Bmax
    end
    if mejor == 0; mejor = numel(dscan); fprintf('AVISO: ningún d evita superar Bmax; se usa el máximo.\n'); end
    dsel = dscan(mejor);
    fprintf('F = %.1f msg/s, yp = %.1f mensajes, Bmax = %d\n', F, yp, Bmax(k));
    fprintf('d elegido = %.1f -> zeta = %.2f, pico = %.0f, ts = %.0f s\n', dsel, zs(mejor), pk(mejor), ts(mejor));
    fprintf('Con d = 0 (sin derivativo): zeta = %.2f, pico = %.0f (%s)\n', zs(1), pk(1), ...
        ternario(pk(1) > Bmax(k), 'SUPERA Bmax: riesgo OOM', 'ok'));

    lamg = lambda_por_paso(h, lam, tp(k), rafaga, dt, N);
    sim_api   = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    1, dt);
    sim_cola  = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    2, dt);
    sim_a0    = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), 0,    3, dt);
    sim_asel  = simular_dia(lamg, mu0(k), Bmax(k), tau(k), g(k), dsel, 3, dt);
    fprintf('Mensajes perdidos  API: %.0f | cola fija: %.0f | auto d=0: %.0f | auto d=%.1f: %.0f\n', ...
        sim_api.perdidos, sim_cola.perdidos, sim_a0.perdidos, dsel, sim_asel.perdidos);
    fprintf('Espera máx. [s]    cola fija: %.1f | auto d=%.1f: %.1f\n', sim_cola.espera_max, dsel, sim_asel.espera_max);

    pf = polyfit(h(ven), lam(ven), 1);
    err_m = abs(m - pf(1)) / abs(pf(1)) * 100;  err_b = abs(b - pf(2)) / abs(pf(2)) * 100;
    bsel = 1 + dsel;
    fode = @(t, Y) [Y(2); (F - bsel * Y(2) - g(k) * Y(1)) / tau(k)];
    [to, Yo] = ode45(fode, [0 1200], [0; 0], odeset('RelTol', 1e-8, 'AbsTol', 1e-8));
    ya = respuesta_escalon(tau(k), bsel, g(k), F, to');
    err_ode = max(abs(ya' - Yo(:, 1))) / abs(yp) * 100;
    fprintf('Validación: error m = %.2e %%, error b = %.2e %%, error 2º orden vs ode45 = %.2e %%\n', err_m, err_b, err_ode);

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

destino = 'resultados.js';
if exist(fullfile('..', 'web'), 'dir'); destino = fullfile('..', 'web', 'resultados.js'); end
fid = fopen(destino, 'w');
fprintf(fid, 'const RESULTADOS = %s;\n', jsonencode(S));
fclose(fid);
exportar_csv(S); fprintf('\nListo: se escribió %s (abre web/index.html) y los CSV de resultados.\n', destino);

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
    n = numel(x); sx = 0; sy = 0; sxy = 0; sxx = 0;  % Sumas de las ecuaciones normales (Sx, Sy, Sxy, Sxx)
    for i = 1:n
        sx = sx + x(i); sy = sy + y(i); sxy = sxy + x(i) * y(i); sxx = sxx + x(i)^2;
    end
    m = (n * sxy - sx * sy) / (n * sxx - sx^2);  % Ecuaciones normales, pendiente: m = (n*Sxy - Sx*Sy)/(n*Sxx - Sx^2)
    b = (sy - m * sx) / n;  % Ecuaciones normales, intercepto: b = (Sy - m*Sx)/n
    ybar = sy / n; sse = 0; sst = 0;  % Coeficiente de determinacion: R2 = 1 - SSE/SST
    for i = 1:n
        sse = sse + (y(i) - (m * x(i) + b))^2; sst = sst + (y(i) - ybar)^2;
    end
    R2 = 1 - sse / sst;
end

function y = respuesta_escalon(a, b, c, F, t)
    disc = b^2 - 4 * a * c;  yp = F / c;  z0 = -yp;  % Discriminante: Delta = b^2 - 4*a*c, y yp = F/c
    tol = 1e-9 * (b^2 + 4 * abs(a * c));
    y = zeros(size(t));
    if disc > tol
        r1 = (-b + sqrt(disc)) / (2 * a); r2 = (-b - sqrt(disc)) / (2 * a);  % Sobreamortiguado (Delta>0): raices reales r1, r2 = (-b +- sqrt(Delta))/(2a)
        C1 = (-r2 * z0) / (r1 - r2); C2 = (r1 * z0) / (r1 - r2);
        for i = 1:numel(t); y(i) = yp + C1 * exp(r1 * t(i)) + C2 * exp(r2 * t(i)); end  % Sobreamortiguado: y = yp + C1*e^(r1*t) + C2*e^(r2*t)
    elseif abs(disc) <= tol
        r = -b / (2 * a); C1 = z0; C2 = -r * z0;  % Critico (Delta=0): raiz doble r = -b/(2a)
        for i = 1:numel(t); y(i) = yp + (C1 + C2 * t(i)) * exp(r * t(i)); end  % Critico: y = yp + (C1 + C2*t)*e^(r*t)
    else
        al = -b / (2 * a); be = sqrt(-disc) / (2 * a); C1 = z0; C2 = (-al * z0) / be;  % Subamortiguado (Delta<0): alfa = -b/(2a), beta = sqrt(-Delta)/(2a)
        for i = 1:numel(t); y(i) = yp + exp(al * t(i)) * (C1 * cos(be * t(i)) + C2 * sin(be * t(i))); end  % Subamortiguado: y = yp + e^(alfa*t)*(C1*cos(beta*t) + C2*sin(beta*t))
    end
end

function mx = maximo(y)
    mx = y(1);
    for i = 2:numel(y); if y(i) > mx; mx = y(i); end; end
end

function t_s = asentamiento(t, y, yp, banda)
    t_s = 0;
    for i = 1:numel(t)
        if abs(y(i) - yp) > banda / 100 * abs(yp); t_s = t(i); end
    end
end

function lamg = lambda_por_paso(h, lam, tp, rafaga, dt, N)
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
    N = numel(lamg); paso = round(60 / dt); n = floor(N / paso);
    R.t_min = zeros(1, n); R.lambda = zeros(1, n); R.q = zeros(1, n); R.mu = zeros(1, n);
    q = 0; mu = mu0; perd = 0; qmax = 0; wmax = 0; k = 0;
    for i = 1:N
        lam = lamg(i);
        if modo == 1
            perd = perd + max(0, lam - mu0) * dt;  % Modo 1, API directa: lo que excede mu0 se pierde
        elseif modo == 2
            q = max(q + (lam - mu0) * dt, 0);  % Modo 2, cola fija (Euler): q = q + (lambda - mu0)*dt
            if q > Bmax; perd = perd + (q - Bmax); q = Bmax; end
            mu = mu0;
        else
            qd = lam - mu;  % Modo 3, balance de la cola: q' = lambda - mu
            mut = mu0 + g * q + d * qd;  % Modo 3, objetivo del autoescalador: mu* = mu0 + g*q + d*q'
            q = max(q + qd * dt, 0);  % Modo 3, Euler para la cola: q = q + q'*dt
            mu = max(mu + (mut - mu) / tau * dt, 0);  % Modo 3, Euler con retardo: mu = mu + (mu* - mu)/tau*dt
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

function v = pedir_vec(msg, def)
    s = input(sprintf('%s [%s]: ', msg, num2str(def)), 's');
    if isempty(s); v = def; return; end
    v = str2double(strsplit(strtrim(s)));
    if numel(v) ~= numel(def) || any(isnan(v)); v = def; end
end

function exportar_csv(S)
    nt = numel(S.tenants);
    nombre = cell(nt, 1); m = zeros(nt, 1); b = m; R2 = m; lam_est = m; err_pico = m; F = m; yp = m;
    Bmax = m; d_sel = m; zeta = m; pico = m; ts = m; perd_api = m; perd_cola = m; perd_a0 = m; perd_asel = m;
    for k = 1:nt
        T = S.tenants(k);
        nombre{k} = T.nombre;
        m(k) = T.reg.m; b(k) = T.reg.b; R2(k) = T.reg.R2; lam_est(k) = T.reg.lambda_est; err_pico(k) = T.reg.error_pico_pct;
        F(k) = T.modelo.F; yp(k) = T.modelo.yp; Bmax(k) = T.modelo.Bmax; d_sel(k) = T.modelo.d_sel;
        zeta(k) = T.modelo.zeta_sel; pico(k) = T.modelo.pico_sel; ts(k) = T.modelo.ts_sel;
        perd_api(k) = T.sim.api.perdidos; perd_cola(k) = T.sim.cola.perdidos;
        perd_a0(k) = T.sim.auto0.perdidos; perd_asel(k) = T.sim.auto_sel.perdidos;
        tabla = table(T.sim.t_min(:) / 60, T.sim.lambda(:), T.sim.cola.q(:), T.sim.auto0.q(:), T.sim.auto_sel.q(:), ...
            'VariableNames', {'hora', 'lambda_msg_s', 'cola_fija', 'auto_d0', 'auto_d_elegido'});
        writetable(tabla, ['simulacion_' T.nombre '.csv']);
        barrido = table(T.escaneo.d(:), T.escaneo.zeta(:), T.escaneo.pico(:), T.escaneo.ts(:), ...
            'VariableNames', {'d', 'zeta', 'pico', 'asentamiento_s'});
        writetable(barrido, ['barrido_d_' T.nombre '.csv']);
    end
    resumen = table(nombre, m, b, R2, lam_est, err_pico, F, yp, Bmax, d_sel, zeta, pico, ts, perd_api, perd_cola, perd_a0, perd_asel, ...
        'VariableNames', {'tenant', 'm', 'b', 'R2', 'lambda_estimada', 'error_pico_pct', 'F', 'yp', 'Bmax', 'd_elegido', ...
        'zeta', 'pico_cola', 'asentamiento_s', 'perdidos_api', 'perdidos_cola_fija', 'perdidos_auto_d0', 'perdidos_auto_d_elegido'});
    writetable(resumen, 'resumen_resultados.csv');
end
