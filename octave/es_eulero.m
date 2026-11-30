% ES_EULERO  Eulero esplicito e implicito per x' = t + sin(x + t), x(0) = 5.
f = @(t, x) t + sin(x + t);
T = 3;
x0 = 5;
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
[~, xref] = ode45(f, [0, T], x0, opts);  % soluzione di riferimento
xT = xref(end);
fprintf('  dt      errore esplicito   errore implicito\n');
for dt = [0.2, 0.1, 0.05, 0.025, 0.0125]
    N = round(T / dt);
    ye = x0;
    yi = x0;
    for k = 1:N
        t0 = (k - 1) * dt;
        t1 = k * dt;
        ye = ye + dt * f(t0, ye);  % esplicito
        % implicito: si risolve F(z) = 0 nell'incognita z = y_k
        F = @(z) z - yi - dt * f(t1, z);
        yi = fzero(F, yi);
    end
    fprintf('%6.4f   %14.5f   %16.5f\n', dt, abs(ye - xT), abs(yi - xT));
end
