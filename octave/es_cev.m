% ES_CEV  Simulazione del modello CEV dS = r S dt + sigma0 S^beta dW:
% Eulero con valore assoluto e schema logaritmico; prezzo Monte Carlo.
rng(2);
S0 = 100;
r = 0.01;
beta = 0.5;
sigma0 = 3;
T = 1;
E = 100;
NMC = 40000;
fprintf('  passi      dt     Eulero+|.|   logaritmico\n');
for n = [4, 12, 52, 252]
    dt = T / n;
    Sa = S0 * ones(NMC, 1);
    Sl = Sa;
    for k = 1:n
        Z = randn(NMC, 1);
        Sa = abs(Sa + r * Sa * dt + sigma0 * abs(Sa).^beta * sqrt(dt) .* Z);
        v = sigma0 * Sl.^(beta - 1);  % sigma(S) locale
        Sl = Sl .* exp((r - 0.5 * v.^2) * dt + v * sqrt(dt) .* Z);
    end
    Ca = exp(-r * T) * mean(max(Sa - E, 0));  % Eulero con valore assoluto
    Cl = exp(-r * T) * mean(max(Sl - E, 0));  % schema logaritmico
    fprintf('%6d  %7.4f  %11.3f  %12.3f\n', n, dt, Ca, Cl);
end
