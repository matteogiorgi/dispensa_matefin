% ES_MONTE_CARLO  Call europea con il metodo Monte Carlo:
% stima semplice, variabili antitetiche, variabile di controllo.
pkg load statistics  % normcdf
rng(1);  % riproducibilita'
S0 = 100;
E = 100;
r = 0.05;
sigma = 0.3;
T = 1;
N = 10000;
Cex = bs_prezzo(S0, E, r, sigma, T, 0);
ST = @(z) S0 * exp((r - 0.5 * sigma^2) * T + sigma * sqrt(T) * z);
% 1) Monte Carlo semplice
Z = randn(N, 1);
g = exp(-r * T) * max(ST(Z) - E, 0);
C1 = mean(g);
se1 = std(g) / sqrt(N);
% 2) variabili antitetiche: N/2 coppie (Z, -Z)
Z2 = randn(N / 2, 1);
ga = exp(-r * T) * (max(ST(Z2) - E, 0) + max(ST(-Z2) - E, 0)) / 2;
C2 = mean(ga);
se2 = std(ga) / sqrt(N / 2);
% 3) variabile di controllo X = S(T), con E[S(T)] = S0*exp(rT)
X = ST(Z);
gu = max(X - E, 0);  % payoff non scontato
cv = cov([gu, X]);  % matrice 2x2
cstar = cv(1, 2) / cv(2, 2);
gc = exp(-r * T) * (gu - cstar * (X - S0 * exp(r * T)));
C3 = mean(gc);
se3 = std(gc) / sqrt(N);
ic = [C1 - 1.96 * se1, C1 + 1.96 * se1];  % intervallo di confidenza al 95%
fprintf('prezzo esatto            %8.4f\n', Cex);
fprintf('MC semplice              %8.4f  (err. std. %.4f, ', C1, se1);
fprintf('IC 95%%: [%.3f, %.3f])\n', ic);
fprintf('variabili antitetiche    %8.4f  (err. std. %.4f)\n', C2, se2);
fprintf('variabile di controllo   %8.4f  (err. std. %.4f, ', C3, se3);
fprintf('c* = %.3f)\n', cstar);
