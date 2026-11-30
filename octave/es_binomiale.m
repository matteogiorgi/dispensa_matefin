% ES_BINOMIALE  Albero binomiale: esempio a due periodi, convergenza a
% Black-Scholes, put americana.
pkg load statistics  % normcdf
% esempio a due periodi (dati del modello a un periodo)
S = 100;
u = 1.2;
d = 0.9;
i = 0.0425;
E = 80;
pu = (1 + i - d) / (u - d);
pd = 1 - pu;
VT = max(S * [u^2, u * d, d^2] - E, 0);
Vu = (pu * VT(1) + pd * VT(2)) / (1 + i);
Vd = (pu * VT(2) + pd * VT(3)) / (1 + i);
D = (pu * Vu + pd * Vd) / (1 + i);
fprintf('due periodi: D_u = %.4f, D_d = %.4f, D = %.4f\n', Vu, Vd, D);
% convergenza dell'albero di Cox-Ross-Rubinstein
S0 = 100;
E = 100;
r = 0.05;
sigma = 0.3;
T = 1;
Cbs = bs_prezzo(S0, E, r, sigma, T, 0);
fprintf('\n     n   prezzo binomiale     errore\n');
for n = [10, 50, 100, 500, 1000, 5000]
    Cn = binomiale(S0, E, r, sigma, T, n, 'call');
    fprintf('%6d   %16.4f   %8.4f\n', n, Cn, Cn - Cbs);
end
fprintf('Black-Scholes: %.4f\n', Cbs);
% put americana ed europea
Pam = binomiale(S0, E, r, sigma, T, 2000, 'put', true);
Peu = binomiale(S0, E, r, sigma, T, 2000, 'put', false);
fprintf('\nput, n = 2000: europea %.4f, americana %.4f\n', Peu, Pam);
