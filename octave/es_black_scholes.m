% ES_BLACK_SCHOLES  Prezzi e greche di Black-Scholes, verifica della PDE.
pkg load statistics  % normcdf
S = 100;
E = 100;
r = 0.05;
sigma = 0.3;
tau = 1;
q = 0.02;
[C, P] = bs_prezzo(S, E, r, sigma, tau, q);
fprintf('call = %.4f   put = %.4f\n', C, P);
gc = bs_greche(S, E, r, sigma, tau, q, 'call');
gp = bs_greche(S, E, r, sigma, tau, q, 'put');
fprintf('        Delta     Gamma     Theta      Vega       Rho\n');
riga = '%s %8.4f %9.5f %9.4f %9.4f %9.4f\n';
fprintf(riga, 'call', gc.delta, gc.gamma, gc.theta, gc.vega, gc.rho);
fprintf(riga, 'put ', gp.delta, gp.gamma, gp.theta, gp.vega, gp.rho);
% PDE con le greche: Theta + (r-q) S Delta + 0.5 sigma^2 S^2 Gamma - r C = 0
res = gc.theta + (r - q) * S * gc.delta;
res = res + 0.5 * sigma^2 * S^2 * gc.gamma - r * C;
fprintf('residuo della PDE (call): %.1e\n', res);
