% ES_BASKET  Call su un paniere di due titoli con moti browniani
% geometrici correlati (decomposizione di Cholesky).
rng(3);
S10 = 100;
S20 = 100;
s1 = 0.2;
s2 = 0.3;
rho = 0.5;
r = 0.03;
T = 1;
E = 100;
w1 = 0.6;
w2 = 0.4;
N = 1e6;
R = vertcat([1, rho], [rho, 1]);  % matrice di correlazione
L = chol(R, 'lower');  % L*L' = R
Z = L * randn(2, N);  % righe correlate
S1 = S10 * exp((r - 0.5 * s1^2) * T + s1 * sqrt(T) * Z(1, :));
S2 = S20 * exp((r - 0.5 * s2^2) * T + s2 * sqrt(T) * Z(2, :));
g = exp(-r * T) * max(w1 * S1 + w2 * S2 - E, 0);
fprintf('correlazione campionaria di Z: %.4f\n', corr(Z(1, :)', Z(2, :)'));
fprintf('prezzo = %.4f, errore standard = %.4f\n', mean(g), std(g) / sqrt(N));
