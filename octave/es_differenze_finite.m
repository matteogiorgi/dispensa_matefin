% ES_DIFFERENZE_FINITE  Call europea con dividendi: schemi implicito,
% Crank-Nicolson ed esplicito a confronto con la formula esatta;
% put americana.
pkg load statistics  % normcdf
E = 100;
r = 0.05;
q = 0.02;
sigma = 0.3;
T = 1;
Smax = 4 * E;
% implicito: NS - 1 raddoppia, Nt - 1 quadruplica (errore / 4 circa)
fprintf('implicito\n   NS     Nt    MaxError\n');
for j = 0:3
    NS = 50 * 2^j + 1;
    Nt = 25 * 4^j + 1;
    [S, U] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, 'implicito', 'call');
    err = max(abs(U - bs_prezzo(S, E, r, sigma, T, q)));
    fprintf('%5d  %5d   %9.6f\n', NS, Nt, err);
end
% implicito e Crank-Nicolson: NS - 1 e Nt - 1 raddoppiano entrambi
fprintf('\n   NS     Nt   implicito   Crank-Nicolson   CN + 2 impliciti\n');
for j = 0:3
    NS = 50 * 2^j + 1;
    Nt = 25 * 2^j + 1;
    [S, Ui] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, 'implicito', 'call');
    [~, Uc] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, 'cn', 'call');
    [~, Ur] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, 'cn', 'call', false, 2);
    Cex = bs_prezzo(S, E, r, sigma, T, q);
    err = [max(abs(Ui - Cex)), max(abs(Uc - Cex)), max(abs(Ur - Cex))];
    fprintf('%5d  %5d   %9.6f   %14.6f   %16.6f\n', NS, Nt, err);
end
% schema esplicito: stabile se dt <= dS^2/(sigma^2 Smax^2) (circa)
NS = 101;
dS = Smax / (NS - 1);
dtlim = dS^2 / (sigma^2 * Smax^2);
fprintf('\nesplicito, NS = %d: ', NS);
fprintf('limite di stabilita'' dt circa %.5f\n', dtlim);
for Nt = [1001, 784]
    [S, U] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, 'esplicito', 'call');
    dtk = T / (Nt - 1);
    fprintf('  Nt = %4d (dt = %.5f): max |U| = %.3g\n', Nt, dtk, max(abs(U)));
end
% put americana (q = 0): esercizio anticipato a ogni passo
[S, Ua] = fd_bs(E, r, 0, sigma, T, Smax, 401, 1001, 'implicito', 'put', true);
[~, Pe] = bs_prezzo(100, E, r, sigma, T, 0);
Pa = Ua(S == 100);
fprintf('\nput in S = 100: europea %.4f, ', Pe);
fprintf('americana (differenze finite) %.4f\n', Pa);
