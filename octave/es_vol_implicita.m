% ES_VOL_IMPLICITA  Volatilita' implicita con il metodo di bisezione.
pkg load statistics  % normcdf
S0 = 100;
E = 100;
r = 0.02;
q = 0;
T = 1;
Cbar = 10;  % prezzo osservato
epsi = 1e-6;
f = @(s) bs_prezzo(S0, E, r, s, T, q) - Cbar;
sigA = 0;  % come nelle slide: d1 = +Inf e il prezzo e' comunque corretto
sigB = 0.6;
fA = f(sigA);
it = 0;
while (sigB - sigA) > epsi
    sigM = 0.5 * (sigA + sigB);
    fM = f(sigM);
    it = it + 1;
    if fM * fA > 0  % stesso segno: zero in [sigM, sigB]
        sigA = sigM;
        fA = fM;
    else  % segni opposti: zero in [sigA, sigM]
        sigB = sigM;
    end
end
sigstar = 0.5 * (sigA + sigB);
fprintf('volatilita'' implicita = %.6f dopo %d iterazioni\n', sigstar, it);
