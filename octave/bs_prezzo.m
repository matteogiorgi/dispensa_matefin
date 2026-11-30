function [C, P] = bs_prezzo(S, E, r, sigma, tau, q)
    % BS_PREZZO  Prezzo di Black-Scholes di call e put europee.
    % [C, P] = bs_prezzo(S, E, r, sigma, tau, q)
    % S: prezzo del sottostante, E: strike, r: tasso privo di rischio,
    % sigma: volatilita', tau = T - t: tempo alla scadenza,
    % q: tasso di dividendo continuo (0 se assente).
    % Funziona anche con S vettore.
    if nargin < 6
        q = 0;
    end
    sq = sigma .* sqrt(tau);
    d1 = (log(S ./ E) + (r - q + 0.5 * sigma.^2) .* tau) ./ sq;
    d2 = d1 - sq;
    C = S .* exp(-q * tau) .* normcdf(d1) - E * exp(-r * tau) .* normcdf(d2);
    P = C - S .* exp(-q * tau) + E * exp(-r * tau);  % parita' put-call
end
