function g = bs_greche(S, E, r, sigma, tau, q, tipo)
    % BS_GRECHE  Greche di Black-Scholes (Delta, Gamma, Theta, Vega, Rho).
    % g = bs_greche(S, E, r, sigma, tau, q, tipo), tipo = 'call' o 'put'.
    % Theta e' la derivata rispetto al tempo di calendario t.
    d1 = (log(S ./ E) + (r - q + 0.5 * sigma^2) * tau) ./ (sigma * sqrt(tau));
    d2 = d1 - sigma * sqrt(tau);
    n1 = exp(-0.5 * d1.^2) / sqrt(2 * pi);  % densita' normale in d1
    g.gamma = exp(-q * tau) * n1 ./ (S * sigma * sqrt(tau));
    g.vega = S .* exp(-q * tau) .* n1 * sqrt(tau);
    % parte comune di Theta
    th0 = -S .* exp(-q * tau) .* n1 * sigma / (2 * sqrt(tau));
    tq = q * S .* exp(-q * tau);
    tr = r * E * exp(-r * tau);
    if strcmp(tipo, 'call')
        g.delta = exp(-q * tau) * normcdf(d1);
        g.theta = th0 + tq .* normcdf(d1) - tr * normcdf(d2);
        g.rho = E * tau * exp(-r * tau) * normcdf(d2);
    else
        g.delta = -exp(-q * tau) * normcdf(-d1);
        g.theta = th0 - tq .* normcdf(-d1) + tr * normcdf(-d2);
        g.rho = -E * tau * exp(-r * tau) * normcdf(-d2);
    end
end
