function V = binomiale(S0, E, r, sigma, T, n, tipo, americana)
    % BINOMIALE  Prezzo con l'albero di Cox-Ross-Rubinstein a n periodi.
    % V = binomiale(S0, E, r, sigma, T, n, tipo, americana)
    % tipo: 'call' o 'put';  americana: true per l'esercizio anticipato
    if nargin < 8
        americana = false;
    end
    dt = T / n;
    u = exp(sigma * sqrt(dt));
    d = 1 / u;
    cap = exp(r * dt);
    pu = (cap - d) / (u - d);
    pd = 1 - pu;
    if strcmp(tipo, 'call')
        pay = @(S) max(S - E, 0);
    else
        pay = @(S) max(E - S, 0);
    end
    V = pay(S0 * u.^(0:n) .* d.^(n:-1:0));  % nodi a scadenza
    for j = n - 1:-1:0  % induzione all'indietro
        V = (pu * V(2:j + 2) + pd * V(1:j + 1)) / cap;
        if americana
            V = max(V, pay(S0 * u.^(0:j) .* d.^(j:-1:0)));
        end
    end
end
