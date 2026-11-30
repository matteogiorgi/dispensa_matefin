function [S, U] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, schema, tipo, amer, nimp)
    % FD_BS  Differenze finite per la PDE di Black-Scholes (call o put).
    % [S, U] = fd_bs(E, r, q, sigma, T, Smax, NS, Nt, schema, tipo, amer, nimp)
    % schema: 'esplicito', 'implicito' o 'cn' (Crank-Nicolson)
    % tipo: 'call' o 'put';  amer: true per l'opzione americana
    % nimp: con 'cn', numero di passi impliciti iniziali (Rannacher)
    % Restituisce la griglia S e il prezzo U in t = 0 (cioe' tau = T).
    if nargin < 11
        amer = false;
    end
    if nargin < 12
        nimp = 0;
    end
    dS = Smax / (NS - 1);
    dt = T / (Nt - 1);
    S = (0:NS - 1)' * dS;
    g = r - q;
    if strcmp(tipo, 'call')
        payoff = max(S - E, 0);
    else
        payoff = max(E - S, 0);
    end
    U = payoff;  % condizione iniziale (tau = 0)
    i = (2:NS - 1)';  % nodi interni
    % coefficienti dello schema implicito
    a = g * S(i) * dt / (2 * dS) - 0.5 * sigma^2 * S(i).^2 * dt / dS^2;
    b = 1 + sigma^2 * S(i).^2 * dt / dS^2 + r * dt;
    c = -g * S(i) * dt / (2 * dS) - 0.5 * sigma^2 * S(i).^2 * dt / dS^2;
    % diagonali complete dei sistemi tridiagonali (prima e ultima riga: bordi)
    ai = vertcat(0, a, 0);
    bi = vertcat(1, b, 1);
    ci = vertcat(0, c, 0);  % schema implicito
    an = vertcat(0, a / 2, 0);
    bn = vertcat(1, 1 + (b - 1) / 2, 1);
    cn = vertcat(0, c / 2, 0);  % Crank-Nicolson
    for k = 1:Nt - 1
        tau = k * dt;  % tempo tau_{k+1}
        if strcmp(tipo, 'call')  % condizioni al contorno
            bc1 = 0;
            bcN = Smax * exp(-q * tau) - E * exp(-r * tau);
        else
            bc1 = E * exp(-r * tau);
            bcN = 0;
        end
        Unew = U;
        passo = schema;
        if strcmp(schema, 'cn') && k <= nimp
            % i primi passi impliciti smorzano l'angolo del payoff
            passo = 'implicito';
        end
        switch passo
            case 'esplicito'
                dU = (U(i + 1) - U(i - 1)) / (2 * dS);  % derivata prima
                % derivata seconda
                d2U = (U(i + 1) - 2 * U(i) + U(i - 1)) / dS^2;
                LU = g * S(i) .* dU + 0.5 * sigma^2 * S(i).^2 .* d2U - r * U(i);
                Unew(i) = U(i) + dt * LU;
                Unew(1) = bc1;
                Unew(NS) = bcN;
            case 'implicito'
                Unew = thomas(ai, bi, ci, vertcat(bc1, U(i), bcN));
            case 'cn'
                rhs = -a / 2 .* U(i - 1) + (1 - (b - 1) / 2) .* U(i);
                rhs = rhs - c / 2 .* U(i + 1);
                Unew = thomas(an, bn, cn, vertcat(bc1, rhs, bcN));
        end
        if amer
            Unew = max(Unew, payoff);  % esercizio anticipato
        end
        U = Unew;
    end
end
