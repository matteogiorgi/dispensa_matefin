function x = thomas(a, b, c, d)
    % THOMAS  Risolve il sistema tridiagonale
    % a(i)*x(i-1) + b(i)*x(i) + c(i)*x(i+1) = d(i),  i = 1..n
    % (a(1) e c(n) non vengono usati). Costo proporzionale a n.
    n = length(b);
    cp = zeros(n, 1);
    dp = zeros(n, 1);
    x = zeros(n, 1);
    cp(1) = c(1) / b(1);
    dp(1) = d(1) / b(1);
    for i = 2:n  % eliminazione in avanti
        m = b(i) - a(i) * cp(i - 1);
        if i < n
            cp(i) = c(i) / m;
        end
        dp(i) = (d(i) - a(i) * dp(i - 1)) / m;
    end
    x(n) = dp(n);
    for i = n - 1:-1:1  % sostituzione all'indietro
        x(i) = dp(i) - cp(i) * x(i + 1);
    end
end
