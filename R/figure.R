# Genera tutte le figure (PDF) e le tabelle numeriche (.tex) della dispensa.
# Eseguire dalla cartella dispensa/:  Rscript R/figure.R

source("R/comune.R")
set.seed(20261116)
dir.create(dir_fig, showWarnings = FALSE)

lab_tau <- function(v) paste0("t = ", v)

# =====================================================================
# Capitolo 1 - Richiami e metodi numerici per ODE
# =====================================================================
cat("Capitolo 1\n")

# 1.1 Capitalizzazione m volte l'anno e continua
t <- seq(0, 10, by = 0.01); delta <- 0.10
df <- rbind(
  data.frame(t = t, M = (1 + delta)^floor(t), s = "m = 1 (annuale)"),
  data.frame(t = t, M = (1 + delta / 2)^floor(2 * t), s = "m = 2 (semestrale)"),
  data.frame(t = t, M = (1 + delta / 12)^floor(12 * t), s = "m = 12 (mensile)"),
  data.frame(t = t, M = exp(delta * t), s = "continua"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(t, M, colour = s)) + geom_line(linewidth = 0.5) +
  scale_colour_manual(values = col_serie[c(2, 3, 4, 1)]) +
  labs(x = "t (anni)", y = "montante di 1 euro") + tema()
salva(p, "cap1-capitalizzazione")

# 1.2 Eulero esplicito e implicito per dx/dt = t + sin(x + t), x(0) = 5
f <- function(t, x) t + sin(x + t)
rk4 <- function(Tf, h) {
  n <- round(Tf / h); x <- 5; tt <- 0; out <- numeric(n + 1); out[1] <- x
  for (k in 1:n) {
    k1 <- f(tt, x); k2 <- f(tt + h / 2, x + h / 2 * k1)
    k3 <- f(tt + h / 2, x + h / 2 * k2); k4 <- f(tt + h, x + h * k3)
    x <- x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); tt <- tt + h; out[k + 1] <- x
  }
  data.frame(t = (0:n) * h, x = out)
}
eulero <- function(Tf, h, implicito = FALSE) {
  n <- round(Tf / h); y <- numeric(n + 1); y[1] <- 5
  for (k in 1:n) {
    tk <- (k - 1) * h
    if (!implicito) {
      y[k + 1] <- y[k] + h * f(tk, y[k])
    } else {
      # risolve z - y_k - h f(t_{k+1}, z) = 0 con bisezione
      F <- function(z) z - y[k] - h * f(tk + h, z)
      lo <- y[k] - 10; hi <- y[k] + 10 + 2 * h * (tk + h)
      while (F(lo) > 0) lo <- lo - 10
      while (F(hi) < 0) hi <- hi + 10
      y[k + 1] <- uniroot(F, c(lo, hi), tol = 1e-12)$root
    }
  }
  data.frame(t = (0:n) * h, x = y)
}
Tf <- 3
ref <- rk4(Tf, 1e-3)
df <- rbind(
  cbind(ref, s = "soluzione di riferimento"),
  cbind(eulero(Tf, 0.25), s = "Eulero esplicito, Δt = 0,25"),
  cbind(eulero(Tf, 0.25, TRUE), s = "Eulero implicito, Δt = 0,25"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(t, x, colour = s)) +
  geom_line(data = subset(df, s == levels(df$s)[1]), linewidth = 0.6) +
  geom_line(data = subset(df, s != levels(df$s)[1]), linewidth = 0.4) +
  geom_point(data = subset(df, s != levels(df$s)[1]), size = 1.4) +
  scale_colour_manual(values = c(col_neutro, col_serie[1:2])) +
  labs(x = "t", y = "x(t)") + tema()
salva(p, "cap1-eulero")

# tabella: errore al tempo T = 3 al variare di dt
xT <- tail(ref$x, 1)
righe <- c("\\begin{tabular}{rrrrr}", "\\toprule",
           "$\\Delta t$ & passi & errore esplicito & errore implicito & rapporto (espl.) \\\\",
           "\\midrule")
prev <- NA
for (h in c(0.2, 0.1, 0.05, 0.025, 0.0125)) {
  ee <- abs(tail(eulero(Tf, h)$x, 1) - xT)
  ei <- abs(tail(eulero(Tf, h, TRUE)$x, 1) - xT)
  rap <- if (is.na(prev)) "--" else num(prev / ee, 2)
  righe <- c(righe, sprintf("%s & %d & %s & %s & %s \\\\", num(h, 4),
                            round(Tf / h), num(ee, 5), num(ei, 5), rap))
  prev <- ee
}
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-eulero-errore")

# 1.3 Stabilita' sul problema modello x' = -a x, a = 10
a <- 10
mk <- function(h, impl = FALSE, Tf = 2) {
  n <- round(Tf / h); i <- 0:n
  y <- if (impl) (1 / (1 + a * h))^i else (1 - a * h)^i
  data.frame(t = i * h, y = y)
}
casi <- list(
  list(h = 0.05, impl = FALSE, s = "esplicito, Δt = 0,05 (aΔt = 0,5)"),
  list(h = 0.18, impl = FALSE, s = "esplicito, Δt = 0,18 (aΔt = 1,8)"),
  list(h = 0.22, impl = FALSE, s = "esplicito, Δt = 0,22 (aΔt = 2,2)"),
  list(h = 0.22, impl = TRUE, s = "implicito, Δt = 0,22"))
df <- do.call(rbind, lapply(casi, function(z) cbind(mk(z$h, z$impl), s = z$s)))
df$s <- factor(df$s, levels = sapply(casi, `[[`, "s"))
ex <- data.frame(t = seq(0, 2, by = 0.005)); ex$y <- exp(-a * ex$t)
p <- ggplot(df, aes(t, y)) +
  geom_line(data = ex, colour = col_neutro, linewidth = 0.5) +
  geom_line(aes(colour = s), linewidth = 0.4) + geom_point(aes(colour = s), size = 1) +
  facet_wrap(~s, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = col_serie[c(1, 4, 8, 3)], guide = "none") +
  labs(x = "t", y = expression(y[i])) + tema()
salva(p, "cap1-stabilita", h = 4.2)

# =====================================================================
# Capitolo 2 - Probabilita' e processi stocastici
# =====================================================================
cat("Capitolo 2\n")

# 2.1 Densita' normali
v <- seq(-6, 6, by = 0.01)
df <- rbind(data.frame(v = v, f = dnorm(v, 0, 1), s = "N(0, 1)"),
            data.frame(v = v, f = dnorm(v, 0, 2), s = "N(0, 2)"),
            data.frame(v = v, f = dnorm(v, 2, 0.7), s = "N(2; 0,7)"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(v, f, colour = s)) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = col_serie[1:3]) +
  labs(x = "v", y = expression(f[V](v))) + tema()
salva(p, "cap2-normali", h = 2.8)

# 2.2 Random walk semplice simmetrica
n <- 60
df <- do.call(rbind, lapply(1:5, function(j)
  data.frame(t = 0:n, V = c(0, cumsum(sample(c(-1, 1), n, TRUE))), s = paste("traiettoria", j))))
p <- ggplot(df, aes(t, V, colour = s)) + geom_step(linewidth = 0.4) +
  scale_colour_manual(values = col_serie[1:5]) +
  labs(x = "t", y = expression(V[t])) + tema() + theme(legend.position = "none")
salva(p, "cap2-randomwalk", h = 2.8)

# 2.3 Random walk riscalata per n crescente
df <- do.call(rbind, lapply(c(10, 100, 1000, 10000), function(nn) {
  X <- sample(c(-1, 1), nn, TRUE)
  data.frame(t = (0:nn) / nn, W = c(0, cumsum(X)) / sqrt(nn), s = paste("n =", nn))
}))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(t, W)) + geom_line(colour = col_serie[1], linewidth = 0.3) +
  facet_wrap(~s, ncol = 2) + labs(x = "t", y = expression(W[n](t))) + tema()
salva(p, "cap2-donsker", h = 4)

# 2.4 Traiettorie del processo di Wiener con bande +-2 sqrt(t)
nn <- 2000; tt <- (0:nn) / nn
df <- do.call(rbind, lapply(1:6, function(j)
  data.frame(t = tt, W = c(0, cumsum(rnorm(nn, 0, sqrt(1 / nn)))), s = paste("traiettoria", j))))
bnd <- data.frame(t = tt, lo = -2 * sqrt(tt), hi = 2 * sqrt(tt))
p <- ggplot() +
  geom_ribbon(data = bnd, aes(t, ymin = lo, ymax = hi), fill = "#2a78d6", alpha = 0.08) +
  geom_line(data = bnd, aes(t, hi), linetype = 2, colour = col_neutro, linewidth = 0.3) +
  geom_line(data = bnd, aes(t, lo), linetype = 2, colour = col_neutro, linewidth = 0.3) +
  geom_line(data = df, aes(t, W, colour = s), linewidth = 0.3) +
  scale_colour_manual(values = col_serie[1:6], guide = "none") +
  labs(x = "t", y = expression(W[t])) + tema()
salva(p, "cap2-wiener", h = 2.9)

# 2.5 Moto browniano geometrico: traiettorie e densita' lognormale
S0 <- 100; mu <- 0.08; sig <- 0.3; nn <- 500; tt <- (0:nn) / nn
df <- do.call(rbind, lapply(1:8, function(j) {
  W <- c(0, cumsum(rnorm(nn, 0, sqrt(1 / nn))))
  data.frame(t = tt, S = S0 * exp((mu - sig^2 / 2) * tt + sig * W), s = paste("traiettoria", j))
}))
med <- data.frame(t = tt, S = S0 * exp(mu * tt))
p1 <- ggplot() + geom_line(data = df, aes(t, S, colour = s), linewidth = 0.3) +
  geom_line(data = med, aes(t, S), colour = col_testo, linewidth = 0.6, linetype = 2) +
  scale_colour_manual(values = col_serie, guide = "none") +
  labs(x = "t", y = expression(S[t])) + tema()
salva(p1, "cap2-gbm-traiettorie", h = 2.9)
x <- seq(1, 300, by = 0.5)
dln <- function(x, t) dlnorm(x, log(S0) + (mu - sig^2 / 2) * t, sig * sqrt(t))
df <- rbind(data.frame(x = x, f = dln(x, 0.25), s = "t = 0,25"),
            data.frame(x = x, f = dln(x, 1), s = "t = 1"),
            data.frame(x = x, f = dln(x, 3), s = "t = 3"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(x, f, colour = s)) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = col_serie[1:3]) +
  labs(x = "s", y = "densità di S(t)") + tema()
salva(p, "cap2-lognormale", h = 2.8)

# =====================================================================
# Capitolo 3 - Derivati e Black-Scholes
# =====================================================================
cat("Capitolo 3\n")

# 3.1 Payoff dei future (F = 2,0302)
F <- 2 * exp(0.03 * 0.5); ST <- seq(0, 5, by = 0.01)
df <- rbind(data.frame(S = ST, P = F - ST, s = "future di vendita: F − S(T)"),
            data.frame(S = ST, P = ST - F, s = "future di acquisto: S(T) − F"))
p <- ggplot(df, aes(S, P, colour = s)) + geom_hline(yintercept = 0, colour = col_neutro, linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_vline(xintercept = F, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  annotate("text", x = F + 0.08, y = -2.6, label = "S(T) = F", hjust = 0, family = font_fam, size = 3.2) +
  scale_colour_manual(values = col_serie[1:2]) + labs(x = "S(T)", y = "payoff") + tema()
salva(p, "cap3-future", h = 2.8)

# 3.2 Payoff call, put, binaria
S <- seq(0, 200, by = 0.5); E <- 100
df <- rbind(data.frame(S = S, P = pmax(S - E, 0), s = "call: max(S − E, 0)"),
            data.frame(S = S, P = pmax(E - S, 0), s = "put: max(E − S, 0)"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, P)) + geom_line(aes(colour = s), linewidth = 0.6) +
  facet_wrap(~s) + scale_colour_manual(values = col_serie[1:2], guide = "none") +
  labs(x = "S", y = "payoff") + tema()
salva(p, "cap3-payoff", h = 2.6)
db <- data.frame(S = c(0, 100, 100, 200), P = c(0, 0, 1, 1))
p <- ggplot(db, aes(S, P)) + geom_path(colour = col_serie[1], linewidth = 0.6) +
  annotate("point", x = 100, y = 0, size = 2, colour = col_serie[1]) +
  annotate("point", x = 100, y = 1, size = 2, shape = 21, fill = "white", colour = col_serie[1]) +
  labs(x = "S", y = "payoff") + tema()
salva(p, "cap3-binaria", w = 4, h = 2.4)

# 3.3 Opzione barriera up-and-out: due traiettorie
nn <- 1000; tt <- seq(0, 2, length.out = nn + 1)
mkpath <- function(seed) { set.seed(seed); W <- c(0, cumsum(rnorm(nn, 0, sqrt(2 / nn))))
  75 * exp((0.05 - 0.09 / 2) * tt + 0.3 * W) }
cand <- sapply(1:400, function(s) { x <- mkpath(s); c(any(x >= 90), tail(x, 1) > 70 & tail(x, 1) < 90) })
s_hit <- which(cand[1, ] & cand[2, ])[1]; s_no <- which(!cand[1, ] & cand[2, ])[1]
df <- rbind(data.frame(t = tt, S = mkpath(s_no), s = "barriera mai raggiunta: si esercita"),
            data.frame(t = tt, S = mkpath(s_hit), s = "barriera raggiunta: l'opzione si estingue"))
hit <- subset(df, s == unique(df$s)[2]); hit <- hit[which(hit$S >= 90)[1], ]
p <- ggplot(df, aes(t, S, colour = s)) +
  geom_hline(yintercept = 90, colour = col_serie[8], linewidth = 0.4) +
  geom_hline(yintercept = 70, colour = col_neutro, linetype = 2, linewidth = 0.3) +
  annotate("text", x = 0.02, y = 92, label = "barriera U = 90", hjust = 0, family = font_fam, size = 3.2) +
  annotate("text", x = 2, y = 61, label = "strike E = 70", hjust = 1, family = font_fam, size = 3.2) +
  geom_line(linewidth = 0.35) +
  geom_point(data = hit, size = 2.2, shape = 21, fill = "white", stroke = 0.8) +
  scale_colour_manual(values = col_serie[c(1, 2)]) + labs(x = "t (anni)", y = "S(t)") + tema()
salva(p, "cap3-barriera", h = 3)

# 3.4 Prezzi di Black-Scholes in funzione di S per t diversi
E <- 100; r <- 0.05; sig <- 0.3; T <- 1; S <- seq(0, 200, by = 1)
tv <- c(1, 0.5, 0)
mk <- function(tipo) do.call(rbind, lapply(tv, function(t0)
  data.frame(S = S, V = bs(S, E, r, sig, T - t0, tipo = tipo), s = paste0("t = ", sub(".", ",", t0, fixed = TRUE),
    if (t0 == 1) " (scadenza: payoff)" else ""))))
dc <- mk("call"); dc$o <- "call C(t, S)"; dp <- mk("put"); dp$o <- "put P(t, S)"
df <- rbind(dc, dp); df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, V, colour = s)) + geom_line(linewidth = 0.5) + facet_wrap(~o, scales = "free_y") +
  scale_colour_manual(values = c(col_neutro, col_serie[2], col_serie[1])) +
  labs(x = "S", y = "prezzo") + tema()
salva(p, "cap3-bs-prezzi", h = 3)

# 3.5 Monte Carlo per la call europea
S0 <- 100; E <- 100; r <- 0.05; sig <- 0.3; T <- 1
Cex <- bs(S0, E, r, sig, T)
Nmax <- 1e5
Z <- rnorm(Nmax)
g <- pmax(S0 * exp((r - sig^2 / 2) * T + sig * sqrt(T) * Z) - E, 0)
Ns <- unique(round(10^seq(2, 5, by = 0.02)))
stima <- sapply(Ns, function(n) exp(-r * T) * mean(g[1:n]))
se <- sapply(Ns, function(n) exp(-r * T) * sd(g[1:n]) / sqrt(n))
df <- data.frame(N = Ns, C = stima, lo = stima - 1.96 * se, hi = stima + 1.96 * se)
p <- ggplot(df, aes(N, C)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_serie[1], alpha = 0.15) +
  geom_line(colour = col_serie[1], linewidth = 0.5) +
  geom_hline(yintercept = Cex, colour = col_serie[2], linewidth = 0.5, linetype = 2) +
  annotate("text", x = 1.2e2, y = Cex + 0.25, label = sprintf("prezzo esatto = %s", numc(Cex, 4)),
           hjust = 0, family = font_fam, size = 3.2) +
  scale_x_log10(labels = scales::label_number(big.mark = ".", decimal.mark = ",")) +
  labs(x = expression(N[MC]~"(scala logaritmica)"), y = expression(C[MC](0, S(0)))) + tema()
salva(p, "cap3-mc-convergenza", h = 3)
# errore medio su repliche indipendenti
Nr <- 10^(2:5); rep <- 200
err <- sapply(Nr, function(n) mean(replicate(rep, {
  z <- rnorm(n); abs(exp(-r * T) * mean(pmax(S0 * exp((r - sig^2 / 2) * T + sig * sqrt(T) * z) - E, 0)) - Cex)
})))
de <- data.frame(N = Nr, e = err, rif = err[1] * sqrt(Nr[1] / Nr))
p <- ggplot(de, aes(N, e)) +
  geom_line(aes(y = rif), colour = col_neutro, linetype = 2, linewidth = 0.4) +
  geom_line(colour = col_serie[1], linewidth = 0.5) + geom_point(colour = col_serie[1], size = 2) +
  annotate("text", x = 1.3e3, y = err[1] * sqrt(100 / 1300) * 1.6, label = "pendenza −1/2",
           family = font_fam, size = 3.2, colour = col_secondario) +
  scale_x_log10(labels = scales::label_number(big.mark = ".", decimal.mark = ",")) + scale_y_log10() +
  labs(x = expression(N[MC]), y = "errore medio assoluto") + tema()
salva(p, "cap3-mc-errore", w = 4.6, h = 2.9)
righe <- c("\\begin{tabular}{rrrr}", "\\toprule",
           "$N_{MC}$ & stima $C_{MC}$ & errore standard & intervallo al 95\\% \\\\", "\\midrule")
for (n in c(1e2, 1e3, 1e4, 1e5)) {
  i <- which(Ns == n)
  righe <- c(righe, sprintf("%s & %s & %s & $[%s,\\ %s]$ \\\\", format(n, big.mark = ".", decimal.mark = ",", scientific = FALSE),
    num(stima[i], 4), num(se[i], 4), num(df$lo[i], 3), num(df$hi[i], 3)))
}
righe <- c(righe, "\\midrule", sprintf("\\multicolumn{4}{l}{Prezzo esatto (formula di Black--Scholes): $C(0, 100) = %s$} \\\\", num(Cex, 4)),
           "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-mc-call")

# 3.5bis Modello binomiale a piu' periodi (approfondimento)
# esempio a due periodi con i dati del modello a un periodo
S <- 100; u <- 1.2; d <- 0.9; i <- 0.0425; E <- 80
pu <- (1 + i - d) / (u - d); pd <- 1 - pu
VT <- pmax(S * c(u^2, u * d, d^2) - E, 0)
Vu <- (pu * VT[1] + pd * VT[2]) / (1 + i); Vd <- (pu * VT[2] + pd * VT[3]) / (1 + i)
V0 <- (pu * Vu + pd * Vd) / (1 + i)
V0b <- (pu^2 * VT[1] + 2 * pu * pd * VT[2] + pd^2 * VT[3]) / (1 + i)^2
stopifnot(abs(V0 - V0b) < 1e-12)
scrivi_tex(c(sprintf("\\newcommand{\\BNVu}{%s}", num(Vu, 4)), sprintf("\\newcommand{\\BNVd}{%s}", num(Vd, 4)),
             sprintf("\\newcommand{\\BNVzero}{%s}", num(V0, 4))), "val-binomiale")

# convergenza del prezzo CRR della call a Black-Scholes
S0 <- 100; E <- 100; r <- 0.05; sig <- 0.3; T <- 1
Cbs <- bs(S0, E, r, sig, T)
nn <- 1:200
Cn <- sapply(nn, function(n) crr(S0, E, r, sig, T, n))
df <- data.frame(n = nn, C = Cn, s = ifelse(nn %% 2 == 0, "n pari", "n dispari"))
p <- ggplot(df, aes(n, C)) +
  geom_hline(yintercept = Cbs, colour = col_serie[2], linewidth = 0.5, linetype = 2) +
  geom_line(colour = col_griglia, linewidth = 0.3) +
  geom_point(aes(colour = s), size = 0.9) +
  annotate("text", x = 120, y = Cbs + 0.35, label = sprintf("Black–Scholes = %s", numc(Cbs, 4)),
           family = font_fam, size = 3.2, colour = col_secondario) +
  scale_colour_manual(values = col_serie[c(1, 3)]) +
  coord_cartesian(ylim = c(Cbs - 1.2, Cbs + 1.2)) +
  labs(x = "numero di periodi n", y = "prezzo binomiale della call") + tema()
salva(p, "cap3-binomiale-convergenza", h = 3)
righe <- c("\\begin{tabular}{rrrr}", "\\toprule", "$n$ & prezzo binomiale & errore & $n \\times$ errore \\\\", "\\midrule")
for (n in c(10, 50, 100, 500, 1000, 5000)) {
  cn <- crr(S0, E, r, sig, T, n)
  righe <- c(righe, sprintf("%s & %s & $%s$ & $%s$ \\\\", format(n, big.mark = ".", decimal.mark = ","),
                            num(cn, 4), num(cn - Cbs, 4), num(n * (cn - Cbs), 2)))
}
righe <- c(righe, "\\midrule", sprintf("\\multicolumn{4}{l}{Formula di Black--Scholes: $%s$} \\\\", num(Cbs, 4)),
           "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-binomiale-convergenza")

# put americana: albero contro differenze finite
pa_tree <- crr(S0, E, r, sig, T, 2000, "put", TRUE)
pe_tree <- crr(S0, E, r, sig, T, 2000, "put", FALSE)
fdp <- fd_bs(E, r, 0, sig, T, 4 * E, 401, 1001, tipo = "put", esercizio = "bermuda")
pa_fd <- fdp$U[which(abs(fdp$S - S0) < 1e-9)]
scrivi_tex(c(sprintf("\\newcommand{\\BNputam}{%s}", num(pa_tree, 4)), sprintf("\\newcommand{\\BNputeu}{%s}", num(pe_tree, 4)),
             sprintf("\\newcommand{\\BNputeuBS}{%s}", num(bs(S0, E, r, sig, T, tipo = "put"), 4)),
             sprintf("\\newcommand{\\BNputfd}{%s}", num(pa_fd, 4))), "val-binomiale-put")

# 3.6 Effetto dei dividendi
S <- seq(50, 150, by = 1)
df <- rbind(data.frame(S = S, V = bs(S, 100, 0.05, 0.3, 1, 0), s = "q = 0"),
            data.frame(S = S, V = bs(S, 100, 0.05, 0.3, 1, 0.03), s = "q = 0,03"),
            data.frame(S = S, V = bs(S, 100, 0.05, 0.3, 1, 0.08), s = "q = 0,08"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, V, colour = s)) + geom_line(linewidth = 0.5) +
  scale_colour_manual(values = col_serie[1:3]) + labs(x = "S", y = "C(0, S)") + tema()
salva(p, "cap3-dividendi", w = 4.6, h = 2.8)

# 3.7 Greche (approfondimento)
E <- 100; r <- 0.05; sig <- 0.3; S <- seq(40, 180, by = 0.5)
taus <- c(1, 0.5, 0.1)
df <- do.call(rbind, lapply(taus, function(tau) {
  g <- greche(S, E, r, sig, tau)
  lab <- paste0("T − t = ", sub(".", ",", tau, fixed = TRUE))
  rbind(data.frame(S = S, v = g$delta, gr = "Delta", s = lab),
        data.frame(S = S, v = g$gamma, gr = "Gamma", s = lab),
        data.frame(S = S, v = g$theta, gr = "Theta", s = lab),
        data.frame(S = S, v = g$rho, gr = "Rho", s = lab))
}))
df$s <- factor(df$s, levels = unique(df$s)); df$gr <- factor(df$gr, levels = c("Delta", "Gamma", "Theta", "Rho"))
p <- ggplot(df, aes(S, v, colour = s)) + geom_line(linewidth = 0.5) +
  geom_vline(xintercept = E, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  facet_wrap(~gr, scales = "free_y", ncol = 2) + scale_colour_manual(values = col_serie[1:3]) +
  labs(x = "S", y = NULL) + tema()
salva(p, "cap3-greche", h = 4.6)
# tabella delle greche e verifica della PDE
q <- 0.02; S0 <- 100; T <- 1
righe <- c("\\begin{tabular}{lrrrrrr}", "\\toprule", " & prezzo & $\\Delta$ & $\\Gamma$ & $\\Theta$ & Vega & $\\rho$ \\\\", "\\midrule")
res <- c()
for (tp in c("call", "put")) {
  g <- greche(S0, E, r, sig, T, q, tp); v <- bs(S0, E, r, sig, T, q, tp)
  righe <- c(righe, sprintf("%s & %s & $%s$ & %s & $%s$ & %s & $%s$ \\\\", tp, num(v, 4), num(g$delta, 4), num(g$gamma, 5),
                            num(g$theta, 4), num(g$vega, 4), num(g$rho, 4)))
  res <- c(res, g$theta + (r - q) * S0 * g$delta + 0.5 * sig^2 * S0^2 * g$gamma - r * v)
}
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-greche")
esp_res <- floor(log10(max(abs(res))))
scrivi_tex(sprintf("\\newcommand{\\GRresiduo}{10^{%d}}", esp_res), "val-greche")

# copertura delta discreta: P&L di chi vende una call e si copre
set.seed(101)
mu <- 0.10; S0 <- 100; E <- 100; r <- 0.05; sig <- 0.3; T <- 1; Npath <- 20000
hedge <- function(nreb) {
  dt <- T / nreb; S <- rep(S0, Npath)
  C0 <- bs(S0, E, r, sig, T); delta <- greche(S, E, r, sig, T)$delta
  cash <- C0 - delta * S
  for (k in 1:nreb) {
    S <- S * exp((mu - sig^2 / 2) * dt + sig * sqrt(dt) * rnorm(Npath))
    cash <- cash * exp(r * dt)
    if (k < nreb) { dnew <- greche(S, E, r, sig, T - k * dt)$delta; cash <- cash - (dnew - delta) * S; delta <- dnew }
  }
  cash + delta * S - pmax(S - E, 0)
}
nr <- c(4, 12, 52, 252)
pl <- lapply(nr, hedge)
righe <- c("\\begin{tabular}{rrrr}", "\\toprule", "ribilanciamenti & media P\\&L & dev.\\ standard P\\&L & dev.\\ st.\\ $\\times \\sqrt{\\text{ribil.}}$ \\\\", "\\midrule")
for (j in seq_along(nr)) righe <- c(righe, sprintf("%d & $%s$ & %s & %s \\\\", nr[j], num(mean(pl[[j]]), 3), num(sd(pl[[j]]), 3), num(sd(pl[[j]]) * sqrt(nr[j]), 2)))
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-copertura")
df <- rbind(data.frame(v = pl[[2]], s = "12 ribilanciamenti (mensili)"), data.frame(v = pl[[4]], s = "252 ribilanciamenti (giornalieri)"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(v, fill = s)) + geom_histogram(bins = 80, alpha = 0.75, position = "identity", colour = NA) +
  scale_fill_manual(values = col_serie[c(2, 1)]) + coord_cartesian(xlim = c(-8, 8)) +
  labs(x = "profitto e perdita finale della strategia coperta", y = "frequenza") + tema()
salva(p, "cap3-copertura", h = 2.9)

# riduzione della varianza nel Monte Carlo
set.seed(202)
N <- 10000; S0 <- 100; E <- 100; r <- 0.05; sig <- 0.3; T <- 1
Cex <- bs(S0, E, r, sig, T)
STf <- function(z) S0 * exp((r - sig^2 / 2) * T + sig * sqrt(T) * z)
z <- rnorm(N); g <- exp(-r * T) * pmax(STf(z) - E, 0)
plain <- c(mean(g), sd(g) / sqrt(N))
z2 <- rnorm(N / 2); ga <- exp(-r * T) * (pmax(STf(z2) - E, 0) + pmax(STf(-z2) - E, 0)) / 2
anti <- c(mean(ga), sd(ga) / sqrt(N / 2))
X <- STf(z); EX <- S0 * exp(r * T)
gu <- pmax(STf(z) - E, 0)                 # payoff non scontato, come nella formula del testo
cst <- cov(gu, X) / var(X); gc <- exp(-r * T) * (gu - cst * (X - EX))
cv <- c(mean(gc), sd(gc) / sqrt(N)); rhoGX <- cor(g, X)
righe <- c("\\begin{tabular}{lrrr}", "\\toprule", "metodo & stima & errore standard & varianza relativa \\\\", "\\midrule",
  sprintf("Monte Carlo semplice & %s & %s & 1 \\\\", num(plain[1], 4), num(plain[2], 4)),
  sprintf("variabili antitetiche & %s & %s & %s \\\\", num(anti[1], 4), num(anti[2], 4), num((anti[2] / plain[2])^2, 3)),
  sprintf("variabile di controllo & %s & %s & %s \\\\", num(cv[1], 4), num(cv[2], 4), num((cv[2] / plain[2])^2, 3)),
  "\\midrule", sprintf("\\multicolumn{4}{l}{Prezzo esatto: $%s$} \\\\", num(Cex, 4)), "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-varianza")
scrivi_tex(c(sprintf("\\newcommand{\\VRrho}{%s}", num(rhoGX, 4)), sprintf("\\newcommand{\\VRrhoq}{%s}", num(1 - rhoGX^2, 3)),
             sprintf("\\newcommand{\\VRc}{%s}", num(cst, 3))), "val-varianza")

# =====================================================================
# Capitolo 4 - Differenze finite
# =====================================================================
cat("Capitolo 4\n")
E <- 100; r <- 0.05; q <- 0.02; sig <- 0.3; T <- 1; Smax <- 4 * E

# 4.1 Soluzione numerica (implicito) contro formula esatta
sol <- fd_bs(E, r, q, sig, T, Smax, 401, 401)
esatto <- bs(sol$S, E, r, sig, T, q)
df <- rbind(data.frame(S = sol$S, V = pmax(sol$S - E, 0), s = "payoff (τ = 0)"),
            data.frame(S = sol$S, V = sol$U, s = "differenze finite (τ = T)"))
df$s <- factor(df$s, levels = unique(df$s))
p1 <- ggplot(subset(df, S <= 200), aes(S, V, colour = s)) + geom_line(linewidth = 0.5) +
  geom_point(data = data.frame(S = sol$S, V = esatto, s = "formula esatta")[seq(1, 201, by = 10), ],
             aes(S, V), colour = col_serie[2], size = 1.4, inherit.aes = FALSE) +
  scale_colour_manual(values = c(col_neutro, col_serie[1])) +
  labs(x = "S", y = "U(τ, S)") + tema()
salva(p1, "cap4-fd-soluzione", h = 2.9)
de <- data.frame(S = sol$S, e = sol$U - esatto)
p <- ggplot(de, aes(S, e)) + geom_hline(yintercept = 0, colour = col_neutro, linewidth = 0.3) +
  geom_line(colour = col_serie[1], linewidth = 0.5) +
  geom_vline(xintercept = E, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  labs(x = "S", y = expression(U[i]^{N[t]} - U(T, S[i]))) + tema()
salva(p, "cap4-fd-errore", w = 4.6, h = 2.6)

# 4.2 Instabilita' dello schema esplicito
# condizione (euristica, termine diffusivo): dt <= dS^2 / (sigma^2 Smax^2)
NS <- 101; dS <- Smax / (NS - 1); dtlim <- dS^2 / (sig^2 * Smax^2)
Nt_ok <- ceiling(T / (0.9 * dtlim)) + 1
Nt_ko <- ceiling(T / (1.15 * dtlim)) + 1
s_ok <- fd_bs(E, r, q, sig, T, Smax, NS, Nt_ok, schema = "esplicito")
s_ko <- fd_bs(E, r, q, sig, T, Smax, NS, Nt_ko, schema = "esplicito")
df <- rbind(data.frame(S = s_ok$S, V = s_ok$U, s = sprintf('N[t] == %d ~ "(" * Delta * t == "%s" * "): stabile"', Nt_ok, numc(T / (Nt_ok - 1), 5))),
            data.frame(S = s_ko$S, V = pmax(pmin(s_ko$U, 400), -100), s = sprintf('N[t] == %d ~ "(" * Delta * t == "%s" * "): instabile"', Nt_ko, numc(T / (Nt_ko - 1), 5))))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, V)) + geom_line(aes(colour = s), linewidth = 0.4) +
  facet_wrap(~s, scales = "free_y", labeller = label_parsed) +
  scale_colour_manual(values = col_serie[c(1, 8)], guide = "none") + labs(x = "S", y = "U(T, S)") + tema()
salva(p, "cap4-fd-instabile", h = 2.8)
scrivi_tex(c(sprintf("\\newcommand{\\FDNSinst}{%d}", NS), sprintf("\\newcommand{\\FDdtlim}{%s}", num(dtlim, 5)),
             sprintf("\\newcommand{\\FDNtok}{%d}", Nt_ok), sprintf("\\newcommand{\\FDNtko}{%d}", Nt_ko)), "val-fd-instabile")

# 4.3 Tabella di convergenza: NS raddoppia, Nt quadruplica
righe <- c("\\begin{tabular}{rrrrr}", "\\toprule",
           "$N_S$ & $N_t$ & $\\Delta S$ & $\\Delta t$ & MaxError \\\\", "\\midrule")
prev <- NA; rapp <- c()
for (j in 0:3) {
  NS <- 50 * 2^j + 1; Nt <- 25 * 4^j + 1
  sl <- fd_bs(E, r, q, sig, T, Smax, NS, Nt)
  me <- max(abs(sl$U - bs(sl$S, E, r, sig, T, q)))
  righe <- c(righe, sprintf("%d & %d & %s & %s & %s \\\\", NS, Nt, num(Smax / (NS - 1), 2), num(T / (Nt - 1), 6), num(me, 6)))
  if (!is.na(prev)) rapp <- c(rapp, prev / me)
  prev <- me
}
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-fd-convergenza")
scrivi_tex(sprintf("\\newcommand{\\FDrapporti}{%s}", paste(num(rapp, 2), collapse = "; ")), "val-fd-rapporti")

# 4.4 Crank-Nicolson (approfondimento)
E <- 100; r <- 0.05; q <- 0.02; sig <- 0.3; T <- 1; Smax <- 4 * E
righe <- c("\\begin{tabular}{rrrrr}", "\\toprule", "$N_S$ & $N_t$ & implicito & Crank--Nicolson & CN + 2 passi impliciti \\\\", "\\midrule")
for (j in 0:3) {
  NS <- 50 * 2^j + 1; Nt <- 25 * 2^j + 1
  e <- sapply(list(c("implicito", 0), c("cn", 0), c("cn", 2)), function(o) {
    sl <- fd_bs(E, r, q, sig, T, Smax, NS, Nt, schema = o[1], n_rannacher = as.numeric(o[2]))
    max(abs(sl$U - bs(sl$S, E, r, sig, T, q))) })
  righe <- c(righe, sprintf("%d & %d & %s & %s & %s \\\\", NS, Nt, num(e[1], 5), num(e[2], 5), num(e[3], 5)))
}
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-cn")
Tb <- 0.25; sl0 <- fd_bs(E, r, q, sig, Tb, Smax, 801, 11, schema = "cn")
sl2 <- fd_bs(E, r, q, sig, Tb, Smax, 801, 11, schema = "cn", n_rannacher = 2)
dS <- sl0$S[2] - sl0$S[1]; ii <- 2:(length(sl0$S) - 1)
gam <- function(U) (U[ii + 1] - 2 * U[ii] + U[ii - 1]) / dS^2
Gex <- greche(sl0$S[ii], E, r, sig, Tb, q)$gamma
pan <- c("Crank–Nicolson", "Crank–Nicolson + 2 passi impliciti")
df <- rbind(data.frame(S = sl0$S[ii], G = gam(sl0$U), s = "differenze finite", o = pan[1]),
            data.frame(S = sl0$S[ii], G = Gex, s = "Gamma esatto", o = pan[1]),
            data.frame(S = sl2$S[ii], G = gam(sl2$U), s = "differenze finite", o = pan[2]),
            data.frame(S = sl0$S[ii], G = Gex, s = "Gamma esatto", o = pan[2]))
df$o <- factor(df$o, levels = pan); df$s <- factor(df$s, levels = c("Gamma esatto", "differenze finite"))
df <- subset(df, S >= 70 & S <= 130)
p <- ggplot(df, aes(S, G, colour = s, linewidth = s)) + geom_line() + facet_wrap(~o, scales = "free_y") +
  scale_colour_manual(values = c(col_neutro, col_serie[1])) + scale_linewidth_manual(values = c(1.2, 0.5)) +
  labs(x = "S", y = "Gamma") + tema()
salva(p, "cap4-cn-oscillazioni", h = 3)
scrivi_tex(c(sprintf("\\newcommand{\\CNerrA}{%s}", num(max(abs(sl0$U - bs(sl0$S, E, r, sig, Tb, q))), 4)),
             sprintf("\\newcommand{\\CNerrB}{%s}", num(max(abs(sl2$U - bs(sl2$S, E, r, sig, Tb, q))), 4))), "val-cn")

# =====================================================================
# Capitolo 5 - Complementi
# =====================================================================
cat("Capitolo 5\n")

# 5.1 Bermuda/americane: proiezione sul payoff (schema illustrativo)
# put americana (q = 0) e call americana con dividendi
E <- 100; T <- 1; sig <- 0.3
am_put <- fd_bs(E, 0.05, 0, sig, T, 4 * E, 401, 1001, tipo = "put", esercizio = "bermuda", salva_tutto = TRUE)
eu_put <- bs(am_put$S, E, 0.05, sig, T, 0, "put")
am_call <- fd_bs(E, 0.03, 0.08, sig, T, 4 * E, 401, 1001, tipo = "call", esercizio = "bermuda", salva_tutto = TRUE)
eu_call <- bs(am_call$S, E, 0.03, sig, T, 0.08, "call")
Nt <- 1001
mkd <- function(o, S, am, eu, pay) {
  d <- rbind(data.frame(S = S, V = pay, s = "payoff"),
             data.frame(S = S, V = eu, s = "europea (formula)"),
             data.frame(S = S, V = am, s = "americana (differenze finite)"))
  d$o <- o; d
}
df <- rbind(mkd("put, r = 0,05, q = 0", am_put$S, am_put$U[, Nt], eu_put, pmax(E - am_put$S, 0)),
            mkd("call, r = 0,03, q = 0,08", am_call$S, am_call$U[, Nt], eu_call, pmax(am_call$S - E, 0)))
df$s <- factor(df$s, levels = c("payoff", "europea (formula)", "americana (differenze finite)"))
df <- subset(df, S >= 40 & S <= 180)
p <- ggplot(df, aes(S, V, colour = s)) + geom_line(linewidth = 0.5) + facet_wrap(~o, scales = "free") +
  scale_colour_manual(values = c(col_neutro, col_serie[2], col_serie[1])) + labs(x = "S", y = "prezzo in t = 0") + tema()
salva(p, "cap5-americane", h = 3)
# frontiera di esercizio
front <- function(sol, tipo) {
  pay <- if (tipo == "put") pmax(E - sol$S, 0) else pmax(sol$S - E, 0)
  sapply(2:ncol(sol$U), function(k) {
    ex <- which(abs(sol$U[, k] - pay) < 1e-9 & pay > 0)
    if (!length(ex)) NA else if (tipo == "put") sol$S[max(ex)] else sol$S[min(ex)]
  })
}
df <- rbind(data.frame(t = T - am_put$tau[-1], Sb = front(am_put, "put"), o = "put americana (q = 0)"),
            data.frame(t = T - am_call$tau[-1], Sb = front(am_call, "call"), o = "call americana (q = 0,08)"))
df$o <- factor(df$o, levels = unique(df$o))
p <- ggplot(df, aes(t, Sb, colour = o)) + geom_line(linewidth = 0.6) +
  geom_hline(yintercept = E, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  scale_colour_manual(values = col_serie[1:2]) + labs(x = "t", y = expression(S[b](t))) + tema()
salva(p, "cap5-frontiera", w = 4.8, h = 3)

# 5.2 Prezzo della call in funzione di sigma e volatilita' implicita
S0 <- 100; E <- 100; r <- 0.02; T <- 1; Cbar <- 10
sv <- seq(0, 0.9, by = 0.002)
Cs <- bs(S0, E, r, sv, T)
fz <- function(s) bs(S0, E, r, s, T) - Cbar
sA <- 0; sB <- 0.6; it <- data.frame()
fA <- fz(sA)
for (k in 1:30) {
  sM <- (sA + sB) / 2; fM <- fz(sM)
  it <- rbind(it, data.frame(k = k, sA = sA, sB = sB, sM = sM, fM = fM))
  if (fM * fA > 0) { sA <- sM; fA <- fM } else sB <- sM
}
sstar <- uniroot(fz, c(0.01, 0.6), tol = 1e-12)$root
dsig <- data.frame(s = sv, C = Cs)
p <- ggplot(dsig, aes(s, C)) + geom_line(colour = col_serie[1], linewidth = 0.6) +
  geom_hline(yintercept = Cbar, colour = col_neutro, linewidth = 0.3) +
  annotate("segment", x = sstar, xend = sstar, y = 0, yend = Cbar, linetype = 2, colour = col_serie[2], linewidth = 0.3) +
  annotate("point", x = sstar, y = Cbar, colour = col_serie[2], size = 2) +
  annotate("text", x = sstar + 0.02, y = Cbar - 1.6, label = sprintf("σ* ≈ %s", numc(sstar, 4)), hjust = 0, family = font_fam, size = 3.3) +
  labs(x = "σ", y = "C(0, S(0))") + tema()
salva(p, "cap5-prezzo-sigma", w = 4.8, h = 2.9)
pts <- it[1:4, ]
pts$etichetta <- paste0("σ[M", pts$k, "]")
p <- ggplot(dsig[dsig$s <= 0.62, ], aes(s, C - Cbar)) + geom_hline(yintercept = 0, colour = col_neutro, linewidth = 0.3) +
  geom_line(colour = col_serie[1], linewidth = 0.6) +
  geom_point(data = pts, aes(sM, fM), colour = col_serie[2], size = 2) +
  geom_text(data = pts, aes(sM, fM, label = etichetta), parse = TRUE, nudge_y = 1.3, family = font_fam, size = 3.2) +
  annotate("point", x = c(0, 0.6), y = fz(c(0, 0.6)), colour = col_testo, size = 2) +
  annotate("text", x = c(0.02, 0.585), y = fz(c(0, 0.6)) + c(0.8, -1.3), label = c("σ[A]", "σ[B]"), parse = TRUE, family = font_fam, size = 3.2) +
  labs(x = "σ", y = expression(f(sigma) == C(0, S(0)) - bar(C))) + tema()
salva(p, "cap5-bisezione", w = 4.8, h = 3)
righe <- c("\\begin{tabular}{rllll}", "\\toprule", "$k$ & $\\sigma_A$ & $\\sigma_B$ & $\\sigma_M$ & $f(\\sigma_M)$ \\\\", "\\midrule")
for (k in 1:8) righe <- c(righe, sprintf("%d & %s & %s & %s & $%s$ \\\\", k, num(it$sA[k], 6), num(it$sB[k], 6), num(it$sM[k], 6), num(it$fM[k], 4)))
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-bisezione")
nit <- ceiling(log2(0.6 / 1e-6))
scrivi_tex(c(sprintf("\\newcommand{\\IVsigma}{%s}", num(sstar, 4)), sprintf("\\newcommand{\\IVnit}{%d}", nit),
             sprintf("\\newcommand{\\IVczero}{%s}", num(bs(S0, E, r, 0, T), 4))), "val-iv")

# 5.3 Vega
S <- seq(1, 200, by = 0.5)
vega <- function(S, E, r, sig, tau, q = 0) { d1 <- (log(S / E) + (r - q + sig^2 / 2) * tau) / (sig * sqrt(tau)); S * exp(-q * tau) * dnorm(d1) * sqrt(tau) }
df <- do.call(rbind, lapply(c(1, 0.5, 0.1), function(tau) data.frame(S = S, V = vega(S, 100, 0.05, 0.3, tau),
  s = paste0("T − t = ", sub(".", ",", tau, fixed = TRUE)))))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, V, colour = s)) + geom_line(linewidth = 0.5) + scale_colour_manual(values = col_serie[1:3]) +
  labs(x = "S", y = "Vega") + tema()
salva(p, "cap5-vega", w = 4.8, h = 2.8)

# 5.4 Smile (dati illustrativi, come nella slide)
sm <- data.frame(E = c(80, 90, 100, 110, 120), s = c(0.38, 0.345, 0.335, 0.34, 0.375))
p <- ggplot(sm, aes(E, s)) + geom_hline(yintercept = 0.3, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  geom_line(colour = col_serie[1], linewidth = 0.4) + geom_point(colour = col_serie[1], size = 2.2) +
  annotate("text", x = 81, y = 0.305, label = "Black–Scholes: σ costante", hjust = 0, vjust = 0, family = font_fam, size = 3.1, colour = col_secondario) +
  scale_y_continuous(limits = c(0.25, 0.42)) + labs(x = "strike E", y = "σ*") + tema()
salva(p, "cap5-smile", w = 4.6, h = 2.7)

# 5.5 CEV: volatilita' locale
S <- seq(20, 250, by = 1)
df <- do.call(rbind, lapply(c(0.5, 1, 1.5), function(b) data.frame(S = S, v = 0.3 * (S / 100)^(b - 1),
  s = paste0("β = ", sub(".", ",", b, fixed = TRUE)))))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, v, colour = s)) + geom_line(linewidth = 0.6) + scale_colour_manual(values = col_serie[1:3]) +
  labs(x = "S", y = "σ(S)") + tema()
salva(p, "cap5-cev-vol", w = 4.6, h = 2.7)

# 5.6 Heston: traiettorie della varianza
gam <- 2; th <- 0.04; kk <- 0.3; V0 <- 0.10; nn <- 1000; T <- 3; dt <- T / nn; tt <- (0:nn) * dt
df <- do.call(rbind, lapply(1:5, function(j) {
  V <- numeric(nn + 1); V[1] <- V0
  for (i in 1:nn) { vp <- max(V[i], 0); V[i + 1] <- V[i] + gam * (th - vp) * dt + kk * sqrt(vp * dt) * rnorm(1) }
  data.frame(t = tt, V = pmax(V, 0), s = paste("traiettoria", j))
}))
med <- data.frame(t = tt, V = th + (V0 - th) * exp(-gam * tt))
p <- ggplot() + geom_line(data = df, aes(t, V, colour = s), linewidth = 0.3) +
  geom_line(data = med, aes(t, V), colour = col_testo, linewidth = 0.6, linetype = 2) +
  geom_hline(yintercept = th, colour = col_neutro, linewidth = 0.3) +
  annotate("text", x = 2.95, y = th - 0.006, label = "θ", family = font_fam, size = 3.5) +
  scale_colour_manual(values = col_serie, guide = "none") + labs(x = "t", y = "V(t)") + tema()
salva(p, "cap5-heston", h = 2.9)

# 5.7 Barriera up-and-out con differenze finite
E <- 100; U <- 130; r <- 0.05; sig <- 0.3; T <- 1
bar <- fd_bs(E, r, 0, sig, T, NA, 261, 1001, barriera = U)
S <- seq(0, 160, by = 0.5)
df <- rbind(data.frame(S = S, V = bs(S, E, r, sig, T), s = "call vanilla"),
            data.frame(S = bar$S, V = bar$U, s = "call up-and-out, U = 130"))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(S, V, colour = s)) + geom_line(linewidth = 0.6) +
  geom_vline(xintercept = U, linetype = 2, colour = col_neutro, linewidth = 0.3) +
  scale_colour_manual(values = col_serie[c(2, 1)]) + labs(x = "S", y = "prezzo in t = 0") + tema()
salva(p, "cap5-barriera", w = 4.8, h = 2.9)

# =====================================================================
# Capitolo 6 - Simulazione del modello CEV
# =====================================================================
cat("Capitolo 6\n")
S0 <- 100; r <- 0.01; T <- 1
# esempio delle slide: S = 100, sigma0 = 0.3, beta = 1.1
dts <- c(1, 0.5, 0.25, 0.1, 1 / 52, 1 / 252)
righe <- c("\\begin{tabular}{rrr}", "\\toprule", "$\\Delta t$ & soglia $z^*$ & $P(Z < z^*)$ \\\\", "\\midrule")
for (h in dts) { zs <- -(100 + 0.01 * 100 * h) / (0.3 * 100^1.1 * sqrt(h))
  righe <- c(righe, sprintf("%s & $%s$ & %s \\\\", num(h, 4), num(zs, 2), formatC(pnorm(zs), format = "e", digits = 2))) }
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
righe <- gsub("e-0?([0-9]+)", "\\\\cdot 10^{-\\1}", righe)
righe <- gsub("([0-9])\\.([0-9]{2})\\\\cdot", "$\\1{,}\\2\\\\cdot", righe)
righe <- gsub("(10\\^\\{-[0-9]+\\})", "\\1$", righe)
scrivi_tex(righe, "tab-cev-negativi")

# traiettorie: beta = 0.5, sigma0 = 3 (sigma(100) = 0.3), dt grande per mostrare il problema
b <- 0.5; s0 <- 3; nn <- 25; h <- T / nn
cev_path <- function(Z, schema) {
  S <- numeric(nn + 1); S[1] <- S0
  for (i in 1:nn) {
    if (schema == "abs") { x <- S[i] + r * S[i] * h + s0 * abs(S[i])^b * sqrt(h) * Z[i]; S[i + 1] <- abs(x) }
    else if (schema == "raw") { S[i + 1] <- if (S[i] <= 0) NA else S[i] + r * S[i] * h + s0 * S[i]^b * sqrt(h) * Z[i] }
    else { v <- s0 * S[i]^(b - 1); S[i + 1] <- S[i] * exp((r - v^2 / 2) * h + v * sqrt(h) * Z[i]) }
  }
  S
}
set.seed(7)
df <- do.call(rbind, lapply(1:6, function(j) { Z <- rnorm(nn)
  rbind(data.frame(t = (0:nn) * h, S = cev_path(Z, "abs"), j = j, s = "Eulero con valore assoluto"),
        data.frame(t = (0:nn) * h, S = cev_path(Z, "log"), j = j, s = "schema logaritmico")) }))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(t, S, group = j, colour = factor(j))) + geom_line(linewidth = 0.35) + geom_point(size = 0.6) +
  facet_wrap(~s) + scale_colour_manual(values = col_serie, guide = "none") + labs(x = "t", y = expression(S[t])) + tema()
salva(p, "cap6-cev-traiettorie", h = 3)

# Monte Carlo di una call nel modello CEV: confronto fra schemi al variare di dt
E <- 100; NMC <- 40000
righe <- c("\\begin{tabular}{rrrr}", "\\toprule", "$N$ passi & $\\Delta t$ & Eulero + $|\\cdot|$ & logaritmico \\\\", "\\midrule")
for (nn2 in c(4, 12, 52, 252)) {
  h2 <- T / nn2; Sa <- rep(S0, NMC); Sl <- rep(S0, NMC)
  for (i in 1:nn2) { Z <- rnorm(NMC)
    Sa <- abs(Sa + r * Sa * h2 + s0 * abs(Sa)^b * sqrt(h2) * Z)
    v <- s0 * Sl^(b - 1); Sl <- Sl * exp((r - v^2 / 2) * h2 + v * sqrt(h2) * Z) }
  ca <- exp(-r * T) * mean(pmax(Sa - E, 0)); cl <- exp(-r * T) * mean(pmax(Sl - E, 0))
  righe <- c(righe, sprintf("%d & %s & %s & %s \\\\", nn2, num(h2, 4), num(ca, 3), num(cl, 3)))
}
righe <- c(righe, "\\bottomrule", "\\end{tabular}")
scrivi_tex(righe, "tab-cev-mc")

# =====================================================================
# Capitolo 7 - Opzione basket
# =====================================================================
cat("Capitolo 7\n")
n <- 1500
df <- do.call(rbind, lapply(c(-0.7, 0, 0.7), function(rho) {
  X1 <- rnorm(n); X2 <- rnorm(n)
  data.frame(Z1 = X1, Z2 = rho * X1 + sqrt(1 - rho^2) * X2, s = paste0("ρ = ", sub("-", "−", sub(".", ",", rho, fixed = TRUE), fixed = TRUE)))
}))
df$s <- factor(df$s, levels = unique(df$s))
p <- ggplot(df, aes(Z1, Z2)) + geom_point(colour = col_serie[1], alpha = 0.35, size = 0.5) + facet_wrap(~s) +
  coord_equal(xlim = c(-3.5, 3.5), ylim = c(-3.5, 3.5)) + labs(x = expression(Z[1]), y = expression(Z[2])) + tema()
salva(p, "cap7-correlate", h = 2.6)

S10 <- 100; S20 <- 100; s1 <- 0.2; s2 <- 0.3; r <- 0.03; T <- 1; E <- 100; w1 <- 0.6; w2 <- 0.4
basket <- function(rho, N) {
  X1 <- rnorm(N); X2 <- rnorm(N); Z1 <- X1; Z2 <- rho * X1 + sqrt(1 - rho^2) * X2
  S1 <- S10 * exp((r - s1^2 / 2) * T + s1 * sqrt(T) * Z1); S2 <- S20 * exp((r - s2^2 / 2) * T + s2 * sqrt(T) * Z2)
  g <- exp(-r * T) * pmax(w1 * S1 + w2 * S2 - E, 0)
  c(mean(g), sd(g) / sqrt(N))
}
rv <- seq(-0.9, 0.9, by = 0.1)
res <- t(sapply(rv, basket, N = 2e5))
df <- data.frame(rho = rv, P = res[, 1], lo = res[, 1] - 1.96 * res[, 2], hi = res[, 1] + 1.96 * res[, 2])
p <- ggplot(df, aes(rho, P)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_serie[1], alpha = 0.2) +
  geom_line(colour = col_serie[1], linewidth = 0.5) + geom_point(colour = col_serie[1], size = 1.3) +
  labs(x = "ρ", y = "prezzo della call basket") + tema()
salva(p, "cap7-basket-rho", w = 4.6, h = 2.8)
b5 <- basket(0.5, 1e6)
scrivi_tex(c(sprintf("\\newcommand{\\BKprezzo}{%s}", num(b5[1], 4)), sprintf("\\newcommand{\\BKse}{%s}", num(b5[2], 4)),
             sprintf("\\newcommand{\\BKlo}{%s}", num(b5[1] - 1.96 * b5[2], 3)), sprintf("\\newcommand{\\BKhi}{%s}", num(b5[1] + 1.96 * b5[2], 3))), "val-basket")

cat("Fatto.\n")
