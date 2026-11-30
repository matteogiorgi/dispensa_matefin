# Funzioni e stile comuni a tutti gli script delle figure.
# Uso: Rscript R/figure.R  (dalla cartella dispensa/)

suppressPackageStartupMessages({
  library(ggplot2)
})

# Palette categoriale (ordine fisso, mai ciclato)
col_serie <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
               "#e87ba4", "#008300", "#6250d6", "#e34948")
col_testo <- "#0b0b0b"
col_secondario <- "#52514e"
col_griglia <- "#e4e3df"
col_neutro <- "#8a8984"

# Stessi font della dispensa: Latin Modern Roman per il testo e, per i
# caratteri che non contiene (lettere greche minuscole, simboli), Latin
# Modern Math, il font matematico della stessa famiglia.
font_fam <- "Latin Modern Roman,Latin Modern Math"

tema <- function(base = 10) {
  theme_minimal(base_size = base, base_family = font_fam) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = col_griglia, linewidth = 0.3),
      axis.line = element_line(colour = col_neutro, linewidth = 0.3),
      axis.ticks = element_line(colour = col_neutro, linewidth = 0.3),
      axis.text = element_text(colour = col_secondario),
      axis.title = element_text(colour = col_testo),
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(colour = col_testo),
      strip.text = element_text(colour = col_testo, face = "plain", size = rel(1)),
      plot.margin = margin(4, 8, 4, 4),
      # sfondo trasparente, per i grafici dentro le sezioni a sfondo verde
      plot.background = element_rect(fill = "transparent", colour = NA),
      panel.background = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.key = element_rect(fill = "transparent", colour = NA),
      strip.background = element_rect(fill = "transparent", colour = NA)
    )
}

dir_fig <- "figure"
# PDF con i simboli delle formule (expression) in Latin Modern Math
pdf_latin_modern <- function(...) {
  cairo_pdf(..., symbolfamily = cairoSymbolFont("Latin Modern Math", usePUA = FALSE))
}
salva <- function(p, nome, w = 5.8, h = 3.2) {
  p <- mi_grafico(p)
  ggsave(file.path(dir_fig, paste0(nome, ".pdf")), p, width = w, height = h,
         device = pdf_latin_modern, bg = "transparent")  # sfondo trasparente
  cat("  figura:", nome, "\n")
}

# Scrittura di piccoli file .tex (tabelle, valori) da includere con \input
scrivi_tex <- function(righe, nome) {
  writeLines(righe, file.path(dir_fig, paste0(nome, ".tex")))
  cat("  tabella:", nome, "\n")
}
num <- function(x, d = 4) {
  s <- formatC(x, format = "f", digits = d, big.mark = "")
  sub(".", "{,}", s, fixed = TRUE)
}

# ---------------------------------------------------------------------
# Formula di Black-Scholes (con dividendo continuo q)
# ---------------------------------------------------------------------
bs <- function(S, E, r, sigma, tau, q = 0, tipo = "call") {
  out <- numeric(length(S))
  S <- rep_len(S, max(length(S), length(sigma), length(tau)))
  sigma <- rep_len(sigma, length(S)); tau <- rep_len(tau, length(S))
  for (j in seq_along(S)) {
    if (tau[j] <= 0 || sigma[j] <= 0) {
      fw <- S[j] * exp(-q * tau[j]) - E * exp(-r * tau[j])
      out[j] <- if (tipo == "call") max(fw, 0) else max(-fw, 0)
    } else if (S[j] <= 0) {
      out[j] <- if (tipo == "call") 0 else E * exp(-r * tau[j])
    } else {
      d1 <- (log(S[j] / E) + (r - q + sigma[j]^2 / 2) * tau[j]) /
        (sigma[j] * sqrt(tau[j]))
      d2 <- d1 - sigma[j] * sqrt(tau[j])
      out[j] <- if (tipo == "call") {
        S[j] * exp(-q * tau[j]) * pnorm(d1) - E * exp(-r * tau[j]) * pnorm(d2)
      } else {
        E * exp(-r * tau[j]) * pnorm(-d2) - S[j] * exp(-q * tau[j]) * pnorm(-d1)
      }
    }
  }
  out
}

# ---------------------------------------------------------------------
# Algoritmo di Thomas per sistemi tridiagonali
#   a: sottodiagonale (a[1] non usato), b: diagonale,
#   c: sopradiagonale (c[n] non usato), d: termine noto
# ---------------------------------------------------------------------
thomas <- function(a, b, c, d) {
  n <- length(b)
  cp <- numeric(n); dp <- numeric(n); x <- numeric(n)
  cp[1] <- c[1] / b[1]; dp[1] <- d[1] / b[1]
  for (i in 2:n) {
    m <- b[i] - a[i] * cp[i - 1]
    cp[i] <- if (i < n) c[i] / m else 0
    dp[i] <- (d[i] - a[i] * dp[i - 1]) / m
  }
  x[n] <- dp[n]
  for (i in (n - 1):1) x[i] <- dp[i] - cp[i] * x[i + 1]
  x
}

# ---------------------------------------------------------------------
# Differenze finite per la PDE di Black-Scholes nella variabile tau = T - t
#   schema = "esplicito" | "implicito"
#   esercizio = "europea" | "bermuda" (proiezione sul payoff a ogni passo)
#   barriera = NULL oppure U (up-and-out: dominio [0, U], D(t, U) = 0)
# Restituisce list(S, tau, U = matrice NS x Nt, oppure solo l'ultima)
# ---------------------------------------------------------------------
fd_bs <- function(E, r, q, sigma, T, Smax, NS, Nt, tipo = "call",
                  schema = "implicito", esercizio = "europea",
                  barriera = NULL, salva_tutto = FALSE, n_rannacher = 0) {
  if (!is.null(barriera)) Smax <- barriera
  dS <- Smax / (NS - 1); dt <- T / (Nt - 1)
  S <- (0:(NS - 1)) * dS; tau <- (0:(Nt - 1)) * dt
  g <- r - q
  payoff <- if (tipo == "call") pmax(S - E, 0) else pmax(E - S, 0)
  if (!is.null(barriera)) payoff[NS] <- 0
  U <- payoff
  if (salva_tutto) Utot <- matrix(NA, NS, Nt)
  if (salva_tutto) Utot[, 1] <- U
  i <- 2:(NS - 1)
  ai <- g * S[i] * dt / (2 * dS) - 0.5 * sigma^2 * S[i]^2 * dt / dS^2
  bi <- 1 + sigma^2 * S[i]^2 * dt / dS^2 + r * dt
  ci <- -g * S[i] * dt / (2 * dS) - 0.5 * sigma^2 * S[i]^2 * dt / dS^2
  bordo <- function(tk) {
    if (!is.null(barriera)) {
      if (tipo == "call") c(0, 0) else c(E * exp(-r * tk), 0)
    } else if (tipo == "call") {
      c(0, Smax * exp(-q * tk) - E * exp(-r * tk))
    } else {
      c(E * exp(-r * tk), 0)
    }
  }
  for (k in 1:(Nt - 1)) {
    bc <- bordo(tau[k + 1])
    if (schema == "cn" && k > n_rannacher) {
      # Crank-Nicolson: media fra schema esplicito e implicito
      a <- c(0, ai / 2, 0); b <- c(1, 1 + (bi - 1) / 2, 1); cc <- c(0, ci / 2, 0)
      rhs <- U[i] - (ai / 2) * U[i - 1] - ((bi - 1) / 2) * U[i] - (ci / 2) * U[i + 1]
      Unew <- thomas(a, b, cc, c(bc[1], rhs, bc[2]))
    } else if (schema == "esplicito") {
      Unew <- U
      Unew[i] <- U[i] + dt * (g * S[i] * (U[i + 1] - U[i - 1]) / (2 * dS) +
        0.5 * sigma^2 * S[i]^2 * (U[i + 1] - 2 * U[i] + U[i - 1]) / dS^2 -
        r * U[i])
      Unew[1] <- bc[1]; Unew[NS] <- bc[2]
    } else {
      a <- c(0, ai, 0); b <- c(1, bi, 1); cc <- c(0, ci, 0)
      d <- c(bc[1], U[i], bc[2])
      Unew <- thomas(a, b, cc, d)
    }
    if (esercizio == "bermuda") Unew <- pmax(Unew, payoff)
    U <- Unew
    if (salva_tutto) Utot[, k + 1] <- U
  }
  if (salva_tutto) list(S = S, tau = tau, U = Utot) else list(S = S, tau = tau, U = U)
}

# Numero con virgola decimale per le etichette dei grafici
numc <- function(x, d = 4) sub(".", ",", formatC(x, format = "f", digits = d), fixed = TRUE)

# ---------------------------------------------------------------------
# Modello binomiale di Cox-Ross-Rubinstein a n periodi
#   u = exp(sigma sqrt(dt)), d = 1/u, fattore di capitalizzazione exp(r dt)
#   americana = TRUE: esercizio anticipato a ogni nodo
# ---------------------------------------------------------------------
crr <- function(S0, E, r, sigma, T, n, tipo = "call", americana = FALSE) {
  dt <- T / n; u <- exp(sigma * sqrt(dt)); d <- 1 / u
  cap <- exp(r * dt); p <- (cap - d) / (u - d)
  payoff <- function(S) if (tipo == "call") pmax(S - E, 0) else pmax(E - S, 0)
  S <- S0 * u^(0:n) * d^(n:0)          # nodi a scadenza (k salite)
  V <- payoff(S)
  for (j in (n - 1):0) {
    V <- (p * V[2:(j + 2)] + (1 - p) * V[1:(j + 1)]) / cap
    if (americana) V <- pmax(V, payoff(S0 * u^(0:j) * d^(j:0)))
  }
  V
}

# ---------------------------------------------------------------------
# Greche di Black-Scholes (con dividendo continuo q); tau = T - t
# ---------------------------------------------------------------------
greche <- function(S, E, r, sigma, tau, q = 0, tipo = "call") {
  d1 <- (log(S / E) + (r - q + sigma^2 / 2) * tau) / (sigma * sqrt(tau))
  d2 <- d1 - sigma * sqrt(tau)
  nd1 <- dnorm(d1)
  gamma <- exp(-q * tau) * nd1 / (S * sigma * sqrt(tau))
  vega <- S * exp(-q * tau) * nd1 * sqrt(tau)
  if (tipo == "call") {
    delta <- exp(-q * tau) * pnorm(d1)
    theta <- -S * exp(-q * tau) * nd1 * sigma / (2 * sqrt(tau)) +
      q * S * exp(-q * tau) * pnorm(d1) - r * E * exp(-r * tau) * pnorm(d2)
    rho <- E * tau * exp(-r * tau) * pnorm(d2)
  } else {
    delta <- -exp(-q * tau) * pnorm(-d1)
    theta <- -S * exp(-q * tau) * nd1 * sigma / (2 * sqrt(tau)) -
      q * S * exp(-q * tau) * pnorm(-d1) + r * E * exp(-r * tau) * pnorm(-d2)
    rho <- -E * tau * exp(-r * tau) * pnorm(-d2)
  }
  data.frame(delta = delta, gamma = gamma, theta = theta, vega = vega, rho = rho)
}

# ---------------------------------------------------------------------
# Corsivo matematico nelle etichette dei grafici, come nelle formule
# della dispensa: le variabili (lettere isolate, lettere greche minuscole)
# diventano caratteri Unicode "matematici corsivi" (presenti in Latin
# Modern Math); parole, numeri, operatori e greche maiuscole restano in
# tondo. La N delle distribuzioni normali diventa la N calligrafica.
# ---------------------------------------------------------------------
mi_car <- function(ch) {
  cp <- utf8ToInt(ch)
  if (ch == "h") return("ℎ")                            # h corsivo
  if (cp >= 65 && cp <= 90) return(intToUtf8(0x1D434 + cp - 65))   # A-Z
  if (cp >= 97 && cp <= 122) return(intToUtf8(0x1D44E + cp - 97))  # a-z
  if (cp >= 0x3B1 && cp <= 0x3C9) return(intToUtf8(0x1D6FC + cp - 0x3B1))  # α-ω
  ch
}
mi <- function(x) {
  if (!is.character(x)) return(x)
  x <- gsub("(?<![A-Za-z])N\\(", "\U0001D4A9(", x, perl = TRUE)
  # una "e", "o", "a" o "i" minuscola fra due parole e' una congiunzione o
  # una preposizione, non una variabile: la si protegge e resta in tondo
  x <- gsub("(?<=[A-Za-zàèéìòù]{2} )([eoai])(?= [A-Za-zàèéìòù]{2})", "\u0001\\1", x, perl = TRUE)
  pat <- "(?<![A-Za-z\u0001])[A-Za-z](?![A-Za-z'’])|[α-ω]"
  m <- gregexpr(pat, x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(v) vapply(v, mi_car, ""))
  gsub("\u0001", "", x, fixed = TRUE)
}
# nell'ordine Unicode da U+03B1 (alpha) a U+03C9 (omega); "sigma1" e' il sigma finale
greche_nomi <- c("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
                 "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho",
                 "sigma1", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega")
parole_plotmath <- c("bar", "hat", "tilde", "italic", "bold", "plain", "paste", "frac",
                     "sqrt", "list", "sum", "prod", "integral", "over", "group",
                     "bgroup", "widehat", "widetilde", "atop", "phantom", "infinity",
                     "cdots", "ldots", "degree")
mi_nome <- function(n) {
  if (n %in% greche_nomi) return(as.name(mi_car(intToUtf8(0x3B1 + match(n, greche_nomi) - 1))))
  if (grepl("^[A-Za-z]+$", n)) return(as.name(paste(vapply(strsplit(n, "")[[1]], mi_car, ""), collapse = "")))
  as.name(n)
}
mi_expr <- function(e) {
  if (is.name(e)) return(mi_nome(as.character(e)))
  if (is.character(e)) return(mi(e))
  if (is.call(e)) {
    testa <- e[[1]]
    if (is.name(testa) && grepl("^[A-Za-z]+$", as.character(testa)) &&
        !(as.character(testa) %in% parole_plotmath)) e[[1]] <- mi_nome(as.character(testa))
    if (is.call(testa)) e[[1]] <- mi_expr(testa)  # per esempio f[V](v)
    if (length(e) > 1) for (k in 2:length(e)) if (!is.null(e[[k]])) e[[k]] <- mi_expr(e[[k]])
    return(e)
  }
  e
}
mi_dati <- function(d) {
  if (!is.data.frame(d)) return(d)
  for (nm in names(d)) {
    if (is.character(d[[nm]])) d[[nm]] <- mi(d[[nm]])
    else if (is.factor(d[[nm]])) levels(d[[nm]]) <- mi(levels(d[[nm]]))
  }
  d
}
mi_grafico <- function(p) {
  lab <- p$labels
  for (nm in names(lab)) {
    v <- lab[[nm]]
    if (is.expression(v)) lab[[nm]] <- as.expression(lapply(v, mi_expr))
    else if (is.call(v) || is.name(v)) lab[[nm]] <- mi_expr(v)
    else if (is.character(v)) lab[[nm]] <- mi(v)
  }
  p$labels <- lab
  p$data <- mi_dati(p$data)
  for (l in p$layers) {
    l$data <- mi_dati(l$data)
    if (is.character(l$aes_params$label)) l$aes_params$label <- mi(l$aes_params$label)
  }
  p
}
