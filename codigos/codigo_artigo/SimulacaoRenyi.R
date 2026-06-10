
# Divergencia de Renyi como teste de aderencia em tabelas esparsas

library(dplyr)
library(ggplot2)

set.seed(2026)

nrep   <- 20000
sig    <- 0.05
k      <- 10
alphas <- seq(0.1, 2, 0.1)
ns     <- c(20, 50, 100, 300)

# Estatistica de Renyi para uma matriz k x R de contagens (1 coluna por replicacao)
renyi_gof <- function(obs, p0, a) {
  n <- colSums(obs)
  phat <- sweep(obs, 2, n, "/")
  if (abs(a - 1) < 1e-8) {                 # limite alpha -> 1 (G^2)
    L <- phat * log(phat / p0)
    L[phat == 0] <- 0
    return(2 * n * colSums(L))
  }
  (2 * n / (a * (a - 1))) * log(colSums(phat^a * p0^(1 - a)))
}

# Nulo uniforme e duas alternativas
p0 <- rep(1 / k, k)
tilt <- function(p, idx, f) { p[idx] <- p[idx] * f; p / sum(p) }
ord <- order(p0, decreasing = TRUE)
alts <- list("bump (alta prob.)"   = tilt(p0, ord[1:3], 1.8),
             "cauda (baixa prob.)" = tilt(p0, tail(ord, 3), 3.4))

# Para cada n: H0 simulado uma vez (nivel + valor critico calibrado), cada H1 uma vez (poder)
run_n <- function(n) {
  M0 <- rmultinom(nrep, n, p0)
  M1 <- lapply(alts, function(p) rmultinom(nrep, n, p))
  crit_chi <- qchisq(1 - sig, k - 1)
  lapply(alphas, function(a) {
    t0 <- renyi_gof(M0, p0, a)
    crit_cal <- quantile(t0, 1 - sig, names = FALSE)
    tibble(n = n, alpha = a,
           size_chi  = mean(t0 > crit_chi),
           alt       = names(alts),
           power_chi = sapply(M1, function(M) mean(renyi_gof(M, p0, a) > crit_chi)),
           power_cal = sapply(M1, function(M) mean(renyi_gof(M, p0, a) > crit_cal)))
  }) |> bind_rows()
}

resultados <- lapply(ns, run_n) |> bind_rows()
write.csv(resultados, "resultados_renyi.csv", row.names = FALSE)

# Erro tipo I (depende so de H0)
resultados %>%
  distinct(n, alpha, size_chi) %>%
  ggplot(aes(alpha, size_chi, colour = factor(n))) +
  geom_hline(yintercept = sig, linetype = 2, colour = "grey50") +
  geom_line() + geom_point() +
  labs(x = expression(alpha), y = "Erro tipo I", colour = "n") +
  theme_minimal()
ggsave("fig_erro_tipo_I.png", width = 8, height = 4, dpi = 150)

# Poder calibrado por tipo de alternativa
resultados %>%
  ggplot(aes(alpha, power_cal, colour = factor(n))) +
  geom_line() + geom_point() +
  facet_wrap(~ alt) +
  labs(x = expression(alpha), y = "Poder (calibrado)", colour = "n") +
  theme_minimal()
ggsave("fig_poder_calibrado.png", width = 8, height = 4, dpi = 150)