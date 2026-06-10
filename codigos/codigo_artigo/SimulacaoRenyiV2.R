# O papel do parametro de ordem alpha na divergencia de Renyi
# para testes de aderencia com categorias raras (tabelas esparsas)

library(dplyr)
library(tidyr)
library(ggplot2)

set.seed(981348530)

sig <- 0.05
M   <- 8          # numero de categorias
n   <- 2000       # tamanho amostral
r   <- 5000       # replicacoes de Monte Carlo

# Estatistica de Renyi (matriz M x R de contagens; pi0 = freq. relativas esperadas)
D_renyi <- function(obs, pi0, alpha) {
  N <- colSums(obs); phat <- sweep(obs, 2, N, "/")
  (2 * N / (alpha * (alpha - 1))) * log(colSums((pi0^alpha) * (phat^(1 - alpha))))
}
# Pearson (baseline separado)
D_chi2 <- function(obs, pi0) {
  N <- colSums(obs); phat <- sweep(obs, 2, N, "/")
  N * colSums((phat - pi0)^2 / pi0)
}
# Geometrica truncada em {0,...,M-1}
tgeom <- function(p, M) dgeom(0:(M - 1), p) / pgeom(M - 1, p)

crit <- qchisq(1 - sig, M - 1)

# ---------------------------------------------------------------------------
# Estudo 1 - papel de alpha no ERRO TIPO I sob diferentes niveis de esparsidade
# p0 maior => cauda mais rara => maior esparsidade
# ---------------------------------------------------------------------------
alpha_grid <- c(0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
p0_grid    <- c(0.5, 0.7, 0.9)

nivel <- lapply(p0_grid, function(p0) {
  pi0 <- tgeom(p0, M); M0 <- rmultinom(r, n, pi0)
  tibble(p0 = p0, alpha = alpha_grid,
         nivel   = sapply(alpha_grid, function(a) mean(D_renyi(M0, pi0, a) > crit)),
         pearson = mean(D_chi2(M0, pi0) > crit))
}) %>% bind_rows()

write.csv(nivel, "nivel_renyi.csv", row.names = FALSE)

ggplot(nivel, aes(alpha, nivel)) +
  geom_hline(yintercept = sig, linetype = 2, colour = "grey50") +
  geom_hline(aes(yintercept = pearson), linetype = 3, colour = "firebrick") +
  geom_line() + geom_point() +
  scale_x_log10() +
  facet_wrap(~ p0, labeller = label_both) +
  labs(x = expression(alpha ~ "(escala log)"), y = "Erro tipo I",
       caption = "tracejado cinza = nivel nominal; pontilhado vermelho = Pearson") +
  theme_minimal()
ggsave("fig_erro_tipo_I.png", width = 9, height = 3.5, dpi = 150)

# ---------------------------------------------------------------------------
# Estudo 2 - poder B(p) em torno de p0, para alpha pequenos vs Pearson
# (valor critico qui-quadrado, como no estudo do professor)
# ---------------------------------------------------------------------------
p0_pow   <- 0.7
p1_grid  <- seq(0.60, 0.80, by = 0.01)
alpha_pow <- c(0.001, 0.1, 0.5)
pi0 <- tgeom(p0_pow, M)

poder <- lapply(p1_grid, function(p1) {
  M1 <- rmultinom(r, n, tgeom(p1, M))
  tibble(p1 = p1,
         estatistica = c(paste0("alpha = ", alpha_pow), "Pearson"),
         poder = c(sapply(alpha_pow, function(a) mean(D_renyi(M1, pi0, a) > crit)),
                   mean(D_chi2(M1, pi0) > crit)))
}) %>% bind_rows()

write.csv(poder, "poder_renyi.csv", row.names = FALSE)

ggplot(poder, aes(p1, poder, colour = estatistica, linetype = estatistica)) +
  geom_hline(yintercept = sig, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = p0_pow, linetype = 3, colour = "grey70") +
  geom_line(linewidth = 0.9) +
  ylim(0, 1) +
  labs(x = expression(italic(p)[1]), y = expression(B(italic(p))), colour = NULL, linetype = NULL) +
  theme_minimal()
ggsave("fig_poder.png", width = 7, height = 4, dpi = 150)

# ---------------------------------------------------------------------------
# Tabela de nivel no console 
# ---------------------------------------------------------------------------
nivel %>%
  select(p0, alpha, nivel) %>%
  tidyr::pivot_wider(names_from = p0, values_from = nivel, names_prefix = "p0=") %>%
  print(n = Inf)
