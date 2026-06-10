# Divergencia de Renyi em testes de aderencia com categorias raras
# Convencao Matsushita et al.: D = (2n/(a(a-1))) log(sum pi0^a phat^(1-a)), a em (0,1)

library(dplyr); library(tidyr); library(ggplot2)
set.seed(981348530)

sig <- 0.05; M <- 8; n <- 2000; r <- 5000
crit <- qchisq(1 - sig, M - 1)

D_renyi <- function(obs, pi0, a) { #RenyiPack1.R
  N <- colSums(obs); phat <- sweep(obs, 2, N, "/")
  (2 * N / (a * (a - 1))) * log(colSums(pi0^a * phat^(1 - a)))
}
D_chi2 <- function(obs, pi0) {
  N <- colSums(obs); phat <- sweep(obs, 2, N, "/")
  N * colSums((phat - pi0)^2 / pi0)
}
tgeom <- function(p, M) dgeom(0:(M - 1), p) / pgeom(M - 1, p) #R40 - Example 1.txt

# Estudo 1: erro tipo I vs alpha em tres niveis de esparsidade (p0 maior = cauda mais rara)
alpha_grid <- c(0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)

nivel <- lapply(c(0.5, 0.7, 0.9), function(p0) {
  pi0 <- tgeom(p0, M); M0 <- rmultinom(r, n, pi0)
  tibble(p0 = p0, alpha = alpha_grid,
         nivel   = sapply(alpha_grid, function(a) mean(D_renyi(M0, pi0, a) > crit)),
         pearson = mean(D_chi2(M0, pi0) > crit))
}) |> bind_rows()
write.csv(nivel, "nivel_renyi.csv", row.names = FALSE)

# Tabela de nivel (alpha x esparsidade), com a linha do Pearson
tab_nivel <- nivel |>
  transmute(alpha = as.character(alpha), p0, nivel) |>
  bind_rows(distinct(nivel, p0, pearson) |>
              transmute(alpha = "Pearson", p0, nivel = pearson)) |>
  pivot_wider(names_from = p0, values_from = nivel, names_prefix = "p0=") |>
  mutate(across(where(is.numeric), \(x) round(x, 3)))
cat("\n=== Erro tipo I (nominal 0.05) ===\n"); print(tab_nivel, n = Inf)

ggplot(nivel, aes(alpha, nivel)) +
  geom_hline(yintercept = sig, linetype = 2, colour = "grey50") +
  geom_hline(aes(yintercept = pearson), linetype = 3, colour = "firebrick") +
  geom_line() + geom_point() + scale_x_log10() +
  facet_wrap(~ p0, labeller = label_both) +
  labs(x = expression(alpha), y = "Erro tipo I") + theme_minimal()
ggsave("fig_erro_tipo_I.png", width = 9, height = 3.5, dpi = 150)

# Estudo 2: poder B(p) em torno de p0 = 0.7, alpha pequenos vs Pearson
p0 <- 0.7; alpha_pow <- c(0.001, 0.1, 0.5); pi0 <- tgeom(p0, M)

poder <- lapply(seq(0.60, 0.80, 0.01), function(p1) {
  M1 <- rmultinom(r, n, tgeom(p1, M))
  tibble(p1 = p1, estatistica = c(paste0("alpha = ", alpha_pow), "Pearson"),
         poder = c(sapply(alpha_pow, function(a) mean(D_renyi(M1, pi0, a) > crit)),
                   mean(D_chi2(M1, pi0) > crit)))
}) |> bind_rows()
write.csv(poder, "poder_renyi.csv", row.names = FALSE)

# Tabela de poder (p1 x estatistica)
tab_poder <- poder |>
  pivot_wider(names_from = estatistica, values_from = poder) |>
  mutate(across(where(is.numeric), \(x) round(x, 3)))
cat("\n=== Poder B(p1), p0 = 0.7 ===\n"); print(tab_poder, n = Inf)

ggplot(poder, aes(p1, poder, colour = estatistica, linetype = estatistica)) +
  geom_hline(yintercept = sig, linetype = 2, colour = "grey50") +
  geom_line(linewidth = 0.9) + ylim(0, 1) +
  labs(x = expression(italic(p)[1]), y = expression(B(italic(p))),
       colour = NULL, linetype = NULL) + theme_minimal()
ggsave("fig_poder.png", width = 7, height = 4, dpi = 150)

# Amostra da base gerada sob H0 (p0 = 0.7): esperado vs 5 tabelas simuladas
set.seed(1)
pi0_ex <- tgeom(0.7, M)
ex <- rmultinom(5, n, pi0_ex); colnames(ex) <- paste0("sim", 1:5)
base_exemplo <- tibble(categoria = 0:(M - 1),
                       pi0 = round(pi0_ex, 5),
                       esperado = round(n * pi0_ex, 1)) |>
  bind_cols(as_tibble(ex))
cat("\n=== Base gerada (H0, p0 = 0.7): contagem esperada vs simulacoes ===\n")
print(base_exemplo, n = Inf)

