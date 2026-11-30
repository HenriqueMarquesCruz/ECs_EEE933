## =====================================================================
## AnaliseFatorial.R — EEE933, Proposta: fatorial 2 x 2 x 2 desbalanceado
## Resposta: Bab (LA3) | Fatores: Grupo (Controle/ND), Sexo (F/M), Faixa (6-14/>=15)
## Le Dados_Fatorial_LA3.csv (mesma pasta deste script) e segue o plano:
##   1. Exploratoria (boxplots por combinacao de niveis, graficos de interacao)
##   2. Premissas (Shapiro-Wilk, Fligner-Killeen, Durbin-Watson) em Bab e log10(Bab)
##   3. ANOVA fatorial com soma de quadrados Tipo III (desbalanceado; nao depende da ordem)
##   4. Estimativas dos efeitos e comparacoes multiplas (Tukey)
##   5. Equivalencia (TOST, margem 0,5 sigma) se nao houver efeito do diagnostico
##   6. Plano B / sensibilidade: Kruskal-Wallis e teste de permutacao
## Saidas: pasta Resultados_R (log_analise.txt e figuras .png)
## =====================================================================

## ---- 0. Pacotes, pasta e leitura ----
for (p in c("car", "multcomp")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(car)
library(multcomp)

arq <- "Dados_Fatorial_LA3.csv"
if (!file.exists(arq) && requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
}
if (!file.exists(arq)) {
  stop("Nao achei ", arq, " em ", getwd(),
       ". Use Session > Set Working Directory > To Source File Location.")
}

d <- read.csv(arq, stringsAsFactors = FALSE, check.names = FALSE)
d$Grupo  <- factor(d$Grupo, levels = c("Controle", "ND"))
d$Sexo   <- factor(d$Sexo,  levels = c("F", "M"))
d$Faixa  <- factor(d$Faixa, levels = c("6-14", ">=15"))
d        <- d[order(d$Ordem), ]                       # ordem cronologica (Durbin-Watson)
d$Celula <- interaction(d$Grupo, d$Sexo, d$Faixa, sep = ".")

alpha   <- 0.05
fatores <- c("Grupo", "Sexo", "Faixa")
termos  <- c("Grupo", "Sexo", "Faixa", "Grupo:Sexo", "Grupo:Faixa",
             "Sexo:Faixa", "Grupo:Sexo:Faixa")
set.seed(1)

dir.create("Resultados_R", showWarnings = FALSE)
sink("Resultados_R/log_analise.txt", split = TRUE)

cat("Pacientes:", nrow(d), "\n")

## ---- 1. Exploratoria ----
cat("\n===== 1. Pacientes por combinacao de niveis =====\n")
print(ftable(table(Grupo = d$Grupo, Sexo = d$Sexo, Faixa = d$Faixa)))

cat("\n===== Bab (uV) por combinacao de niveis =====\n")
desc <- aggregate(Bab_uV ~ Grupo + Sexo + Faixa, data = d,
                  FUN = function(x) round(c(n = length(x), media = mean(x), dp = sd(x),
                                            mediana = median(x)), 2))
print(do.call(data.frame, desc))

# Boxplot por combinacao de niveis, ordenado por Faixa > Sexo > Grupo
ordem_cel <- with(expand.grid(Grupo = levels(d$Grupo), Sexo = levels(d$Sexo),
                              Faixa = levels(d$Faixa)),
                  paste(Grupo, Sexo, Faixa, sep = "."))
rot_cel   <- sub("Controle", "Ctrl", gsub("\\.", " ", ordem_cel))
rot_cel   <- sub("6-14", "6–14", sub(">=15", "≥15", rot_cel))
d$CelulaPlot <- factor(as.character(d$Celula), levels = ordem_cel)

png("Resultados_R/boxplot_combinacoes.png", width = 1600, height = 900, res = 150)
par(mar = c(7, 4.5, 2, 1))
boxplot(Bab_uV ~ CelulaPlot, data = d, las = 2, xlab = "", ylab = "Bab (µV)",
        col = rep(c("grey95", "grey80"), 4), outline = FALSE, names = rot_cel,
        ylim = range(d$Bab_uV))   # eixo cobre todos os pontos (outline = FALSE cortava os maiores)
stripchart(Bab_uV ~ CelulaPlot, data = d, vertical = TRUE, method = "jitter",
           pch = 16, col = rgb(0, 0, 0, 0.45), add = TRUE)
abline(v = 4.5, lty = 3)
invisible(dev.off())

# Interacao: medias geometricas (escala da ANOVA em log), mesmo eixo y nos dois paineis
mg     <- aggregate(log10(Bab_uV) ~ Grupo + Sexo + Faixa, data = d, FUN = mean)
mg$geo <- 10^mg[["log10(Bab_uV)"]]
ylim_i <- range(mg$geo) + c(-1, 1)

png("Resultados_R/interacao.png", width = 1600, height = 750, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (fx in levels(d$Faixa)) {
  s <- mg[mg$Faixa == fx, ]
  plot(NA, xlim = c(0.8, 2.2), ylim = ylim_i, xaxt = "n", xlab = "Grupo",
       ylab = "Média geométrica de Bab (µV)",
       main = paste("Faixa", sub("6-14", "6–14", sub(">=15", "≥15", fx))))
  axis(1, at = 1:2, labels = levels(d$Grupo))
  for (k in seq_along(levels(d$Sexo))) {
    sx <- levels(d$Sexo)[k]
    sk <- s[s$Sexo == sx, ]
    v  <- sk$geo[match(levels(d$Grupo), sk$Grupo)]
    lines(1:2, v, type = "b", pch = c(16, 17)[k], lty = k)
  }
  legend("top", legend = levels(d$Sexo), pch = c(16, 17), lty = 1:2,
         title = "Sexo", bty = "n", horiz = TRUE)
}
invisible(dev.off())

## ---- 2. Premissas nas duas escalas ----
checar <- function(resp, rotulo) {
  f  <- as.formula(paste(resp, "~ Grupo * Sexo * Faixa"))
  m  <- aov(f, data = d)
  y  <- model.response(model.frame(m))
  sw <- shapiro.test(residuals(m))
  fk <- fligner.test(y ~ d$Celula)
  dw <- durbinWatsonTest(lm(f, data = d))
  cat(sprintf("\n-- Escala: %s --\n", rotulo))
  cat(sprintf("Shapiro-Wilk (residuos):          W = %.4f | p = %.4f\n", sw$statistic, sw$p.value))
  cat(sprintf("Fligner-Killeen (8 combinacoes):  X2 = %.3f | p = %.4f\n", fk$statistic, fk$p.value))
  cat(sprintf("Durbin-Watson (ordem dos exames): D = %.3f | p = %.4f\n", dw$dw, dw$p))
  png(sprintf("Resultados_R/premissas_%s.png", gsub("[^A-Za-z0-9]", "", rotulo)),
      width = 1600, height = 600, res = 150)
  par(mfrow = c(1, 3))
  qqPlot(residuals(m), pch = 16, main = paste("QQ dos residuos -", rotulo),
         ylab = "Residuos", id = FALSE)
  plot(fitted(m), residuals(m), pch = 16, xlab = "Valores ajustados",
       ylab = "Residuos", main = "Residuos x ajustados"); abline(h = 0, lty = 2)
  plot(residuals(m), type = "b", pch = 16, xlab = "Ordem dos exames",
       ylab = "Residuos", main = "Residuos x ordem"); abline(h = 0, lty = 2)
  invisible(dev.off())
  list(ok = sw$p.value > alpha && fk$p.value > alpha, m = m, resp = resp)
}

cat("\n===== 2. Premissas (alpha =", alpha, ") =====\n")
res_bruto <- checar("Bab_uV", "Bab bruta")
if (all(d$Bab_uV > 0)) {
  res_log <- checar("log10(Bab_uV)", "log10 Bab")
} else {
  cat("\nHa Bab <= 0: escala log nao aplicavel.\n")
  res_log <- list(ok = FALSE)
}

if (res_bruto$ok) {
  escala <- res_bruto
  cat("\n=> Premissas atendidas na escala bruta: ANOVA em Bab.\n")
} else if (res_log$ok) {
  escala <- res_log
  cat("\n=> Premissas falham na escala bruta e sao atendidas em log10: ANOVA em log10(Bab).\n")
  cat("   (diferencas em log10 = razoes de amplitude: 10^diferenca)\n")
} else {
  escala <- if (!is.null(res_log$m)) res_log else res_bruto
  cat("\n=> Premissas falham nas duas escalas: ANOVA apenas como referencia;",
      "conclusoes pelo Plano B (secao 6).\n")
}
resp <- escala$resp
m    <- escala$m

## ---- 3. ANOVA fatorial: soma de quadrados Tipo III ----
# Com dados desbalanceados, a soma de quadrados sequencial (Tipo I, usada pelo aov)
# depende da ordem dos fatores na formula. A soma de quadrados Tipo III testa cada
# efeito ajustado por todos os outros termos do modelo e nao depende da ordem.
# Ela exige contrastes que somam zero (contr.sum).
options(contrasts = c("contr.sum", "contr.poly"))
cat("\n===== 3. ANOVA fatorial, soma de quadrados Tipo III (", resp, ") =====\n", sep = "")
m3  <- lm(as.formula(paste(resp, "~ Grupo * Sexo * Faixa")), data = d)
an3 <- Anova(m3, type = 3)
print(an3)
cat(sprintf("R2 = %.3f\n", summary(m3)$r.squared))

# Conferencia: com outra ordem dos fatores, o Tipo III da o mesmo resultado
m3b  <- lm(as.formula(paste(resp, "~ Faixa * Sexo * Grupo")), data = d)
an3b <- Anova(m3b, type = 3)
cat("\nConferencia (ordem Faixa * Sexo * Grupo), valor-p dos efeitos principais:\n")
print(round(an3b[fatores, "Pr(>F)"], 4))

tab3 <- data.frame(Efeito = termos, F = round(an3[termos, "F value"], 3),
                   p = round(an3[termos, "Pr(>F)"], 4))
tab3$Decisao <- ifelse(tab3$p < alpha, "significativo", "nao significativo")
cat("\nResumo:\n"); print(tab3, row.names = FALSE)
sig <- termos[an3[termos, "Pr(>F)"] < alpha]

# Sensibilidade: mesmos dados com soma de quadrados Tipo II e Tipo I (sequencial).
# Tipo II: cada efeito principal ajustado pelos outros efeitos principais (supoe
# ausencia de interacao com ele). Tipo I: depende da ordem; mostra-se a faixa de
# valores-p nas 6 ordens dos fatores. Apenas para comparacao; a decisao e pelo Tipo III.
cat("\n-- Sensibilidade: p-valor dos efeitos principais com outros tipos de soma de quadrados --\n")
an2 <- Anova(m3, type = 2)
ordens <- list(c("Grupo","Sexo","Faixa"), c("Grupo","Faixa","Sexo"), c("Sexo","Grupo","Faixa"),
               c("Sexo","Faixa","Grupo"), c("Faixa","Grupo","Sexo"), c("Faixa","Sexo","Grupo"))
p1 <- sapply(ordens, function(o) {
  a <- anova(lm(as.formula(paste(resp, "~", paste(o, collapse = " * "))), data = d))
  a[fatores, "Pr(>F)"]
})
rownames(p1) <- fatores
sens <- data.frame(Efeito = fatores,
                   Tipo_I_min = round(apply(p1, 1, min), 4),
                   Tipo_I_max = round(apply(p1, 1, max), 4),
                   Tipo_II    = round(an2[fatores, "Pr(>F)"], 4),
                   Tipo_III   = round(an3[fatores, "Pr(>F)"], 4))
print(sens, row.names = FALSE)

## ---- 4. Estimativas e comparacoes multiplas ----
cat("\n===== 4. Estimativas dos efeitos e comparacoes multiplas =====\n")
# Modelo de medias por combinacao de niveis (8 medias), com contrastes de tratamento
m_cel <- aov(as.formula(paste(resp, "~ Celula")), data = d,
             contrasts = list(Celula = "contr.treatment"))
niv   <- levels(d$Celula)
partes <- strsplit(niv, ".", fixed = TRUE)   # c(Grupo, Sexo, Faixa) de cada combinacao

# Efeitos principais como diferenca de medias marginais nao ponderadas
# (media simples das 4 combinacoes de cada nivel): e o que o Tipo III testa.
cat("\nEfeitos principais (medias marginais nao ponderadas), IC 95%:\n")
K_pr <- t(sapply(seq_along(fatores), function(f) {
  lv <- levels(d[[fatores[f]]])
  ifelse(sapply(partes, `[`, f) == lv[2], 1 / 4, -1 / 4)
}))
colnames(K_pr) <- niv
rownames(K_pr) <- sapply(fatores, function(f) paste0(f, ": ", levels(d[[f]])[2], " - ", levels(d[[f]])[1]))
est <- confint(glht(m_cel, linfct = mcp(Celula = K_pr)), calpha = univariate_calpha())$confint
print(round(est, 4))
if (grepl("log10", resp)) {
  cat("Como razao de amplitude (10^diferenca):\n")
  print(round(10^est, 3))
}

interacoes_sig <- sig[grepl(":", sig)]
if (length(interacoes_sig) > 0) {
  cat("\nInteracao significativa (", paste(interacoes_sig, collapse = ", "),
      "): efeitos simples, comparando so combinacoes que diferem em UM fator.\n", sep = "")
  pares <- combn(seq_along(niv), 2)
  pares <- pares[, apply(pares, 2, function(p) sum(partes[[p[1]]] != partes[[p[2]]]) == 1), drop = FALSE]
  K <- matrix(0, ncol(pares), length(niv), dimnames = list(
    apply(pares, 2, function(p) paste(niv[p[2]], "-", niv[p[1]])), niv))
  for (r in seq_len(ncol(pares))) { K[r, pares[1, r]] <- -1; K[r, pares[2, r]] <- 1 }
  tk <- glht(m_cel, linfct = mcp(Celula = K))
  print(summary(tk)); print(confint(tk))
} else if (length(sig) > 0) {
  cat("\nSem interacao significativa. Efeito(s) principal(is) significativo(s):",
      paste(sig, collapse = ", "), "\n")
  cat("Com 2 niveis por fator, o teste F do Tipo III ja e a comparacao entre os niveis;",
      "a estimativa e o IC estao acima.\n")
} else {
  cat("\nNenhum efeito significativo: comparacoes multiplas nao realizadas.\n")
}

## ---- 5. Equivalencia (TOST) para o diagnostico ----
cat("\n===== 5. Equivalencia Controle x ND (TOST) =====\n")
y_esc <- model.response(model.frame(m))
sigma <- sqrt(deviance(m) / df.residual(m))       # DP residual da ANOVA (raiz do MSE)
delta <- 0.5 * sigma
cat(sprintf("Escala: %s | sigma (raiz do MSE) = %.4f | margem delta* = 0,5 sigma = %.4f\n",
            resp, sigma, delta))

if (an3["Grupo", "Pr(>F)"] >= alpha) {
  dd <- data.frame(y = y_esc, Grupo = d$Grupo)
  # t.test(y ~ Grupo) usa a diferenca media(Controle) - media(ND)
  p1 <- t.test(y ~ Grupo, data = dd, alternative = "greater", mu = -delta, var.equal = TRUE)$p.value
  p2 <- t.test(y ~ Grupo, data = dd, alternative = "less",    mu =  delta, var.equal = TRUE)$p.value
  ic <- t.test(y ~ Grupo, data = dd, conf.level = 1 - 2 * alpha, var.equal = TRUE)$conf.int
  cat(sprintf("H01 (dif = -delta): p = %.4f | H02 (dif = +delta): p = %.4f\n", p1, p2))
  cat(sprintf("IC %d%% da diferenca (Controle - ND): [%.4f; %.4f] | margem: [%.4f; %.4f]\n",
              round(100 * (1 - 2 * alpha)), ic[1], ic[2], -delta, delta))
  cat(ifelse(p1 < alpha && p2 < alpha,
             "=> Equivalencia demonstrada: |Controle - ND| < 0,5 sigma.\n",
             "=> Equivalencia NAO demonstrada (resultado inconclusivo).\n"))
  # Complemento: diferenca ajustada por sexo e faixa (modelo aditivo), IC 90%
  ic_aj <- confint(lm(y ~ Grupo + Sexo + Faixa, data = cbind(dd["y"], d[c("Grupo", "Sexo", "Faixa")]),
                      contrasts = list(Grupo = "contr.treatment", Sexo = "contr.treatment",
                                       Faixa = "contr.treatment")),
                   level = 1 - 2 * alpha)["GrupoND", ]
  cat(sprintf("Complemento - diferenca ND - Controle ajustada por sexo e faixa, IC 90%%: [%.4f; %.4f]\n",
              ic_aj[1], ic_aj[2]))
} else {
  cat("Grupo significativo: TOST nao se aplica (ver secoes 3 e 4).\n")
}

## ---- 6. Plano B / sensibilidade (nao parametrico) ----
cat("\n===== 6. Plano B / sensibilidade =====\n")
kw <- kruskal.test(Bab_uV ~ Celula, data = d)
cat(sprintf("Kruskal-Wallis entre as 8 combinacoes de niveis: X2 = %.3f | gl = %d | p = %.4f\n",
            kw$statistic, kw$parameter, kw$p.value))
cat("(so indica se alguma combinacao difere; nao separa efeitos principais e interacoes)\n")

x_c <- d$Bab_uV[d$Grupo == "Controle"]; x_n <- d$Bab_uV[d$Grupo == "ND"]
t_hat  <- mean(x_n) - mean(x_c)
R      <- 9999
todos  <- c(x_c, x_n)
t_perm <- replicate(R, { s <- sample(todos); mean(s[-seq_along(x_c)]) - mean(s[seq_along(x_c)]) })
p_perm <- (1 + sum(abs(t_perm) >= abs(t_hat))) / (R + 1)
cat(sprintf("Permutacao (media ND - Controle, bilateral, R = %d): dif = %.3f uV | p = %.4f\n",
            R, t_hat, p_perm))

sink()
cat("\nLog e figuras salvos em", file.path(getwd(), "Resultados_R"), "\n")