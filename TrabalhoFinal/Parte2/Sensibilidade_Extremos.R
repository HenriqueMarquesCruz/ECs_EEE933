## =====================================================================
## Sensibilidade_Extremos.R — EEE933
## Repete a ANOVA Tipo III (log10 Bab) e o TOST do AnaliseFatorial.R
## com e sem os registros de Bab extrema:
##   Ordem 84: Controle, F, 11 anos, 57,7 uV — interferencia de 60 Hz (artefato)
##   Ordem 49: ND, M, 6 anos, 61,6 uV — forma de onda normal, amplitude alta
## Le Dados_Fatorial_LA3.csv (mesma pasta deste script).
## Saida: tabela na tela e em Resultados_R/sensibilidade_extremos.txt
## =====================================================================

if (!requireNamespace("car", quietly = TRUE)) install.packages("car")
library(car)

arq <- "Dados_Fatorial_LA3.csv"
if (!file.exists(arq) && requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
}
if (!file.exists(arq)) stop("Nao achei ", arq, " em ", getwd())

d0 <- read.csv(arq, stringsAsFactors = FALSE, check.names = FALSE)
d0$Grupo <- factor(d0$Grupo, levels = c("Controle", "ND"))
d0$Sexo  <- factor(d0$Sexo,  levels = c("F", "M"))
d0$Faixa <- factor(d0$Faixa, levels = c("6-14", ">=15"))
d0$y     <- log10(d0$Bab_uV)

options(contrasts = c("contr.sum", "contr.poly"))   # necessario para o Tipo III
alpha  <- 0.05
termos <- c("Grupo", "Sexo", "Faixa", "Grupo:Sexo", "Grupo:Faixa",
            "Sexo:Faixa", "Grupo:Sexo:Faixa")

cenarios <- list("Todos"          = integer(0),
                 "Sem 84"         = 84L,
                 "Sem 49 e 84"    = c(49L, 84L))

analisar <- function(excl) {
  d  <- d0[!(d0$Ordem %in% excl), ]
  m  <- lm(y ~ Grupo * Sexo * Faixa, data = d)
  an <- Anova(m, type = 3)
  sigma <- sqrt(deviance(m) / df.residual(m))
  delta <- 0.5 * sigma
  # TOST igual ao AnaliseFatorial.R: t de duas amostras, variancias iguais,
  # diferenca media(Controle) - media(ND)
  p1 <- t.test(y ~ Grupo, data = d, alternative = "greater", mu = -delta, var.equal = TRUE)$p.value
  p2 <- t.test(y ~ Grupo, data = d, alternative = "less",    mu =  delta, var.equal = TRUE)$p.value
  ic <- t.test(y ~ Grupo, data = d, conf.level = 1 - 2 * alpha, var.equal = TRUE)$conf.int
  c(n = nrow(d),
    SW = shapiro.test(residuals(m))$p.value,
    an[termos, "Pr(>F)"],
    margem_pct = (10^delta - 1) * 100,
    ND_Ctrl_inf_pct = (10^(-ic[2]) - 1) * 100,   # IC 90% de ND/Controle, em %
    ND_Ctrl_sup_pct = (10^(-ic[1]) - 1) * 100,
    equivalente = as.numeric(p1 < alpha && p2 < alpha))
}

res <- sapply(cenarios, function(e) analisar(e))
rownames(res)[3:9] <- termos
tab <- as.data.frame(res)

dir.create("Resultados_R", showWarnings = FALSE)
sink(file.path("Resultados_R", "sensibilidade_extremos.txt"), split = TRUE)
cat("Sensibilidade aos registros de Bab extrema (ANOVA Tipo III em log10 Bab)\n\n")
cat("p-valores (Shapiro-Wilk dos residuos e efeitos):\n")
print(round(tab[c("SW", termos), ], 4))
cat("\nTOST (IC 90% de ND/Controle, em %; margem = +-0,5 sigma convertida em %):\n")
out <- tab[c("n", "margem_pct", "ND_Ctrl_inf_pct", "ND_Ctrl_sup_pct"), ]
print(round(out, 1))
cat("\nEquivalencia demonstrada (1 = sim, 0 = nao):\n")
print(unlist(tab["equivalente", ]))
cat("\nObs.: a margem em % e o limite superior (+); o limite inferior da margem e 10^(-delta) - 1.\n")
sink()
