
# ============================================================================
# Tamaño de muestra en regresión logística: simulación Monte Carlo (R base)
# Métodos: EPV, Hsieh, Demidenko, UF (Ec. 3 original) y UF-E (empírico nuevo)
# Autores: E. Maya Guzmán, M. D. Hernández Ripalda
#
# Uso:
#   Rscript simulacion_tamano_muestra.R simular   # reanudable (resultados.csv)
#   Rscript simulacion_tamano_muestra.R analizar  # tablas, figuras, Challenger
#   Rscript simulacion_tamano_muestra.R verificar # potencia con cada n
#
# UF-E es PRELIMINAR: su verificación externa en ingeniería, ciencias sociales
# y medicina está pendiente (ver protocolo al final).
# ============================================================================

ALFA <- 0.05; POTENCIA <- 0.80
ZA <- qnorm(1 - ALFA / 2); ZB <- qnorm(POTENCIA)
REPS <- 1000          # réplicas por punto de búsqueda y de verificación
GAMMA <- log(1.3)     # coeficiente de la interacción X1*X2
BETA_SEC <- 0.2       # coeficientes secundarios
SEMILLA <- 20261214

disenio <- expand.grid(D = c(.1, .2, .3, .4, .5), OR = c(1.5, 2, 2.5),
                       p = c(3, 5, 10, 15), rho = c(0, .3, .6), inter = c(0, 1))
disenio$id <- seq_len(nrow(disenio))

# ---- Generación de datos ---------------------------------------------------
gen_X <- function(n, p, rho) {          # normales equicorrelacionadas
  z0 <- rnorm(n)
  sqrt(rho) * z0 + sqrt(1 - rho) * matrix(rnorm(n * p), n, p)
}
matriz_modelo <- function(X, inter) {
  if (inter == 1) cbind(1, X, X[, 1] * X[, 2]) else cbind(1, X)
}
coeficientes <- function(s) {           # sin intercepto
  c(log(s$OR), rep(BETA_SEC, s$p - 1), if (s$inter == 1) GAMMA)
}
calibrar_b0 <- function(s, m = 100000) { # fija la prevalencia marginal en D
  M <- matriz_modelo(gen_X(m, s$p, s$rho), s$inter)[, -1]
  eta <- drop(M %*% coeficientes(s))
  uniroot(function(b0) mean(plogis(b0 + eta)) - s$D, c(-25, 25))$root
}

# ---- Ajuste IRLS y prueba de Wald sobre beta1 ------------------------------
ajustar <- function(M, y) {
  b <- numeric(ncol(M)); b[1] <- qlogis(min(max(mean(y), .01), .99))
  for (it in 1:25) {
    mu <- plogis(drop(M %*% b)); w <- mu * (1 - mu)
    H <- crossprod(M * sqrt(w))
    R <- tryCatch(chol(H), error = function(e) NULL)
    if (is.null(R)) return(c(sig = 0, falla = 1))
    paso <- backsolve(R, forwardsolve(t(R), crossprod(M, y - mu)))
    b <- b + drop(paso)
    if (max(abs(b)) > 15) return(c(sig = 0, falla = 1))   # separación
    if (max(abs(paso)) < 1e-4) {
      se <- sqrt(chol2inv(R)[2, 2])
      return(c(sig = as.numeric(b[2] / se > ZA), falla = 0))
    }
  }
  c(sig = 0, falla = 1)
}
potencia_sim <- function(n, s, b0, reps = REPS) {
  beta <- c(b0, coeficientes(s))
  r <- vapply(seq_len(reps), function(i) {
    M <- matriz_modelo(gen_X(n, s$p, s$rho), s$inter)
    y <- as.numeric(runif(n) < plogis(drop(M %*% beta)))
    ajustar(M, y)
  }, numeric(2))
  c(pot = mean(r[1, ]), falla = mean(r[2, ]))
}

# ---- Fórmulas analíticas ---------------------------------------------------
vif <- function(p, rho) 1 / (1 - rho^2 * (p - 1) / (1 + (p - 2) * rho))
n_epv <- function(D, p) 10 * p / D
n_hsieh <- function(D, OR, p, rho)
  (ZA + ZB)^2 / (log(OR)^2 * D * (1 - D)) * vif(p, rho)
n_demidenko <- function(D, OR, p, rho) { # predictor N(0,1), dos varianzas
  b1 <- log(OR)
  E <- function(f) integrate(function(x) f(x) * dnorm(x), -10, 10)$value
  b0 <- uniroot(function(a) E(function(x) plogis(a + b1 * x)) - D,
                c(-20, 20))$root
  w <- function(x) { m <- plogis(b0 + b1 * x); m * (1 - m) }
  s0 <- E(w); s1 <- E(function(x) x * w(x)); s2 <- E(function(x) x^2 * w(x))
  V1 <- s0 / (s0 * s2 - s1^2); V0 <- 1 / (D * (1 - D))
  (ZA * sqrt(V0) + ZB * sqrt(V1))^2 / b1^2 * vif(p, rho)
}
n_uf_original <- function(D, p, C) POTENCIA * D * p * (1 + log(1 + p)) + C

# ---- Búsqueda del n empírico -----------------------------------------------
n_empirico <- function(s) {
  set.seed(SEMILLA + s$id)
  b0 <- calibrar_b0(s)
  nD <- n_demidenko(s$D, s$OR, s$p, s$rho)
  n <- max(ceiling(1.15 * nD), 4 * s$p); ns <- pw <- NULL
  for (i in 1:3) {
    r <- potencia_sim(n, s, b0)
    ns <- c(ns, n); pw <- c(pw, r["pot"])
    # modelo local: z(potencia) = k * sqrt(n) - ZA
    k <- mean((qnorm(pmin(pmax(pw, .02), .98)) + ZA) / sqrt(ns))
    n <- max(ceiling(((ZA + ZB) / k)^2), s$p + 10)
  }
  v <- potencia_sim(n, s, b0)            # verificación independiente
  data.frame(s, n_emp = n, k = k, pot_verif = unname(v["pot"]),
             falla = unname(v["falla"]), n_dem = nD,
             n_hsieh = n_hsieh(s$D, s$OR, s$p, s$rho),
             n_epv = n_epv(s$D, s$p),
             n_uf = n_uf_original(s$D, s$p, ifelse(s$inter == 1, 1.5, 1)))
}

simular <- function(archivo = "resultados.csv", limite_seg = Inf) {
  t0 <- Sys.time()
  hechos <- if (file.exists(archivo)) read.csv(archivo)$id else integer(0)
  for (i in setdiff(disenio$id, hechos)) {
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > limite_seg) break
    r <- n_empirico(disenio[i, ])
    write.table(r, archivo, sep = ",", row.names = FALSE,
                col.names = !file.exists(archivo), append = file.exists(archivo))
  }
  cat("Escenarios terminados:", nrow(read.csv(archivo)), "de", nrow(disenio), "\n")
}

# ---- UF-E: corrección empírica sobre Demidenko -----------------------------
# n_UFE = n_Demidenko * exp(g0 + g1*p + g2*ln(OR)^2 + g3*D + g4*rho + g5*inter)
FORMA <- log(n_emp / n_dem) ~ p + I(log(OR)^2) + D + rho + inter

analizar <- function(archivo = "resultados.csv") {
  d <- read.csv(archivo); d <- d[order(d$id), ]
  stopifnot(nrow(d) == nrow(disenio))
  set.seed(SEMILLA)
  d$conjunto <- "validacion"
  d$conjunto[sample(nrow(d), round(.7 * nrow(d)))] <- "calibracion"
  mod <- lm(FORMA, data = d[d$conjunto == "calibracion", ])
  d$n_ufe <- d$n_dem * exp(predict(mod, d))
  write.csv(d, "resultados_completos.csv", row.names = FALSE)
  print(summary(mod)); print(round(coef(mod), 4))

  v <- d[d$conjunto == "validacion", ]
  met <- c(EPV = "n_epv", Hsieh = "n_hsieh", Demidenko = "n_dem",
           UF_Ec3 = "n_uf", UF_E = "n_ufe")
  resumen <- function(x) t(sapply(met, function(m) {
    e <- (x[[m]] - x$n_emp) / x$n_emp
    pot <- pnorm(x$k * sqrt(x[[m]]) - ZA)   # potencia estimada por la curva
    if (m == "n_uf") pot[] <- NA            # fuera del rango de la curva
    c(sesgo_pct = 100 * mean(e), error_abs_pct = 100 * mean(abs(e)),
      dentro_10pct = 100 * mean(abs(e) <= .10), potencia = mean(pot))
  }))
  cat("\n== Validación (escenarios no usados para calibrar) ==\n")
  r <- resumen(v); print(round(r, 3)); write.csv(r, "tabla_validacion.csv")
  for (f in c("p", "rho", "inter", "D", "OR")) {
    cat("\n-- Error absoluto (%) por", f, "--\n")
    tb <- sapply(split(v, v[[f]]), function(x) resumen(x)[, "error_abs_pct"])
    print(round(tb, 1))
  }
  cat("\nPotencia verificada en n_emp:", round(quantile(d$pot_verif, c(0,.025,.5,.975,1)), 3),
      "\nTasa media de fallas:", mean(d$falla), "\n")

  graficar(v, guardar = TRUE)
  challenger()
}

# ---- Potencia simulada con el n que propone cada método -------------------
verificar <- function(archivo = "potencia_metodos.csv", limite_seg = Inf) {
  t0 <- Sys.time(); d <- read.csv("resultados_completos.csv")
  hechos <- if (file.exists(archivo)) read.csv(archivo)$id else integer(0)
  for (i in setdiff(d$id, hechos)) {
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > limite_seg) break
    s <- d[d$id == i, ]; set.seed(2 * SEMILLA + i); b0 <- calibrar_b0(s)
    pot <- sapply(c(EPV = "n_epv", Hsieh = "n_hsieh", Demidenko = "n_dem",
                    UF_E = "n_ufe"),
                  function(m) potencia_sim(ceiling(s[[m]]), s, b0)["pot"])
    names(pot) <- c("EPV", "Hsieh", "Demidenko", "UF_E")
    write.table(data.frame(id = i, conjunto = s$conjunto, t(pot)), archivo,
                sep = ",", row.names = FALSE, col.names = !file.exists(archivo),
                append = file.exists(archivo))
  }
  cat("Verificados:", nrow(read.csv(archivo)), "de", nrow(d), "\n")
}

# ---- Gráficos: se muestran en el panel Plots de RStudio y se guardan -------
graficar <- function(v, guardar = TRUE) {
  dibujar1 <- function() {
    ms <- c("n_hsieh", "n_dem", "n_ufe")
    mm <- sapply(ms, function(m)
      tapply(100 * abs(v[[m]] - v$n_emp) / v$n_emp, v$p, mean))
    matplot(as.numeric(rownames(mm)), mm, type = "b", pch = 15:17, lty = 1:3,
            col = 1:3, xlab = "Número de predictores (p)",
            ylab = "Error absoluto relativo medio (%)",
            main = "Error del tamaño de muestra según p",
            ylim = c(0, max(mm) * 1.2))
    legend("topleft", c("Hsieh", "Demidenko", "UF-E"), pch = 15:17,
           lty = 1:3, col = 1:3, bty = "n")
  }
  dibujar2 <- function() {
    op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2, 1)); on.exit(par(op))
    nom <- c(n_epv = "EPV", n_hsieh = "Hsieh", n_dem = "Demidenko", n_ufe = "UF-E")
    for (m in names(nom)) {
      plot(v$n_emp, v[[m]], log = "xy", pch = 1, cex = .6,
           xlab = "n empírico", ylab = "n del método", main = nom[m])
      abline(0, 1, lty = 2)
    }
  }
  dibujar1(); dibujar2()                      # panel Plots (use las flechas)
  if (guardar) {
    png("figura1_error_por_p.png", 1800, 1100, res = 220); dibujar1(); dev.off()
    png("figura2_n_estimado_vs_empirico.png", 1800, 1600, res = 220)
    dibujar2(); dev.off()
  }
  invisible(NULL)
}

# ---- UF-E con los coeficientes publicados (dominio: rejilla simulada) ------
# D en [0.1, 0.5]; OR en [1.5, 2.5]; p en [3, 15]; rho en [0, 0.6]; inter 0/1
COEF_UFE <- c(intercepto = -0.2104073197, p = 0.0319851345, lnOR2 = 0.2114921641, D = -0.0505457313, rho = 0.3750156546, inter = 0.0820460228)
n_ufe <- function(D, OR, p, rho = 0, inter = 0) {
  n_demidenko(D, OR, p, rho) *
    exp(sum(COEF_UFE * c(1, p, log(OR)^2, D, rho, inter)))
}

# ---- Demostración rápida (minutos): gráficos en el panel Plots -------------
demo_rapido <- function(n_escenarios = 12, reps = 300) {
  REPS <<- reps                                # menos réplicas: solo ilustrativo
  set.seed(SEMILLA)
  sub <- disenio[sample(nrow(disenio), n_escenarios), ]
  res <- do.call(rbind, lapply(seq_len(nrow(sub)), function(i) {
    cat("Escenario", i, "de", nrow(sub), "\n")
    r <- n_empirico(sub[i, ])
    r$n_ufe <- n_ufe(r$D, r$OR, r$p, r$rho, r$inter); r
  }))
  graficar(res, guardar = FALSE)
  print(round(res[, c("D","OR","p","rho","inter","n_emp","n_hsieh","n_dem","n_ufe")], 1))
  invisible(res)
}

# ---- Punto de entrada -------------------------------------------------------
# En RStudio: setwd("carpeta con este script"); source("simulacion_tamano_muestra.R")
#   ejecutar("demo")      # minutos; gráficos en el panel Plots
#   ejecutar("analizar")  # usa resultados.csv incluido: tablas y gráficos
#   ejecutar("simular")   # corrida completa (reanudable, unos 25 min)
#   ejecutar("verificar") # potencia con el n de cada método (unos 25 min)
ejecutar <- function(que = "analizar", limite_seg = Inf) {
  switch(que,
    demo = demo_rapido(),
    simular = simular(limite_seg = limite_seg),
    analizar = analizar(),
    verificar = verificar(limite_seg = limite_seg),
    stop("Opciones: demo, simular, analizar, verificar"))
}

# ---- Ilustración: Challenger (Dalal et al., 1989) --------------------------
challenger <- function() {
  temp <- c(66,70,69,68,67,72,73,70,57,63,70,78,67,53,67,75,70,81,76,79,75,76,58)
  falla <- c(0,1,0,0,0,0,0,0,1,1,1,0,0,1,0,0,0,0,0,0,1,0,1)
  m <- glm(falla ~ temp, family = binomial)
  OR_de <- exp(-coef(m)[2] * sd(temp))   # OR por 1 DE de descenso
  D <- mean(falla)
  cat("\n== Challenger ==\n"); print(summary(m)$coefficients)
  cat("DE temp:", sd(temp), " OR por DE:", OR_de, " D:", D,
      "\nn Hsieh:", n_hsieh(D, OR_de, 1, 0),
      " n Demidenko:", n_demidenko(D, OR_de, 1, 0), "\n")
}

# ---- Aplicación a datos nuevos (verificación pendiente) --------------------
# datos: data.frame con respuesta 0/1 y predictores numéricos.
# Estima D, OR (por 1 DE), p y rho de un PILOTO y devuelve n por método.
n_desde_piloto <- function(datos, respuesta, principal) {
  y <- datos[[respuesta]]
  X <- scale(datos[, setdiff(names(datos), respuesta), drop = FALSE])
  m <- glm(y ~ X, family = binomial)
  OR <- exp(abs(coef(m)[paste0("X", principal)])); p <- ncol(X)
  R2 <- if (p > 1) summary(lm(X[, principal] ~ X[, colnames(X) != principal]))$r.squared else 0
  c(D = mean(y), OR = unname(OR), p = p,
    Hsieh = n_hsieh(mean(y), unname(OR), 1, 0) / (1 - R2),
    Demidenko = n_demidenko(mean(y), unname(OR), 1, 0) / (1 - R2))
}
# PROTOCOLO PENDIENTE (no ejecutado):
#  1. Ingeniería: defecto/no defecto o falla/no falla de proceso.
#  2. Ciencias sociales: p. ej., deserción escolar.
#  3. Medicina: diagnóstico o desenlace clínico.
#  En cada área: registrar el análisis antes, usar una base grande como
#  población, remuestrear tamaños n, medir la potencia real de cada método y
#  no recalibrar UF-E con los datos de verificación.

if (!interactive()) {

  a <- commandArgs(trailingOnly = TRUE)
  if (length(a)) ejecutar(a[1], if (length(a) > 1) as.numeric(a[2]) else Inf)
} else {
  message("Listo. Use ejecutar(\"demo\"), ejecutar(\"analizar\"), ",
          "ejecutar(\"simular\") o ejecutar(\"verificar\").")
}
