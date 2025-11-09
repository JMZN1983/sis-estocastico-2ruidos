# ============================================================
#  SIS Estocástico (reducción de ruido) — Monte Carlo + Euler–Maruyama
#  Fig. 1: Extinción (R0s<1) — trayectorias, Tmax=60
#  Fig. 2: Persistencia (R0s>1) — trayectorias (arriba) & densidades estacionarias (abajo), Tmax=300
#  Fig. 3: Umbral R0s=1 — trayectorias (arriba) & densidad empírica final (abajo), Tmax=300
#  Paleta Okabe–Ito, paneles limpios .
# ============================================================

# ---------------------------
# Paquetes utizados
# ---------------------------
paquetes <- c("ggplot2", "patchwork", "dplyr", "knitr", "scales")
for (p in paquetes) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2); library(patchwork); library(dplyr); library(knitr); library(scales)

set.seed(2025)

# ---------------------------
# Estilo y paleta de colores 
# ---------------------------
paleta_okabe_ito <- c(
  negro  = "#000000", naranja = "#E69F00", cielo = "#56B4E9", azulado = "#0072B2",
  bermellon = "#D55E00", verde  = "#009E73", amarillo = "#F0E442", purpura = "#CC79A7", gris = "#999999"
)

tema_q1 <- function(){
  theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          plot.title  = element_text(face = "bold"),
          strip.text  = element_text(face = "bold"),
          legend.position = "top",
          axis.title.x = element_text(margin = margin(t = 6)),
          axis.title.y = element_text(margin = margin(r = 6)))
}

# ---------------------------
# Definiciones del modelo
# ---------------------------

# R0s = beta/(mu+gamma) - rho^2/(2*(mu+gamma))
# (El término -rho^2/(2*(mu+gamma)) proviene de la corrección de Itô
#  luego de trabajar con la transformación logit y combinar ruidos.)
calcular_R0s <- function(beta, mu, gamma, rho){
  beta/(mu + gamma) - rho^2/(2*(mu + gamma))
}

# Deriva del SDE en z(t) para el esquema de Euler–Maruyama:
# z_{t+dt} = z_t + b(z_t) dt + sigma(z_t) dW_t,  dW_t ~ N(0, dt)
# b(z) = beta*z*(1-z) - (mu+gamma)*z + (sigma^2/2)*z*(1-z)*(1-2z)
deriva_b <- function(z, beta, mu, gamma, sigma){
  beta*z*(1 - z) - (mu + gamma)*z + (sigma^2/2)*z*(1 - z)*(1 - 2*z)
}

# ---------------------------
# Simulación con Euler–Maruyama
# ---------------------------
# Esquema EM clásico 1D: z_{n+1} = z_n + b(z_n)*dt + h(z_n)*sqrt(dt)*N(0,1)
# Aquí: h(z) = kappa * z * (1 - z), con kappa = sqrt(sigma^2 + rho^2)
# - Generamos incrementos brownianos dW ~ N(0, dt).
# - Proyectamos el valor a [0,1] para evitar "fugas" numéricas debido a discretización,
#   lo que elimina absorciones falsas en 0/1 por pasos grandes (mejora estabilidad).
# - Este proyector es una práctica numérica; el proceso continuo permanece en (0,1).
simular_trayectoria_EM <- function(z_inicial, dt, pasos, beta, mu, gamma, sigma, rho){
  kappa <- sqrt(sigma^2 + rho^2)  #  (dos ruidos combinados)
  z <- numeric(pasos + 1)
  z[1] <- z_inicial
  for (t in 1:pasos){
    dW <- rnorm(1, mean = 0, sd = sqrt(dt))  # incremento browniano ~ N(0, dt)
    z_prox <- z[t] +
      deriva_b(z[t], beta, mu, gamma, sigma)*dt +  # término determinista (deriva)
      kappa * z[t]*(1 - z[t]) * dW                 # término estocástico
    # Proyección a [0,1] por estabilidad numérica
    z[t+1] <- max(0, min(1, z_prox))
  }
  z
}

# ---------------------------
# Densidad estacionaria teórica π(z) y momentos (solo persistencia)
# ---------------------------
# Parámetros (m, j, ell) usados en la fórmula cerrada de π(z).
obtener_m_j_ell <- function(beta, mu, gamma, sigma, rho){
  den <- sigma^2 + rho^2
  m   <- (2*beta - 2*(mu+gamma) + sigma^2) / den
  j   <- (-2*beta + 2*(mu+gamma) + sigma^2) / den
  ell <-  2*(mu+gamma) / den
  list(m = m, j = j, ell = ell)
}

pi_sin_normalizar <- function(z, m, j, ell){
  # Protección numérica contra 0 y 1 exactos
  z <- pmin(pmax(z, 1e-9), 1 - 1e-9)
  z^(m - 2) * (1 - z)^(j - 2) * exp(-ell/(1 - z))
}

constante_normalizacion_pi <- function(m, j, ell){
  # Integramos numéricamente en (0,1) para obtener K^{-1}
  valor <- integrate(function(x) pi_sin_normalizar(x, m, j, ell),
                     lower = 0, upper = 1, rel.tol = 1e-8, subdivisions = 8000)$value
  1/valor
}

pi_numerica <- function(z, m, j, ell){
  K <- constante_normalizacion_pi(m, j, ell)
  K * pi_sin_normalizar(z, m, j, ell)
}

momento_teorico <- function(r, m, j, ell){
  # M_r = ∫ x^r π(x) dx = K ∫ x^r [núcleo] dx
  K <- constante_normalizacion_pi(m, j, ell)
  integrate(function(x) x^r * K * pi_sin_normalizar(x, m, j, ell),
            lower = 0, upper = 1, rel.tol = 1e-8, subdivisions = 8000)$value
}

# ---------------------------
# Gráficos — utilidades
# ---------------------------

# Trayectorias para un caso (con estadísticos tipo Monte Carlo)
# - Repetimos N_estadísticos trayectorias (Monte Carlo) para resumir con mediana e IQR.
graficar_trayectorias_caso <- function(caso, T_max, dt = 0.1,
                                       N_estadisticos = 220, N_trayectorias_mostrar = 60,
                                       mostrar_mediana = TRUE, mostrar_IQR = TRUE,
                                       salto_eje_x = 10){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  tiempo <- seq(0, T_max, by = dt)
  
  # Simulaciones Monte Carlo (cada columna una trayectoria)
  M <- replicate(N_estadisticos,
                 simular_trayectoria_EM(z_inicial = z0, dt = dt, pasos = pasos,
                                        beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
                                        sigma = caso$sigma, rho = caso$rho))
  # thinning para reducir puntos dibujados
  cada <- 10
  idx <- seq(1, length(tiempo), by = cada)
  tiempo_thin <- tiempo[idx]
  
  # Muestras a mostrar
  mantener <- sample(seq_len(ncol(M)), size = min(N_trayectorias_mostrar, ncol(M)))
  M_viz <- M[, mantener, drop = FALSE]
  
  df_lineas <- data.frame(
    time = rep(tiempo_thin, times = ncol(M_viz)),
    z    = as.vector(M_viz[idx, , drop = FALSE]),
    path = rep(seq_len(ncol(M_viz)), each = length(tiempo_thin))
  )
  
  # Estadísticos por tiempo (mediana, IQR) sobre todas las trayectorias
  # Monte Carlo = repetición de experimentos para estimar funcionales)
  z_en_t <- split(as.vector(M[idx, , drop = FALSE]),
                  rep(seq_along(tiempo_thin), each = ncol(M)))
  mediana <- sapply(z_en_t, median)
  q25     <- sapply(z_en_t, quantile, 0.25)
  q75     <- sapply(z_en_t, quantile, 0.75)
  df_estad <- data.frame(time = tiempo_thin, med = mediana, q25 = q25, q75 = q75)
  
  ggplot() +
    { if (mostrar_IQR)
      geom_ribbon(data = df_estad, aes(x = time, ymin = q25, ymax = q75),
                  fill = "grey85") } +
    geom_line(data = df_lineas, aes(x = time, y = z, group = path),
              color = paleta_okabe_ito["gris"], alpha = 0.55, linewidth = 0.35) +
    { if (mostrar_mediana)
      geom_line(data = df_estad, aes(x = time, y = med),
                color = paleta_okabe_ito["azulado"], linewidth = 1.05) } +
    scale_x_continuous(limits = c(0, T_max),
                       breaks = seq(0, T_max, by = salto_eje_x),
                       labels = scales::label_number(accuracy = 1)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
    labs(x = "Time", y = "z(t)") +
    tema_q1() +
    theme(axis.text.x = element_text(size = 9))
}

# Histograma de la cola temporal vs π(z) (solo cuando hay régimen estacionario)
# líneas verticales:
# - roja sólida: media teórica
# - rojas punteadas: media teórica ± sd teórica
# - negra trazo largo: media empírica
graficar_hist_vs_pi <- function(caso, T_max = 300, dt = 0.1,
                                N_estadisticos = 160, fraccion_cola = 0.5, salto_cola = 20){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  R0s <- calcular_R0s(caso$beta, caso$mu, caso$gamma, caso$rho)
  
  # Simulación Monte Carlo
  M <- replicate(N_estadisticos,
                 simular_trayectoria_EM(z_inicial = z0, dt = dt, pasos = pasos,
                                        beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
                                        sigma = caso$sigma, rho = caso$rho))
  # Extraemos la "cola" temporal  para construir histograma
  i0 <- max(2, floor(nrow(M)*(1 - fraccion_cola)))
  idx <- seq(i0, nrow(M), by = salto_cola)
  z_cola <- as.numeric(M[idx, , drop = FALSE])
  
  pars <- obtener_m_j_ell(caso$beta, caso$mu, caso$gamma, caso$sigma, caso$rho)
  m <- pars$m; j <- pars$j; ell <- pars$ell
  
  # Sin estacionario si R0s<=1 o m<=1
  if (!is.finite(R0s) || R0s <= 1 || !is.finite(m) || m <= 1){
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = "No stationary density (R0s ≤ 1)", size = 5) +
        labs(x = "z", y = "Density") +
        tema_q1()
    )
  }
  
  # Momentos teóricos desde la π(z) (normalizada numéricamente)
  media_teo  <- momento_teorico(1, m, j, ell)
  m2_teo     <- momento_teorico(2, m, j, ell)
  var_teo    <- max(0, m2_teo - media_teo^2)
  sd_teo     <- sqrt(var_teo)
  media_emp  <- mean(z_cola)
  
  # Curva de π(z) evaluada en una malla
  z_grid <- seq(0.001, 0.999, length.out = 600)
  df_pi  <- data.frame(z = z_grid, pi = pi_numerica(z_grid, m, j, ell))
  
  ggplot(data.frame(z = z_cola), aes(x = z)) +
    geom_histogram(aes(y = after_stat(..density..)), bins = 60,
                   fill = paleta_okabe_ito["amarillo"], color = "white") +
    geom_line(data = df_pi, aes(x = z, y = pi),
              color = paleta_okabe_ito["azulado"], linewidth = 1.05) +
    geom_vline(xintercept = media_teo, color = paleta_okabe_ito["bermellon"],
               linewidth = 1.05, linetype = "solid") +
    geom_vline(xintercept = media_teo - sd_teo, color = paleta_okabe_ito["bermellon"],
               linewidth = 0.9, linetype = "dotted") +
    geom_vline(xintercept = media_teo + sd_teo, color = paleta_okabe_ito["bermellon"],
               linewidth = 0.9, linetype = "dotted") +
    geom_vline(xintercept = media_emp, color = paleta_okabe_ito["negro"],
               linewidth = 0.9, linetype = "longdash") +
    coord_cartesian(xlim = c(0, 1)) +
    labs(x = "z", y = "Density") +
    tema_q1()
}

# ---------------------------
# Casos (variando  z0)
# ---------------------------

# Fig. 1 — Extinción (R0s<1), Tmax=60
casos_A <- {
  tmp <- list(
    list(nombre = "A1", beta = 0.60, mu = 0.55, gamma = 0.40, sigma = 0.40, rho = 0.60, z0 = 0.10),
    list(nombre = "A2", beta = 0.55, mu = 0.55, gamma = 0.45, sigma = 0.40, rho = 0.70, z0 = 0.20),
    list(nombre = "A3", beta = 0.65, mu = 0.60, gamma = 0.45, sigma = 0.60, rho = 0.70, z0 = 0.80),
    list(nombre = "A4", beta = 0.70, mu = 0.60, gamma = 0.45, sigma = 0.30, rho = 0.80, z0 = 0.50),
    list(nombre = "A5", beta = 0.50, mu = 0.50, gamma = 0.45, sigma = 0.50, rho = 0.85, z0 = 0.30),
    list(nombre = "A6", beta = 0.68, mu = 0.60, gamma = 0.45, sigma = 0.40, rho = 0.85, z0 = 0.70)
  )
  lapply(tmp, function(c){
    c$R0s <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
    c$etiqueta <- c$nombre
    c
  })
}

# Fig. 2 — Persistencia (R0s>1), Tmax=300 ( R0s>1)
casos_B <- {
  tmp <- list(
    list(nombre = "B1", beta = 1.20, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.50, z0 = 0.10),
    list(nombre = "B2", beta = 1.50, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.50, z0 = 0.30),
    list(nombre = "B3", beta = 1.20, mu = 0.20, gamma = 0.40, sigma = 0.40, rho = 0.50, z0 = 0.50),
    list(nombre = "B4", beta = 1.20, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.20, z0 = 0.70),
    list(nombre = "B5", beta = 1.40, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.40, z0 = 0.90),
    list(nombre = "B6", beta = 1.35, mu = 0.25, gamma = 0.45, sigma = 0.60, rho = 0.40, z0 = 0.20)
  )
  lapply(tmp, function(c){
    c$R0s <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
    c$etiqueta <- c$nombre
    c
  })
}

# Fig. 3 — Umbral (R0s = 1) ⇒ beta = (mu+gamma) + rho^2/2 (con R0s con signo negativo)
crear_caso_umbral <- function(mu = 0.30, gamma = 0.50, rho = 0.50, sigma = 0.40, z0 = 0.50){
  beta_umbral <- (mu + gamma) + (rho^2)/2
  c <- list(nombre = "Umbral", beta = beta_umbral, mu = mu, gamma = gamma,
            sigma = sigma, rho = rho, z0 = z0)
  c$R0s <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
  c$etiqueta <- c$nombre
  c
}
caso_D <- crear_caso_umbral()

# ---------------------------
# Figuras
# ---------------------------

# FIGURA 1 — Extinción (Tmax=25, eje x corto para visualizar extinción)
graficos_A <- lapply(casos_A, graficar_trayectorias_caso, T_max = 25, dt = 0.1,
                     N_estadisticos = 220, N_trayectorias_mostrar = 60,
                     mostrar_mediana = TRUE, mostrar_IQR = TRUE,
                     salto_eje_x = 5)
figura_1 <- (graficos_A[[1]] | graficos_A[[2]] | graficos_A[[3]]) /
  (graficos_A[[4]] | graficos_A[[5]] | graficos_A[[6]]) +
  plot_annotation(title = "Figure 1. Extinction — 6 cases (trajectories; Tmax=25)") &
  theme(plot.title = element_text(face = "bold", size = 14))
print(figura_1)

# FIGURA 2 — Persistencia (B: trayectorias; C: hist vs π)
graficos_B <- lapply(casos_B, graficar_trayectorias_caso, T_max = 300, dt = 0.1,
                     N_estadisticos = 220, N_trayectorias_mostrar = 60,
                     mostrar_mediana = TRUE, mostrar_IQR = TRUE,
                     salto_eje_x = 100)
graficos_C <- lapply(casos_B, graficar_hist_vs_pi, T_max = 300, dt = 0.1,
                     N_estadisticos = 160, fraccion_cola = 0.5, salto_cola = 20)

figura_2 <- (graficos_B[[1]] | graficos_B[[2]] | graficos_B[[3]]) /
  (graficos_C[[1]] | graficos_C[[2]] | graficos_C[[3]]) /
  (graficos_B[[4]] | graficos_B[[5]] | graficos_B[[6]]) /
  (graficos_C[[4]] | graficos_C[[5]] | graficos_C[[6]]) +
  plot_annotation(title = "Figure 2. Persistence — trajectories (top) & stationary densities (bottom)") &
  theme(plot.title = element_text(face = "bold", size = 14))
print(figura_2)

# FIGURA 3 — Umbral (trayectorias + densidad empírica final)
figura_3_arriba <- graficar_trayectorias_caso(caso_D, T_max = 300, dt = 0.1,
                                              N_estadisticos = 220, N_trayectorias_mostrar = 60,
                                              mostrar_mediana = TRUE, mostrar_IQR = TRUE,
                                              salto_eje_x = 100) +
  labs(title = "Figure 3 (top). Threshold (R0s = 1) — trajectories; Tmax=300")

graficar_hist_final <- function(caso, T_max = 300, dt = 0.1,
                                N_estadisticos = 200, fraccion_cola = 0.2, salto_cola = 5){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  M <- replicate(N_estadisticos,
                 simular_trayectoria_EM(z_inicial = z0, dt = dt, pasos = pasos,
                                        beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
                                        sigma = caso$sigma, rho = caso$rho))
  i0 <- max(2, floor(nrow(M)*(1 - fraccion_cola)))
  idx <- seq(i0, nrow(M), by = salto_cola)
  z_final <- as.numeric(M[idx, , drop = FALSE])
  
  ggplot(data.frame(z = z_final), aes(x = z)) +
    geom_histogram(aes(y = after_stat(..density..)), bins = 60,
                   fill = paleta_okabe_ito["amarillo"], color = "white") +
    coord_cartesian(xlim = c(0,1)) +
    labs(title = "Figure 3 (bottom). Threshold — final empirical density (null recurrent, non-stationary)",
         x = "z", y = "Density") +
    tema_q1()
}
figura_3_abajo <- graficar_hist_final(caso_D, T_max = 300, dt = 0.1,
                                      N_estadisticos = 200, fraccion_cola = 0.2, salto_cola = 5)

figura_3 <- figura_3_arriba / figura_3_abajo
print(figura_3)

# ---------------------------
# Tabla de parámetros (para nuestro articulo)
# ---------------------------
casos_a_tabla <- function(lista_casos, prefijo_figura, T_max, dt){
  do.call(rbind, lapply(seq_along(lista_casos), function(i){
    c <- lista_casos[[i]]
    data.frame(
      Panel = sprintf("%s%d", prefijo_figura, i),
      beta  = c$beta, mu = c$mu, gamma = c$gamma, sigma = c$sigma, rho = c$rho, z0 = c$z0,
      R0s   = round(calcular_R0s(c$beta, c$mu, c$gamma, c$rho), 3),
      Tmax  = T_max, dt = dt, stringsAsFactors = FALSE
    )
  }))
}

tabla_1 <- casos_a_tabla(casos_A, "1-", T_max = 60,  dt = 0.1)
tabla_2 <- casos_a_tabla(casos_B, "2-", T_max = 300, dt = 0.1)
tabla_3 <- casos_a_tabla(list(caso_D), "3-", T_max = 300, dt = 0.1)

tabla_parametros <- bind_rows(tabla_1, tabla_2, tabla_3) %>%
  select(Panel, beta, mu, gamma, sigma, rho, z0, R0s, Tmax, dt)

tabla_latex <- knitr::kable(
  tabla_parametros,
  format = "latex",
  booktabs = TRUE,
  caption = "Simulation parameters by figure/panel (noise-reduced SIS, Monte Carlo).",
  label = "tab:simparams",
  col.names = c("Panel", "$\\beta$", "$\\mu$", "$\\gamma$", "$\\sigma$", "$\\rho$",
                "$z_0$", "$R_0^{\\mathrm{s}}$", "$T_{\\max}$", "$\\Delta t$")
)

# ---------------------------
# Exportación e descargas de mi pc
# ------------- --------------
directorio_salida <- "D:/Descargas abril"
directorio_salida <- normalizePath(directorio_salida, winslash = "/", mustWork = FALSE)
dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)
print(paste("Output directory:", directorio_salida))

dispositivo_pdf <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
marca_tiempo <- function() format(Sys.time(), "%Y%m%d_%H%M%S")
sanear_nombre <- function(x) gsub("[、]", "_", x)  # por si Windows introduce ese caracter

guardar_grafico <- function(grafico, base, ancho, alto, alto_png = NULL, dpi = 300){
  base <- sanear_nombre(base)
  ts <- marca_tiempo()
  archivo_pdf <- file.path(directorio_salida, paste0(base, "_", ts, ".pdf"), fsep = "/")
  archivo_png <- file.path(directorio_salida, paste0(base, "_", ts, ".png"), fsep = "/")
  if (is.null(alto_png)) alto_png <- alto
  
  #  PDF 
  try({
    ggsave(filename = archivo_pdf, plot = grafico, width = ancho, height = alto, device = dispositivo_pdf)
    print(paste("Saved:", archivo_pdf))
  }, silent = TRUE)
  
  ggsave(filename = archivo_png, plot = grafico, width = ancho, height = alto_png, dpi = dpi)
  print(paste("Saved:", archivo_png))
}

# Guardar figuras (títulos y textos en inglés para publicación)
guardar_grafico(figura_1, "Figure_1_Extinction_T60", ancho = 11, alto = 7)
guardar_grafico(figura_2, "Figure_2_Persistence_Paired_T300", ancho = 11, alto = 14)
guardar_grafico(figura_3, "Figure_3_Threshold_R0s1_T300", ancho = 11, alto = 10)

# Guardar tabla LaTeX
archivo_tex <- file.path(directorio_salida, sanear_nombre("parametros_figuras.tex"), fsep = "/")
writeLines(tabla_latex, archivo_tex)
print(paste("LaTeX table saved to:", archivo_tex))


