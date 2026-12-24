# librerie ----------------------------------------------------------------

# funzioni utili
source(file = "mmsf_hm_fun.R")
library(zoo)
library(quantmod)
library(snowfall)


# generazione dati --------------------------------------------------------

## garch ------------------------------------------------------------

set.seed(2910)


theta0 <- c(mu    = 5.504794e-04,
            omega = 2.750598e-06,
            alpha = 1.262240e-01,
            beta  = 8.513125e-01)
# dallo STOXX 600

# disegno MC
n_seq    <- c(250, 500, 1000, 2000, 5000, 10000)
B        <- 2500          # repliche Monte Carlo per ogni n
dir_dati <- "mmsf_hm_dati/"
dir.create(dir_dati, showWarnings = FALSE)   


garch_gen <- rgarch(n = 2e3,
                    mu    = theta0[["mu"]],
                    omega = theta0[["omega"]],
                    alpha = theta0[["alpha"]],
                    beta  = theta0[["beta"]],
                    shift = 200)
saveRDS(object = garch_gen, file = "mmsf_hm_dati/garch_gen.rds")

## dati per il MC -------------------------------------------------------------------

set.seed(2910)
# restituisce una lista di numerosità crescente di serie generate dal garch
lista_rgarch <- lapply(n_seq, function(n) {
  replicate(B, rgarch(n     = n,
                      mu    = theta0[["mu"]],
                      omega = theta0[["omega"]],
                      alpha = theta0[["alpha"]],
                      beta  = theta0[["beta"]],
                      shift = 200)$livelli)
})
names(lista_rgarch) <- n_seq

saveRDS(lista_rgarch, "mmsf_hm_dati/lista_rgarch.rds")

## stoxx -------------------------------------------------------------------

f_stoxx <- paste0(dir_dati, "stoxx600_daily.csv")

# riscarica se file non esiste nella cartella dati
if (!file.exists(f_stoxx)) {
  stoxx_raw <- getSymbols(
    "^STOXX",
    src = "yahoo",
    from = "2000-01-01",
    to = "2026-11-01",
    auto.assign = FALSE
  )

  # tail(stoxx_raw)
  # finisce il 30 ottobre

  # salvataggio in memoria
  write.zoo(
    stoxx_raw,
    file = f_stoxx,
    sep = ",",
    row.names = FALSE
  )
}

# read.csv.zoo(file = "stoxx600_daily.csv")



# analisi serie  --------------------------------------------------


## app serie generata -----------------------------------------------------


y_sim <- garch_gen$livelli

### smv ####
ris_sim <- garch_fit_fin(dati = y_sim,
                         verbose = TRUE,
                         plot = TRUE)

saveRDS(object = ris_sim, file = "mmsf_hm_dati/serie1_risultati")

controlla_derivate(y_sim, ris_sim$theta_hat)


ris_num <- garch_fit_easy(y_sim, verbose = TRUE)
saveRDS(ris_num, "mmsf_hm_dati/serie1_risultati_num")



### residui ####
# grafico dei residui standardizzati
plot(
  ris_sim$residui_standardizzati,
  pch = 16,
  cex = 0.4,
  # main = "",
  xlab = "",
  ylab = ""
)
# acf pacf residui standardizzati
acf(
  ris_sim$residui_standardizzati,
  # main = "",
  xlab = "Lag",
  ylab = "ACF"
)

pacf(
  ris_sim$residui_standardizzati,
  # main = "",
  xlab = "Lag",
  ylab = "PACF"
)
# normalità residui standardizzati
qqnorm(
  ris_sim$residui_standardizzati,
  pch = 16,
  # main = ""
  cex = 0.4
)
qqline(ris_sim$residui_standardizzati,
       col = "grey40",
       lwd = .5)

### previsioni stimate ####
plot(y_sim^2,
     # main = "",
     type = "l",
)
lines(ris_sim$varianze, col = "cornflowerblue")


## app stoxx600 ------------------------------------------------------

ohlc_stoxx600 <- zoo::read.csv.zoo(file = "mmsf_hm_dati/stoxx600_daily.csv")
stoxx600 <- Cl(ohlc_stoxx600)
stoxx600 <- na.omit(stoxx600)

# serie
plot(stoxx600,
     main = "STOXX Europe 600")

# rendimenti logaritimici
r_stoxx600 <- na.omit(diff(log(stoxx600)))
plot(r_stoxx600, main = "Rendimenti logaritmici giornalieri STOXX 600")


### smv stoxx####


ris_stoxx600 <- garch_fit_fin(dati = r_stoxx600,
                              verbose = TRUE,
                              plot = TRUE)

saveRDS(object = ris_stoxx600, file = "mmsf_hm_dati/stoxx_risultati.rds")

controlla_derivate(r_stoxx600, ris_stoxx600$theta_hat)

### parkinson stoxx ####

# prezzi giornalieri come vettori numerici
O <- as.numeric(Op(ohlc_stoxx600))
H <- as.numeric(Hi(ohlc_stoxx600))
L <- as.numeric(Lo(ohlc_stoxx600))
C <- as.numeric(Cl(ohlc_stoxx600))

# giorni validi
ok <- !is.na(O) & !is.na(H) & !is.na(L) & !is.na(C) &
  H > L & H >= pmax(O, C) & L <= pmin(O, C)

# stimatore di Parkinson (varianza giornaliera)
park <- (log(H) - log(L))^2 / (4 * log(2))
park[!ok] <- NA
park <- zoo::zoo(park, zoo::index(ohlc_stoxx600))

# varianza GARCH e rendimenti al quadrato, sulle date dei rendimenti
idx    <- zoo::index(r_stoxx600)
mu_hat <- unname(ris_stoxx600$theta_hat[1])
stopifnot(length(ris_stoxx600$varianze) == length(idx))

s2 <- zoo::zoo(ris_stoxx600$varianze, idx)                       # sigma_t^2 | F_{t-1}
r2 <- zoo::zoo((as.numeric(r_stoxx600) - mu_hat)^2, idx)         # proxy rumorosa

# stesso giorno t per tutte e tre le serie
d_park <- na.omit(merge(park = park, r2 = r2, s2 = s2, all = FALSE))
dd     <- as.data.frame(d_park)

# rapporto medio Parkinson / GARCH: quantifica la sottostima dovuta alla notte
cat("Media park / media s2:", mean(dd$park) / mean(dd$s2), "\n")

# grafico di controllo
plot(100 * sqrt(d_park$park), col = "grey70", lwd = 0.6,
     xlab = "", ylab = "Volatilità (%)")
lines(100 * sqrt(d_park$s2), col = "cornflowerblue", lwd = 1.2)

saveRDS(object = list(dati = d_park, esclusi = sum(!ok)),
        file = "mmsf_hm_dati/stoxx_parkinson.rds")

### residui stoxx ####
# grafico dei residui standardizzati
plot(ris_stoxx600$residui_standardizzati,
     # main = "",
     type = "l")

acf(
  ris_stoxx600$residui_standardizzati,
  # main = "",
  xlab = "Lag",
  ylab = "ACF"
)


pacf(
  ris_stoxx600$residui_standardizzati,
  main = "",
  xlab = "Lag",
  ylab = "PACF"
)


qqnorm(ris_stoxx600$residui_standardizzati,
       pch = 16,
       # main = ""
       cex = 0.4
)
qqline(ris_stoxx600$residui_standardizzati,
       col = "grey40",
       lwd = .5)

### previsioni stoxx ####
h_stoxx600 <- zoo::zoo(ris_stoxx600$varianze, order.by = zoo::index(r_stoxx600))

plot(
  r_stoxx600^2,
  type = "l",
  ylim = range(as.numeric(r_stoxx600)^2, ris_stoxx600$varianze, finite = TRUE),
  main = "STOXX 600: rendimenti al quadrato e varianze stimate",
  xlab = "Data",
  ylab = ""
)

lines(h_stoxx600, col = "cornflowerblue", lwd = 1.5)

legend(
  "topleft",
  legend = c("Rendimenti al quadrato", "Varianza stimata"),
  col = c("black", "cornflowerblue"),
  lty = 1,
  bty = "n"
)


# mc studio di simulazione ------------------------------------------------------


## simulazione al variare di n ---------------------------------------------

# Stima Monte Carlo in parallelo


n_core   <- max(1, parallel::detectCores() - 1)

stopifnot(
  length(lista_rgarch) == length(n_seq),
  all(sapply(lista_rgarch, nrow) == n_seq)
)
names(lista_rgarch) <- as.character(n_seq)

system.time({
  sfInit(parallel = TRUE, cpus = n_core)
  sfExport(
    "jacob", "theta_from_lambda", "grad11_theta", "grad11_lambda",
    "ngrad11_lambda", "nlvgarch11_lambda", "lvgarch11_lambda", "stima_serie"
  )
  
  ris_mc <- lapply(lista_rgarch, function(mat) {
    out <- sfSapply(split(mat, col(mat)), stima_serie)       # 5 x B
    th  <- t(apply(out[1:4, ], 2, function(l) theta_from_lambda(unname(l))))
    colnames(th) <- c("mu", "omega", "alpha", "beta")
    list(theta = th, conv = out[5, ])
  })
  
  sfStop()
})
# utente   sistema trascorso
# 2.355     1.609   242.296

matr_ris_n <- lapply(ris_mc, `[[`, "theta")      # B x 4 per ogni n
conv_n     <- lapply(ris_mc, `[[`, "conv")

stopifnot(identical(names(matr_ris_n), as.character(n_seq)))

saveRDS(matr_ris_n, paste0(dir_dati, "matr_ris_n.rds"))
saveRDS(conv_n,     paste0(dir_dati, "conv_n.rds"))

# stime a n = 10000
matr_theta <- matr_ris_n[["10000"]]
saveRDS(matr_theta, paste0(dir_dati, "matr_theta.rds"))

sapply(conv_n, function(x) mean(x != 0))
# quota di non convergenze per n


# mc analisi risultati ----------------------------------------------------

# Studio Monte Carlo GARCH(1,1)


theta <- theta0
nomi_par   <- names(theta)
nomi_hat   <- expression(hat(mu), hat(omega), hat(alpha), hat(beta))
nomi_theta <- expression(mu, omega, alpha, beta)
z95        <- qnorm(0.975)              # IC approssimati al 95%

stopifnot(identical(names(matr_ris_n), as.character(n_seq)))

stopifnot(nrow(matr_theta) == B)
k <- seq_len(B)

# convergenza dell'ottimizzatore
f_conv <- paste0(dir_dati, "conv_n.rds")
if (file.exists(f_conv)) {
  cat("Quota di non convergenze per n:\n")
  print(sapply(readRDS(f_conv), function(x) mean(x != 0)))
}

# funzione per standardizzare
std_ord <- function(x) sort(c(scale(x)))


## istogrammi delle stime (n = 10000) --------------------------------------------------

for (i in 1:4) {
  hist(
    matr_theta[, i],
    breaks = 50,
    main = nomi_par[i],
    xlab = expression(hat(theta)),
    col = "grey90",
    border = "grey30"
  )
  abline(v = theta[i], col = "cornflowerblue", lty = 2, lwd = 1.5)
}


## distorsione e errore MC -------------------------------------

media_mc <- colMeans(matr_theta)
bias     <- media_mc - theta
se_bias  <- apply(matr_theta, 2, sd) / sqrt(B)

tab_bias <- cbind(
  theta       = theta,
  media_MC    = media_mc,
  distorsione = bias,
  SE_MC       = se_bias,
  z           = bias / se_bias          # |z| > 2 circa: distorsione distinguibile dal rumore MC
)
print(tab_bias, digits = 3)
saveRDS(tab_bias, file = paste0(dir_dati, "bias_stime.rds"))


## media cumulata delle stime con IC MC al 95% -----------------------------

for (i in 1:4) {
  x <- matr_theta[, i]
  
  media_cumulata <- cumsum(x) / k
  
  # Somma cumulata degli scarti quadratici
  xc       <- x - x[1]
  somma_xc <- cumsum(xc)
  ss       <- pmax(cumsum(xc^2) - somma_xc^2 / k, 0)
  
  # errore standard della media cumulata = sd campionaria / sqrt(k)
  se_cumulato <- rep(NA_real_, B)
  se_cumulato[-1] <- sqrt(ss[-1] / (k[-1] * (k[-1] - 1)))
  
  lower <- media_cumulata - z95 * se_cumulato
  upper <- media_cumulata + z95 * se_cumulato
  
  plot(
    k, media_cumulata,
    type = "l",
    ylim = range(lower, upper, media_cumulata, theta[i], finite = TRUE),
    main = paste("Media cumulata di", nomi_par[i]),
    xlab = "Numero di repliche Monte Carlo",
    ylab = "Media delle stime"
  )
  lines(k, lower, col = "cornflowerblue", lty = 2)
  lines(k, upper, col = "cornflowerblue", lty = 2)
  abline(h = theta[i], col = "grey", lwd = 0.5)
}


## E(theta_hat) -> theta: media delle stime al variare di n, con IC MC 95% -------------

medie <- t(sapply(matr_ris_n, colMeans))
sd_n  <- t(sapply(matr_ris_n, function(x) apply(x, 2, sd)))
B_n   <- sapply(matr_ris_n, nrow)
se_mc <- sd_n / sqrt(B_n)               # SE della media MC, per ciascun n

for (i in 1:4) {
  lo <- medie[, i] - z95 * se_mc[, i]
  hi <- medie[, i] + z95 * se_mc[, i]
  
  plot(
    n_seq, medie[, i],
    type = "b", pch = 19, log = "x", xaxt = "n",
    ylim = range(lo, hi, theta[i], finite = TRUE),
    main = paste("Media delle stime di", nomi_par[i]),
    xlab = "Numero di osservazioni (scala log)",
    ylab = "Media Monte Carlo"
  )
  axis(1, at = n_seq, labels = n_seq, cex.axis = 0.8)
  arrows(n_seq, lo, n_seq, hi, angle = 90, code = 3, length = 0.03)
  abline(h = theta[i], col = "grey50", lty = 2, lwd = 2)
}


## V(theta_hat) -> 0: varianza delle stime al variare di n (log-log) -------------------

varianze <- t(sapply(matr_ris_n, function(x) apply(x, 2, var)))

for (i in 1:4) {
  plot(
    n_seq, varianze[, i],
    type = "b", pch = 19, log = "xy", xaxt = "n",
    main = paste("Varianza delle stime di", nomi_par[i]),
    xlab = "Numero di osservazioni (scala log)",
    ylab = "Varianza Monte Carlo (scala log)"
  )
  axis(1, at = n_seq, labels = n_seq, cex.axis = 0.8)
  # riferimento 1/n ancorato al primo punto
  lines(n_seq, varianze[1, i] * n_seq[1] / n_seq,
        col = "grey50", lty = 2, lwd = 2)
}


## QQ-plot per ciascun n  ----------------------------

q_teo <- qnorm(ppoints(B))      # quantili teorici N(0,1)

for (j in seq_along(n_seq)) {
  for (i in 1:4) {
    z <- std_ord(matr_ris_n[[j]][, i])
    
    plot(
      q_teo, z, type = "n",
      ylim = range(z),
      main = paste(nomi_par[i], "- n =", n_seq[j]),
      xlab = "Quantili normali teorici",
      ylab = "Quantili empirici standardizzati"
    )
    abline(0, 1, col = "grey30", lty = 2)
    points(q_teo, z, pch = 16, cex = 0.4)
  }
}


## tabelle test di normalita' ----------------------------------------------------------

# test di Jarque-Bera sulle stime, per parametro e per n
pval_normalita <- sapply(matr_ris_n, function(matr) {
  apply(matr, 2, function(x) {
    jb <- tseries::jarque.bera.test(x)
    unname(jb$p.value)
  })
})
print(format(pval_normalita, scientific = TRUE, digits = 3), quote = FALSE)
saveRDS(object = pval_normalita, file = paste0(dir_dati, "mc_tab_jb"))

# test di D'Agostino-Pearson
pval_normalita_dago <- sapply(matr_ris_n, function(matr) {
  apply(matr, 2, function(x) {
    dago <- fBasics::dagoTest(x)
    # primo p-value: test omnibus (chi-quadrato con 2 gdl)
    unname(dago@test$p.value[1])
  })
})
print(format(pval_normalita_dago, scientific = TRUE, digits = 3), quote = FALSE)
saveRDS(object = pval_normalita_dago, file = paste0(dir_dati, "mc_tab_dago"))


## QQ-plot sovrapposto n = 250 vs n = 10000  --------------------------

col_a <- "grey80"      # come nel report (se troppo tenue: "grey60")
col_b <- "cornflowerblue"

for (i in 1:4) {
  
  za <- std_ord(matr_ris_n[["250"]][, i])
  zb <- std_ord(matr_ris_n[["10000"]][, i])
  
  plot(
    q_teo, za, type = "n",
    ylim = range(za, zb),
    main = nomi_hat[i],
    xlab = "Quantili normali teorici",
    ylab = "Quantili empirici standardizzati"
  )
  abline(0, 1, col = "grey30", lty = 2)
  points(q_teo, za, pch = 16, cex = 0.5, col = adjustcolor(col_a, 0.7))
  points(q_teo, zb, pch = 16, cex = 0.5, col = adjustcolor(col_b, 0.7))
  
}


par(mar = c(0, 0, 0, 0))
plot.new()
legend(
  "center",
  legend = c("n = 250", "n = 10000"),
  col    = c(col_a, col_b),
  pch    = 16,
  horiz  = TRUE,
  bty    = "n",
  cex    = 1
  
)


## densita' di sqrt(n)(theta_hat - theta_0) al variare di n ----------------------------

ns <- sort(as.numeric(names(matr_ris_n)))

colori   <- character(length(ns))
altri    <- ns != 10000
colori[altri] <- gray.colors(sum(altri), start = 0.80, end = 0.30)
colori[ns == 10000] <- "cornflowerblue"
spessori <- ifelse(ns == 10000, 2.5, 1.5)

# disegna n = 10000 per ultimo
ordine <- c(which(ns != 10000), which(ns == 10000))

for (i in 1:4) {
  densita <- lapply(ns, function(n) {
    density(sqrt(n) * (matr_ris_n[[as.character(n)]][, i] - theta[i]))
  })
  
  lim_x <- range(unlist(lapply(densita, function(d) d$x)))
  lim_y <- c(0, max(vapply(densita, function(d) max(d$y), numeric(1))))
  
  plot(
    densita[[1]], type = "n",
    xlim = lim_x, ylim = lim_y,
    main = nomi_theta[i],
    xlab = expression(sqrt(n) * (hat(theta) - theta[0])),
    ylab = "Densit\u00e0"
  )
  
  for (m in ordine) {
    lines(densita[[m]], col = colori[m], lwd = spessori[m])
  }
  
  abline(v = 0, col = "grey40", lty = 2)
}

# legenda comune in un PNG separato

par(mar = c(0, 0, 0, 0))
plot.new()
legend(
  "center",
  legend = paste("n =", ns),
  col    = colori,
  lwd    = spessori,
  lty    = 1,
  ncol   = 3,
  bty    = "n",
  cex    = 1
)