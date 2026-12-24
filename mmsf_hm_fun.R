
# pacchetti richiesti ---------------------------------------------------------------

pacchetti <- c("numDeriv", "snowfall", "zoo", "quantmod", "tseries", "fBasics")
mancanti  <- pacchetti[!sapply(pacchetti, requireNamespace, quietly = TRUE)]
if (length(mancanti) > 0) {
  stop("Installare i pacchetti mancanti: ", paste(mancanti, collapse = ", "))
}
invisible(lapply(pacchetti, library, character.only = TRUE))



# generazione ####
# funzione che simula un garch(1,1) con costante
# da distribuzione gaussiana
#  yt = mu + epsilon_t
# sigma2t <- omega + alpha * epsilon_t-1^2 + beta * sigma2_t-1
# restituisce yt, sigma2, epsilont

rgarch <- function(n, mu, omega, alpha, beta, shift = 10) {
  stopifnot(alpha + beta < 1)

  # varianza incondizionata
  v0 <- omega / (1 - alpha - beta)

  # inizializzazione
  r_t      <- numeric(n)
  sigma2_t <- numeric(n)
  epsilon_t <- numeric(n)

  sigma2_t[1] <- v0
  epsilon_t[1] <- rnorm(1, mean = 0, sd = sqrt(v0))

  for (i in 2:(n + shift)) {
    sigma2_t[i] <- omega + alpha * epsilon_t[i - 1]^2 + beta * sigma2_t[i - 1]
    epsilon_t[i] <- rnorm(1, mean = 0, sd = sqrt(sigma2_t[i]))
  }

  index <- (shift + 1):(n + shift)

  r_t <- epsilon_t[index] + mu
  sigma2_t <- sigma2_t[index]
  epsilon_t <- epsilon_t[index]

  list(
    livelli = r_t,
    varianze = sigma2_t,
    innovazioni = epsilon_t
  )
}

# funzione che simula un garch(1,1) con costante
# da distribuzione t di student
# restituisce yt, sigma2, epsilont
rgarch_tsdt <- function(n, mu, w, omega, alpha, beta, shift = 500) {
  stopifnot(w > 2, alpha + beta < 1)

  N <- n + shift
  sigma2 <- numeric(N)
  eps <- numeric(N)

  sigma2[1] <- omega / (1 - alpha - beta)
  z <- rt(N, df = w) * sqrt((w - 2) / w)
  # in questo caso standardizzo media 0 varianza 1
  eps[1] <- sqrt(sigma2[1]) * z[1]

  for (i in 2:N) {
    sigma2[i] <- omega + alpha * eps[i - 1]^2 + beta * sigma2[i - 1]
    eps[i] <- sqrt(sigma2[i]) * z[i]
  }

  index <- (shift + 1):N

  list(livelli = mu + eps[index],
    varianze = sigma2[index],
    innovazioni = eps[index])
}
# rgarch_tsdt(10, 5, 3, 0.01, 0.05, 0.93, 10)

# verosimiglianza ####
## ll theta ####

# funzione che calcola la log verosimiglianza di un garch(1,1)
# con innovazioni gaussiane
# restituisce scalare
lvgarch11_theta <- function(theta, y) {
  n <- length(y)
  mu <- theta[1]
  omega <- theta[2]
  alpha <- theta[3]
  beta  <- theta[4]
  epsilon2 <- (y - mu)^2

  h <- numeric(n)
  h[1] <- omega / (1 - alpha - beta)

  for (i in 2:n)
  {
    h[i] <- omega + alpha * epsilon2[i - 1] + beta * h[i - 1]
  }

  h  <- h[2:n]
  epsilon2 <- epsilon2[2:n]

  sum(-0.5 * log(h) - 0.5 * (epsilon2 / h))
}

## nll theta ####
nlvgarch11_theta <- function(theta, y) {
  -lvgarch11_theta(theta, y)
}

## ll lambda ####

# alpha = delta * gamma
# beta = delta * (1-gamma)
# alpha + beta < 1
# delta = logit(l2); gamma <- logit(l3)
lvgarch11_lambda <- function(lambda, y) {
  n <- length(y)
  mu <- lambda[1]
  omega <-  exp(lambda[2])
  delta <- plogis(lambda[3])          # alpha + beta
  gamma <- plogis(lambda[4])          # quota di alpha
  epsilon2 <- (y - mu)^2

  alpha <- delta * gamma
  beta  <- delta * (1 - gamma)

  h <- numeric(n)
  h[1] <- omega / (1 - alpha - beta)

  for (i in 2:n)
  {
    h[i] <- omega + alpha * epsilon2[i - 1] + beta * h[i - 1]
  }

  h  <- h[2:n]
  epsilon2 <- epsilon2[2:n]

  sum(-0.5 * log(h) - 0.5 * (epsilon2 / h))
}

## nll lambda ####
nlvgarch11_lambda <- function(lambda, y) {
  -lvgarch11_lambda(lambda, y)
}

# derivate ####
## trasformazione inversa
# funzione che riporta
# dalla parametrizzazione in lambda
# alla parametrizzazione in theta
theta_from_lambda <- function(lambda) {
  mu <- lambda[1]
  omega <- exp(lambda[2])
  delta <- plogis(lambda[3])
  gamma <- plogis(lambda[4])

  alpha <- delta * gamma
  beta  <- delta * (1 - gamma)

  c(mu = mu,
    omega = omega,
    alpha = alpha,
    beta = beta)
}


## jacobiano della trasformazione
# calcolato in j di lambda cappello
jacob <- function(lambda) {

  mu <- lambda[1]
  omega <- exp(lambda[2])
  delta <- plogis(lambda[3])
  gamma <- plogis(lambda[4])

  j <- matrix(0, ncol = 4, nrow = 4)

  j[1, 1] <- 1
  j[2, 2] <- omega
  j[3, 3] <- delta * (1 - delta) * gamma
  j[3, 4] <- delta * gamma * (1 - gamma)
  j[4, 3] <- delta * (1 - delta) * (1 - gamma)
  j[4, 4] <- -delta * gamma * (1 - gamma)

  return(j)
}


## gradiente ####
# funzione che calcola il gradiente analitico
# nella parametrizzazione theta

grad11_theta <- function(theta, y) {
  Tn <- length(y)

  mu    <- theta[1]
  omega <- theta[2]
  alpha <- theta[3]
  beta  <- theta[4]

  eps  <- y - mu
  eps2 <- eps^2

  h    <- numeric(Tn)
  h_mu <- numeric(Tn)
  h_w  <- numeric(Tn)
  h_a  <- numeric(Tn)
  h_b  <- numeric(Tn)

  denom <- 1 - alpha - beta

  h[1] <- omega / denom

  h_mu[1] <- 0
  h_w[1]  <- 1 / denom
  h_a[1]  <- omega / denom^2
  h_b[1]  <- omega / denom^2

  for (t in 2:Tn)
  {
    h[t] <- omega + alpha * eps2[t - 1] + beta * h[t - 1]

    h_mu[t] <- -2 * alpha * eps[t - 1] + beta * h_mu[t - 1]
    h_w[t]  <- 1 + beta * h_w[t - 1]
    h_a[t]  <- eps2[t - 1] + beta * h_a[t - 1]
    h_b[t]  <- h[t - 1] + beta * h_b[t - 1]
  }

  w <- -0.5 / h[-1] + 0.5 * eps2[-1] / h[-1]^2

  c(
    mu    = sum(eps[-1] / h[-1] + w * h_mu[-1]),
    omega = sum(w * h_w[-1]),
    alpha = sum(w * h_a[-1]),
    beta  = sum(w * h_b[-1])
  )
}

ngrad11_theta <- function(theta, y) {
  -grad11_theta(theta, y)
}

# funzione che calcola il gradiente analitico
# nella parametrizzazione lambda

# sfruttando il fatto che
# grad lambda = jt grad theta
grad11_lambda <- function(lambda, y) {
  theta <- theta_from_lambda(unname(lambda))

  g_theta <- grad11_theta(theta, y)

  J <- jacob(lambda)

  as.vector(crossprod(J, g_theta))
}

ngrad11_lambda <- function(lambda, y) {
  -grad11_lambda(lambda, y)
}

# in questo caso ho un vettore per ogni osservazione
# non la somma dei contributi come nel gradiente

score11_theta <- function(theta, y)
{
  y <- as.numeric(y)
  n <- length(y)
  
  mu    <- theta[1]
  omega <- theta[2]
  alpha <- theta[3]
  beta  <- theta[4]
  
  eps  <- y - mu
  eps2 <- eps^2
  
  h    <- numeric(n)
  h_mu <- numeric(n)
  h_w  <- numeric(n)
  h_a  <- numeric(n)
  h_b  <- numeric(n)
  
  denom <- 1 - alpha - beta
  
  h[1] <- omega / denom
  
  h_mu[1] <- 0
  h_w[1]  <- 1 / denom
  h_a[1]  <- omega / denom^2
  h_b[1]  <- omega / denom^2
  
  for (t in 2:n)
  {
    h[t] <- omega +
      alpha * eps2[t - 1] +
      beta * h[t - 1]
    
    h_mu[t] <- -2 * alpha * eps[t - 1] +
      beta * h_mu[t - 1]
    
    h_w[t] <- 1 + beta * h_w[t - 1]
    
    h_a[t] <- eps2[t - 1] + beta * h_a[t - 1]
    
    h_b[t] <- h[t - 1] + beta * h_b[t - 1]
  }
  
  w <- -0.5 / h[-1] + 0.5 * eps2[-1] / h[-1]^2
  
  score <- matrix(0, nrow = n - 1, ncol = 4)
  
  score[, 1] <- eps[-1] / h[-1] + w * h_mu[-1]
  score[, 2] <- w * h_w[-1]
  score[, 3] <- w * h_a[-1]
  score[, 4] <- w * h_b[-1]
  
  colnames(score) <- c("mu", "omega", "alpha", "beta")
  
  score
}


## hessiano ####

# funzione che calcola l'hessiano analitico
# nella parametrizzazione theta
hess11_theta <- function(theta, y) {
  Tn <- length(y)
  mu <- theta[1]; omega <- theta[2]; alpha <- theta[3]; beta <- theta[4]
  
  eps  <- y - mu
  eps2 <- eps^2
  D    <- 1 - alpha - beta
  
  h <- numeric(Tn)
  A <- matrix(0, Tn, 4)          # colonne: mu, omega, alpha, beta
  h[1]   <- omega / D
  A[1, ] <- c(0, 1 / D, omega / D^2, omega / D^2)
  
  Ht <- matrix(0, 4, 4)
  Ht[2, 3] <- Ht[3, 2] <- Ht[2, 4] <- Ht[4, 2] <- 1 / D^2
  Ht[3, 3] <- Ht[3, 4] <- Ht[4, 3] <- Ht[4, 4] <- 2 * omega / D^3
  
  H <- matrix(0, 4, 4)
  e_mu <- c(1, 0, 0, 0)
  
  for (t in 2:Tn) {
    a_prev <- A[t - 1, ]
    
    h[t] <- omega + alpha * eps2[t - 1] + beta * h[t - 1]
    A[t, ] <- c(-2 * alpha * eps[t - 1] + beta * a_prev[1],
                1 + beta * a_prev[2],
                eps2[t - 1] + beta * a_prev[3],
                h[t - 1] + beta * a_prev[4])
    
    M <- matrix(0, 4, 4)
    M[1, 3] <- M[3, 1] <- -2 * eps[t - 1]
    M[1, 1] <- 2 * alpha
    M[, 4] <- M[, 4] + a_prev
    M[4, ] <- M[4, ] + a_prev
    Ht <- beta * Ht + M
    
    a    <- A[t, ]
    ht   <- h[t]
    et   <- eps[t]
    f_h  <- -0.5 / ht + 0.5 * et^2 / ht^2
    f_hh <- 0.5 / ht^2 - et^2 / ht^3
    f_eh <- et / ht^2
    f_ee <- -1 / ht
    
    H <- H + f_ee * (e_mu %o% e_mu) -
      f_eh * (e_mu %o% a + a %o% e_mu) +
      f_hh * (a %o% a) + f_h * Ht
  }
  
  dimnames(H) <- list(names(theta), names(theta))
  H
}

nhess11_theta <- function(theta, y) -hess11_theta(theta, y)



# funzione finale ####

# serie sempliche che stima velocemente i parametri del modello garch
# stima di una serie: parte da punti di avvio ricavati dalla serie stessa
stima_serie <- function(y) {
  delta0 <- 0.95
  alpha0 <- 0.10
  start <- c(mean(y),
             log(var(y) * (1 - delta0)),
             qlogis(delta0),
             qlogis(alpha0 / delta0))
  fit <- nlminb(start     = start,
                objective = nlvgarch11_lambda,
                gradient  = ngrad11_lambda,
                y         = y,
                control   = list(eval.max = 1000, iter.max = 500))
  c(fit$par, conv = fit$convergence)             # 4 lambda + codice di convergenza
}

# funzione che stima via mv i parametri di
# un garch 1,1 con costante
# restituisce lista
# contributi individuali l_t alla log-verosimiglianza (parametrizzazione lambda)
# restituisce un vettore di lunghezza n - 1 (costante esclusa)
lvgarch11_contrib_lambda <- function(lambda, y) {
  th    <- unname(theta_from_lambda(lambda))
  mu    <- th[1]
  omega <- th[2]
  alpha <- th[3]
  beta <- th[4]
  n     <- length(y)
  eps2  <- (y - mu)^2

  h    <- numeric(n)
  h[1] <- omega / (1 - alpha - beta)
  for (i in 2:n) h[i] <- omega + alpha * eps2[i - 1] + beta * h[i - 1]

  -0.5 * log(h[-1]) - 0.5 * eps2[-1] / h[-1]
}

# stima ML di un GARCH(1,1) con costante: procedura interamente numerica
garch_fit_easy <- function(dati, verbose = FALSE) {

  dati <- as.numeric(dati)
  n    <- length(dati)

  # valori iniziali in lambda
  delta0 <- 0.95
  alpha0 <- 0.10
  start <- c(mean(dati),
    log(var(dati) * (1 - delta0)),
    qlogis(delta0),
    qlogis(alpha0 / delta0))

  # ottimizzazione senza gradiente analitico
  fit <- nlminb(start,
                nlvgarch11_lambda,
                y = dati,
                scale = c(1e3, 1, 1, 1),
                control = list(eval.max = 1000, iter.max = 500)
                )

  lambda_hat <- unname(fit$par)
  theta_hat  <- theta_from_lambda(lambda_hat)
  names(theta_hat) <- c("mu", "omega", "alpha", "beta")

  # gradiente e hessiana numerici in lambda
  grad_lambda <- numDeriv::grad(lvgarch11_lambda, lambda_hat, y = dati)
  H_lambda    <- numDeriv::hessian(nlvgarch11_lambda, lambda_hat, y = dati)

  # Jacobiano numerico della trasformazione lambda -> theta
  J_num <- numDeriv::jacobian(function(l) unname(theta_from_lambda(l)), lambda_hat)
  J_inv <- solve(J_num)

  # quantità riportate in theta (valide nel punto di massimo)
  grad_theta <- as.vector(t(J_inv) %*% grad_lambda)
  H_theta    <- t(J_inv) %*% H_lambda %*% J_inv        # = - d2 l / dtheta dtheta'
  dimnames(H_theta) <- list(names(theta_hat), names(theta_hat))

  # covarianza ML (metodo delta)
  Sigma_lambda <- solve(H_lambda)
  vcov_ml      <- J_num %*% Sigma_lambda %*% t(J_num)

  # covarianza QML: score individuali numerici, (n - 1) x 4
  S_lambda <- numDeriv::jacobian(lvgarch11_contrib_lambda, lambda_hat, y = dati)
  I_lambda <- crossprod(S_lambda)
  vcov_qml <- J_num %*% Sigma_lambda %*% I_lambda %*% Sigma_lambda %*% t(J_num)

  se_ml  <- sqrt(diag(vcov_ml))
  se_qml <- sqrt(diag(vcov_qml))
  z_ml   <- unname(theta_hat) / se_ml
  z_qml  <- unname(theta_hat) / se_qml

  tabella <- data.frame(
    parametro = names(theta_hat),
    stima     = unname(theta_hat),
    se_mv     = se_ml,
    se_qml    = se_qml,
    z_mv      = z_ml,
    pval_ml   = 2 * pnorm(abs(z_ml),  lower.tail = FALSE),
    z_qml     = z_qml,
    pval_qml  = 2 * pnorm(abs(z_qml), lower.tail = FALSE),
    row.names = NULL
  )

  diagnostica <- list(
    loglik        = -fit$objective - (n - 1) / 2 * log(2 * pi),
    convergenza   = fit$convergence,
    messaggio     = fit$message,
    iterazioni    = fit$iterations,
    valutazioni   = unname(fit$evaluations["function"]),
    max_grad      = max(abs(grad_theta)),
    min_autoval_H = min(eigen(H_theta, symmetric = TRUE, only.values = TRUE)$values),
    kappa_H       = kappa(H_lambda, exact = TRUE)
  )

  if (verbose) {
    print(tabella)
    str(diagnostica)
  }

  list(theta_hat   = theta_hat,
    lambda_hat  = lambda_hat,
    grad_theta  = grad_theta,
    hess_lambda = H_lambda,
    hess_theta  = H_theta,
    jacobiano   = J_num,
    vcov        = vcov_ml,
    vcov_qml    = vcov_qml,
    tabella     = tabella,
    diagnostica = diagnostica)
}
garch_fit_fin <- function(dati,
                          verbose = TRUE,
                          plot = FALSE) {
  dati <- as.numeric(dati)
  n <- length(dati)

  # Start lambda
  delta0 <- 0.95
  alpha0 <- 0.10

  start <- c(
    mean(dati),
    log(var(dati) * (1 - delta0)),
    qlogis(delta0),
    qlogis(alpha0 / delta0)
  )

  # SMV in lambda
  fit_nlminb <- nlminb(
    start = start,
    objective = nlvgarch11_lambda,
    gradient = ngrad11_lambda,
    y = dati,
    control = list(
      eval.max = 1000,
      iter.max = 500
    )
  )

  lambda_hat <- unname(fit_nlminb$par)

  # SMV in theta
  theta_hat <- theta_from_lambda(lambda_hat)

  # Hessiana analitica in theta, valutata in theta_hat.
  # Nel massimo il gradiente è nullo, quindi H_lambda = J' H_theta J:
  # gli SE si calcolano direttamente in theta, senza metodo delta
  h_theta <- -hess11_theta(theta_hat, dati)    # = - d2 l / dtheta dtheta'

  # covarianza ML: inversa dell'informazione osservata
  sigma_theta <- solve(h_theta)
  se_theta <- sqrt(diag(sigma_theta))

  # p val wald
  z_val <- unname(theta_hat) / unname(se_theta)
  pval <- 2 * pnorm(abs(z_val), lower.tail = FALSE)


  # stime qml varianza
  # Score individuali analitici in theta: (n - 1) x 4
  score_theta <- score11_theta(theta_hat, dati)

  # Somma dei prodotti esterni degli score
  i0 <- crossprod(score_theta)

  # Covarianza robusta QML (sandwich) in theta
  sigma_theta_qml <- sigma_theta %*% i0 %*% sigma_theta

  se_theta_qml <- sqrt(diag(sigma_theta_qml))

  z_val_qml <- unname(theta_hat) / unname(se_theta_qml)

  pval_qml <- 2 * pnorm(
    abs(z_val_qml),
    lower.tail = FALSE
  )


  # theta hat
  mu    <- theta_hat[1]
  omega <- theta_hat[2]
  alpha <- theta_hat[3]
  beta  <- theta_hat[4]

  # innovazioni
  eps <- dati - mu
  eps2 <- eps^2

  h <- numeric(n)
  h[1] <- omega / (1 - alpha - beta)

  # varianze stimate
  for (i in 2:n) {
    h[i] <- omega +
      alpha * eps2[i - 1] +
      beta * h[i - 1]
  }

  # residui standardizzati
  res.st <- eps[-1] / sqrt(h[-1])

  # test di jb
  jb <- tseries::jarque.bera.test(res.st)

  if (plot) {
    qqnorm(
      res.st,
      main = "QQ-plot dei residui standardizzati",
      pch = 16,
      cex = 0.5
    )

    qqline(res.st, lwd = 0.5)
  }


  tabella <- data.frame(
    parametro = names(theta_hat),
    stima = unname(theta_hat),
    se_mv = unname(se_theta),
    se_qml = unname(se_theta_qml),
    z_mv = unname(z_val),
    pval_ml = unname(pval),
    z_qml = unname(z_val_qml),
    pval_qml = unname(pval_qml),
    row.names = NULL
  )

  if (verbose) {
    print(tabella)

    cat("\nTest di Jarque–Bera sui residui standardizzati:\n")
    print(jb)
  }

  risultati <- list(
    theta_hat = theta_hat,
    vcov = sigma_theta,
    vcov_qml = sigma_theta_qml,
    innovazioni = eps,
    varianze = h,
    residui_standardizzati = res.st,
    jb = jb,
    convergence = fit_nlminb$convergence,
    message = fit_nlminb$message,
    tabella = tabella
  )
  return(risultati)
}


# controllo derivate analitiche ---------------------------------------
# dati theta_hat
controlla_derivate <- function(dati, theta_hat) {
  dati <- as.numeric(dati)
  rel  <- function(a, b) max(abs(a - b)) / max(abs(b))
  to_lambda <- function(p) c(p[1], log(p[2]), qlogis(p[3] + p[4]), qlogis(p[3] / (p[3] + p[4])))

  # 1) derivate analitiche vs numeriche, in un punto lontano dal massimo
  th <- unname(theta_hat) * c(1, 1.2, 0.9, 0.95)
  la <- unname(to_lambda(th))

  ma <- list(zero.tol = 1e-30)
  g_th_num <- numDeriv::grad(function(p) lvgarch11_theta(p, dati), th, method.args = ma)
  g_la_num <- numDeriv::grad(function(l) lvgarch11_lambda(l, dati), la)
  H_num    <- numDeriv::hessian(function(p) lvgarch11_theta(p, dati), th,
    method.args = list(zero.tol = 1e-30, d = 1e-3))
  H_an     <- hess11_theta(th, dati)
  s        <- 1 / sqrt(abs(diag(H_num)))            # normalizza la scala dei parametri

  err <- c(gradiente_theta  = rel(grad11_theta(th, dati), g_th_num),
    gradiente_lambda = rel(grad11_lambda(la, dati), g_la_num),
    hessiana_theta   = rel(H_an * outer(s, s), H_num * outer(s, s)))

  # 2) errori standard nel massimo con tre metodi
  lh    <- unname(to_lambda(unname(theta_hat)))
  J     <- jacob(lh)
  h_num <- numDeriv::hessian(function(l) nlvgarch11_lambda(l, dati), lh)
  h_jac <- numDeriv::jacobian(function(l) ngrad11_lambda(l, dati), lh)
  h_jac <- (h_jac + t(h_jac)) / 2
  se <- cbind(
    hess_numerica  = sqrt(diag(J %*% solve(h_num) %*% t(J))),
    jac_gradiente  = sqrt(diag(J %*% solve(h_jac) %*% t(J))),
    hess_analitica = sqrt(diag(solve(-hess11_theta(unname(theta_hat), dati))))
  )
  rownames(se) <- c("mu", "omega", "alpha", "beta")

  list(errori_relativi = err,
    se = se,
    diff_rel_se = apply(se, 1, function(x) max(abs(x / x[1] - 1))))
}