library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
tic()

## ============================================================
## MA(w=4) control limit calibration -- APPROXIMATION ORDER k=8
## Generalized from the validated k=1 and k=4 scripts, following
## the same deterministic phase-progression logic (u0 -> ... -> u1).
## Number of transient states = k + w + 1 = 8 + 4 + 1 = 13
## Number of branch transitions = k + w = 12
##
## IMPORTANT: validate the resulting LSC against the Monte Carlo
## simulator (simula_RL_MAw, span=4) before trusting it.
## ============================================================

tole=1e-8
options(digits = 15)
A <- Miwa()
n=1
u0=0
u1=0                      # kept 0 for calibration (ARL at delta=0)
DESVIO <- 1/(n^0.5)

Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}

w <- 4
k <- 8
Sigma_k  <- Sigma_MA(m = 8, w = w, DESVIO)   # k = 8
Sigma_k1 <- Sigma_MA(m = 9, w = w, DESVIO)   # k + 1 = 9

LSC_optim <- function(LSC) {

  A <- Miwa()

  # ---- Branch 1 ----
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, u0)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pa <- Rn[1] / Rd[1]

  # ---- Branch 2 ----
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pb <- Rn[1] / Rd[1]

  # ---- Branch 3 ----
  mu_d <- c(u0, u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pc <- Rn[1] / Rd[1]

  # ---- Branch 4 ----
  mu_d <- c(u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pd <- Rn[1] / Rd[1]

  # ---- Branch 5 ----
  mu_d <- c(u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pe <- Rn[1] / Rd[1]

  # ---- Branch 6 ----
  mu_d <- c(u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pf <- Rn[1] / Rd[1]

  # ---- Branch 7 ----
  mu_d <- c(u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pg <- Rn[1] / Rd[1]

  # ---- Branch 8 ----
  mu_d <- c(u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, ((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  ph <- Rn[1] / Rd[1]

  # ---- Branch 9 ----
  mu_d <- c(((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((3)*u0 + 1*u1)/4, ((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pi <- Rn[1] / Rd[1]

  # ---- Branch 10 ----
  mu_d <- c(((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((2)*u0 + 2*u1)/4, ((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pj <- Rn[1] / Rd[1]

  # ---- Branch 11 ----
  mu_d <- c(((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((1)*u0 + 3*u1)/4, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pk <- Rn[1] / Rd[1]

  # ---- Branch 12 ----
  mu_d <- c(u1, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pl <- Rn[1] / Rd[1]

  # ---- Transition matrix (13 states) ----
  c1 <- c(0, pa, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c2 <- c(0, 0, pb, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c3 <- c(0, 0, 0, pc, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c4 <- c(0, 0, 0, 0, pd, 0, 0, 0, 0, 0, 0, 0, 0)
  c5 <- c(0, 0, 0, 0, 0, pe, 0, 0, 0, 0, 0, 0, 0)
  c6 <- c(0, 0, 0, 0, 0, 0, pf, 0, 0, 0, 0, 0, 0)
  c7 <- c(0, 0, 0, 0, 0, 0, 0, pg, 0, 0, 0, 0, 0)
  c8 <- c(0, 0, 0, 0, 0, 0, 0, 0, ph, 0, 0, 0, 0)
  c9 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, pi, 0, 0, 0)
  c10 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pj, 0, 0)
  c11 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pk, 0)
  c12 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pl)
  c13 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pl)
  Q <- rbind(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, c13)

  V <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  I <- diag(rep(1, 13))
  U <- ones(13, 1)

  P1 <- solve(I - Q)
  ARLa <- V %*% P1
  ARLb <- ARLa %*% U

  return((ARLb - 370.4)^2)
}

LI <- 1.0 / sqrt(n)
LS <- 2.5 / sqrt(n)

par_optim <- optimize(LSC_optim, lower = LI, upper = LS, tol = .Machine$double.eps)
Ua <- par_optim[[1]][1]
cat('LSC (k=8, w=4) =', Ua, "\n")
print(par_optim)

toc()