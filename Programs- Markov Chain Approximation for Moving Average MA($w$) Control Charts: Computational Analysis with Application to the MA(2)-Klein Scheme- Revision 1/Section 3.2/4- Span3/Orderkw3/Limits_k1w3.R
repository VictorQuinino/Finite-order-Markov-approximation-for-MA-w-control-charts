library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
tic()

## ============================================================
## MA(w=3) control limit calibration -- APPROXIMATION ORDER k=1
##
## Generalized directly from the validated k=4 program, following
## the same phase-progression logic:
##   u0 -> u0 -> u2a (1/3 post-shift) -> u2b (2/3 post-shift) -> u1 (stable)
## which depends only on w (=3), not on k. What changes with k is
## the window size (dimension) of the tracked state.
##
## Number of transient states = k + w + 1 = 1 + 3 + 1 = 5
## (states I, a, b, c, d; d duplicates c's composition, matching
## the convention used in the validated k=4 script).
##
## IMPORTANT: this derivation was reconstructed by generalizing the
## pattern in the k=4 script; VALIDATE the resulting LSC against the
## Monte Carlo simulator (simula_RL_MAw, span=3) before trusting it.
## ============================================================

tole <- 1e-8
options(digits = 15)
A <- Miwa()

n  <- 5
u0 <- 0
u1 <- 0                      # kept 0 for calibration (ARL at delta=0)
u2a <- (u1 + 2 * u0) / 3     # 1/3 post-shift composition
u2b <- (2 * u1 + u0) / 3     # 2/3 post-shift composition
DESVIO <- 1 / (n^0.5)

Sigma_MA <- function(m, w, DESVIO) {
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i, j) {
    (sigma2 / w^2) * pmax(0, w - abs(i - j))
  })
}

w <- 3
Sigma1 <- Sigma_MA(m = 1, w = w, DESVIO)   # k = 1
Sigma2 <- Sigma_MA(m = 2, w = w, DESVIO)   # k + 1 = 2

LSC_optim <- function(LSC) {
  
  A <- Miwa()
  
  # ---- Branch 1: I (u0) -> a (u2a) ----
  mu1 <- c(u0)
  R1  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1, sigma = Sigma1, algorithm = A)
  
  mu2 <- c(u0, u2a)
  R2  <- pmvnorm(lower = c(-LSC, -LSC), upper = c(LSC, LSC), mean = mu2, sigma = Sigma2, algorithm = A)
  
  pa <- R2[1] / R1[1]
  
  # ---- Branch 2: a (u2a) -> b (u2b) ----
  mu1a <- c(u2a)
  R1a  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1a, sigma = Sigma1, algorithm = A)
  
  mu2a <- c(u2a, u2b)
  R2a  <- pmvnorm(lower = c(-LSC, -LSC), upper = c(LSC, LSC), mean = mu2a, sigma = Sigma2, algorithm = A)
  
  pb <- R2a[1] / R1a[1]
  
  # ---- Branch 3: b (u2b) -> c (u1, first time fully post-shift) ----
  mu1b <- c(u2b)
  R1b  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1b, sigma = Sigma1, algorithm = A)
  
  mu2b <- c(u2b, u1)
  R2b  <- pmvnorm(lower = c(-LSC, -LSC), upper = c(LSC, LSC), mean = mu2b, sigma = Sigma2, algorithm = A)
  
  pc <- R2b[1] / R1b[1]
  
  # ---- Branch 4: c (u1) -> d (u1, stable self-loop) ----
  mu1c <- c(u1)
  R1c  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1c, sigma = Sigma1, algorithm = A)
  
  mu2c <- c(u1, u1)
  R2c  <- pmvnorm(lower = c(-LSC, -LSC), upper = c(LSC, LSC), mean = mu2c, sigma = Sigma2, algorithm = A)
  
  pd <- R2c[1] / R1c[1]
  
  # ---- Transition matrix (5 states: I, a, b, c, d) ----
  c1 <- c(0, pa, 0, 0, 0)
  c2 <- c(0, 0, pb, 0, 0)
  c3 <- c(0, 0, 0, pc, 0)
  c4 <- c(0, 0, 0, 0, pd)
  c5 <- c(0, 0, 0, 0, pd)   # duplicate of c4's composition (stable state), same convention as k=4 script
  
  Q <- rbind(c1, c2, c3, c4, c5)
  
  V <- c(1, 0, 0, 0, 0)
  I <- diag(rep(1, 5))
  U <- ones(5, 1)
  
  P1 <- solve(I - Q)
  ARLa <- V %*% P1
  ARLb <- ARLa %*% U
  
  return((ARLb - 370.4)^2)
}

LI <- 1.0 / sqrt(n)  
LS <- 2.5 / sqrt(n)


par_optim <- optimize(LSC_optim, lower = LI, upper = LS, tol = .Machine$double.eps)
Ua <- par_optim[[1]][1]
cat('LSC (k=1, w=3) =', Ua, "\n")

toc()