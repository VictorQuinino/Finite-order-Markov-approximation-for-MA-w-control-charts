library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
library(writexl)
tic()

## ============================================================
## MA(w=5), APPROXIMATION ORDER k=10 -- ARL1/SDRL evaluation
## Uses the control limit h already calibrated (Limits_k10w5.R)
## for the target ARL0 = 370.4, n=5.
## ============================================================

options(digits = 5)

n <- 5
u0 <- 0

LSC <- PASTE_H_FINAL_HERE       # <-- n=5, from Limits_k10w5.R

DESVIO <- 1/(n^0.5)

UU <- c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)
Result <- matrix(0, 13, 3)

Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}

w <- 5
k <- 10
Sigma_k  <- Sigma_MA(m = 10, w = w, DESVIO)
Sigma_k1 <- Sigma_MA(m = 11, w = w, DESVIO)

for (i in 1:13) {
  A <- GenzBretz(maxpts = 1e7, abseps = 1e-7, releps = 0)
  A <- Miwa()
  u1 <- UU[i]

  ################### Branch 1 ###################
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, u0, u0, u0)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pa <- Rn[1] / Rd[1]

  ################### Branch 2 ###################
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pb <- Rn[1] / Rd[1]

  ################### Branch 3 ###################
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pc <- Rn[1] / Rd[1]

  ################### Branch 4 ###################
  mu_d <- c(u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pd <- Rn[1] / Rd[1]

  ################### Branch 5 ###################
  mu_d <- c(u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pe <- Rn[1] / Rd[1]

  ################### Branch 6 ###################
  mu_d <- c(u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pf <- Rn[1] / Rd[1]

  ################### Branch 7 ###################
  mu_d <- c(u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pg <- Rn[1] / Rd[1]

  ################### Branch 8 ###################
  mu_d <- c(u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  ph <- Rn[1] / Rd[1]

  ################### Branch 9 ###################
  mu_d <- c(u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pi <- Rn[1] / Rd[1]

  ################### Branch 10 ###################
  mu_d <- c(u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u0, ((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pj <- Rn[1] / Rd[1]

  ################### Branch 11 ###################
  mu_d <- c(((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((4)*u0 + 1*u1)/5, ((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pk <- Rn[1] / Rd[1]

  ################### Branch 12 ###################
  mu_d <- c(((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((3)*u0 + 2*u1)/5, ((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pl <- Rn[1] / Rd[1]

  ################### Branch 13 ###################
  mu_d <- c(((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((2)*u0 + 3*u1)/5, ((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pm <- Rn[1] / Rd[1]

  ################### Branch 14 ###################
  mu_d <- c(((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(((1)*u0 + 4*u1)/5, u1, u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  pn <- Rn[1] / Rd[1]

  ################### Branch 15 ###################
  mu_d <- c(u1, u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rd <- pmvnorm(lower = rep(-LSC, k), upper = rep(LSC, k), mean = mu_d, sigma = Sigma_k, algorithm = A)
  mu_n <- c(u1, u1, u1, u1, u1, u1, u1, u1, u1, u1, u1)
  Rn <- pmvnorm(lower = rep(-LSC, k+1), upper = rep(LSC, k+1), mean = mu_n, sigma = Sigma_k1, algorithm = A)
  po <- Rn[1] / Rd[1]

  ################### Transition matrix (16 states) ###################
  c1 <- c(0, pa, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c2 <- c(0, 0, pb, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c3 <- c(0, 0, 0, pc, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c4 <- c(0, 0, 0, 0, pd, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c5 <- c(0, 0, 0, 0, 0, pe, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c6 <- c(0, 0, 0, 0, 0, 0, pf, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  c7 <- c(0, 0, 0, 0, 0, 0, 0, pg, 0, 0, 0, 0, 0, 0, 0, 0)
  c8 <- c(0, 0, 0, 0, 0, 0, 0, 0, ph, 0, 0, 0, 0, 0, 0, 0)
  c9 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, pi, 0, 0, 0, 0, 0, 0)
  c10 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pj, 0, 0, 0, 0, 0)
  c11 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pk, 0, 0, 0, 0)
  c12 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pl, 0, 0, 0)
  c13 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pm, 0, 0)
  c14 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, pn, 0)
  c15 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, po)
  c16 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, po)
  Q <- rbind(c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, c13, c14, c15, c16)

  V <- c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  I <- diag(rep(1, 16))
  U <- ones(16, 1)
  P1 <- solve((I - Q))
  ARLa <- V %*% P1
  ARLb <- ARLa %*% U

  AR <- V %*% P1 %*% U
  M1 <- P1 %^% 2
  SDRL <- (2 %*% V %*% M1 %*% Q %*% U - (AR^2) + AR)^0.5

  Result[i,1] <- u1
  Result[i,2] <- ARLb
  Result[i,3] <- SDRL
}

Result_k10 <- data.frame(Result)
names(Result_k10) <- c("delta", "ARL", "SDRL")
writexl::write_xlsx(Result_k10, "Result_MA5_k10.xlsx")

print(Result_k10)

toc()