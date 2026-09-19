library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
library(writexl)
clear()
tic()
tole=1e-8
options(digits = 5)
A <- Miwa()
n=5
u0=0

## ============================================================
## MA(w=3), APPROXIMATION ORDER k=1 -- ARL1/SDRL evaluation
## Uses the control limit h already calibrated (LSC_MA3_k1.R)
## for the target ARL0 = 370.4.
## ============================================================

LSC=0.761939778165796      #n=5 (calibrate separately with n=5 if needed)
#LSC=1.70374913873984       # <-- n=1, from the k=1 calibration validated earlier

#LSC=1.7037
DESVIO <- 1/(n^0.5)

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}

w <- 3
Sigma1 <- Sigma_MA(m = 1, w = w, DESVIO)   # k = 1
Sigma2 <- Sigma_MA(m = 2, w = w, DESVIO)   # k + 1 = 2

for (i in 1:13){
  A <- Miwa()
  u1  = UU[i]
  u2a = (u1 + 2*u0)/3
  u2b = (2*u1 + u0)/3
  
  ################### Branch 1: I (u0) -> a (u2a) ##################
  
  mu1 <- c(u0)
  R1  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1, sigma = Sigma1, algorithm = A)
  
  mu2 <- c(u0, u2a)
  R2  <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2, sigma = Sigma2, algorithm = A)
  
  pa = R2[1] / R1[1]
  
  ################### Branch 2: a (u2a) -> b (u2b) ##################
  
  mu1a <- c(u2a)
  R1a  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1a, sigma = Sigma1, algorithm = A)
  
  mu2a <- c(u2a, u2b)
  R2a  <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2a, sigma = Sigma2, algorithm = A)
  
  pb = R2a[1] / R1a[1]
  
  ################### Branch 3: b (u2b) -> c (u1, first time) ##################
  
  mu1b <- c(u2b)
  R1b  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1b, sigma = Sigma1, algorithm = A)
  
  mu2b <- c(u2b, u1)
  R2b  <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2b, sigma = Sigma2, algorithm = A)
  
  pc = R2b[1] / R1b[1]
  
  ################### Branch 4: c (u1) -> d (u1, stable self-loop) ##################
  
  mu1c <- c(u1)
  R1c  <- pmvnorm(lower = -LSC, upper = LSC, mean = mu1c, sigma = Sigma1, algorithm = A)
  
  mu2c <- c(u1, u1)
  R2c  <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2c, sigma = Sigma2, algorithm = A)
  
  pd = R2c[1] / R1c[1]
  
  ################### Transition matrix (5 states: I, a, b, c, d) ##################
  
  c1 <- c(0, pa, 0, 0, 0)
  c2 <- c(0, 0, pb, 0, 0)
  c3 <- c(0, 0, 0, pc, 0)
  c4 <- c(0, 0, 0, 0, pd)
  c5 <- c(0, 0, 0, 0, pd)   # duplicate of c4's composition (stable state)
  
  Q  <- rbind(c1, c2, c3, c4, c5)
  
  V <- c(1,0,0,0,0)
  I = diag(rep(1,5))
  U = ones(5,1)
  P1 = solve((I-Q))
  ARLa = V%*%P1
  ARLb = ARLa%*%U
  
  AR  = V%*%P1%*%U
  M1  = P1%^%2
  SDRL = (2%*%V%*%M1%*%Q%*%U - (AR^2) + AR)^0.5
  
  Result[i,1] = u1
  Result[i,2] = ARLb
  Result[i,3] = SDRL
}

Result_k1 = data.frame(Result)
names(Result_k1) <- c("delta", "ARL", "SDRL")
#writexl::write_xlsx(Result_k1, "Result_MA3_k1_n1.xlsx")
writexl::write_xlsx(Result_k1, "Result_MA3_k1_n5.xlsx")
print(Result_k1)

toc()