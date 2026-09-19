library(pracma)
library(expm)
library(mvtnorm)
library(writexl)
tic()

## ============================================================
## MA(w=10), APPROXIMATION ORDER k=17 -- ARL1/SDRL evaluation
## Uses the control limit h already calibrated (Limits_k17w10.R)
## for the target ARL0 = 370.4, n=1.
## ============================================================

options(digits=5)

w   <- 10
n   <- 5
k   <- 17

LSC <- 0.3879971003       # <-- n=1, from Limits_k17w10.R

DESVIO <- 1/sqrt(n)
d2 <- k
d3 <- k+1
nprob  <- k + w
ntrans <- nprob + 1

A <- GenzBretz(maxpts = 1e6, abseps = 1e-6, releps = 0)
#A <- Miwa()

Sigma_MA <- function(m,w,DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m,1:m,function(i,j){
    (sigma2/w^2)*pmax(0,w-abs(i-j))
  })
}
Sigma2 <- Sigma_MA(d2,w,DESVIO)
Sigma3 <- Sigma_MA(d3,w,DESVIO)

lower2 <- rep(-LSC,d2); upper2 <- rep(LSC,d2)
lower3 <- rep(-LSC,d3); upper3 <- rep(LSC,d3)

prob2 <- function(mu)
  pmvnorm(lower=lower2, upper=upper2, mean=as.numeric(mu), sigma=Sigma2, algorithm=A)[1]
prob3 <- function(mu)
  pmvnorm(lower=lower3, upper=upper3, mean=as.numeric(mu), sigma=Sigma3, algorithm=A)[1]

UU <- c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)
Result <- matrix(0,length(UU),3)

for (idx in seq_along(UU)) {  #seq_along(UU)
  u1 <- UU[idx]
  u0 <- 0
  print(idx)
  trans <- (1:(w-1))*u1/w
  seqmu <- c(rep(u0,k), trans, rep(u1,nprob))

  p <- numeric(nprob)
  for (j in 1:nprob) {
    mu2 <- seqmu[j:(j+k-1)]
    mu3 <- seqmu[j:(j+k)]
    p[j] <- prob3(mu3) / prob2(mu2)
  }

  Q <- matrix(0,ntrans,ntrans)
  for (j in 1:nprob) Q[j,j+1] <- p[j]
  Q[ntrans,ntrans] <- p[nprob]

  V <- c(1,rep(0,ntrans-1))
  I <- diag(ntrans)
  U <- rep(1,ntrans)
  P1 <- solve(I-Q)

  ARL  <- V %*% P1 %*% U
  M1   <- P1 %^% 2
  SDRL <- (2 %*% V %*% M1 %*% Q %*% U - (ARL^2) + ARL)^0.5

  Result[idx,1] <- u1
  Result[idx,2] <- ARL
  Result[idx,3] <- SDRL
}

Result_k17 <- data.frame(Result)
names(Result_k17) <- c("delta","ARL","SDRL")
writexl::write_xlsx(Result_k17, "Result_MA10_k17.xlsx")

print(Result_k17)

toc()
