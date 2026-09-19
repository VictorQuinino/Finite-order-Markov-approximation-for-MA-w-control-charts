library(pracma)
library(expm)
library(mvtnorm)
tic()

## ============================================================
## MA(w=10) control limit calibration -- APPROXIMATION ORDER k=12
## Generalized, general-k version of the user's own k=2(w-1)=18
## script, using the minimal correct padding nprob = k + w
## (rather than the special-case formula 2k+4, valid only at
## k=2(w-1)).
## ============================================================

options(digits=10)

########################################################
# Inputs
########################################################
w   <- 10                  # MA span
u1  <- 0                    # shift (kept 0 for calibration)
n   <- 5
k   <- 12                  # approximation order

LSC_optim <- function(LSC){
maxpts <- 1e6
abseps <- 1e-6
########################################################
# Derived parameters
########################################################
DESVIO <- 1/sqrt(n)
d2 <- k
d3 <- k+1
nprob  <- k + w              # minimal number of branch transitions
ntrans <- nprob + 1          # transient states (includes duplicate stable state)
########################################################
# Integration algorithm
########################################################
A <- GenzBretz(maxpts=maxpts,abseps=abseps,releps=0)
A <- Miwa(steps=16)
########################################################
# MA covariance matrix
########################################################
Sigma_MA <- function(m,w,DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m,1:m,function(i,j){
    (sigma2/w^2)*pmax(0,w-abs(i-j))
  })
}
Sigma2 <- Sigma_MA(d2,w,DESVIO)
Sigma3 <- Sigma_MA(d3,w,DESVIO)
########################################################
# Integration limits
########################################################
lower2 <- rep(-LSC,d2)
upper2 <- rep( LSC,d2)
lower3 <- rep(-LSC,d3)
upper3 <- rep( LSC,d3)
########################################################
# Probability functions
########################################################
prob2 <- function(mu)
  pmvnorm(lower=lower2,
          upper=upper2,
          mean=as.numeric(mu),
          sigma=Sigma2,
          algorithm=A)[1]
prob3 <- function(mu)
  pmvnorm(lower=lower3,
          upper=upper3,
          mean=as.numeric(mu),
          sigma=Sigma3,
          algorithm=A)[1]
########################################################
# Sequence of means
########################################################
u0 <- 0
trans <- (1:(w-1))*u1/w
seqmu <- c(
  rep(u0,k),
  trans,
  rep(u1,nprob)
)
########################################################
# pj probabilities
########################################################
p <- numeric(nprob)
for(j in 1:nprob){
  mu2 <- seqmu[j:(j+k-1)]
  mu3 <- seqmu[j:(j+k)]
  R2 <- prob2(mu2)
  R3 <- prob3(mu3)
  p[j] <- R3/R2
}
########################################################
# Matrix Q
########################################################
Q <- matrix(0,ntrans,ntrans)
for(j in 1:nprob)
  Q[j,j+1] <- p[j]
Q[ntrans,ntrans] <- p[nprob]
########################################################
# ARL
########################################################
V <- c(1,rep(0,ntrans-1))
I <- diag(ntrans)
U <- rep(1,ntrans)
P1 <- solve(I-Q)
ARL <- V %*% P1 %*% U
return((ARL-370.4))
}

LI <- 0.2
LS <- 2
par_optim <- uniroot(LSC_optim,lower=LI,upper=LS)
Ua <- par_optim[[1]][1]
cat('LSC (k=12, w=10, n=1) =',Ua,"\n")
print(par_optim)

toc()
