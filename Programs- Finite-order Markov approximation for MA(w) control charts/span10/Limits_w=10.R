library(pracma)
library(expm)
library(mvtnorm)

clear()
tic()

options(digits=10)

########################################################
# ENTRADAS
########################################################

w   <- 10                  # span da MA (mude aqui)
u1  <- 0                  # shift

n <- 1

LSC_optim<- function(LSC){

maxpts <- 1e6
abseps <- 1e-6

########################################################
# PARÂMETROS DERIVADOS
########################################################

DESVIO <- 1/sqrt(n)

k <- 2*(w-1)

d2 <- k
d3 <- k+1

nprob  <- 2*k+4
ntrans <- 2*k+5

########################################################
# ALGORITMO DE INTEGRAÇÃO
########################################################

A <- GenzBretz(maxpts=maxpts,
               abseps=abseps,
               releps=0)
#A <- Miwa()
########################################################
# MATRIZ DE COVARIÂNCIA MA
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
# LIMITES DAS INTEGRAIS
########################################################

lower2 <- rep(-LSC,d2)
upper2 <- rep( LSC,d2)

lower3 <- rep(-LSC,d3)
upper3 <- rep( LSC,d3)

########################################################
# FUNÇÕES DE PROBABILIDADE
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
# SEQUÊNCIA DE MÉDIAS
########################################################

u0 <- 0

trans <- (1:(w-1))*u1/w

seqmu <- c(
  rep(u0,k),
  trans,
  rep(u1,nprob)
)

########################################################
# PROBABILIDADES pj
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
# MATRIZ Q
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

LI=0.2
LS=2

par_optim<- optimize(LSC_optim,lower=LI,upper = LS,tol = .Machine$double.eps)
par_optim<-uniroot(LSC_optim,lower=LI,upper = LS)
Ua=par_optim[[1]][1] 
cat('U=',Ua,"\n") 

toc()