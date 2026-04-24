library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
clear()
tic()
# Ramo 1
tole=1e-5
n=1
u0=0
u1=0
u2=(u1+u0)/2
DESVIO <- 1/(n^0.5)
options(digits = 8)
m=2
w=2
Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}
Sigma2<-Sigma_MA(m,w,DESVIO)


#Sigma2 <- matrix(c((DESVIO^2)/w, (w-1)*(DESVIO^2)/(w^2), 
#(w-1)*(DESVIO^2)/(w^2), (DESVIO^2)/w), nrow = 2) # matriz de covariância

LSC_optim<- function(LSC){
A <- Miwa()
mu2 <- c(u0, u2) # vetor média

R2 <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2, sigma = Sigma2,algorithm = A)
R1 <- pnorm(LSC,mean = u0,sd = DESVIO/(2^0.5)) - pnorm(-LSC,mean = u0,sd = DESVIO/(2^0.5))

pa=R2[1] /R1[1]


###################Ramo 2##################

mu2a <- c(u2, u1) # vetor média

R2a <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2a, sigma = Sigma2,algorithm = A)
R1a <- pnorm(LSC,mean = u2,sd = DESVIO/(2^0.5)) - pnorm(-LSC,mean = u2,sd = DESVIO/(2^0.5))

pb=R2a[1] /R1a[1]


###################Ramo 2##################

mu2a <- c(u2, u1) # vetor média

R2a <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2a, sigma = Sigma2,algorithm = A)
R1a <- pnorm(LSC,mean = u2,sd = DESVIO/(2^0.5)) - pnorm(-LSC,mean = u2,sd = DESVIO/(2^0.5))

pb=R2a[1] /R1a[1]



###################Ramo 3##################

mu2b <- c(u1, u1) # vetor média

R2b <- pmvnorm(lower = c(-LSC,-LSC), upper = c(LSC,LSC), mean = mu2b, sigma = Sigma2,algorithm = A)
R1b <- pnorm(LSC,mean = u1,sd = DESVIO/(2^0.5)) - pnorm(-LSC,mean = u1,sd = DESVIO/(2^0.5))

pc=R2b[1] /R1b[1]


c1<-c(0,pa,0,0)
c2<-c(0,0,pb,0)
c3<-c(0,0,0,pc)
c4<-c(0,0,0,pc)

Q  <- rbind(c1,c2,c3,c4)

V <- c(1,0,0,0)
I=diag(rep(1,4)) 
U=ones(4,1)
P1=solve((I-Q))
ARLa=V%*%P1
ARLb=ARLa%*%U

return((ARLb-370.4)^2)

}

LI=0.5
LS=2.5

par_optim<- optimize(LSC_optim,lower=LI,upper = LS,tol = .Machine$double.eps)

Ua=par_optim[[1]][1] 
cat('U=',Ua,"\n") 


toc()

      