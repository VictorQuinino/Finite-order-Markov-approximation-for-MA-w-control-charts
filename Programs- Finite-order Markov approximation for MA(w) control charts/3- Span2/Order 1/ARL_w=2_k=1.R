library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
clear()
tic()
# Ramo 1
tole=1e-5
A <- Miwa()
n=1
u0=0
DESVIO <- 1/(n^0.5)
LSC=2.1081056 #n=1
#LSC=0.94277347  #n=5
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

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

for (ii in 1:13){
  A <- Miwa()
  u1=UU[ii]
  u2=(u1+u0)/2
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


AR=V%*%P1%*%U
M1=P1%^%2
SDRL=(2%*%V%*%M1%*%Q%*%U-(AR^2)+AR)^0.5

Result[ii,1]=u1
Result[ii,2]=ARLb
Result[ii,3]=SDRL
}

Result=data.frame(Result)
writexl::write_xlsx(Result,"Result.xlsx")
toc()

      