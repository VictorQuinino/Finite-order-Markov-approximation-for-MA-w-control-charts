library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
library(writexl)
clear()
tic()
#tole=1e-8
options(digits = 5)
A <- GenzBretz(
  maxpts = 1e6,#1e7
  abseps = 1e-6,#1e-10
  releps = 0
)

#A <- Miwa()
n=1
u0=0
#LSC=0.576462180733236        #n=5
LSC=1.28910503283051    #n=1

DESVIO <- 1/(n^0.5)

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}

Sigma5<-Sigma_MA(m = 8, w = 5, DESVIO)
Sigma6<-Sigma_MA(m = 9, w = 5, DESVIO)

for (i in 1:13){
  print(i)
  u1=UU[i]
  u2a=(u1+4*u0)/5
  u2b=(2*u1+3*u0)/5
  u2c=(3*u1+2*u0)/5
  u2d=(4*u1+1*u0)/5
  
  #A <- Miwa()
  
  mu2 <- c(u0,u0, u0,u0,u0,u0,u0,u0) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0, u0,u0,u0,u0,u0,u0,u2a) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pa=R3[1] /R2[1]
  
  
  ###################Ramo 2##################
  
  mu2 <- c(u0, u0,u0,u0,u0,u0,u0,u2a) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0, u0,u0,u0,u0,u0,u0,u2a,u2b) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pb=R3[1] /R2[1]
  
  
  ###################Ramo 3##################
  
  mu2 <- c(u0,u0,u0,u0,u0,u0,u2a,u2b) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0,u0,u0,u0,u0,u2a,u2b,u2c) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pc=R3[1] /R2[1]
  
  ####Ramo4#####
  
  mu2 <- c(u0,u0,u0,u0,u0,u2a,u2b,u2c) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0,u0,u0,u0,u2a,u2b,u2c,u2d) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pd=R3[1] /R2[1]
  
  ####Ramo5#####
  
  mu2 <- c(u0,u0,u0,u0,u2a,u2b,u2c,u2d) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0,u0,u0,u2a,u2b,u2c,u2d,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pe=R3[1] /R2[1]
  
  ####Ramo6#####
  
  mu2 <- c(u0,u0,u0,u2a,u2b,u2c,u2d,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0,u0,u2a,u2b,u2c,u2d,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pf=R3[1] /R2[1]
  
  ####Ramo7#####
  
  mu2 <- c(u0,u0,u2a,u2b,u2c,u2d,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u0,u2a,u2b,u2c,u2d,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pg=R3[1] /R2[1]
  
  ####Ramo8#####
  
  mu2 <- c(u0,u2a,u2b,u2c,u2d,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u0,u2a,u2b,u2c,u2d,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  ph=R3[1] /R2[1]
  
  ####Ramo9#####
  
  mu2 <- c(u2a,u2b,u2c,u2d,u1,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u2a,u2b,u2c,u2d,u1,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pi=R3[1] /R2[1]
  
  ####Ramo10#####
  
  mu2 <- c(u2b,u2c,u2d,u1,u1,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u2b,u2c,u2d,u1,u1,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pj=R3[1] /R2[1]
  
  ####Ramo11#####
  
  mu2 <- c(u2c,u2d,u1,u1,u1,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u2c,u2d,u1,u1,u1,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pk=R3[1] /R2[1]
  
  ####Ramo12#####
  
  mu2 <- c(u2d,u1,u1,u1,u1,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u2d,u1,u1,u1,u1,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pl=R3[1] /R2[1]
  
  ####Ramo13#####
  
  mu2 <- c(u1,u1,u1,u1,u1,u1,u1,u1) # vetor média
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma5,algorithm = A)
  
  mu3 <- c(u1,u1,u1,u1,u1,u1,u1,u1,u1) # vetor média
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma6,algorithm = A)
  
  pm=R3[1] /R2[1]
  
  c7 <- c(0, pa, 0,0,0,0,0,0,0,0,0,0,0,0)   
  c8 <- c(0, 0,pb,0,0,0,0,0,0,0,0,0,0,0)   
  c9 <- c(0, 0,0,pc,0,0,0,0,0,0,0,0,0,0)
  c10<-c(0,0,0,0,pd,0,0,0,0,0,0,0,0,0)
  c11<-c(0,0,0,0,0,pe,0,0,0,0,0,0,0,0)
  c12<-c(0,0,0,0,0,0,pf,0,0,0,0,0,0,0)
  c13<-c(0,0,0,0,0,0,0,pg,0,0,0,0,0,0)
  c14<-c(0,0,0,0,0,0,0,0,ph,0,0,0,0,0)
  c15<-c(0,0,0,0,0,0,0,0,0,pi,0,0,0,0)
  c16<-c(0,0,0,0,0,0,0,0,0,0,pj,0,0,0)
  c17<-c(0, 0,0,0,0,0,0,0,0,0,0,pk,0,0)
  c18<-c(0, 0,0,0,0,0,0,0,0,0,0,0,pl,0)
  c19<-c(0, 0,0,0,0,0,0,0,0,0,0,0,0,pm)
  c20<-c(0, 0,0,0,0,0,0,0,0,0,0,0,0,pm)
  Q<-rbind(c7,c8,c9,c10,c11,c12,c13,c14,c15,c16,c17,c18,c19,c20)
  
  V <- c(1,0,0,0,0,0,0,0,0,0,0,0,0,0)
  I=diag(rep(1,14)) 
  U=ones(14,1)
  P1=solve((I-Q))
  ARLa=V%*%P1
  ARLb=ARLa%*%U
AR=V%*%P1%*%U
M1=P1%^%2
SDRL=(2%*%V%*%M1%*%Q%*%U-(AR^2)+AR)^0.5

#cat('ARL_Markov=',ARLb,"\n") 
Result[i,1]=u1
Result[i,2]=ARLb
Result[i,3]=SDRL
}

Result=data.frame(Result)
writexl::write_xlsx(Result,"Result.xlsx")

toc()

      