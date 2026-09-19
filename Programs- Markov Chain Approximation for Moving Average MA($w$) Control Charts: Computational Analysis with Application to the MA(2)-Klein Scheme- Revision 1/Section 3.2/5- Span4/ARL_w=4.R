library(pracma)
library(expm)
library(mvtnorm)
library(cubature)
library(writexl)
clear()
tic()
tole=1e-8
options(digits = 5)
#A <- GenzBretz(abseps = tole, releps = 0)
A <- Miwa()
n=5
u0=0
#LSC=0.651782538753188     #n=5
#LSC=1.45743006379498  #n=1
LSC=0.651782538753188
DESVIO <- 1/(n^0.5)

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)
Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  
  outer(1:m, 1:m, function(i,j){
    (sigma2 / w^2) * pmax(0, w - abs(i-j))
  })
}

Sigma4<-Sigma_MA(m = 6, w = 4, DESVIO)
Sigma5<-Sigma_MA(m = 7, w = 4, DESVIO)

for (i in 1:13){
  print(i)
  A <- Miwa()
  u1=UU[i]
  u2a=(u1+3*u0)/4
  u2b=(2*u1+2*u0)/4
  u2c=(3*u1+1*u0)/4
  
  DESVIO <- 1/(n^0.5)
  A <- Miwa()
  
  mu2 <- c(u0,u0, u0,u0,u0,u0) # Mean
  
  R2 <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2, sigma = Sigma4,algorithm = A)
  
  mu3 <- c(u0,u0,u0,u0,u0,u0,u2a) # Mean
  R3<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3, sigma = Sigma5,algorithm = A)
  
  pa=R3[1] /R2[1]
  
  
  ################### Branch 2 ##################
  
  mu2a <- c(u0,u0,u0,u0,u0,u2a) # Mean
  
  R2a <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2a, sigma = Sigma4,algorithm = A)
  
  
  mu3a <- c(u0,u0,u0,u0,u0,u2a,u2b) # Mean
  
  R3a<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3a, sigma = Sigma5,algorithm = A)
  
  
  pb=R3a[1] /R2a[1]
  
  ################### Branch 3 ##################
  
  mu2b <- c(u0,u0,u0,u0,u2a,u2b) # Mean
  
  R2b <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2b, sigma = Sigma4,algorithm = A)
  
  
  mu3b <- c(u0,u0,u0,u0,u2a,u2b,u2c) # Mean
  R3b<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3b, sigma = Sigma5,algorithm = A)
  
  
  pc=R3b[1] /R2b[1]
  
  ################### Branch 4 ###################
  
  mu2c <- c(u0,u0,u0,u2a,u2b,u2c) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u0,u0,u0,u2a,u2b,u2c,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pd=R3c[1] /R2c[1]
  
  ################### Branch 5 ###################
  
  mu2c <- c(u0,u0,u2a,u2b,u2c,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u0,u0,u2a,u2b,u2c,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pe=R3c[1] /R2c[1]
  
  ################### Branch 6 ###################
  
  mu2c <- c(u0,u2a,u2b,u2c,u1,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u0,u2a,u2b,u2c,u1,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pf=R3c[1] /R2c[1]
  
  ################### Branch 7 ###################
  
  mu2c <- c(u2a,u2b,u2c,u1,u1,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u2a,u2b,u2c,u1,u1,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pg=R3c[1] /R2c[1]
  
  ################### Branch 8 ###################
  
  mu2c <- c(u2b,u2c,u1,u1,u1,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u2b,u2c,u1,u1,u1,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  ph=R3c[1] /R2c[1]
  
  ################### Branch 9 ###################
  
  mu2c <- c(u2c,u1,u1,u1,u1,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u2c,u1,u1,u1,u1,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pi=R3c[1] /R2c[1]
  
  ################### Branch 10 ###################
  
  mu2c <- c(u1,u1,u1,u1,u1,u1) # Mean
  
  R2c <- pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper = c(LSC,LSC,LSC,LSC,LSC,LSC), mean = mu2c, sigma = Sigma4,algorithm = A)
  
  mu3c <- c(u1,u1,u1,u1,u1,u1,u1) # Mean
  R3c<-pmvnorm(lower = c(-LSC,-LSC,-LSC,-LSC,-LSC,-LSC,-LSC), upper=c(LSC,LSC,LSC,LSC,LSC,LSC,LSC), mean = mu3c, sigma = Sigma5,algorithm = A)
  
  pj=R3c[1] /R2c[1]
  
  
  
  c7 <- c(0, pa, 0,0,0,0,0,0,0,0,0)   
  c8 <- c(0, 0,pb,0,0,0,0,0,0,0,0)   
  c9 <- c(0, 0,0,pc,0,0,0,0,0,0,0)
  c10<-c(0, 0,0,0,pd,0,0,0,0,0,0)
  c11<-c(0, 0,0,0,0,pe,0,0,0,0,0)
  c12<-c(0, 0,0,0,0,0,pf,0,0,0,0)
  c13<-c(0, 0,0,0,0,0,0,pg,0,0,0)
  c14<-c(0, 0,0,0,0,0,0,0,ph,0,0)
  c15<-c(0, 0,0,0,0,0,0,0,0,pi,0)
  c16<-c(0, 0,0,0,0,0,0,0,0,0,pj)
  c17<-c(0, 0,0,0,0,0,0,0,0,0,pj)
  Q  <- rbind(c7, c8, c9,c10,c11,c12,c13,c14,c15,c16,c17)
  
  V <- c(1,0,0,0,0,0,0,0,0,0,0)
  I=diag(rep(1,11)) 
  U=ones(11,1)
  P1=solve((I-Q))
  ARLa=V%*%P1
  ARLb=ARLa%*%U
  
  #x <- solve(I - Q, U)
  #ARLb <- V %*% x

AR=V%*%P1%*%U
M1=P1%^%2
SDRL=(2%*%V%*%M1%*%Q%*%U-(AR^2)+AR)^0.5

  
  
  
#cat('ARL_Markov=',ARLb,"\n") 
Result[i,1]=u1
Result[i,2]=ARLb
Result[i,3]=SDRL
}

Result4=data.frame(Result)
writexl::write_xlsx(Result4,"Result4.xlsx")

toc()

      
