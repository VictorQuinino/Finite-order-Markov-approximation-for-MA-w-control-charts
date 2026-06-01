library(pracma)
library(expm)
clear ()
tic()
gera_50_MA2_regra22_lado <- function(n, LIC, LSC){
  
  repeat{
    
    # 51 means -> 50 MA(2)
    n_medias <- 51
    
    amostras <- matrix(rnorm(n * n_medias, 0, 1),
                       nrow = n_medias, ncol = n)
    
    medias <- rowMeans(amostras)
    
    M2 <- (medias[-1] + medias[-length(medias)]) / 2
    
    # Identifies a sample being above or below control limits
    acima  <- M2 >= LSC
    abaixo <- M2 <= LIC
    
    # Verifies two consecultive samples being beyond control limits
    duas_acima  <- any(acima[-1]  & acima[-length(acima)])
    duas_abaixo <- any(abaixo[-1] & abaixo[-length(abaixo)])
    
    # Moves on only if there are no consecultive samples beyond the same control limit
    if(!(duas_acima | duas_abaixo)){
      
      return(list(
        amostras = amostras,
        medias = medias,
        medias_moveis = M2,
        acima = acima,
        abaixo = abaixo
      ))
    }
  }
}

u0=0
n   <- 5
LSC <- 1.626660557
LSC <- 1.628660557
#LSC=0.7274647166 
LSC=0.7284647166 
LIC=-LSC


n_sim=1000000

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

for (ii in 1:13){
u1=UU[ii]
print(u1)
GG=matrix(0,n_sim,1)
for (i in 1:n_sim){
  resultado <- gera_50_MA2_regra22_lado(n, LIC, LSC)
  R1=resultado$amostras[51,]
  
  if (mean(R1)>LSC){
  s1<-1
  s2<-0
  }
  if (mean(R1)< LIC){
    s1<-0
    s2<-1
  }
  if (mean(R1)<= LSC & mean(R1)>=LIC){
    s1<-0
    s2<-0
  }
  D<-c()
    while (s1<2 & s2<2){
    
    R=rnorm(n,u1,1)
  
  M=(mean(R)+mean(R1))/2

  if (M<LIC){
    D=c(D,1)
    s2=s2+1
    s1=0
  }
  if (M>LSC){
    D=c(D,1)
    s2=0
    s1=s1+1
  }
  if (M>=LIC & M<=LSC){
    D=c(D,1)
    s2=0
    s1=0
  }
  
  
  R1=R
  
  }
  
  GG[i]=sum(D)
  
}
  
ARL1=mean(GG)
SDRL=(var(GG))^0.5
Result[ii,1]=u1
Result[ii,2]=ARL1
Result[ii,3]=SDRL

  
}
ResultK=data.frame(Result)
writexl::write_xlsx(ResultK,"ResultK.xlsx")
toc()


  



