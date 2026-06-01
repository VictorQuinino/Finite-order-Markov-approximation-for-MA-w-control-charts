library(pracma)
library(expm)
clear ()
tic()
gera_50_MA_dentro <- function(n, span, LIC, LSC){
  
  repeat{
    
    # Number of necessary means
    n_medias <- 50 + (span - 1)
    
    # Generates all samples at once
    amostras <- matrix(rnorm(n * n_medias, 0, 1),
                       nrow = n_medias, ncol = n)
    
    # Sample means
    medias <- rowMeans(amostras)
    
    # General moving averages
    MA <- stats::filter(medias, rep(1/span, span), sides = 1)
    
    # Removes initial NAs
    MA <- MA[!is.na(MA)]
    
    # Condition: all samples within control limits
    if(all(MA > LIC & MA < LSC)){
      
      return(list(
        amostras = amostras,
        medias = medias,
        medias_moveis = MA
      ))
    }
  }
}


u0=0
n   <- 1
#LSC <-0.576462180733236 
LSC<-1.28910503283051
#LIC <- -0.576462180733236 
LIC<- -1.28910503283051


n_sim=1000000

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

for (ii in 1:13){
u1=UU[ii]
print(u1)
GG=matrix(0,n_sim,1)
for (i in 1:n_sim){
  resultado <- gera_50_MA_dentro(n, 5, LIC, LSC)
  R4=resultado$amostras[54,]
  R3=resultado$amostras[53,]
  R2=resultado$amostras[52,]
  R1=resultado$amostras[51,]
  
  D<-c()
  s1<-0
  while (s1==0){
    
    R=rnorm(n,u1,1)
  
  M=(mean(R)+mean(R1)+mean(R2)+mean(R3)+mean(R4))/5

  if (M<LIC | M>LSC){
    D=c(D,1)
    s1=s1+1
  }else{
    D=c(D,1)
    }
  R1=R2
  R2=R3
  R3=R4
  R4=R
  
  
  
  }
  
  GG[i]=sum(D)
  
}
  
ARL1=mean(GG)
SDRL=(var(GG))^0.5
Result[ii,1]=u1
Result[ii,2]=ARL1
Result[ii,3]=SDRL

  
}
Result5=data.frame(Result)
writexl::write_xlsx(Result5,"Result5.xlsx")
toc()


  



