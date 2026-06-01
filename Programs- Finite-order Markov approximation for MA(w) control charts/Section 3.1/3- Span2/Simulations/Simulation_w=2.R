library(pracma)
library(expm)
clear ()
tic()
gera_50_MA2_dentro <- function(n, LIC, LSC){
  
  repeat{
    
    # 51 means -> 50 MA(2)
    n_medias <- 51
    
    amostras <- matrix(rnorm(n * n_medias, 0, 1),
                       nrow = n_medias, ncol = n)
    
    medias <- rowMeans(amostras)
    
    M2 <- (medias[-1] + medias[-length(medias)]) / 2
    
    # Condition: all samples within the control limits 
    if(all(M2 > LIC & M2 < LSC)){
      
      return(list(
        amostras = amostras,
        medias = medias,
        medias_moveis = M2
      ))
    }
  }
}

u0=0
n   <- 1
#LSC <- 2.10824212715639 
LSC=0.942834540568196
LIC=-LSC


n_sim=1000 #000

UU=c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.25,1.5)

Result=matrix(0,13,3)

for (ii in 1:13){
u1=UU[ii]
print(u1)
GG=matrix(0,n_sim,1)
for (i in 1:n_sim){
  resultado <- gera_50_MA2_dentro(n, LIC, LSC)
  R1=resultado$amostras[51,]
  D<-c()
  s1<-0
  while (s1==0){
    
    R=rnorm(n,u1,1)
  
  M=(mean(R)+mean(R1))/2

  if (M<LIC | M>LSC){
    D=c(D,1)
    s1=s1+1
  }else{
    D=c(D,1)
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
Result2=data.frame(Result)
writexl::write_xlsx(Result2,"Result2.xlsx")
toc()


  



