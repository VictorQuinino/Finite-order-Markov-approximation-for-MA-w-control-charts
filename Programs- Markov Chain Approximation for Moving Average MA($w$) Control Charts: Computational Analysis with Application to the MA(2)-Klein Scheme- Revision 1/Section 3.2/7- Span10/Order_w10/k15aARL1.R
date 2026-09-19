library(pracma)
library(mvtnorm)
library(writexl)
library(parallel)

tic()

options(digits = 10)

########################################################
# Inputs
########################################################
w   <- 10
n   <- 1
k   <- 15

LSC <- 0.8673561933       # Limite de controle calibrado

DESVIO <- 1 / sqrt(n)
d2 <- k
d3 <- k + 1
nprob  <- k + w
ntrans <- nprob + 1

# Matrizes de Covariância
Sigma_MA <- function(m, w, DESVIO) {
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i, j) {
    (sigma2 / w^2) * pmax(0, w - abs(i - j))
  })
}

Sigma2 <- Sigma_MA(d2, w, DESVIO)
Sigma3 <- Sigma_MA(d3, w, DESVIO)

lower2 <- rep(-LSC, d2); upper2 <- rep(LSC, d2)
lower3 <- rep(-LSC, d3); upper3 <- rep(LSC, d3)

UU <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5)

########################################################
# Função de Avaliação para um único u1
########################################################
calcular_ARL1 <- function(u1) {
  # Configuração de alta precisão dentro do worker
  A <- GenzBretz(maxpts = 1e7, abseps = 1e-7, releps = 0)
  set.seed(123)
  
  u0 <- 0
  trans <- (1:(w - 1)) * u1 / w
  seqmu <- c(rep(u0, k), trans, rep(u1, nprob))
  
  p <- numeric(nprob)
  for (j in 1:nprob) {
    mu2 <- seqmu[j:(j + k - 1)]
    mu3 <- seqmu[j:(j + k)]
    
    R2 <- pmvnorm(lower = lower2, upper = upper2, mean = as.numeric(mu2), sigma = Sigma2, algorithm = A)[1]
    R3 <- pmvnorm(lower = lower3, upper = upper3, mean = as.numeric(mu3), sigma = Sigma3, algorithm = A)[1]
    
    p[j] <- R3 / R2
  }
  
  Q <- matrix(0, ntrans, ntrans)
  for (j in 1:nprob) Q[j, j + 1] <- p[j]
  Q[ntrans, ntrans] <- p[nprob]
  
  V <- c(1, rep(0, ntrans - 1))
  I <- diag(ntrans)
  U <- rep(1, ntrans)
  
  P1 <- solve(I - Q)
  
  ARL  <- as.numeric(V %*% P1 %*% U)
  M1   <- P1 %*% P1   # Substituição de P1 %^% 2 por multiplicação direta
  SDRL <- as.numeric((2 * (V %*% M1 %*% Q %*% U) - (ARL^2) + ARL)^0.5)
  
  return(c(u1, ARL, SDRL))
}

########################################################
# Execução Paralela
########################################################
num_cores <- max(1, detectCores() - 1) # Usa os núcleos disponíveis
cl <- makeCluster(num_cores)

# Exporta variáveis e pacotes necessários para os núcleos
clusterExport(cl, c("w", "n", "k", "LSC", "DESVIO", "d2", "d3", "nprob", "ntrans",
                    "Sigma2", "Sigma3", "lower2", "upper2", "lower3", "upper3"))
clusterEvalQ(cl, {
  library(mvtnorm)
})

# Processamento paralelo sobre o vetor UU
res_list <- parLapply(cl, UU, calcular_ARL1)
stopCluster(cl)

# Organização dos Resultados
Result <- do.call(rbind, res_list)
Result_k15 <- data.frame(Result)
names(Result_k15) <- c("delta", "ARL", "SDRL")

writexl::write_xlsx(Result_k15, "Result_MA10_k15.xlsx")
print(Result_k15)

toc()