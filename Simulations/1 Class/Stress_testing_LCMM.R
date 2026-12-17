library(lcmm)
library(parallel)
library(tidyverse)
library(MASS)
setwd(this.path::here())
n_cores <- detectCores() - 2

dgp <- function(n, t = 2, eps = 3, rvar1 = 0.5,rvar2 = 4,rvar3 = 2) {
  cycle <- seq(0, t, 1)
  id <- seq(1, n, 1)
  probs = c(0.6,0.2,0.1,0.1)
  samp =  sapply(1:n ,function(x) sample(1:4, 1, prob = probs))
 
  
  
  df <- data.frame(
    id = rep(id, each = length(cycle)),
    cycle = rep(cycle, n),
    treat = rep(rbinom(n, 1, 0.5), each = length(cycle)),
    class = rep(samp, each = 3)
  )
  
  b0_1 <- 10
  b1_1 <- 6
  b2_1 <- 6
  b3_1 <- 3
  
  
  
  b0_2 <- -15
  b1_2 <- -2
  b2_2 <- 5
  b3_2 <- 0
  
  b0_3 = b0_2
  b1_3 = b1_1 + b0_1 - b0_2
  b2_3 = b2_1 + b0_1 - b0_2
  b3_3 = 3
  
  b0_4 = 6
  b1_4 = -12
  b2_4 = 12
  b3_4 = 3
  
  
  rint_1 <- rnorm(n, 0, rvar1)
  rint_2 <- rnorm(n, 0, rvar2)
  rint_3 = rnorm(n,0,rvar3)
  
  mm <- model.matrix(~ 1 + factor(cycle) + treat, data = df)
  
  Sigmat = matrix(c(eps,1,1,
                    1,eps,1,
                    1,1,eps), nrow = 3, byrow = T)
  
  e_i = mvrnorm(n, rep(0, length(cycle)), Sigma = Sigmat)
  e_i = matrix(t(e_i), ncol = 1)
  
  y1 = b0_1 * mm[, 1] + b1_1 * mm[, 2] + b2_1 * mm[, 3] + b3_1 * mm[, 4] +
    rint_1[df$id] + e_i
  
  y2 = b0_2 * mm[, 1] + b1_2 * mm[, 2] + b2_2 * mm[, 3] + b3_2 * mm[, 4] +
    rint_2[df$id] + e_i
  
  y3 = b0_3 * mm[, 1] + b1_3 * mm[, 2] + b2_3 * mm[, 3] + b3_3 * mm[, 4] +
    rint_2[df$id] + e_i
  
  y4 = b0_4 * mm[, 1] + b1_4 * mm[, 2] + b2_4 * mm[, 3] + b3_4 * mm[, 4] +
    rint_3[df$id] + e_i
  
  

  df$y = y_mat[cbind(seq_len(nrow(y_mat)), df$class)]
  
  for(i in 1:nrow(df)){
    if(df$class[i] == 4 & df$cycle[i] == 0){
      df$y[i] = df$y[i] -8
    }
  }
  
  df$y = pmax(df$y, quantile(df$y,0.08))
  
  return(df)
}

df <- dgp(500, 2, 5, 0.5,5,2)

hist(df$y, bucke)


#ggplot(df, aes(x = as.factor(cycle), y = y, 
             #  group = as.factor(id), colour = as.factor(id))) + 
  #geom_line()

lcm1 <- hlme(
  fixed = y ~ factor(cycle),
  random = ~ 1,
  subject = "id",
  var.time = "cycle",
  data = df,
  nproc = n_cores
)

summary(lcm1)

lcm2 <- gridsearch(
  m = hlme(
    fixed = y ~ factor(cycle),
    mixture = ~ factor(cycle),
    random = ~ 1,
    ng = 2,
    nwg = FALSE,
    subject = "id",
    var.time = "cycle",
    data = df,
    nproc = 1
  ),
  rep = 50,
  maxiter = 15,
  minit = lcm1,
  cl = n_cores
)

lcm3 <- gridsearch(
  m = hlme(
    fixed = y ~ factor(cycle),
    mixture = ~ factor(cycle),
    random = ~ 1,
    ng = 3,
    nwg = FALSE,
    subject = "id",
    var.time = "cycle",
    data = df,
    nproc = 1
  ),
  rep = 50,
  maxiter = 15,
  minit = lcm1,
  cl = n_cores
)

lcm4 <- gridsearch(
  m = hlme(
    fixed = y ~ factor(cycle),
    mixture = ~ factor(cycle),
    random = ~ 1,
    ng = 4,
    nwg = FALSE,
    subject = "id",
    var.time = "cycle",
    data = df,
    nproc = 1
  ),
  rep = 50,
  maxiter = 15,
  minit = lcm1,
  cl = n_cores
)


summarytable(lcm1, lcm2, lcm3, lcm4)

newdat <- data.frame(cycle = c(0, 1, 2))

p1 = predictY(lcm1, newdata = newdat, var.time = "cycle", na.action = 2)
p2 = predictY(lcm2, newdata = newdat, var.time = "cycle", na.action = 2)
p3 = predictY(lcm3, newdata = newdat, var.time = "cycle", na.action = 2)
p4 <- predictY(lcm4, newdata = newdat, var.time = "cycle", na.action = 2)
par(mfrow = c(1,4))
plot(p1)
plot(p2)
plot(p3)
plot(p4)

plot(lcm3)

plot(lcm4)

p4

