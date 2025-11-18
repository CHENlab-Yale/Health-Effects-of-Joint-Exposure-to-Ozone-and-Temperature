rm(list=ls())
gc()
library(dplyr)
library(mvmeta)
library(openxlsx)
library(dlnm)
library(splines2)

time1 <- Sys.time()
# 0. basic settings ----
data.path <- save.path <- "~/Results/"
# formula.main.char<-"Case_status ~ cbtemp + cbhumid + strata(MMI_ID)"
max.lag <- 0
exp.dist <- readRDS(paste0(data.path, "Results.0.Dist_all.rds"))
exp.dist <- as.data.frame(exp.dist)
type.seq <- c("raw","random")


### 1. exposure distribution in the contiguous U.S.
## (1) temperature distribution
temp.var <- "tavg"
weather.dist.single <- exp.dist %>% dplyr::select(pct, tavg)
weather.dist.single <- as.data.frame(weather.dist.single)
weather.dist.single <- weather.dist.single[seq(1, 1001, 5), ]
temp.boundary <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(0,100))] # should be the same as the boundaries for all the temperature bases in all the climate zones
MMT.boundary <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(1,99))]
temp.var.knots <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(25, 50, 75))]
temp.median.pct <- 50
temp.median <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(temp.median.pct))] # center
# weather.dist.single <- weather.dist.single[1:251,]
# weather.dist.single <- weather.dist.single[252:501,]
temp.seq <- as.numeric(weather.dist.single[,temp.var])
temp.var.spline <- "ns"
temp.var.df <- length(temp.var.knots) + 1
exposure.x.seq <- list("tavg"=expression(paste("Daily mean temperature quantile (%)")))
exposure.x.label <- exposure.x.seq[[temp.var]]
## (2) air pollution distribution
pollution.dist <- as.data.frame(exp.dist)
str(pollution.dist)
# 'data.frame':	1001 obs. of  5 variables:
# $ pct : num  0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 ...
# $ tavg: num  -26.7 -21.4 -19.9 -18.3 -17.5 ...
# $ dp  : num  -25.62 -17.69 -13.54 -11.49 -9.51 ...
# $ pm10: num  -3.05 -0.127 0.571 1.656 2.294 ...
# $ o3  : num  -0.832 1.597 2.233 2.983 3.112 ...
pollution.dist <- pollution.dist[seq(1, 1001, 5), ]
o3.var.spline <- pm.var.spline <- "ns"
o3.var.knots <- as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(25,50,75)),"o3"])
o3.boundary <- as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(0,100)),"o3"])
MMP.boundary <- as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(1, 99)),"o3"])
# o3.median <-as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(24)),"O3"]) # center
o3.median <- 20
O3.seq <- seq(0, 60, length.out = 121)
o3.var.df <- length(o3.var.knots) + 1
exposure.y.label <- "Daily ozone concentration"


### 2. create basis for estimation
## (1) create the basis
cbtemp <- dlnm::onebasis(temp.seq, fun = temp.var.spline, knots = temp.var.knots, df = temp.var.df, Boundary.knots = temp.boundary)
cbtemp.df <- as.data.frame(cbtemp)
colnames(cbtemp.df) <- paste0("cbtemp", colnames(cbtemp.df))
cbtemp.median <- dlnm::onebasis(temp.median, fun = temp.var.spline, knots = temp.var.knots, df = temp.var.df, Boundary.knots = temp.boundary)
cbtemp.median <- as.matrix(as.data.frame(cbtemp.median))
colnames(cbtemp.median) <- paste0("cbtemp", colnames(cbtemp.median))
cbtemp.centered <- cbtemp.df - cbtemp.median[rep(1,nrow(cbtemp.df)),]
cbtemp.df$temp.pct <- weather.dist.single$pct
cbtemp.df$temp.value <- temp.seq
cbtemp.centered$temp.pct <- weather.dist.single$pct
cbtemp.centered$temp.value <- temp.seq

cbo3 <- dlnm::onebasis(O3.seq, fun = o3.var.spline, knots = o3.var.knots, df = o3.var.df, Boundary.knots = o3.boundary)
cbo3.df <- as.data.frame(cbo3)
colnames(cbo3.df) <- paste0("cbo3", colnames(cbo3.df))
cbo3.median <- dlnm::onebasis(o3.median, fun = o3.var.spline, knots = o3.var.knots, df = o3.var.df, Boundary.knots = o3.boundary)
cbo3.median <- as.matrix(as.data.frame(cbo3.median))
colnames(cbo3.median) <- paste0("cbo3", colnames(cbo3.median))
cbo3.centered <- cbo3.df - cbo3.median[rep(1,nrow(cbo3.df)),]
# cbo3.df$o3.pct <- pollution.dist$pct
cbo3.df$o3.value <- O3.seq
# cbo3.centered$o3.pct <- pollution.dist$pct
cbo3.centered$o3.value <- O3.seq



cbtemp.expand <- as.matrix(cbtemp.df[rep(1:nrow(cbtemp.df), each=nrow(cbo3.df)),])
cbo3.expand <- as.matrix(cbo3.df[rep(1:nrow(cbo3.df), times=nrow(cbtemp.df)),])
cbtemp.centered.expand <- as.matrix(cbtemp.centered[rep(1:nrow(cbtemp.centered), each=nrow(cbo3.centered)),])
cbo3.centered.expand <- as.matrix(cbo3.centered[rep(1:nrow(cbo3.centered), times=nrow(cbtemp.centered)),])

## (2) interaction between basis
# a. for odds ratio
cb.forOR <- NULL # interact and then center
cb.ref.interact <- base::kronecker(cbo3.median, cbtemp.median, make.dimnames = TRUE)
cb.forOR.batch <- NULL
for (i in 1:nrow(cbtemp.expand)) {
  cbo3.single <- cbo3.expand[i,paste0("cbo3b", 1:o3.var.df)]
  cbtemp.single <- cbtemp.expand[i,paste0("cbtempb", 1:temp.var.df)]
  cb.forOR.single <- base::kronecker(cbo3.single, cbtemp.single, make.dimnames = TRUE)
  cb.forOR.batch <- rbind(cb.forOR.batch, cb.forOR.single)
  if (i%%200==0|i==nrow(cbtemp.expand)){
    cb.forOR <- rbind(cb.forOR, cb.forOR.batch)
    cb.forOR.batch <- NULL
  }
} # no batch: 2.5 min; batch: 5.3 sec
cb.forOR.centered <- cb.forOR - cb.ref.interact[rep(1,nrow(cb.forOR)),]
cb.forOR.centered <- cbind(cb.forOR.centered, # o3.pct=cbo3.expand[,"o3.pct"],
                           o3.value=cbo3.expand[,"o3.value"],
                           temp.pct=cbtemp.expand[,"temp.pct"],
                           temp.value=cbtemp.expand[,"temp.value"])
# b. for interaction term
cb.forROR <- NULL
cb.forROR.batch <- NULL
for (i in 1:nrow(cbtemp.centered.expand)) {
  cbo3.single <- cbo3.centered.expand[i,paste0("cbo3b", 1:o3.var.df)]
  cbtemp.single <- cbtemp.centered.expand[i,paste0("cbtempb", 1:temp.var.df)]
  cb.forROR.single <- base::kronecker(cbo3.single, cbtemp.single, make.dimnames = TRUE)
  cb.forROR.batch <- rbind(cb.forROR.batch, cb.forROR.single)
  if (i%%200==0|i==nrow(cbtemp.centered.expand)){
    cb.forROR <- rbind(cb.forROR, cb.forROR.batch)
    cb.forROR.batch <- NULL
  }
} # no batch: 2.5 min; batch: 5.3 sec
cb.forROR.centered <- cbind(cb.forROR, # o3.pct=cbo3.centered.expand[,"o3.pct"],
                            o3.value=cbo3.centered.expand[,"o3.value"],
                            temp.pct=cbtemp.centered.expand[,"temp.pct"],
                            temp.value=cbtemp.centered.expand[,"temp.value"])



### 3. read in the meta estimates ----
basis.ofinterest <- c(paste0("cbo3b",1:o3.var.df),
                      paste0("cbtempb",1:temp.var.df),
                      paste0("cbo3b",rep(1:o3.var.df, times=temp.var.df),
                             ":cbtempb",rep(1:temp.var.df, each=o3.var.df)))
for (typei in type.seq) {
  cat(typei, "\n")
  model.result <- readRDS(paste0(save.path, "Results.2.Model_based_on_", typei,"_data.rds"))
  meta.coef.raw <- model.result$coef
  meta.vcov.raw <- model.result$var
  
  meta.coef <- meta.coef.raw %>% filter(variable %in% basis.ofinterest)
  meta.vcov <- meta.vcov.raw %>% filter(variable %in% basis.ofinterest)
  meta.vcov <- meta.vcov[, c(basis.ofinterest, "variable")]
  ### 4. predict and output
  ## (1) OR
  OR.pred.x <- cbind(cbo3.centered.expand[, 1:o3.var.df],
                     cbtemp.centered.expand[, 1:temp.var.df],
                     cb.forOR.centered[, 1:(o3.var.df*temp.var.df)])
  OR.pred.x <- OR.pred.x[,meta.coef$variable]
  meta.coef$variable <- NULL
  # a. check order
  if(prod(colnames(OR.pred.x)==meta.vcov$variable)==FALSE) stop("Variables not matched!")
  meta.vcov$variable <- NULL
  if(prod(colnames(OR.pred.x)==colnames(meta.vcov))==FALSE) stop("Variables not matched!")
  # b. point estimate
  OR.est <- OR.pred.x %*% as.matrix(meta.coef)
  colnames(OR.est) <- "est"
  OR.est <- cbind(OR.est, cb.forOR.centered[,(o3.var.df*temp.var.df+1):(o3.var.df*temp.var.df+3)])
  OR.est <- as.data.frame(OR.est)
  # c. variance estimate
  OR.var.est <- diag(OR.pred.x %*% as.matrix(meta.vcov) %*% t(OR.pred.x))
  OR.est$est.se <- sqrt(OR.var.est)
  # d. p-value
  OR.est$p.value <- NA
  for (i in 1:nrow(OR.est)) {
    # if (OR.est$o3.pct[i]==50 & OR.est$temp.pct[i]==50) next
    # if (OR.est$o3.value[i]==o3.median & OR.est$temp.pct[i]==temp.median.pct) next
    OR.est$p.value[i] <- 2 * pnorm(0,mean=abs(OR.est$est[i]),
                                   sd=OR.est$est.se[i])
  }
  saveRDS(OR.est, file = paste0(save.path,"Results.3.",typei,"_OR_est.rds"))
  
  
  ## (2) ROR
  col.ofinterst <- paste0("cbo3b", rep(1:o3.var.df, times=temp.var.df),
                                  ":cbtempb", rep(1:temp.var.df, each=o3.var.df))
  meta.coef.interact <- meta.coef.raw %>% filter(variable %in% col.ofinterst)
  meta.vcov.interact <- meta.vcov.raw %>% filter(variable %in% col.ofinterst)
  meta.vcov.interact <- meta.vcov.interact[, c(col.ofinterst, "variable")]
  ROR.pred.x <- cb.forROR.centered[, 1:(o3.var.df*temp.var.df)]
  ROR.pred.x <- ROR.pred.x[,meta.coef.interact$variable]
  meta.coef.interact$variable <- NULL
  # a. check order
  if(prod(colnames(ROR.pred.x)==meta.vcov.interact$variable)==FALSE) stop("Variables not matched!")
  meta.vcov.interact$variable <- NULL
  if(prod(colnames(ROR.pred.x)==colnames(meta.vcov.interact))==FALSE) stop("Variables not matched!")
  
  # b. point estimate
  ROR.est <- ROR.pred.x %*% as.matrix(meta.coef.interact)
  colnames(ROR.est) <- "est"
  ROR.est <- cbind(ROR.est, cb.forROR.centered[,(o3.var.df*temp.var.df+1):(o3.var.df*temp.var.df+3)])
  ROR.est <- as.data.frame(ROR.est)
  # c. variance estimate
  ROR.var.est <- diag(ROR.pred.x %*% as.matrix(meta.vcov.interact) %*% t(ROR.pred.x))
  ROR.est$est.se <- sqrt(ROR.var.est)
  # d. p-value
  ROR.est$p.value <- NA
  for (i in 1:nrow(ROR.est)) {
    # if (ROR.est$o3.pct[i]==50 | ROR.est$temp.pct[i]==50) next
    # if (ROR.est$o3.value[i]==o3.median | ROR.est$temp.pct[i]==1) next
    ROR.est$p.value[i] <- 2 * pnorm(0,mean=abs(ROR.est$est[i]),
                                    sd=ROR.est$est.se[i])
  }
  print(summary(ROR.est$p.value))
  saveRDS(ROR.est, file = paste0(save.path,"Results.4.",typei,"_ROR_est.rds"))
  cat(print(Sys.time()-time1),"\n")
  
} # 0.5 min 


