rm(list=ls())
gc()
### 1. plot
library(dplyr)
library(ggplot2)
library(gridExtra)
library(grid)
library(metR)
library(ggpubr)

data.path <- save.path <- "~/"
y.label <- expression(paste("Daily ", O[3]," (ppb)"))
type.seq <- "raw" # c("raw", "random")
temp.var <- "tavg"
exposure.x.seq <- list("tavg"=expression(paste("Daily mean temperature quantile (%)")),"tmin"=expression(paste("Daily minimum temperature quantile (%)")),"tmax"=expression(paste("Daily maximum temperature quantile (%)")))
exposure.x.label <- exposure.x.seq[[temp.var]]

restrict.grid <- readRDS(paste0(data.path, "Results/Results.C.Temp_o3_absolute_predict_grid_restricted-to-joint-distribution.rds"))
exp.dist <- readRDS(paste0(data.path, "Results/Results.0.Dist_all.rds"))
exp.dist <- as.data.frame(exp.dist)


### 0. distribution
## (1) temperature distribution
weather.dist.single <- exp.dist %>% dplyr::select(pct, tavg)
weather.dist.single <- as.data.frame(weather.dist.single)
MMT.boundary <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(1,99))]
temp.median.pct <- 50
temp.median <- weather.dist.single$tavg[which(as.numeric(weather.dist.single$pct) %in% c(temp.median.pct))]
## (2) air pollution distribution
pollution.dist <- as.data.frame(exp.dist)
o3.boundary <- as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(0,100)),"o3"])
MMP.boundary <- as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(1, 99)),"o3"])
# o3.median <-as.numeric(pollution.dist[which(as.numeric(pollution.dist$pct) %in% c(24)),"O3"])
o3.median <- 20


### 1. read the estimate data
for (typei in type.seq) {
  cat(typei, "\n")
  # for (est.typei in c("OR", "ROR")) {
  
  for (est.typei in c("OR")) {
    if (est.typei=="OR") {
      data <- readRDS(paste0(data.path, "Results/Results.3.",typei,"_OR_est.rds"))
      color.name <- paste0("Odds ratio at lag 0 days")
    }
    if (est.typei=="ROR") {
      data <- readRDS(paste0(data.path, "Results.4.",typei,"_ROR_est.rds"))
      color.name <- paste0("Interaction effect\nat lag 0 days")
    }
    ## restriction
    data <- data %>% 
      left_join(restrict.grid %>% select(o3.value, temp.pct, group.new),
                by = c("o3.value","temp.pct")) %>% 
      filter(!is.na(group.new))
    data$est.exp <- exp(data$est)
    # data$est.exp.new <- scales::squish(scales::rescale(data$est.exp, from = c(limit.lower,limit.upper))) * (limit.upper-limit.lower) + limit.lower
    ## (0) restriction
    data.sub <- data %>% 
      filter( # o3.pct >= 1 & o3.pct <= 99 &
        temp.pct >= 1 & temp.pct <= 99)
    # limit.max <- max(data.sub$est.exp,na.rm=TRUE)
    # limit.min <- min(data.sub$est.exp,na.rm=TRUE)
    
    mid.x <- 1
    text.size <- 8
    if (typei=="raw") break.seq <- seq(0.8, 1.3, 0.1)
    if (typei=="random") break.seq <- seq(0.9, 1.1, 0.05)
    p <-ggplot(data = data.sub,aes(x=temp.pct,y=o3.value,colour=est.exp))+
      geom_point(size=1.5,shape=15)+
      scale_colour_gradient2(low="#08519c", mid = "white",high="#a50f15", midpoint = mid.x,
                             guide="colorbar",na.value="grey50",
                             name=color.name,
                             breaks=break.seq)+
      theme_bw()+
      theme(text = element_text(size = text.size)) +
      geom_vline(xintercept=c(temp.median.pct,1,99), lty=c(5, 3, 3), color=c(grey(0), grey(0.5), grey(0.5)))+
      geom_hline(yintercept=c(o3.median,MMP.boundary), lty=c(5, 3, 3), color=c(grey(0), grey(0.5), grey(0.5)))+
      xlab(exposure.x.label)+
      ylab(y.label)+
      # xlab(NULL)+
      # ylab(NULL)+ 
      # contour
      geom_contour(data=data.sub,aes(x=temp.pct,y=o3.value,z=p.value),color=c("yellow3"),breaks = c(0.001),size=1)+
      geom_contour(data=data.sub,aes(x=temp.pct,y=o3.value,z=p.value),color=c("navy"),breaks = c(0.05),size=1)+
      # annotate("text", x = c(20), y = c(33, 18), label = c("p-value = 0.05", "p-value=0.001"), color=c("navy", "yellow3")) +
      # metR::geom_text_contour(aes(z = p.value), breaks = c(0.001,0.05),stroke = 0.05,skip=0) +
      guides(color = guide_colorbar(barheight = 1, barwidth = 15, title.position = "top", title.hjust = 0.5)) +
      theme(legend.position = "top")
    if (typei=="raw") {
      p <- p + annotate("text", x = c(20), y = c(39, 16), label = c("p-value = 0.05", "p-value=0.001"), color=c("navy", "yellow3"))
    }
    ggsave(p,filename=paste0(save.path,"Results/Fig.",typei,"_OR_2D.jpg"),width = 3.75, height = 3.8, unit="in")
    
  }
}

