rm(list=ls())
gc()


library(stringr)
library(dplyr)
library(ggplot2)
library(ggdensity)
library(gridExtra)
library(grid)

time1 <- Sys.time()


### 0. basic setting
data.path <- save.path <- "~/"
exposure.data <- readRDS(paste0(data.path, "Data/Data.0.Chicago_exposure_ts.rds"))

### 1. relative temperature
dist.cdf <- ecdf(exposure.data$tavg)
temp.relative <- dist.cdf(exposure.data$tavg) * 100
joint.data <- cbind(temp.relative, exposure.data$o3)
colnames(joint.data)[2] <- "o3"

### 5. Joint distribution
## (1) scale
data.all <- as.data.frame(joint.data)
for (exposurei in c("temp.relative","o3")) {
  data.all[[exposurei]]<-data.all[[exposurei]]/sd(data.all[[exposurei]], na.rm = TRUE)
}
saveRDS(data.all,file=paste0(save.path,"Results/Results.A.Temp_relative_O3_scaled.rds"))

## (2) HDR distribution
p<-ggplot(data.all,aes(x=temp.relative,y=o3))+
  coord_equal()+
  geom_hdr(method="kde",probs = c(0.99, 0.95, 0.8))
p.data <- ggplot_build(p)$data[[1]]
saveRDS(p.data,file=paste0(save.path,"Results/Results.B1.geom_hdr_data.rds"))
## (3) scale back
data.all.raw <- as.data.frame(joint.data)
p.data.new <- p.data
p.data.new$x <- p.data.new$x * sd(data.all.raw$temp.relative, na.rm = TRUE)
p.data.new$y <- p.data.new$y * sd(data.all.raw$o3, na.rm = TRUE)
saveRDS(p.data.new,file=paste0(save.path,"Results/Results.B2.geom_hdr_data_scaled_back.rds"))



### 2. plot
# y.label.list <- list("PM25"=expression(paste(PM[2.5]," (",mu,"g/",m^3,")")),"NO2"=expression(paste(NO[2]," (ppb)")),"O3"=expression(paste("Daily mean", O[3]," (ppb)")))
p.data.new <- readRDS(paste0(save.path,"Results.B2.geom_hdr_data_scaled_back.rds"))
y.label <- expression(paste("Daily ", O[3]," (ppb)"))
xlab.text<-expression(paste("Daily mean temperature quantile (%)"))
single.data <- p.data.new
p.withlegend<-ggplot(single.data, aes(x,y))+
  geom_polygon(aes(fill=probs, group=group, subgroup=subgroup))+
  scale_fill_manual(values = c("#a6cee3", "#1f78b4", "#b2df8a")) +
  theme_bw()+
  xlab(xlab.text)+
  ylab(y.label)+
  guides(fill=guide_legend(title="Joint cumulative probability", title.position = "top"))+
  theme(text=element_text(size=13),
        legend.position = "bottom", 
        legend.key.width = unit(30,"points"), legend.key.height = unit(15,"points"))
ggsave(p.withlegend, file=paste0(save.path,"Results/Figure.1.Joint_dist.jpg"),width = 5.5, height = 5, unit="in")

