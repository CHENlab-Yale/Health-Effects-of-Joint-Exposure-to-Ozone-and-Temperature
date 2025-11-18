rm(list=ls())
gc()
library(ggplot2)
library(gridExtra)
library(grid)
library(sf)
library(sfheaders)
library(sp) # over function
data.path <- save.path <- "~/"


### 1. exposure distribution in the contiguous U.S.
## (1) temperature distribution
temp.pct <- seq(0, 1, length.out = 201) * 100
## (2) air pollution distribution
o3.value <- seq(0, 60, length.out = 121)
# pred.grid <- cbind(o3.value[rep(1:nrow(o3.value), each=length(temp.pct)), ],
#                    temp.pct=temp.pct[rep(1:length(temp.pct), times=nrow(o3.value))])
pred.grid <- cbind(o3.value=o3.value[rep(1:length(o3.value), each=length(temp.pct))],
                   temp.pct=temp.pct[rep(1:length(temp.pct), times=length(o3.value))])
pred.grid <- as.data.frame(pred.grid)


### 1. boundaries
p.data.new<-readRDS(file=paste0(data.path,"Results/Results.B2.geom_hdr_data_scaled_back.rds"))
p.99 <- p.data.new %>% 
  mutate(group.new = paste0(group, "_", subgroup))


### 2. create polygon
p99.polygon <- sfheaders::sf_polygon(obj=p.99,x="x",y="y",polygon_id = c("group.new"))
# check
plot(p99.polygon)



### 3. restricted to points within polygon
data.long <- pred.grid
# restrict based on the joint distribution
joint.dist <- p99.polygon
joint.dist.sp <- sf:::as_Spatial(joint.dist)
data.long$x <- data.long$temp.pct
data.long$y <- data.long$o3.value
sf.point <- st_as_sf(x=data.long,coords = c("x","y"))
sp.point <- as_Spatial(sf.point)
assigned.data <- over(sp.point,joint.dist.sp)
assigned.data <- cbind(assigned.data, sp.point@data)
str(assigned.data)
# 'data.frame':	1002001 obs. of  4 variables:
#   $ group.new: chr  NA NA NA NA ...
# $ o3.pct   : num  0 0 0 0 0 0 0 0 0 0 ...
# $ o3.value : num  0.897 0.897 0.897 0.897 0.897 ...
# $ temp.pct : num  0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 ...
assigned.data %>% group_by(group.new) %>% count()
# group.new      n
# <chr>      <int>
#   1 -1-001_1   34047
# 2 -1-001_2   27320
# 3 -1-002_1  176481
# 4 -1-003_1  724752
# 5 NA         39401
saveRDS(assigned.data,file=paste0(save.path,"Results.C.Temp_o3_absolute_predict_grid_restricted-to-joint-distribution.rds"))
