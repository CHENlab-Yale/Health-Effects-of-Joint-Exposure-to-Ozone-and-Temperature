rm(list=ls())
gc()

### 0. basic settings
library(dplyr); library(dlnm); library(splines2); library(survival); library(ggplot2); library(RColorBrewer); library(tidyverse); library(lubridate); library(stringr)
data.path <- save.path <- "~/"


### 0. Load the data
## health data
data <- readRDS(paste0(data.path, "Data/Data.2.Chicago_cc_format_clean.rds"))
str(data)
# 'data.frame':	1145267 obs. of  7 variables:
# $ ID         : int  1 2 3 4 5 6 7 8 9 10 ...
# $ case.status: num  1 1 1 1 1 1 1 1 1 1 ...
# $ date       : Date, format: "1987-01-01" "1987-01-01" "1987-01-01" ...
# $ tavg       : num  -0.278 -0.278 -0.278 -0.278 -0.278 ...
# $ dp         : num  31.5 31.5 31.5 31.5 31.5 31.5 31.5 31.5 31.5 31.5 ...
# $ pm10       : num  27 27 27 27 27 ...
# $ o3         : num  4.38 4.38 4.38 4.38 4.38 ...
data$case.status <- as.integer(data$case.status)
## exposure distribution data
exp.dist <- readRDS(paste0(data.path, "Results/Results.0.Dist_all.rds"))
exp.dist <- as.data.frame(exp.dist)



### 2. Main analysis - settings
## (0) settings
formula.main.char<-"case.status ~ cbo3 + cbtemp + cbo3*cbtemp + cbpm + cbhumid + strata(ID)"
max.lag <- 0
temp.var <- "tavg"
humid.var <- "dp"
## (0) cbpollutant
o3.var.spline <- pm.var.spline <- "ns"
o3.var.knots <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(25,50,75)),"o3"])
o3.boundary <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(0,100)),"o3"])
o3.var.df <- length(o3.var.knots) + 1
pm.var.knots <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(25,50,75)),"pm10"])
pm.boundary <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(0,100)),"pm10"])
pm.var.df <- length(pm.var.knots) + 1
## (1) cbtemp
temp.var.spline <- "ns"
temp.var.knots <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(25,50,75)),temp.var])
temp.var.df <- length(temp.var.knots) + 1
temp.boundary <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(0,100)),temp.var])
# temp.var.knots <- NULL
## (2) cbhumid
humid.var.spline <- "ns"
humid.var.knots <- NULL
humid.var.df <- 4 # equally placed
humid.boundary <- as.numeric(exp.dist[which(as.numeric(exp.dist$pct) %in% c(0,100)),humid.var])



### 3. work on the raw data
source(paste0(data.path, "2.Main_function.R"))
raw.results <- cc_function(data, formula.main.char, max.lag, temp.var, humid.var,
                             o3.var.spline, o3.var.knots, o3.var.df, o3.boundary,
                             pm.var.spline, pm.var.knots, pm.var.df, pm.boundary,
                             temp.var.spline, temp.var.knots, temp.var.df, temp.boundary,
                             humid.var.spline, humid.var.knots, humid.var.df, humid.boundary)
saveRDS(raw.results, file = paste0(save.path, "Results/Results.2.Model_based_on_raw_data.rds"))
