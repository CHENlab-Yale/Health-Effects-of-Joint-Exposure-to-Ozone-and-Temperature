rm(list=ls())

library(stats); library(splines); library(gam); library(dlnm); library(gnm); library(ggplot2)
library(dplyr)

### 0. basic settings
# read the Chicago dataset from dlnm package
Chicago <- chicagoNMMAPS
# save path
save.path <- "~/"


### 1. format Chicago into individual-level long table
str(Chicago)
## (1) exposure data
exposure.data <- Chicago %>% 
  dplyr::select(date, temp, dptp, pm10, o3) %>% 
  rename(tavg = temp, dp=dptp)
saveRDS(exposure.data, file = paste0(save.path, "Data/Data.0.Chicago_exposure_ts.rds"))

## (2) health data
health.data <- Chicago %>% 
  dplyr::select(date, month, cvd) %>% 
  rename(case.month = month)
sum(health.data$cvd) # 260314
health.data.long <- health.data[rep(1:nrow(health.data), times=health.data$cvd),]
dim(health.data.long) # 260314 ===> correct
health.data.long <- health.data.long %>% 
  dplyr::select(-cvd) %>% 
  mutate(case.status = 1) %>% 
  rename(case.date = date) %>% 
  mutate(ID = 1:nrow(health.data.long)) %>% 
  relocate(ID, .before="case.date")
rownames(health.data.long) <- NULL


### 2. select controls for the cases
health.raw <- health.data.long
health.data.all <- health.data.long %>% mutate(date = case.date, 
                                               date.month = lubridate::month(date))
for (lag.week in 1:4) {
  control1 <- health.raw %>% 
    mutate(case.status = 0) %>% 
    mutate(date = case.date - lag.week * 7,
           date.month = lubridate::month(date)) %>% 
    filter(date.month == case.month)
  control2 <- health.raw %>% 
    mutate(case.status = 0) %>% 
    mutate(date = case.date + lag.week * 7,
           date.month = lubridate::month(date)) %>% 
    filter(date.month == case.month)
  health.data.all <- rbind(health.data.all, control1, control2)
  
}
dim(health.data.all) # 1145267
nrow(health.data.all)/nrow(health.data.long) # 4.40 ===> correct
## check
sum(health.data.all$case.month==health.data.all$date.month) # 1145267 ===> correct!

### 3. link with the exposure data
str(health.data.all)
str(exposure.data)
data.all <- health.data.all %>% 
  dplyr::left_join(exposure.data, by = "date")
str(data.all)
saveRDS(data.all, file = paste0(save.path, "Data/Data.1.Chicago_cc_format.rds"))
data.sub <- data.all %>% 
  dplyr::select(-case.date, -case.month, -date.month)
saveRDS(data.sub, file = paste0(save.path, "Data/Data.2.Chicago_cc_format_clean.rds"))


### 4. exposure distribution information
# PM10 had 251 NA out of 5114 observations
for (expi in c("tavg", "dp", "pm10", "o3")) {
  single.data <- exposure.data %>% 
    dplyr::select(all_of(expi))
  assign(paste0(expi,"_dist"),quantile(single.data,seq(0,1,0.001),na.rm=TRUE))
}
pct <- seq(0,1,0.001)*100
dist.results <- cbind(pct,do.call(cbind,lapply(paste0(c("tavg", "dp", "pm10", "o3"),"_dist"),get)))
colnames(dist.results) <- c("pct", "tavg", "dp", "pm10", "o3")
saveRDS(dist.results, file = paste0(save.path, "Results/Results.0.Dist_all.rds"))

