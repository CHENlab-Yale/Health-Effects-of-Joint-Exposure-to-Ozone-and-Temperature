### 0. load the libraries
library(dplyr)
library(dlnm)
library(splines2)
library(survival)

### main function
cc_function <- function(data, formula, max.lag, temp.var, humid.var,
                        o3.var.spline, o3.var.knots, o3.var.df, o3.boundary,
                        pm.var.spline, pm.var.knots, pm.var.df, pm.boundary,
                        temp.var.spline, temp.var.knots, temp.var.df, temp.boundary,
                        humid.var.spline, humid.var.knots, humid.var.df, humid.boundary){
  ### 1. basic check and settings
  formula <- as.formula(formula)
  
  
  ### 2. clean the data
  data.health <- data %>% dplyr::select(c("ID","case.status"))
  if (max.lag == 0){
    temp.ma <- unlist(data %>% dplyr::select(all_of(temp.var)))
    humid.ma <- unlist(data %>% dplyr::select(all_of(humid.var)))
    for (pollutanti in c("o3", "pm10")) {
      assign(paste0(pollutanti, ".ma"), unlist(data %>% dplyr::select(all_of(pollutanti))))
    }
  }
  if (max.lag > 0){
    temp.lag <- data %>% dplyr::select(all_of(c(temp.var,paste0(temp.var,"_lag",1:max.lag))))
    temp.ma <- rowMeans(temp.lag)
    humid.lag <- data %>% dplyr::select(all_of(c(humid.var,paste0(humid.var,"_lag",1:max.lag))))
    humid.ma <- rowMeans(humid.lag)
    for (pollutanti in c("o3", "pm10")) {
      ap.lag <- data %>% dplyr::select(all_of(c(pollutanti,paste0(pollutanti,"_lag",1:max.lag))))
      assign(paste0(pollutanti, ".ma"), rowMeans(ap.lag))
    }
  }
  
  ### 3. create the basis for temperature and humidity
  cbo3 <- dlnm::onebasis(o3.ma, fun = o3.var.spline, knots = o3.var.knots, df = o3.var.df, Boundary.knots = o3.boundary)
  cbpm <- dlnm::onebasis(pm10.ma, fun = pm.var.spline, knots = pm.var.knots, df = pm.var.df, Boundary.knots = pm.boundary)
  cbtemp <- dlnm::onebasis(temp.ma, fun = temp.var.spline, knots = temp.var.knots, df = temp.var.df, Boundary.knots = temp.boundary)
  cbhumid <- dlnm::onebasis(humid.ma, fun = humid.var.spline, knots = humid.var.knots, df = humid.var.df, Boundary.knots = humid.boundary)
  
  
  ### 4. the main conditional logistic model
  main.model <- clogit(formula, data.health, method = "breslow")
  
  ### 5. output
  results.coefficients <- as.data.frame(main.model$coefficients)
  colnames(results.coefficients) <- "basis.coefficient"
  results.coefficients$variable <- rownames(results.coefficients)
  results.var <- as.data.frame(main.model$var)
  colnames(results.var) <- rownames(results.coefficients)
  results.var$variable <- rownames(results.coefficients)
  rownames(results.coefficients) <- NULL
  
  
  return(list("coef"=results.coefficients, "var"=results.var))
}

