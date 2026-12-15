#source('Load_Imports.R')

##### LOADING UP PACKAGES #####

require(doParallel)
require(mice)
#require(VIM) # mice graph 1
require(ggplot2) # mice graph 2
require(lattice) # GAM predicted vs observed plot
require(stringr) # string remove
require(dplyr) # arrange (sorting for GAM)
require(MASS) # fit normal dist in GAM (super balanced sampling)
require(randomForest)
require(earth)
library(glmnet) # LASSO, ElasticNet
require(SuperLearner)
require(mgcv)
require(xgboost)
require(gbm)
require(caret)
#require(cforest)
require(biglasso)
require(MASS)
require(dplyr)
#library(VIM)
#library(biglasso)
library(arm)
#require(ck37r) # SL.mgcv

##### DEFINING THE CUSTOM GAM AND GLM FUNCTIONS #####
# THIS IS DONE SO THAT IT DOES NOT NEED TO READ IN
# THE FUNCTION FILES. HELPS REDUCE OCCURANCE OF ERRORS

####### GAM #####
SL.mgcv_gam <- function(Y, X, newX, family, obsWeights, deg.gam = 2, cts.num = 4, gam.model = NA, verbose = F, ...) {
  # using require instead of requireNamespace() to allow the formula to parse correctly with s(), gam::s() doesn't work, is not recognized as a special function
  #if(!require('gam')) {stop("SL.gam requires the gam package, but it isn't available")} 
  #if("mgcv" %in% loadedNamespaces()) warning("mgcv and gam packages are both in use. You might see an error because both packages use the same function names.")
  # create the formula for gam with a spline for each continuous variable
  cts.x <- apply(X, 2, function(x) (length(unique(x)) > cts.num))
  if(is.atomic(gam.model)){
    if (sum(!cts.x) > 0) { 
      gam.model <- as.formula(paste("Y~", paste(paste("s(", colnames(X[, cts.x, drop = FALSE]), ",", deg.gam,")", sep=""), collapse = "+"), "+", paste(colnames(X[, !cts.x, drop=FALSE]), collapse = "+")))
    } else {
      gam.model <- as.formula(paste("Y~", paste(paste("s(", colnames(X[, cts.x, drop = FALSE]), ",", deg.gam, ")", sep=""), collapse = "+")))
    }
    # fix for when all variables are binomial
    if (sum(!cts.x) == length(cts.x)) {
      gam.model <- as.formula(paste("Y~", paste(colnames(X), collapse = "+"), sep = ""))
    }
  } else {
    
    if(verbose){print(gam.model)}
    fn <- strsplit(as.character(gam.model),split = '~')
    gam.model <- as.formula(paste('Y ~',fn[[3]][1])) # CREATING THE FORMULA WITH THE RESPONSE VARIABLE SET AS Y
  }
  
  if(verbose){print(gam.model)}
  
  
  fit.gam <- mgcv::gam(gam.model, data = X, family = family, control = mgcv::gam.control(maxit = 50), weights = obsWeights)
  
  #fit.gam <- mgcv::gam(test_formula, data = TrainingData[,-c(1,3)], family = gaussian(), control = mgcv::gam.control(maxit = 50))#, weights = obsWeights)
  
  if(verbose){print('fitted')}
  
  if(packageVersion('gam') >= 1.15) {
    pred <- mgcv::predict.gam(fit.gam, newdata = newX, type = "response") # updated gam class in version 1.15
  } else {
    stop("This SL.gam wrapper requires gam version >= 1.15, please update the gam package with 'update.packages('gam')'")
  }
  fit <- list(object = fit.gam)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.mgcv_gam")
  return(out)
}

predict.SL.mgcv_gam <- function(object, newdata, ...){
  #.SL.require('mgcv')
  if(packageVersion('gam') >= 1.15) {
    pred <- mgcv::predict.gam(object = object$object, newdata = newdata, type = "response") # updated gam class in version 1.15
  } else {
    stop("This SL.gam wrapper requires gam version >= 1.15, please update the gam package with 'update.packages('gam')'")
  }
  
  return(pred)
}

####### GLM ######

require('arm')

SL.custom_glm <- function(Y, X, newX, family, obsWeights, glm.model = NA, ...){
  
  
  if(is.atomic(glm.model)){
    glm.model <- as.formula(paste("Y~", paste(colnames(X), collapse="+")))
  } else {
    print(glm.model)
    fn <- strsplit(as.character(glm.model),split = '~')
    glm.model <- as.formula(paste('Y ~',fn[[3]][1])) # CREATING THE FORMULA WITH THE RESPONSE VARIABLE SET 
    print(glm.model)
  }
  
  fit.glm <- glm(glm.model, data = X, family = family, weights = obsWeights)
  
  pred <- predict(fit.glm, newdata = newX, type = "response")
  fit <- list(object = fit.glm)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- c("SL.custom_glm")
  return(out)
}

predict.SL.custom_glm <- function(object, newdata, ...){
  #.SL.require('arm')
  pred <- predict(object = object$object, newdata = newdata, type = "response")
  return(pred)
}

####### READING IN THE DATA #####

run_locally = T

if(run_locally){
  raw_xray_data <- read.csv("superlearner_training_theilsen_errcut_relative_gbmpf2cal_joint_epeak_pi.csv", header = TRUE, row.names = 1)
} else {
  args <- commandArgs(trailingOnly = TRUE)
  input_file <- args[1]
  output_file <- args[2]
  raw_xray_data <- read.csv(input_file, header = TRUE, row.names = 1)
}

do_mice = T

###USERS INPUTS THEIR OWN TRAINING SET INSTEAD OF THIS ONE
#GRBPred <- read.csv(file = "OutputFiles/MEstimator/grb_xray_m_est.csv", header = TRUE, row.names = 1) 

# colnames(GRBPred)

##### NEEDS TO BE EDITED WHEN WE WORK ON MICE
# checking for NA values, if using MICE, should have none
#md.pattern(GRBPred, rotate.names = T)


SqrTermGen <- function(inputData) {
  indVar <- colnames(inputData)
  for (i in 1:length(indVar)) { # Loop over all variables in indVar
    for (j in i:(length(indVar))) { # Loop over all variables at index i and greater than index i
      # If i and j correspond to the same varaible call the variable varSqr
      if (indVar[i] == indVar[j]) {
        inputData[[paste(indVar[i], "Sqr", sep = "")]] <- inputData[, indVar[i]] * inputData[, indVar[j]]
      } # else{
      # inputData[[paste(indVar[i],indVar[j],sep="")]] <- inputData[,indVar[i]]*inputData[,indVar[j]]
      # }
    }
  }
  return(inputData)
}

#addr <-paste("Results_",Sys.Date(),"/Files/",sep='') #THIS HOLDS THE ADDRESS AT WHICH THE FILES ARE OUTPUT
PLOTaddr <-paste("Plot_Output") #THIS HOLDS THE ADDRESS AT WHICH THE PLOTS ARE OUTPUT

sz<-0.8
rez=120


## CREATE DIRECTORIES IF THEY DONT EXIST
# if(!dir.exists(PLOTaddr)){dir.create(PLOTaddr)}
# if(!dir.exists(addr)){dir.create(addr)}


# Pick out Long GRBs — handle both old format (T90 linear) and new format (log10T90 directly)
if ("T90" %in% colnames(raw_xray_data)) {
  raw_xray_data = raw_xray_data[raw_xray_data$T90 > 2,]
  raw_xray_data$log10T90 = log10(raw_xray_data$T90)
} else {
  raw_xray_data = raw_xray_data[raw_xray_data$log10T90 > log10(2),]
}


# creating new subset for only numeric features that are not tied to the response (Redshift_crosscheck)
features_for_mice_preds = subset(raw_xray_data,select = c(log10T90,
                                                          log10Fa,
                                                          log10Ta,
                                                          Alpha,
                                                          Beta,
                                                          Gamma,
                                                          log10Fluence,
                                                          PhotonIndex,
                                                          log10NH,
                                                          log10PeakFlux,
                                                          log10Epeak))

# ---- Non-negotiable outlier detection: single source of truth --------------
# Delegates to generate_nonnegotiable_outliers.R (repo root) so there is only
# ONE place that implements this logic, not one copy per formula-generation
# folder. Recomputes candidate_outliers_*.csv and unions into
# confirmed_outliers_to_drop.txt fresh every run.
source("../../generate_nonnegotiable_outliers.R")
.outliers <- update_nonnegotiable_outliers(raw_xray_data, out_dir = ".", method = "pa_21_all_gbmpf_epeak_pi_emceeformula")
to_drop    <- .outliers$to_drop
reason_for <- setNames(.outliers$candidates$reasons, .outliers$candidates$GRB)

grb_ids      <- rownames(raw_xray_data)
dropped_mask <- grb_ids %in% to_drop
if (any(dropped_mask)) {
  dropped_log <- data.frame(
    GRB    = grb_ids[dropped_mask],
    reason = ifelse(grb_ids[dropped_mask] %in% names(reason_for),
                     reason_for[grb_ids[dropped_mask]], "manual/visual review")
  )
  write.csv(dropped_log, "removed_outliers_final.csv", row.names = FALSE)
  cat("Removed", sum(dropped_mask), "GRB(s) confirmed physically infeasible -- see removed_outliers_final.csv\n")
  raw_xray_data           <- raw_xray_data[!dropped_mask, ]
  features_for_mice_preds <- features_for_mice_preds[!dropped_mask, ]
} else {
  cat("confirmed_outliers_to_drop.txt is empty or matched nothing -- no GRBs removed.\n")
}

# Safety net only -- everything above should already be gone. Kept as NA+impute
# (not a second removal pass) purely to catch anything that slips through
# unreviewed; should find nothing to touch if the checkpoint above did its job.
features_for_mice_preds$log10NH[features_for_mice_preds$log10NH < 20]       <- NA
features_for_mice_preds$Beta[features_for_mice_preds$Beta > 2]              <- NA
features_for_mice_preds$Gamma[features_for_mice_preds$Gamma > 3]            <- NA
features_for_mice_preds$Alpha[features_for_mice_preds$Alpha > 3]            <- NA
features_for_mice_preds$PhotonIndex[features_for_mice_preds$PhotonIndex < 0] <- NA
features_for_mice_preds$log10PeakFlux[is.infinite(features_for_mice_preds$log10PeakFlux)] <- NA

# Fluence/PeakFlux errors may be stored linear (FluenceErr/PeakFluxErr) or
# already dex (log10FluenceErr/log10PeakFluxErr) depending on the source
# catalog -- detect which is present instead of hardcoding the linear names.
fluence_err_col  <- if ("FluenceErr"  %in% colnames(raw_xray_data)) "FluenceErr"  else "log10FluenceErr"
peakflux_err_col <- if ("PeakFluxErr" %in% colnames(raw_xray_data)) "PeakFluxErr" else "log10PeakFluxErr"

features_for_mice_errs = raw_xray_data[, c("T90Err", "log10FaErr", "log10TaErr", "AlphaErr", "BetaErr", fluence_err_col, "PhotonIndexErr", peakflux_err_col)]

if(do_mice){
  set.seed(1)
  
  # features_for_mice_all <- cbind(features_for_mice_preds, features_for_mice_errs)
  mice_model_preds <- mice(data = features_for_mice_preds,
                           m = 20, maxit = 20,  # maxit matches Narendra et al. 2025 Sect. 4.1
                           method = 'midastouch',
                           printFlag = F)
  features_for_mice_preds <- complete(mice_model_preds,20)
  
  mice_model_errs <- mice(data = features_for_mice_errs,
                          m = 20, maxit = 20,  # maxit matches Narendra et al. 2025 Sect. 4.1
                          method = 'midastouch',
                          printFlag = F)
  features_for_mice_errs <- complete(mice_model_errs,20)
  
  GRBPred <- cbind(features_for_mice_preds, features_for_mice_errs)
  # GRBPred<-complete(mice_model,20)
  
} else {
  #NEEDS TO BE EXPANDED IF NO MICE
  GRBPred <- rs_data_preds
}

########### Adding log error columns ###########
# Convert linear-scale errors to dex only if the dex columns aren't already present
if (!"log10T90Err" %in% colnames(GRBPred) && "log10T90" %in% colnames(GRBPred)) {
  T90 <- 10^GRBPred$log10T90
  GRBPred$log10T90Err <- GRBPred$T90Err / (T90 * log(10))
}
if (!"log10FluenceErr" %in% colnames(GRBPred) && "log10Fluence" %in% colnames(GRBPred)) {
  Fluence <- 10^GRBPred$log10Fluence
  GRBPred$log10FluenceErr <- GRBPred$FluenceErr / (Fluence * log(10))
}
if (!"log10PeakFluxErr" %in% colnames(GRBPred) && "log10PeakFlux" %in% colnames(GRBPred)) {
  PeakFlux <- 10^GRBPred$log10PeakFlux
  GRBPred$log10PeakFluxErr <- GRBPred$PeakFluxErr / (PeakFlux * log(10))
}


######### LASSO FEATURE SELECTION ######

library(glmnet)

LASSO <- function(X,Y)
{
  X<-as.matrix(X) # THE TRAINING DATA
  Y<-as.vector(Y) # THE RESPONSE VECTOR
  lasso_model<-cv.glmnet(X,Y,alpha=1) # LASSO REGRESSION
  return(lasso_model)
}

lasso_coef=vector()

for (a in 1:100) {
  lasmod=LASSO(Y = log10(raw_xray_data$Redshift_crosscheck + 1), X = features_for_mice_preds)
  lasso_coef<-cbind(lasso_coef,lasmod$glmnet.fit$beta[,lasmod$glmnet.fit$lambda==lasmod$lambda.1se])
}
lasso_coef_avg = rowMeans(lasso_coef)

# png(filename = paste(PLOTaddr,'LassoFeatures.png',sep = ''))#,width = 600,height = 1000)
# 
# par(mar=c(5,9,1,1))
# barplot(sort(abs(lasso_coef_avg))
#         ,horiz = T,las=1,xlab="Coefficient"
#         ,cex.names = 1.5
#         ,cex.axis = 1.5,cex.lab=1.75
#         ,font.axis=2,font.lab=2
# )
# axis(1,lwd=3,cex.axis=1.5)
# dev.off()
print(lasso_coef_avg)
lassovar = names(lasso_coef_avg[order(abs(lasso_coef_avg), decreasing=TRUE)])

##### SELECT HOW MANY VARIABLES ####
lassovar=head(lassovar,7)  # matches the paper: "the top seven features... are picked"


# generating squared terms for future ML methods
Variables <- subset(GRBPred, select = c(lassovar))
Err <- subset(GRBPred, select = colnames(GRBPred) %in% paste(lassovar,"Err",sep=""))

#GRBPred <- SqrTermGen(Variables)
#GRBPred <- cbind(GRBPred, Err)

# adding z back into original dset
GRBPred$Redshift_crosscheck <- raw_xray_data$Redshift_crosscheck
# unscaled_GRBPred$Redshift_crosscheck <- GRBPred$Redshift_crosscheck

# adding log10z back into original dataset
GRBPred$log10z <- log10(raw_xray_data$Redshift_crosscheck + 1)
# unscaled_GRBPred$log10z <- GRBPred$log10z 

# GRBPred$invz <- 1/(raw_xray_data$Redshift_crosscheck + z_e)
# unscaled_GRBPred$invz <- GRBPred$invz


# writing file to output directory
if (do_mice){
  write.csv(GRBPred, "grb_xray_imputed.csv")
  # write.csv(GRB_Err, "OutputFiles/DataHandle/grb_xray_errors.csv")
} else {
  write.csv(GRBPred, "grb_xray.csv")
  # write.csv(GRB_Err, "OutputFiles/DataHandle/grb_xray_errors.csv")
}


#WE'LL DECIDE IF WE NEED IT
##source("m_estimator.R")

#PredictionData <- tail(GRBPred, n = 0.20 * nrow(GRBPred))

#TrainData <- GRBPred[!(rownames(GRBPred) %in% rownames(PredictionData)),]

#Response <- TrainData$log10z
#Predictors <- subset(TrainData
#                     ,select = -c(log10z, Redshift_crosscheck)) # EXCLUDING LOG10Z, INVZ AND Z

TrainData=GRBPred
#TrainData=read.csv("Total_useable_data_w_MICE_NH&Peak_imputed.csv",header = T,row.names = 1)
PredictionData <- tail(TrainData,n = nrow(TrainData)*(0.1))



### FORMULA GENERATION ##### (none: flagship formula fixed, make_fixed_formula_run.py)
SqrTermGen <- function(inputData){
  
  indVar = colnames(inputData)
  
  for (i in 1:length(indVar)){ #Loop over all variables in indVar
    for (j in i:(length(indVar))){ #Loop over all variables at index i and greater than index i
      #If i and j correspond to the same varaible call the variable varSqr
      if (indVar[i] == indVar[j]){
        inputData[[paste(indVar[i],"Sqr",sep="")]] <- inputData[,indVar[i]]*inputData[,indVar[j]]
      }#else{
      # inputData[[paste(indVar[i],indVar[j],sep="")]] <- inputData[,indVar[i]]*inputData[,indVar[j]]
      #}
    }
  }
  
  return(inputData) 
}

lassovar <- c("log10Fa", "log10T90", "log10PeakFlux", "log10NH", "PhotonIndex", "log10Ta", "Alpha")
Predictor = subset(TrainData, select = lassovar)
SqrData   = SqrTermGen(Predictor)
SqrData$Response <- TrainData$log10z
Formula_for_outlier <- as.formula("Response ~ (log10FaSqr + log10T90 + log10Fa + log10PeakFlux)^2 + log10NH + PhotonIndex + log10Ta + Alpha + log10NHSqr + log10PeakFluxSqr + PhotonIndexSqr + log10TaSqr + log10T90Sqr + AlphaSqr")
print(Formula_for_outlier)
writeLines(deparse(Formula_for_outlier), "Formula_for_outlier.txt")

  require(MASS)
  M_est <- MASS::rlm(Formula_for_outlier, data = SqrData, method = "M", maxit = 50)
  weights <- M_est$w
  weight_threshold <- quantile(weights, 0.05)

  kept_rows    <- rownames(SqrData)[weights > weight_threshold]
  removed_rows <- rownames(SqrData)[weights <= weight_threshold]

  cat("M-estimator outlier cut:", length(removed_rows), "of", nrow(SqrData),
      "GRBs removed (weight <=", round(weight_threshold, 4), ")\n")
  writeLines(removed_rows, "removed_outliers.txt")

  final_cut <- raw_xray_data[rownames(raw_xray_data) %in% kept_rows, ]
  write.csv(final_cut, "final_outliers_removed.csv")
  cat("Final outlier-removed data saved:", nrow(final_cut), "GRBs -> final_outliers_removed.csv\n")
