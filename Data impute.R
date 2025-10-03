##Data impute
library(dplyr)
library(mice)

# covariant <- read.csv("your_file.csv")   # if not already in memory
glimpse(covariant)
sapply(covariant, function(x) sum(is.na(x)))  # quick NA count
covariant <- as.data.frame(covariant)
cov_imp <- covariant %>% 
  mutate(
    smoking       = factor(smoking),          # 0/1/2 → categorical
    Sex           = factor(Sex),              # 0 = female, 1 = male (example)
    Alcohol       = factor(Alcohol),          # ordinal categories 1-6
    Qualifications = ordered(Qualifications),  # treat as ordered factor
    Race = factor(Race)
  )
str(cov_imp)
cov_imp$BMI <- as.numeric(cov_imp$BMI)
cov_imp$Age <- as.numeric(cov_imp$Age)
cov_imp$Townsend <- as.numeric(cov_imp$Townsend)
## 3.1  Default method vector, then tweak
meth <- make.method(cov_imp)

meth["ID"]            <- ""       # do not impute ID
meth["BMI"]           <- "pmm"    # predictive mean matching (continuous)
meth["Age"]           <- "pmm"
meth["Townsend"]      <- "pmm"
meth["smoking"]       <- "polyreg" # multinomial log‐reg
meth["Sex"]           <- "logreg"  # binary logistic
meth["Alcohol"]       <- "polyreg"
meth["Qualifications"]<- "polr"    # proportional odds (ordered)
meth["Race"]          <- "polyreg" # ← NEW，多类别种族用多项逻辑回归

## 3.2  Predictor matrix: prevent ID from being used to predict
pred <- make.predictorMatrix(cov_imp)
pred[ , "ID"] <- 0   # ID predicts nothing
pred["ID", ] <- 0    # ID itself not imputed
set.seed(2025)
imp <- mice(cov_imp,
            m              = 5,
            method         = meth,
            predictorMatrix = pred,
            maxit           = 10)
cov_complete <- complete(imp, 1)   # 第一套插补
table(is.na(cov_complete))
covariant <- cov_complete

classify_bmi <- function(bmi) {
  if (bmi < 18.5) {
    return("underweight")
  } else if (bmi >= 18.5 & bmi < 25) {
    return("normal")
  } else if (bmi >= 25 & bmi < 30) {
    return("overweight")
  } else {
    return("obesity")
  }
}
covariant$BMI <- as.numeric(covariant$BMI)
covariant$BMI <- sapply(covariant$BMI, classify_bmi)
table(covariant$BMI)
covariant$BMI <- factor(covariant$BMI,levels = c('normal', 'underweight','overweight','obesity'))
str(covariant)
save(covariant,file = 'covariant_test_imputed.Rdata')
dim(covariant)
head(covariant)
str(covariant) 
rownames(covariant) <- covariant$ID
covariant <- covariant[covariant$ID %in% rownames(cluster1),]
covariant <- covariant[rownames(cluster1),]
rownames(covariant)
ICD10_DATE_olink[1:4,1:4]
cluster[1:4,1:4]
covariant[1:4,1:4]
rownames(ICD10_DATE_olink) <- ICD10_DATE_olink$Row
ICD10_DATE_olink <- ICD10_DATE_olink[rownames(cluster),]
str(ICD10_DATE_olink)