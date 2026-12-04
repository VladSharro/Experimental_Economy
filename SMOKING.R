rm(list=ls( ))

library(haven)
library(pROC)
library(caret)
library(glmnet)
library(rpart) 
library(rpart.plot)
library(randomForest)
library(xgboost)

setwd("~/FAU/MSE2020627/Seminar Experimental")

data <- read_xpt("LLCP2020.XPT")

required_vars <- c(
  "SMOKE100", # Smoked at Least 100 Cigarettes 1-Y, 2-N, 7-DK, 9-Refused
  "CHECKUP1", # Length of time since last routine checkup 1-Within past year (anytime less than 12 months ago), 2-1-2 years ago, 3-2-5 years ago, 4- >=5years ago, 7-DK, 8-never, 9-refused
  "HLTHPLN1", # Have any health care coverage 1-Y, 2-N, 7-DK, 9-Refused
  "MEDCOST",  # Could Not See Doctor Because of Cost 1-Y, 2-N, 7-DK, 9-Refused
  "DRNKANY5", # Drink any alcoholic beverages in past 30 days  1-Y, 2-N, 7-DK, 9-Refused
  "ASTHMA3",  # Ever Told Had Asthma 1-Y, 2-N, 7-DK, 9-Refused
  "CVDCRHD4", # Ever Diagnosed with Angina or Coronary Heart Disease 1-Y, 2-N, 7-DK, 9-Refused
  "CHCCOPD2", # (Ever told) (you had) chronic obstructive pulmonary disease, C.O.P.D., emphysema or chronic bronchitis? 1-Y, 2-N, 7-DK, 9-Refused
  "_AGE80",   # Age  
  "_SEX",     # Gender 1-M, 2-F
  "_RACE",    # Race 1-White, 2-Black, 3-American Indian or Alaskan native, 4-Asian, 5-Hawaiian or other Pacific Islander, 6-Other, 7-Multiracial, 8-Hispanic, 9-don't know/not sure/refused 
  "MARITAL",  # Marital Status 1-Married, 2-Divorced, 3-Widowed, 4-Separated, 5-Never married, 6-a member of an unmarried couple, 9-refused
  "EDUCA",    # Education level 1- never attended school or only kindergarten, 2-grades 1-8 (elementary), 3- grades 9-11 (some high school), 4-grade 12 or GED (high school graduate), 5-college 1-3 y, 6-college 4 y or more, 9-refused
  "INCOME2",  # Income level 1- less than 10000, 2- 10000-15000, 3- 15000-20000, 4-20000-25000, 5-25000-35000, 6-35000-50000, 7-50000-75000, 8- more than 75000, 77-DK, 99-refused
  "EMPLOY1",  # Employment status 1-employed for wages, 2-self-employed, 3-out of work for 1 y or more, 4- out of work <1y, 5-homemaker, 6-student, 7-retired, 8-unable to work 9-refused
  "RENTHOM1", # Own or Rent Home 1-own, 2-rent, 3-other arrangement, 7-DK, 9-refused
  "CHILDREN", # Number of children 88-none, 99-refused
  "GENHLTH",  # General Health 1-excellent, 2-very good, 3-good, 4-fair, 5-poor, 7-DK, 9-refused
  "_BMI5",    # Computed body mass index, Don’t know/Refused/Missing Notes: WTKG3 = 777 or 999 or HTM4 = 777 or 999 
  "EXERANY2", # Exercise in Past 30 Days 1-Y, 2-N, 7-DK, 9-Refuse
  "MENTHLTH", # Number of Days Mental Health Not Good 88-none, 77-DK, 99-Refused
  "PHYSHLTH", # Number of Days Physical Health Not Good 88-none, 77-DK, 99-Refused
  "_STATE",   # State FIPS Code
  "_URBSTAT", # Urban/Rural Status  1- urban counties, 2-rural counties
  "SEATBELT", # Seatbelt use 1-always, 2-nearly always, 3-sometimes, 4-seldom, 5-never, 7-DK, 8-never drives or rides in a car, 9-refused
  "PERSDOC2", # Has a personal doctor 1-yes, only one, 2-more than one, 3-no, 7-DK, 9-refused
  "ADDEPEV3", # Ever told you had a depressive disorder 1-Y, 2-N, 7-DK, 9-refused
  "VETERAN3" # Served in the US Armed Forces 1-Y, 2-N, 7-DK, 9-refused
)

data_ml <- data[, required_vars]

data_ml_clean <- lapply(data_ml, as.numeric)

# Checkup
data_ml_clean$CHECKUP1[data_ml_clean$CHECKUP1 == 8] <- 0

# Children
data_ml_clean$CHILDREN[data_ml_clean$CHILDREN == 88] <- 0
data_ml_clean$CHILDREN[data_ml_clean$CHILDREN == 99] <- NA

# BMI
data_ml_clean$`_BMI5` <- data_ml_clean$`_BMI5` / 100

# Mental health
data_ml_clean$MENTHLTH[data_ml_clean$MENTHLTH %in% c(77, 99)] <- NA
data_ml_clean$MENTHLTH[data_ml_clean$MENTHLTH == 88] <- 0

# Physical health
data_ml_clean$PHYSHLTH[data_ml_clean$PHYSHLTH %in% c(77, 99)] <- NA
data_ml_clean$PHYSHLTH[data_ml_clean$PHYSHLTH == 88] <- 0

# Smoking: 0 = No, 1 = Yes
data_ml_clean$SMOKE100 <- ifelse(
  data_ml_clean$SMOKE100 == 1, 1,
  ifelse(data_ml_clean$SMOKE100 == 2, 0, NA)
)

# Checkup
data_ml_clean$CHECKUP1 <- factor(
  data_ml_clean$CHECKUP1,
  levels = c(0, 1, 2, 3, 4),
  labels = c(
    "Never",
    "Within past year",
    "1-2 years ago",
    "2-5 years ago",
    "5 or more years ago"
  )
)

# Insurance: 0 = Uninsured, 1 = Insured
data_ml_clean$HLTHPLN1 <- ifelse(
  data_ml_clean$HLTHPLN1 == 1, 1,
  ifelse(data_ml_clean$HLTHPLN1 == 2, 0, NA)
)

# Not See Doctor Because of Cost: 0 = could afford (No), 1 = could not afford (Yes)
data_ml_clean$MEDCOST <- ifelse(
  data_ml_clean$MEDCOST == 1, 1,
  ifelse(data_ml_clean$MEDCOST == 2, 0, NA)
)

# Alcohol in past 30 days: 0 = No, 1= Yes
data_ml_clean$DRNKANY5 <- ifelse(
  data_ml_clean$DRNKANY5 == 1, 1,
  ifelse(data_ml_clean$DRNKANY5 == 2, 0, NA)
)

# Asthma: 0 = no asthma, 1 = has asthma
data_ml_clean$ASTHMA3 <- ifelse(
  data_ml_clean$ASTHMA3 == 1, 1,
  ifelse(data_ml_clean$ASTHMA3 == 2, 0, NA)
)

# Angina or Coronary Heart Disease: 0 = No, 1 = Yes
data_ml_clean$CVDCRHD4 <- ifelse(
  data_ml_clean$CVDCRHD4 == 1, 1,
  ifelse(data_ml_clean$CVDCRHD4 == 2, 0, NA)
)

# C.O.P.D: 0 = No, 1 = yes
data_ml_clean$CHCCOPD2 <- ifelse(
  data_ml_clean$CHCCOPD2 == 1, 1,
  ifelse(data_ml_clean$CHCCOPD2 == 2, 0, NA)
)

# Gender: 0 = Male, 1 = Female
data_ml_clean$`_SEX` <- ifelse(
  data_ml_clean$`_SEX` == 1, 0,
  ifelse(data_ml_clean$`_SEX` == 2, 1, NA)
)

# Exercise: 0 = No, 1 = Yes
data_ml_clean$EXERANY2 <- ifelse(
  data_ml_clean$EXERANY2 == 1, 1,
  ifelse(data_ml_clean$EXERANY2 == 2, 0, NA)
)


# Urban/rural: 0 = Rural, 1 = Urban
data_ml_clean$`_URBSTAT` <- ifelse(
  data_ml_clean$`_URBSTAT` == 1, 1,
  ifelse(data_ml_clean$`_URBSTAT` == 2, 0, NA)
)

data_ml_clean$SEATBELT <- factor(
  data_ml_clean$SEATBELT, levels = c(1:5, 8),
  labels = c("Always", "Nearly always", "Sometimes",
             "Seldom", "Never", "Never in a car")
)

data_ml_clean$PERSDOC2 <- factor(
  data_ml_clean$PERSDOC2, levels = 1:3,
  labels = c("Yes, one", "More than one", "No")
)

# Depressive disorder: 0 = No, 1 = Yes
data_ml_clean$ADDEPEV3 <- ifelse(
  data_ml_clean$ADDEPEV3 == 1, 1,
  ifelse(data_ml_clean$ADDEPEV3 == 2, 0, NA)
)

# Veteran: 0 = No, 1 = Yes
data_ml_clean$VETERAN3 <- ifelse(
  data_ml_clean$VETERAN3 == 1, 1,
  ifelse(data_ml_clean$VETERAN3 == 2, 0, NA)
)


# Race
data_ml_clean$`_RACE` <- factor(
  data_ml_clean$`_RACE`,
  levels = 1:8,
  labels = c(
    "White, non-Hispanic",
    "Black, non-Hispanic",
    "American Indian or Alaska Native",
    "Asian, non-Hispanic",
    "Native Hawaiian or Pacific Islander",
    "Other race, non-Hispanic",
    "Multiracial, non-Hispanic",
    "Hispanic"
  )
)

# Marital status
data_ml_clean$MARITAL <- factor(
  data_ml_clean$MARITAL,
  levels = 1:6,
  labels = c(
    "Married",
    "Divorced",
    "Widowed",
    "Separated",
    "Never married",
    "Unmarried couple"
  )
)

# Education
data_ml_clean$EDUCA <- factor(
  data_ml_clean$EDUCA,
  levels = 1:6,
  labels = c(
    "No schooling / Kindergarten",
    "Elementary school",
    "Some high school",
    "High school graduate",
    "Some college",
    "College graduate"
  )
)

# Income
data_ml_clean$INCOME2 <- factor(
  data_ml_clean$INCOME2,
  levels = 1:8,
  labels = c(
    "Below $10,000",
    "$10,000-$14,999",
    "$15,000-$19,999",
    "$20,000-$24,999",
    "$25,000-$34,999",
    "$35,000-$49,999",
    "$50,000-$74,999",
    "$75,000 or more"
  )
)

# Employment
data_ml_clean$EMPLOY1 <- factor(
  data_ml_clean$EMPLOY1,
  levels = 1:8,
  labels = c(
    "Employed for wages",
    "Self-employed",
    "Unemployed 1 year or more",
    "Unemployed less than 1 year",
    "Homemaker",
    "Student",
    "Retired",
    "Unable to work"
  )
)

# Housing
data_ml_clean$RENTHOM1 <- factor(
  data_ml_clean$RENTHOM1,
  levels = 1:3,
  labels = c(
    "Own",
    "Rent",
    "Other arrangement"
  )
)

# General health
data_ml_clean$GENHLTH <- factor(
  data_ml_clean$GENHLTH,
  levels = 1:5,
  labels = c(
    "Excellent",
    "Very good",
    "Good",
    "Fair",
    "Poor"
  ),
  ordered = TRUE
)

# State
data_ml_clean$`_STATE` <- factor(
  data_ml_clean$`_STATE`,
  levels = c(
    1, 2, 4, 5, 6, 8, 9, 10, 11, 12,
    13, 15, 16, 17, 18, 19, 20, 21, 22,
    23, 24, 25, 26, 27, 28, 29, 30, 31,
    32, 33, 34, 35, 36, 37, 38, 39, 40,
    41, 42, 44, 45, 46, 47, 48, 49, 50,
    51, 53, 54, 55, 56, 66, 72
  ),
  labels = c(
    "Alabama", "Alaska", "Arizona", "Arkansas",
    "California", "Colorado", "Connecticut", "Delaware",
    "District of Columbia", "Florida", "Georgia", "Hawaii",
    "Idaho", "Illinois", "Indiana", "Iowa", "Kansas",
    "Kentucky", "Louisiana", "Maine", "Maryland",
    "Massachusetts", "Michigan", "Minnesota", "Mississippi",
    "Missouri", "Montana", "Nebraska", "Nevada",
    "New Hampshire", "New Jersey", "New Mexico",
    "New York", "North Carolina", "North Dakota", "Ohio",
    "Oklahoma", "Oregon", "Pennsylvania", "Rhode Island",
    "South Carolina", "South Dakota", "Tennessee", "Texas",
    "Utah", "Vermont", "Virginia", "Washington",
    "West Virginia", "Wisconsin", "Wyoming", "Guam",
    "Puerto Rico"
  )
)


data_ml_clean <- as.data.frame(data_ml_clean)

data_ml_complete <- na.omit(data_ml_clean)

write_dta(data_ml_complete, "data_ml_complete.dta")

data_ml_complete <- read_dta("data_ml_complete.dta")

data_ml_complete$EDUCA    <- as_factor(data_ml_complete$EDUCA)
data_ml_complete$INCOME2  <- as_factor(data_ml_complete$INCOME2)
data_ml_complete$MARITAL  <- as_factor(data_ml_complete$MARITAL)
data_ml_complete$CHECKUP1 <- as_factor(data_ml_complete$CHECKUP1)
data_ml_complete$EMPLOY1  <- as_factor(data_ml_complete$EMPLOY1)
data_ml_complete$RENTHOM1 <- as_factor(data_ml_complete$RENTHOM1)
data_ml_complete$GENHLTH  <- as_factor(data_ml_complete$GENHLTH)
data_ml_complete$X_RACE   <- as_factor(data_ml_complete$X_RACE)
data_ml_complete$X_STATE  <- as_factor(data_ml_complete$X_STATE)
data_ml_complete$SEATBELT <- as_factor(data_ml_complete$SEATBELT) 
data_ml_complete$PERSDOC2 <- as_factor(data_ml_complete$PERSDOC2) 

smoke <- factor(data_ml_complete$SMOKE100, levels = c(0, 1),
                labels = c("Never smoker", "Ever smoker"))

# Smoking distribution
barplot(prop.table(table(smoke)),
        main = "Smoking status",
        ylab = "Share", ylim = c(0, 0.7))

# Share of ever smokers by income
share <- tapply(data_ml_complete$SMOKE100 == 1, data_ml_complete$INCOME2, mean)
barplot(share, las = 2, ylim = c(0, 1),
        main = "Share of ever smokers by income",
        ylab = "Share")

set.seed(123)

results <- data.frame(
  Model = character(),
  Accuracy = numeric(),
  Sensitivity = numeric(),
  Specificity = numeric(),
  Balanced_Accuracy = numeric(),
  AUC = numeric(),
  Time_sec = numeric()
)

prop.table(table(data_ml_complete$SMOKE100))

x <- model.matrix(SMOKE100 ~ ., data_ml_complete)[, -1]
y <- data_ml_complete$SMOKE100

train <- sample(1:nrow(x), nrow(x) / 2) 
test <- (-train)
ytest <- y[test]

train_data <- data_ml_complete[train, ]
train_data$SMOKE100 <- factor(train_data$SMOKE100, levels = c(0, 1))
test_data  <- data_ml_complete[-train, ]
test_data$SMOKE100 <- factor(test_data$SMOKE100, levels = c(0, 1))

nrow(train_data)
nrow(test_data)
prop.table(table(train_data$SMOKE100))
prop.table(table(test_data$SMOKE100))

#LOGIT
time_logit <- system.time({logit_model <- glm(SMOKE100 ~ ., data = train_data, family = binomial(link = "logit"))})["elapsed"]
coef(logit_model)

prob_logit <- predict(logit_model, newdata = test_data, type = "response")
yhat_logit <- 1 * (prob_logit > 0.5)

errate_logit=mean(ytest != yhat_logit)

errate_logit
1 - errate_logit

cm_logit <- confusionMatrix(factor(yhat_logit, levels = c(0, 1)), factor(ytest, levels = c(0, 1)), positive = "1")
roc_logit <- roc(ytest, as.numeric(prob_logit), levels = c(0, 1), direction = "<")

results <- rbind(results, data.frame(
  Model = "Logistic Regression",
  Accuracy = cm_logit$overall["Accuracy"],
  Sensitivity = cm_logit$byClass["Sensitivity"],
  Specificity = cm_logit$byClass["Specificity"],
  Balanced_Accuracy = cm_logit$byClass["Balanced Accuracy"],
  AUC = as.numeric(auc(roc_logit)),
  Time_sec = as.numeric(time_logit)
))

#LASSO
time_lasso <- system.time({cvfit <- cv.glmnet(x[train, ],y[train], family = "binomial", alpha = 1, nfolds = 10)
                           model <- glmnet(x[train, ], y[train], family = "binomial", alpha = 1, lambda = cvfit$lambda.min)})["elapsed"]
cvfit$lambda.min
plot(cvfit)
options(scipen=100)
coef(model)

model1 <- glmnet(x[train, ], y[train], family = "binomial", alpha = 1)

plot(model1, xvar = "lambda", label = TRUE) 
abline(v = log(cvfit$lambda.min), lty = 2)

colnames(x)

prob_lasso <- predict(model, newx=x[test,], type="response")
yhat_lasso <- as.numeric(prob_lasso > 0.5)

errate_lasso=mean((ytest!=yhat_lasso)) 
errate_lasso
1-errate_lasso

cm_lasso <- confusionMatrix(factor(yhat_lasso, levels = c(0, 1)), factor(ytest, levels = c(0, 1)), positive = "1")
roc_lasso <- roc(ytest, as.numeric(prob_lasso), levels = c(0, 1), direction = "<")

results <- rbind(results, data.frame(
  Model = "LASSO",
  Accuracy = cm_lasso$overall["Accuracy"],
  Sensitivity = cm_lasso$byClass["Sensitivity"],
  Specificity = cm_lasso$byClass["Specificity"],
  Balanced_Accuracy = cm_lasso$byClass["Balanced Accuracy"],
  AUC = as.numeric(auc(roc_lasso)),
  Time_sec = as.numeric(time_lasso)
))

# Decision (classification) tree
time_tree <- system.time({classtree <- rpart(SMOKE100 ~ .,data = train_data, method = "class")})["elapsed"]
rpart.plot(classtree)

prob_tree <- predict(classtree, newdata = test_data, type = "prob")[, "1"]
yhat_tree <- as.numeric(prob_tree > 0.5)

errate_tree=mean((ytest!=yhat_tree)) 
errate_tree
1-errate_tree

cm_tree  <- confusionMatrix(factor(yhat_tree,  levels = c(0, 1)), factor(ytest, levels = c(0, 1)), positive = "1")
roc_tree <- roc(ytest, as.numeric(prob_tree), levels = c(0, 1), direction = "<")

results <- rbind(results, data.frame(
  Model = "Decision Tree",
  Accuracy = cm_tree$overall["Accuracy"],
  Sensitivity = cm_tree$byClass["Sensitivity"],
  Specificity = cm_tree$byClass["Specificity"],
  Balanced_Accuracy = cm_tree$byClass["Balanced Accuracy"],
  AUC = as.numeric(auc(roc_tree)),
  Time_sec = as.numeric(time_tree)
))

# Random Forest

time_rf <- system.time({randomf <- randomForest(SMOKE100 ~ ., data = train_data,  ntree = 500, importance = TRUE, do.trace = 10)})["elapsed"]
randomf
varImpPlot(randomf)
importance(randomf)

prob_rf <- predict(randomf, newdata = test_data, type = "prob")[, "1"]
yhat_rf <- as.numeric(prob_rf > 0.5)

errate_rf <- mean(ytest != yhat_rf)
errate_rf
1 - errate_rf

cm_rf    <- confusionMatrix(factor(yhat_rf,    levels = c(0, 1)), factor(ytest, levels = c(0, 1)), positive = "1")
roc_rf <- roc(ytest, as.numeric(prob_rf), levels = c(0, 1), direction = "<")

results <- rbind(results, data.frame(
  Model = "Random Forest",
  Accuracy = cm_rf$overall["Accuracy"],
  Sensitivity = cm_rf$byClass["Sensitivity"],
  Specificity = cm_rf$byClass["Specificity"],
  Balanced_Accuracy = cm_rf$byClass["Balanced Accuracy"],
  AUC = as.numeric(auc(roc_rf)),
  Time_sec = as.numeric(time_rf)
))

#Boosting
dtrain <- xgb.DMatrix(data = x[train, ], label = y[train])
dtest <- xgb.DMatrix( data = x[test, ],label = y[test])

time_xgb <- system.time({xgb_model <- xgboost(data = dtrain, nrounds = 100, objective = "binary:logistic", eval_metric = "logloss", max_depth = 3, eta = 0.1, subsample = 0.8, colsample_bytree = 0.8, verbose = 1)})["elapsed"]

prob_xgb <- predict(xgb_model, newdata = dtest)
yhat_xgb <- as.numeric(prob_xgb > 0.5)

errate_xgb <- mean(ytest != yhat_xgb)
errate_xgb
1 - errate_xgb

cm_xgb <- confusionMatrix(factor(yhat_xgb, levels = c(0, 1)), factor(ytest, levels = c(0, 1)), positive = "1")
roc_xgb <- roc(ytest, prob_xgb, levels = c(0, 1), direction = "<")

results <- rbind(results, data.frame(
  Model = "XGBoost",
  Accuracy = cm_xgb$overall["Accuracy"],
  Sensitivity = cm_xgb$byClass["Sensitivity"],
  Specificity = cm_xgb$byClass["Specificity"],
  Balanced_Accuracy = cm_xgb$byClass["Balanced Accuracy"],
  AUC = as.numeric(auc(roc_xgb)),
  Time_sec = as.numeric(time_xgb)
))

rownames(results) <- NULL

print(results)
