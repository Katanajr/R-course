source("Functions_rmph.R")
install.packages(
  c("tidyverse",
    "Rcpp", "gtsummary", "flextable", "gt",
    "car", "gmodels", "Hmisc", "MASS",
    "sjPlot", "sjmisc", "effects",
    "ResourceSelection", "logbin",
    "survival", "bshazard",
    "survey",
    "mice", "miceadds", "mitml", "howManyImputations")
)
library(tidyverse)
library(gtsummary)

# Correct way to install multiple packages at once
install.packages(c("tidyverse", "nhanesA", "Hmisc", "survey"))

load("Data/nhanes1718_rmph.Rdata")
dim(nhanes)

load("Data/nhanes1718_adult_exam_sub_rmph.Rdata")
dim(nhanes_adult_exam_sub)

load("Data/nhanes1718_adult_fast_sub_rmph.Rdata")
dim(nhanes_adult_fast_sub)

load("Data/nhanes_CC_rmph.Rdata")
dim(nhanes_CC)

load("Data/nhanesf.complete.50_rmph.Rdata")
dim(nhanesf.complete.50)

load("Data/nhanesf.complete.30_rmph.Rdata")
dim(nhanesf.complete.30)

load("Data/nhanes1718_adult_exam_sub_rmph.Rdata")
# For convenience, give the dataset a shorter name
nhanes <- nhanes_adult_exam_sub

# Continuous variables
summary(nhanes$sbp)

summary(nhanes$RIDAGEYR)

hist(nhanes$RIDAGEYR)

# Mean
mean(nhanes$sbp, na.rm = T)

# Standard deviation
sd(nhanes$sbp, na.rm = T)

# Median
median(nhanes$sbp, na.rm = T)


# Interquartile range
IQR(nhanes$sbp, na.rm = T)

# 25th and 75th percentile
# (sometimes also referred to as the IQR)
quantile(nhanes$sbp,
         probs = c(0.25, 0.75),
         na.rm = T)

# Minimum
min(nhanes$sbp, na.rm = T)

# Maximum
max(nhanes$sbp, na.rm = T)

# Number of non-missing values for a single variable
sum(complete.cases(nhanes$sbp))

# Number of missing values for a single variable
sum(is.na(nhanes$sbp))

# Categorical variables
table(nhanes$income, useNA = "ifany")

prop.table(table(nhanes$income))

table(nhanes$RIAGENDR, useNA = "always")

prop.table(table(nhanes$RIAGENDR))

par(mfrow=c(1,2))
# barplot() expects frequencies, not the raw data, so use table inside barplot()
barplot(table(nhanes$RIAGENDR),
        ylab = "Frequency", xlab = "Gender")
barplot(table(nhanes$income), horiz=T, cex.names = 0.65, 
        xlab = "Frequency", ylab = "Annual Household Income")

barplot(prop.table(table(nhanes$income)),
        ylab = "Proportion", xlab = "Annual Household Income")

# Summary of the data
summary(nhanes[, c("sbp", "RIDAGEYR", "RIAGENDR", "income")])

# Number of cases
nrow(nhanes[, c("sbp", "RIDAGEYR", "RIAGENDR", "income")])

# Number of cases with no missing data
sum(complete.cases(nhanes[, c("sbp", "RIDAGEYR", "RIAGENDR", "income")]))

# Number of cases with any missing data
sum

# Access the describe function without loading
# the entire Hmisc library using the :: syntax
nhanes %>% 
  select(sbp, RIDAGEYR, RIAGENDR, income) %>% 
  Hmisc::describe()
# (results not shown)

write(Hmisc::html(Hmisc::describe(nhanes)), "nhanes_description.html")

load("Data/nhanes1718_adult_fast_sub_rmph.Rdata")
# For convenience, give the dataset a shorter name
nhanesf <- nhanes_adult_fast_sub

hist(nhanesf$LBDGLUSI, xlab = "Fasting Glucose (mmol/L)", main =  "", breaks = 20)
MEAN <- mean(nhanesf$LBDGLUSI, na.rm = T)
abline(v = MEAN, lwd = 3, col = "red")

cor(nhanesf$LBDGLUSI, nhanesf$BMXWAIST, use = "complete.obs")

plot(LBDGLUSI ~ BMXWAIST, data = nhanesf,
     col = "gray",
     ylab = "Fasting Glucose (mmol/L)",
     xlab = "Waist Circumference (cm)",
     las = 1,  # Rotate the axis labels so they are all horizontal
     pch = 20, # Change the plotting symbol to solid circles 
     font.lab = 2, font.axis = 2) # Bold font
# The lm() function fits a linear regression (discussed more later)
abline(lm(LBDGLUSI ~ BMXWAIST, data = nhanesf), lwd = 2, col = "red")


# NOTE: plot.default is used because plot results in boxplots
#       instead of the actual data points.
#       plot.default does not have a data argument so we must
#       extract y and x using the $ notation.
plot.default(nhanesf$LBDGLUSI ~ nhanesf$smoker,
             col = "gray",
             ylab = "Fasting Glucose (mmol/L)",
             xlab = "Smoking Status", 
             las = 1, pch = 20, font.lab = 2, font.axis = 2,
             xaxt = "n") # Suppresses the x-axis
# Add custom x-axis
axis(1, at = 1:3, labels = levels(nhanesf$smoker), font = 2)
# Compute means
MEANS <- tapply(nhanesf$LBDGLUSI, nhanesf$smoker, mean, na.rm = T)
# Add means to the plot
# NOTE: For points() and lines() the arguments are x, y not y ~ x
points(1:3, MEANS, pch = 20, cex = 3)
lines( 1:3, MEANS, col = "red", lwd=2)

fit.ex4.1 <- lm(LBDGLUSI ~ BMXWAIST, data = nhanesf)
summary(fit.ex4.1)

summary(fit.ex4.1)$coef

# Extract the slope using [] notation
summary(fit.ex4.1)$coef[2,1]

# Extract the slope using row and column headers
summary(fit.ex4.1)$coef["BMXWAIST", "Estimate"]

# Extract the p-value for the slope
summary(fit.ex4.1)$coef["BMXWAIST", "Pr(>|t|)"]

summary(fit.ex4.1)$sigma

fit.ex4.1$df.residual

length(fit.ex4.1$residuals)

summary(fit.ex4.1)$r.squared

summary(fit.ex4.1)$adj.r.squared

summary(fit.ex4.1)$fstatistic

confint(fit.ex4.1)

library(gtsummary)
TABLE2 <- fit.ex4.1 %>%
  tbl_regression(intercept = T,
                 estimate_fun = function(x) style_sigfig(x, digits = 4),
                 pvalue_fun   = function(x) style_pvalue(x, digits = 3),
                 label        = list(BMXWAIST ~ "Waist circumference (cm)")) %>%
  modify_caption("Regression of fasting glucose (mmol/L) on waist circumference")

TABLE2 %>%
  as_flex_table() %>%
  flextable::save_as_docx(path = "MyTable2.docx")

MEAN <- mean(nhanesf$BMXWAIST, na.rm = T)
nhanesf$cBMXWAIST <- nhanesf$BMXWAIST - MEAN
fit.ex4.1.centered <- lm(LBDGLUSI ~ cBMXWAIST, data = nhanesf)
MEAN

round(summary(fit.ex4.1)$coef, 6)

round(summary(fit.ex4.1.centered)$coef, 6)

levels(nhanesf$smoker)

fit.ex4.2 <- lm(LBDGLUSI ~ smoker, data = nhanesf)
summary(fit.ex4.2)

confint(fit.ex4.2)

is.factor(nhanesf$smoker)

table(nhanesf$cat_not_factor, useNA = "ifany")

is.factor(nhanesf$cat_not_factor)

nhanesf <- nhanesf %>% 
  mutate(cat_factor = 
           factor(cat_not_factor,
                  # Enter the existing values
                  levels = c(1,2,3),
                  # Enter new values or omit the labels option
                  # if you want the old values to be the factor level labels
                  labels = c("A", "B", "C")))
# Check
table(nhanesf$cat_not_factor,
      nhanesf$cat_factor, useNA = "ifany")

is.factor(nhanesf$cat_factor)

fit.not_factor <- lm(LBDGLUSI ~ cat_not_factor, data = nhanesf)
fit.factor     <- lm(LBDGLUSI ~ cat_factor,     data = nhanesf)

round(summary(fit.not_factor)$coef, 4)

round(summary(fit.factor)$coef, 4)

nhanesf.releveled <- nhanesf %>% 
  mutate(smoker = relevel(smoker, ref = "Past"))

# Check before (rows) vs. after (columns)
table(nhanesf$smoker, nhanesf.releveled$smoker, useNA = "ifany")

# Re-fit the model using the modified dataset
fit.ex4.2.releveled <- lm(LBDGLUSI ~ smoker, data = nhanesf.releveled)

# Use cbind() to combine the coef and confint output columns
cbind(round(summary(fit.ex4.2.releveled)$coef, 4),
      round(confint(fit.ex4.2.releveled),      4))

car::Anova(fit.ex4.2, type = 3)

fit.binary <- lm(LBDGLUSI ~ RIAGENDR, data = nhanesf)
summary(fit.binary)$coef

car::Anova(fit.binary, type = 3)

library(gtsummary)
TABLE2 <- fit.ex4.2 %>%
  tbl_regression(intercept = T,
                 estimate_fun = function(x) style_sigfig(x, digits = 3),
                 pvalue_fun   = function(x) style_pvalue(x, digits = 3),
                 label        = list(smoker ~ "Smoking Status")) %>%
  # add_global_p() adds the multiple df Type III p-values from car::Anova
  # keep = T keeps the individual p-values comparing levels, as well
  add_global_p(keep = T) %>% 
  modify_caption("Regression of fasting glucose (mmol/L) on smoking status")

round(summary(fit.ex4.1)$coef, 4)

round(summary(fit.ex4.2)$coef, 4)

# Example 4.1
predict(fit.ex4.1,
        newdata = data.frame(BMXWAIST = 100),
        interval = "confidence")

# Example 4.2
predict(fit.ex4.2,
        newdata = data.frame(smoker = "Current"),
        interval = "confidence")

round(summary(fit.ex4.1)$coef, 4)

round(summary(fit.ex4.2)$coef, 4)

# Example 4.1
predict(fit.ex4.1,
        newdata = data.frame(BMXWAIST = 100),
        interval = "confidence")

# Example 4.2
predict(fit.ex4.2,
        newdata = data.frame(smoker = "Current"),
        interval = "confidence")

# Example 4.1 (continuous predictor)
confint(fit.ex4.1)

# Example 4.2 (categorical predictor)
confint(fit.ex4.2)

# Example 4.1 (continuous predictor)
predict(fit.ex4.1,
        newdata = data.frame(BMXWAIST = 100),
        interval = "confidence")

X <- seq(min(nhanesf$BMXWAIST, na.rm=T), 
         max(nhanesf$BMXWAIST, na.rm=T), by = 1)
mypred.cont <- predict(fit.ex4.1,
                       newdata = data.frame(BMXWAIST=X),
                       interval="confidence")
head(data.frame(X, mypred.cont))

par(mfrow=c(1,2))
plot(LBDGLUSI ~ BMXWAIST,   data = nhanesf,
     col="gray",
     ylab = "Fasting Glucose (mmol/L)",
     xlab = "Waist Circumference (cm)",
     las = 1, pch = 20, font.lab = 2, font.axis = 2, cex.axis = 0.75)
# NOTE: For lines() the arguments are x, y not y ~ x
lines(X, mypred.cont[, "fit"], col = "red",  lty = 1, lwd = 2)
lines(X, mypred.cont[, "upr"], col = "blue", lty = 5, lwd = 2)
lines(X, mypred.cont[, "lwr"], col = "blue", lty = 5, lwd = 2)

plot(LBDGLUSI ~ BMXWAIST,   data = nhanesf, ylim = c(4.5, 8.5),
     col="gray",
     ylab = "(zoomed in)",
     xlab = "Waist Circumference (cm)",
     las = 1, pch = 20, font.lab = 2, font.axis = 2, cex.axis = 0.75)
# NOTE: For lines() the arguments are x, y not y ~ x
lines(X, mypred.cont[, "fit"], col = "red",  lty = 1, lwd = 2)
lines(X, mypred.cont[, "upr"], col = "blue", lty = 5, lwd = 2)
lines(X, mypred.cont[, "lwr"], col = "blue", lty = 5, lwd = 2)


# Example 4.2 (categorical predictor)
X <- levels(nhanesf$smoker)
mypred.cat <- predict(fit.ex4.2,
                      newdata = data.frame(smoker=X),
                      interval="confidence")
data.frame(X, mypred.cat)

par(mfrow=c(1,2))
plot.default(nhanesf$LBDGLUSI ~ nhanesf$smoker,
             col="gray",
             ylab = "Fasting Glucose (mmol/L)",
             xlab = "Smoking Status",
             las = 1, pch = 20,
             font.lab = 2, font.axis = 2, xaxt = "n")
axis(1, at = 1:3, labels = levels(nhanesf$smoker), font = 2)
# NOTE: For points() and lines() the arguments are x, y not y ~ x
points(1:3, mypred.cat[, "fit"], col = "red", pch = 20, cex = 1.5)
lines( 1:3, mypred.cat[, "fit"], col = "red")
lines( 1:3, mypred.cat[, "upr"], col = "blue", lty = 5, lwd = 2)
lines( 1:3, mypred.cat[, "lwr"], col = "blue", lty = 5, lwd = 2)

plot.default(nhanesf$LBDGLUSI ~ nhanesf$smoker, ylim = c(4.5, 8.5),
             col="gray",
             ylab = "(zoomed in)",
             xlab = "Smoking Status",
             las = 1, pch = 20,
             font.lab = 2, font.axis = 2, xaxt = "n")
axis(1, at = 1:3, labels = levels(nhanesf$smoker), font = 2)
# NOTE: For points() and lines() the arguments are x, y not y ~ x
points(1:3, mypred.cat[, "fit"], col = "red", pch = 20, cex = 1.5)
lines( 1:3, mypred.cat[, "fit"], col = "red")
lines( 1:3, mypred.cat[, "upr"], col = "blue", lty = 5, lwd = 2)
lines( 1:3, mypred.cat[, "lwr"], col = "blue", lty = 5, lwd = 2)

# Example 4.1 (continuous predictor)
predict(fit.ex4.1,
        newdata = data.frame(BMXWAIST = 100),
        interval = "prediction")

# Example 4.2 (categorical predictor)
predict(fit.ex4.2,
        newdata = data.frame(smoker = "Current"),
        interval = "prediction")   



# Example 4.2 (categorical predictor)
X <- levels(nhanesf$smoker)
mypred.cat <- predict(fit.ex4.2,
                      newdata = data.frame(smoker=X),
                      interval="prediction")
data.frame(X, mypred.cat)

par(mfrow=c(1,2))
plot.default(nhanesf$LBDGLUSI ~ nhanesf$smoker,
             col="gray",
             ylab = "Fasting Glucose (mmol/L)",
             xlab = "Smoking Status",
             las = 1, pch = 20,
             font.lab = 2, font.axis = 2, xaxt = "n")
axis(1, at = 1:3, labels = levels(nhanesf$smoker), font = 2)
# NOTE: For points() and lines() the arguments are x, y not y ~ x
points(1:3, mypred.cat[, "fit"], col = "red", pch = 20, cex = 1.5)
lines( 1:3, mypred.cat[, "fit"], col = "red")
lines( 1:3, mypred.cat[, "upr"], col = "blue", lty = 5, lwd = 2)
lines( 1:3, mypred.cat[, "lwr"], col = "blue", lty = 5, lwd = 2)

plot.default(nhanesf$LBDGLUSI ~ nhanesf$smoker, ylim = c(4.5, 8.5),
             col="gray",
             ylab = "(zoomed in)",
             xlab = "Smoking Status",
             las = 1, pch = 20,
             font.lab = 2, font.axis = 2, xaxt = "n")
axis(1, at = 1:3, labels = levels(nhanesf$smoker), font = 2)
# NOTE: For points() and lines() the arguments are x, y not y ~ x
points(1:3, mypred.cat[, "fit"], col = "red", pch = 20, cex = 1.5)
lines( 1:3, mypred.cat[, "fit"], col = "red")
lines( 1:3, mypred.cat[, "upr"], col = "blue", lty = 5, lwd = 2)
lines( 1:3, mypred.cat[, "lwr"], col = "blue", lty = 5, lwd = 2)

# Example 4.1 (continuous predictor)
predict(fit.ex4.1,
        newdata = data.frame(BMXWAIST = 100),
        interval = "prediction")

# Example 4.2 (categorical predictor)
predict(fit.ex4.2,
        newdata = data.frame(smoker = "Current"),
        interval = "prediction")    


load("Data/unhdd2020.rmph.rData")
# Fit linear, quadratic, and cubic models
fit.poly.1 <- lm(mort_adult_f ~ educ_f, data = unhdd)
fit.poly.2 <- lm(mort_adult_f ~ educ_f + I(educ_f^2), data = unhdd)
fit.poly.3 <- lm(mort_adult_f ~ educ_f + I(educ_f^2) + I(educ_f^3), data = unhdd)
# NOTE: You must use I(X^2) rather than X^2 in the model, but this is not an
# indicator function, it is telling lm to use the transformation inside ().

round(summary(fit.poly.3)$coef, 4)

round(summary(fit.poly.2)$coef, 4)

round(summary(fit.poly.1)$coef, 4)

plot(mort_adult_f ~ educ_f, data = unhdd,
     col = "gray",
     ylab = "Adult female mortality per 1000",
     xlab = "Adult female pop with secondary education (%)",
     las = 1, pch = 20, font.lab = 2, font.axis = 2)
# Get predicted values over a range for plotting
# Add na.rm=T in case there are missing values
X <- seq(min(unhdd$educ_f, na.rm = T),
         max(unhdd$educ_f, na.rm = T), by = 1)
PRED1 <- predict(fit.poly.1, data.frame(educ_f = X))
PRED2 <- predict(fit.poly.2, data.frame(educ_f = X))
PRED3 <- predict(fit.poly.3, data.frame(educ_f = X))
# Add lines to the plot
# NOTE: For lines() the arguments are x, y not y ~ x
lines(X, PRED1, lwd = 2, lty = 1)
lines(X, PRED2, lwd = 2, lty = 2)
lines(X, PRED3, lwd = 2, lty = 3)
# Add a legend
par(font = 2) # Bold
legend(70, 400, c("Linear", "Quadratic", "Cubic"),
       lwd = c(2,2,2), lty = c(1,2,3), seg.len = 4,
       bty = "n", title = "Fit")

# Reduced model (all X terms removed):
fit.reduced <- lm(mort_adult_f ~ 1, data = unhdd)

# Compare reduced and full models
anova(fit.reduced, fit.poly.2)

length(fit.poly.2$residuals)

length(fit.reduced$residuals)

# Reduced model with correct sample
fit.reduced <- lm(mort_adult_f ~ 1, data = unhdd,
                  subset = complete.cases(educ_f))
# Compare reduced and full models
anova(fit.reduced, fit.poly.2)


library(tidyverse)
# Put Functions_rmph.R in same folder as your R project
source("Functions_rmph.R")

load("Data/nhanes1718_adult_fast_sub_rmph.Rdata")
nhanesf <- nhanes_adult_fast_sub
rm(nhanes_adult_fast_sub)

nhanesf %>%
  select(LBDGLUSI, BMXWAIST, smoker, RIDAGEYR,
         RIAGENDR, RIDRETH3, income) %>% 
  summary()

nhanesf.complete <- nhanesf %>% 
  select(LBDGLUSI, BMXWAIST, smoker, RIDAGEYR,
         RIAGENDR, RIDRETH3, income) %>% 
  drop_na()
nrow(nhanesf)

nrow(nhanesf.complete)

# Count the number of unique values
length(unique(nhanesf.complete$LBDGLUSI))

# Numerical summary
summary(nhanesf.complete$LBDGLUSI)

# Histogram
hist(nhanesf.complete$LBDGLUSI, main = "", xlab = "Fasting Glucose (mmol/L)")

# Count the number of unique values
length(unique(nhanesf.complete$LBDGLUSI))

# Numerical summary
summary(nhanesf.complete$LBDGLUSI)

# Count the number of unique values
length(unique(nhanesf.complete$BMXWAIST))

length(unique(nhanesf.complete$RIDAGEYR))

# Numerical summary
summary(nhanesf.complete$BMXWAIST)

summary(nhanesf.complete$RIDAGEYR)

# Histograms
par(mfrow=c(1,2))
hist(nhanesf.complete$BMXWAIST, main = "", xlab = "Waist Circumference (cm)")
hist(nhanesf.complete$RIDAGEYR, main = "", xlab = "Age (years)")

# Categorical predictors
table(nhanesf.complete$smoker, useNA = "ifany")

table(nhanesf.complete$RIAGENDR, useNA = "ifany")

library(dplyr)

# table(nhanesf.complete$RIDRETH3, useNA = "ifany")
# Use count so the display is vertical
# (easier to read when there are many levels)
nhanesf.complete %>%
  count(RIDRETH3)

table(nhanesf.complete$income, useNA = "ifany")

c(is.factor(nhanesf.complete$smoker),
  is.factor(nhanesf.complete$RIAGENDR),
  is.factor(nhanesf.complete$RIDRETH3),
  is.factor(nhanesf.complete$income))

nhanesf.complete %>% 
  select(LBDGLUSI, BMXWAIST, smoker, RIDAGEYR,
         RIAGENDR, RIDRETH3, income) %>% 
  Hmisc::describe()

library(tidyverse)


nhanesf.complete <- nhanesf.complete %>% 
  mutate(race_eth = fct_collapse(RIDRETH3,
                                 "Hispanic"           = c("Mexican American", "Other Hispanic"),
                                 "Non-Hispanic Other" = c("Non-Hispanic Asian", "Other/Multi")))

# Check derivation
TAB <- table(nhanesf.complete$RIDRETH3, nhanesf.complete$race_eth,
             useNA = "ifany")
addmargins(TAB, 1) # Adds a row of column totals


# Rename the levels with shorter labels that fit in the plot
levels(nhanesf.complete$race_eth)

nhanesf.complete$race_ethb <- nhanesf.complete$race_eth
levels(nhanesf.complete$race_ethb) <- c("H", "NHW", "NHB", "NHO")

levels(nhanesf.complete$income)

nhanesf.complete$incomeb <- nhanesf.complete$income
levels(nhanesf.complete$incomeb) <- c("<$25K", "$25K-<$55K", "$55K+")

# If you have not already loaded this file...
# ...do so now to make plotyx() available
source("Functions_rmph.R")

# Change margins
# Default par(mar=c(5, 4, 4, 2) + 0.1) for c(bottom, left, top, right)
par(mar=c(4.5, 4, 1, 1))
par(mfrow=c(2,3))
plotyx("LBDGLUSI", "BMXWAIST",  nhanesf.complete,
       ylab = "FG (mmol/L)", xlab = "Waist Circumference (cm)")
plotyx("LBDGLUSI", "smoker",    nhanesf.complete,
       ylab = "FG (mmol/L)", xlab = "Smoking Status")
plotyx("LBDGLUSI", "RIDAGEYR",  nhanesf.complete, 
       ylab = "FG (mmol/L)", xlab = "Age (years)")
plotyx("LBDGLUSI", "RIAGENDR",  nhanesf.complete, 
       ylab = "FG (mmol/L)", xlab = "Gender")
# Using race_ethb and incomeb (the versions with shorter labels)
plotyx("LBDGLUSI", "race_ethb", nhanesf.complete, 
       ylab = "FG (mmol/L)", xlab = "Race/Ethnicity")
plotyx("LBDGLUSI", "incomeb",   nhanesf.complete,
       ylab = "FG (mmol/L)", xlab = "Income")



fit.ex4.1.cc  <- lm(LBDGLUSI ~ BMXWAIST, data = nhanesf.complete)
summary(fit.ex4.1.cc)
fit.ex4.2.cc  <- lm(LBDGLUSI ~ smoker,   data = nhanesf.complete)
summary(fit.ex4.2.cc)

fit.ex5.1 <- lm(LBDGLUSI ~ BMXWAIST + smoker + RIDAGEYR +
                  RIAGENDR + race_eth + income, data = nhanesf.complete)

library(gtsummary)
TABLE <- fit.ex5.1 %>%
  tbl_regression(intercept = T,
                 estimate_fun = function(x) style_sigfig(x, digits = 3),
                 pvalue_fun   = function(x) style_pvalue(x, digits = 3),
                 label  = list(BMXWAIST ~ "Waist Circumference (cm)",
                               smoker   ~ "Smoking Status",
                               RIDAGEYR ~ "Age (years)",
                               RIAGENDR ~ "Gender",
                               race_eth ~ "Race/Ethnicity",
                               income   ~ "Annual Income")) %>%
  add_global_p(keep = T) %>% 
  modify_caption("Linear regression results for fasting glucose (mmol/L) vs.
                 waist circumference (cm) and smoking, adjusted for demographics")
summary(fit.ex5.1)

confint(fit.ex5.1)

car::Anova(fit.ex5.1, type = 3)

library(gtsummary)
TABLE <- fit.ex5.1 %>%
  tbl_regression(intercept = T,
                 estimate_fun = function(x) style_sigfig(x, digits = 3),
                 pvalue_fun   = function(x) style_pvalue(x, digits = 3),
                 label  = list(BMXWAIST ~ "Waist Circumference (cm)",
                               smoker   ~ "Smoking Status",
                               RIDAGEYR ~ "Age (years)",
                               RIAGENDR ~ "Gender",
                               race_eth ~ "Race/Ethnicity",
                               income   ~ "Annual Income")) %>%
  add_global_p(keep = T) %>% 
  modify_caption("Linear regression results for fasting glucose (mmol/L) vs.
                 waist circumference (cm) and smoking, adjusted for demographics")
# Convert to gt format for Viewer
TABLE_GT <- as_gt(TABLE)

# Display in Viewer panel
TABLE_GT

r1  <- resid(fit.ex5.1)
r2  <- rstandard(fit.ex5.1)
r3  <- rstudent(fit.ex5.1)
# Compare means and standard deviations
COMPARE <- round(data.frame(Mean = c(mean(r1), mean(r2), mean(r3)),
                            SD   = c(sd(r1),   sd(r2),   sd(r3))), 5)
rownames(COMPARE) <- c("Unstandardized", "Standardized", "Studentized")
COMPARE

r1 <- fit.ex5.1$residuals

# To plot for all the predictors.
# car::avPlots(fit.ex5.1, ask = F, layout = c(2,3))

car::avPlots(fit.ex5.1, terms = . ~ BMXWAIST + RIDAGEYR + smoker)

# Stratify by gender
nhanesf.complete.M <- nhanesf.complete %>% 
  filter(RIAGENDR == "Male")
nhanesf.complete.F <- nhanesf.complete %>% 
  filter(RIAGENDR == "Female")

# Check
table(nhanesf.complete$RIAGENDR, useNA = "ifany")
nrow(nhanesf.complete.M)
nrow(nhanesf.complete.F)

# Fit for Males
fit.ex5.2.strat.M <- lm(LBDGLUSI ~ BMXWAIST, data = nhanesf.complete.M)
# Fit for Females
fit.ex5.2.strat.F <- lm(LBDGLUSI ~ BMXWAIST, data = nhanesf.complete.F)

# Fit ignoring gender (for comparison)
# (fit earlier)
# fit.ex4.1.cc  <- lm(LBDGLUSI ~ BMXWAIST, data = nhanesf.complete)
coef(fit.ex4.1.cc)["BMXWAIST"]

# Males only
coef(fit.ex5.2.strat.M)["BMXWAIST"]

# Females only
coef(fit.ex5.2.strat.F)

round(summary(fit.ex5.2)$coef, 3)


round(summary(fit.ex5.2.int)$coef, 3)