# ARDL Time-Series Replication

packages <- c("tidyverse", "urca", "ARDL", "lmtest", "strucchange", "tseries", "dLagM")

# Install missing packages
installed <- rownames(installed.packages())
for (p in packages) {
  if (!(p %in% installed)) install.packages(p)
}

library(tidyverse)
library(urca)
library(ARDL)
library(lmtest)
library(strucchange)
library(tseries)
library(dLagM)

# 1. Simulated Data (1975-2017)
set.seed(42)
years <- 1975:2017
n <- length(years)

GDPpc <- cumsum(rnorm(n, 15, 25)) + 400
ENRG  <- cumsum(rnorm(n, 8, 10)) + 300
CO2   <- cumsum(rnorm(n, 20, 15)) + 50000
FDI   <- abs(rnorm(n, 1.5, 0.8))
TOP   <- cumsum(rnorm(n, 0.2, 1)) + 30
ICT   <- c(rep(0.1, 15), cumsum(rnorm(n - 15, 2, 1)) + 0.5)
URB   <- seq(25, 36, length.out = n)
POP   <- seq(65, 208, length.out = n) * 1e6
HK    <- seq(15, 45, length.out = n) + rnorm(n, 0, 1)

data_raw <- tibble(year = years, GDPpc, ENRG, CO2, FDI, TOP, ICT, URB, POP, HK)

# 2. Transformations
data <- data_raw %>%
  mutate(
    lnGDPpc  = log(GDPpc),
    lnENRG   = log(ENRG),
    lnCO2    = log(CO2),
    lnFDI    = log(FDI),
    lnTOP    = log(TOP),
    lnICT    = log(ICT),
    lnURB    = log(URB),
    lnPOP    = log(POP),
    lnHK     = log(HK),
    lnICT_sq = log(ICT)^2
  )

data_ts <- ts(data, start = 1975, frequency = 1)

# 3. ADF Tests
ur.df(data$lnGDPpc, type = "drift", selectlags = "AIC") %>% summary()
ur.df(data$lnENRG,  type = "drift", selectlags = "AIC") %>% summary()
ur.df(data$lnCO2,   type = "drift", selectlags = "AIC") %>% summary()
ur.df(data$lnICT,   type = "drift", selectlags = "AIC") %>% summary()

ur.df(diff(data$lnGDPpc), type = "drift", selectlags = "AIC") %>% summary()
ur.df(diff(data$lnENRG),  type = "drift", selectlags = "AIC") %>% summary()
ur.df(diff(data$lnCO2),   type = "drift", selectlags = "AIC") %>% summary()
ur.df(diff(data$lnICT),   type = "drift", selectlags = "AIC") %>% summary()

# 4. ARDL Models & Bounds Testing

# Equation 1: GDPpc
ardl_eq1 <- auto_ardl(lnGDPpc ~ lnENRG + lnCO2 + lnTOP + lnICT, data = data_ts, max_order = 2, selection = "AIC")
eq1_model <- ardl_eq1$best_model
summary(eq1_model)
bounds_f_test(eq1_model, case = 3)
multipliers(eq1_model)
recm(eq1_model, case = 3) %>% summary()

# Equation 2: ENRG
ardl_eq2 <- auto_ardl(lnENRG ~ lnGDPpc + lnICT + lnTOP + lnURB, data = data_ts, max_order = 2, selection = "AIC")
eq2_model <- ardl_eq2$best_model
summary(eq2_model)
bounds_f_test(eq2_model, case = 3)
multipliers(eq2_model)
recm(eq2_model, case = 3) %>% summary()

# Equation 3: CO2
ardl_eq3 <- auto_ardl(lnCO2 ~ lnGDPpc + lnICT_sq + lnTOP + lnFDI + lnPOP + lnENRG, data = data_ts, max_order = 2, selection = "AIC")
eq3_model <- ardl_eq3$best_model
summary(eq3_model)
bounds_f_test(eq3_model, case = 3)
multipliers(eq3_model)
recm(eq3_model, case = 3) %>% summary()

# Equation 4: ICT
ardl_eq4 <- auto_ardl(lnICT ~ lnENRG + lnFDI + lnHK + lnTOP, data = data_ts, max_order = 2, selection = "AIC")
eq4_model <- ardl_eq4$best_model
summary(eq4_model)
bounds_f_test(eq4_model, case = 3)
multipliers(eq4_model)
recm(eq4_model, case = 3) %>% summary()

# 5. Diagnostics for All Equations

# Set up a 2x2 grid to view all four CUSUM plots together
par(mfrow = c(2, 2))

# Equation 1 Diagnostics
bgtest(eq1_model)
bptest(eq1_model)
jarque.bera.test(residuals(eq1_model))
cusum_eq1 <- efp(as.ts(residuals(eq1_model)) ~ 1, type = "Rec-CUSUM")
plot(cusum_eq1, main = "CUSUM: Eq 1 (GDPpc)")

# Equation 2 Diagnostics
bgtest(eq2_model)
bptest(eq2_model)
jarque.bera.test(residuals(eq2_model))
cusum_eq2 <- efp(as.ts(residuals(eq2_model)) ~ 1, type = "Rec-CUSUM")
plot(cusum_eq2, main = "CUSUM: Eq 2 (ENRG)")

# Equation 3 Diagnostics
bgtest(eq3_model)
bptest(eq3_model)
jarque.bera.test(residuals(eq3_model))
cusum_eq3 <- efp(as.ts(residuals(eq3_model)) ~ 1, type = "Rec-CUSUM")
plot(cusum_eq3, main = "CUSUM: Eq 3 (CO2)")

# Equation 4 Diagnostics
bgtest(eq4_model)
bptest(eq4_model)
jarque.bera.test(residuals(eq4_model))
cusum_eq4 <- efp(as.ts(residuals(eq4_model)) ~ 1, type = "Rec-CUSUM")
plot(cusum_eq4, main = "CUSUM: Eq 4 (ICT)")

# Reset grid back to default single plot
par(mfrow = c(1, 1))