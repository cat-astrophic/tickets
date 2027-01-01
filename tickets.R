# This script performs the econometric analysis for pollution and tickets

# Loading libraries

library(modelsummary)
library(stargazer)
library(sandwich)
library(ggplot2)
library(leaflet)
library(lmtest)
library(tigris)
library(dplyr)
library(MASS)
library(AER)
library(sf)

# Project directory

direc <- 'D:/tickets/'

# Read in the data

data <- read.csv(paste0(direc, 'data/raw_data.csv'))
counts <- read.csv(paste0(direc, 'data/counts_data.csv'))
wind <- read.csv(paste0(direc, 'data/wind_data.csv'))
pm <- read.csv(paste0(direc, 'data/daily_PM.csv'))
ax <- read.csv(paste0(direc, 'data/CrashData_test_6478750435646127290.csv'))
va <- read_sf(paste0(direc, 'data/shape/va_counties.shp'))

# Creating additional variables

data$VEHICLE_SEARCHED <- ifelse(data$VEHICLE.SEARCHED == 'Y', 1, 0)
data$PERSON_SEARCHED <- ifelse(data$PERSON.SEARCHED == 'Y', 1, 0)
data$SEARCHED <- pmax(data$VEHICLE_SEARCHED, data$PERSON_SEARCHED)
data$SEARCHED_BOTH <- (data$VEHICLE_SEARCHED == data$PERSON_SEARCHED) * data$SEARCHED
data$ARRESTED <- ifelse(data$ACTION.TAKEN == 'Arrest', 1, 0)
data$TICKETED <- ifelse(data$ACTION.TAKEN == 'Citation/Summons', 1, 0)
data$FORCE <- ifelse(data$FORCE.USED.BY.OFFICER == 'Y', 1, 0)

# Subsetting to remove observations where the explanatory variables are ambiguous

data <- data %>% filter(ENGLISH.SPEAKING %in% c('Y', 'N'))
data <- data %>% filter(GENDER %in% c('Female', 'Male'))
data <- data %>% filter(ETHNICITY %in% c('Non-Hispanic or Latino', 'Hispanic or Latino'))
data <- data %>% filter(RACE %in% c('White', 'Black or African American', 'Asian or Native Hawaiian or Other Pacific Islander', 'American Indian or Alaska Native'))
data <- data %>% filter(RESIDENCY %in% c('Resident of city/county of stop', 'Out of State resident', 'Other Virginia jurisdiction resident'))

# Create a week of year variable

shit <- function(day) {
  
  ref <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  
  a <- gregexpr('/', day)[[1]][1]
  b <- gregexpr('/', day)[[1]][2]
  
  val <- as.integer(substr(day, a+1, b-1)) + sum(ref[1:(as.integer(substr(day, 1, a-1)))]) - 31
  
  return(ceiling(val/7))
  
}

weak <- c()

for (i in 1:nrow(data)) {
  
  print(i)
  weak <- c(weak, shit(data$STOP_DATE[i]))
  
}

data$WEEK <- weak

# Flagging minors in the data

data$MINOR <- as.integer(data$AGE < 18)

# Updating counts$Date to match data$STOP_DATE

date_fixer <- function (d) {
  
  a <- gregexpr(pattern = '-', d)[[1]][1]
  b <- gregexpr(pattern = '-', d)[[1]][2]
  
  mon <- ifelse(substr(d, 6, 6) == 0, substr(d, 7, 7), substr(d, 6, 7))
  da <- ifelse(substr(d, 9, 9) == 0, substr(d, 10, 10), substr(d, 9, 10))
  
  xxx <- paste0(mon, '/', da, '/', substr(d, 1, 4))
  
  return (xxx)
  
}

counts$DATE2 <- date_fixer(counts$Date)

# Combined searches data

counts$Searched <- counts$Vehicles_Searched + counts$Persons_Searched

# Adding counts data to data

data <- left_join(data, counts, by = c('STOP_DATE' = 'DATE2', 'JURISDICTION' = 'Jurisdiction', 'AGENCY.NAME' = 'Agency'))

# Adding PM data to data

pm$Date2 <- paste0(substr(pm$Date, 1, 4), '-', substr(pm$Date, 5, 6), '-', substr(pm$Date, 7, 8))

data <- left_join(data, pm, by = c('FIPS.x' = 'FIPS', 'Date' = 'Date2'))

# Adding wind data to data (some FIPS have multiple stations so I take the mean values)

w.date <- c()
w.speed <- c()
w.direc <- c()
w.fips <- c()

w.date.list <- unique(wind$Date)
w.fips.list <- unique(wind$FIPS)

for (f in w.fips.list) {
  
  print(f)
  tmp <- wind[which(wind$FIPS == f),]
  
  for (d in w.date.list) {
    
    tmp2 <- tmp[which(tmp$Date == d),]
    w.date <- c(w.date, d)
    w.speed <- c(w.speed, mean(tmp2$Speed, na.rm = TRUE))
    w.direc <- c(w.direc, mean(tmp2$Direction, na.rm = TRUE))
    w.fips <- c(w.fips, f)
    
  }
  
}

wind2 <- as.data.frame(cbind(w.date, w.fips, w.speed, w.direc))
colnames(wind2) <- c('Date', 'FIPS', 'Speed', 'Direction')
wind2$FIPS <- as.integer(wind2$FIPS)
wind2$Speed <- as.integer(wind2$Speed)
wind2$Direction <- as.integer(wind2$Direction)

data <- left_join(data, wind2, by = c('FIPS.x' = 'FIPS', 'Date' = 'Date'))

# Creating a day of week variable

dates <- sort(unique(data$Date))
dow <- c()

for (i in 1:nrow(data)) {
  
  print(i)
  dow <- c(dow, (which(dates == data$Date[i]) - 2) %% 7)
  
}

data$DOW <- dow

# Binary rain data

data$Rain <- ifelse(data$PRCP > 0 & data$PRCP < 90, 1, 0)

# Creating binary wind direction categories

data$Wind <- floor(data$Direction/90)

# Identifying high PM days

cutoff <- quantile(data$PM, c(.75), na.rm = TRUE)
data$PMX <- as.integer(data$PM > cutoff)

# Month FE

mos <- c()

for (i in 1:nrow(data)) {
  
  print(i)
  mos <- c(mos, strsplit(data$STOP_DATE[i], '/')[[1]][1])
  
}

data$Month <- mos

# Save this version of data to minimize the intense crying

write.csv(data, paste0(direc, 'data/final_data.csv'), row.names = FALSE)

# Re-leveling fixed effects

data <- within(data, RACE <- relevel(factor(RACE), ref = 'White'))
data <- within(data, ETHNICITY <- relevel(factor(ETHNICITY), ref = 'Non-Hispanic or Latino'))
data <- within(data, GENDER <- relevel(factor(GENDER), ref = 'Female'))
data <- within(data, RESIDENCY <- relevel(factor(RESIDENCY), ref = 'Resident of city/county of stop'))
data <- within(data, REASON.FOR.STOP <- relevel(factor(REASON.FOR.STOP), ref = 'Traffic Violation'))

# OLS BASELINE REGRESSIONS

# Running regressions for ticketed as an outcome conditional on being stopped

ticket.xxx <- lm(TICKETED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                 + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                 + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                 + factor(JURISDICTION), data = data)

xticket.xxx <- coeftest(ticket.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being stopped

arrested.xxx <- lm(ARRESTED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                   + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                   + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                   + factor(JURISDICTION), data = data)

xarrested.xxx <- coeftest(arrested.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being searched

arrestedx.xxx <- lm(ARRESTED ~ PMX + log(Stops) + log(Searched) + factor(REASON.FOR.STOP) + MINOR
                    + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                    + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                    + factor(JURISDICTION), data = data[which(data$SEARCHED == 1),])

xarrestedx.xxx <- coeftest(arrestedx.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for being searched in any capacity as an outcome conditional on being stopped

searched.xxx <- lm(SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                   + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                   + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                   + factor(JURISDICTION), data = data)

xsearched.xxx <- coeftest(searched.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the vehicle being searched as an outcome conditional on being stopped

vehicle.xxx <- lm(VEHICLE_SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                  + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                  + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                  + factor(JURISDICTION), data = data)

xvehicle.xxx <- coeftest(vehicle.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the driver being searched as an outcome conditional on being stopped

driver.xxx <- lm(PERSON_SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                 + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                 + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                 + factor(JURISDICTION), data = data)

xdriver.xxx <- coeftest(driver.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being stopped

force.xxx <- lm(FORCE ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                + factor(JURISDICTION), data = data)

xforce.xxx <- coeftest(force.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being arrested

forcex.xxx <- lm(FORCE ~ PMX + log(Stops) + log(Arrests) + factor(REASON.FOR.STOP) + MINOR
                 + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                 + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                 + factor(JURISDICTION), data = data[which(data$ARRESTED == 1),])

xforcex.xxx <- coeftest(forcex.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# IV REGRESSIONS

# Running regressions for ticketed as an outcome conditional on being stopped

ticket_iv.xxx <- ivreg(TICKETED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                       + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xticket_iv.xxx <- coeftest(ticket_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being stopped

arrested_iv.xxx <- ivreg(ARRESTED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                         + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xarrested_iv.xxx <- coeftest(arrested_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being searched

arrestedx_iv.xxx <- ivreg(ARRESTED ~ PMX + log(Stops) + log(Searched) + factor(REASON.FOR.STOP) + MINOR
                          + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                          + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                          + factor(JURISDICTION) | . - PMX + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data[which(data$SEARCHED == 1),])

xarrestedx_iv.xxx <- coeftest(arrestedx_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for being searched in any capacity as an outcome conditional on being stopped

searched_iv.xxx <- ivreg(SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                         + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xsearched_iv.xxx <- coeftest(searched_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the vehicle being searched as an outcome conditional on being stopped

vehicle_iv.xxx <- ivreg(VEHICLE_SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                        + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                        + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                        + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xvehicle_iv.xxx <- coeftest(vehicle_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the driver being searched as an outcome conditional on being stopped

driver_iv.xxx <- ivreg(PERSON_SEARCHED ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                       + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xdriver_iv.xxx <- coeftest(driver_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being stopped

force_iv.xxx <- ivreg(FORCE ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                      + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                      + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                      + factor(JURISDICTION) | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data)

xforce_iv.xxx <- coeftest(force_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being arrested

forcex_iv.xxx <- ivreg(FORCE ~ PMX + log(Stops) + log(Arrests) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month)
                       + factor(JURISDICTION) | . - PMX + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data[which(data$ARRESTED == 1),])

xforcex_iv.xxx <- coeftest(forcex_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Saving results

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv.txt'), row.names = FALSE)

write.csv(stargazer(xticket.xxx, xarrested.xxx, xarrestedx.xxx, xsearched.xxx, xvehicle.xxx, xdriver.xxx, xforce.xxx, xforcex.xxx,
                    type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month'), omit.stat = c('ser', 'f')),
          paste0(direc, 'results/pm_ols.txt'), row.names = FALSE)

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_tex.txt'), row.names = FALSE)

write.csv(stargazer(xticket.xxx, xarrested.xxx, xarrestedx.xxx, xsearched.xxx, xvehicle.xxx, xdriver.xxx, xforce.xxx, xforcex.xxx,
                    omit = c('AGENCY.NAME', 'JURISDICTION', 'Month'), omit.stat = c('ser', 'f')),
          paste0(direc, 'results/pm_ols_tex.txt'), row.names = FALSE)

write.csv(stargazer(ticket_iv.xxx, arrested_iv.xxx, arrestedx_iv.xxx, searched_iv.xxx, vehicle_iv.xxx, driver_iv.xxx,
                    force_iv.xxx, forcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_unadj.txt'), row.names = FALSE)

write.csv(stargazer(ticket.xxx, arrested.xxx, arrestedx.xxx, searched.xxx, vehicle.xxx, driver.xxx, force.xxx, forcex.xxx,
                    type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month'), omit.stat = c('ser', 'f')),
          paste0(direc, 'results/pm_ols_unadj.txt'), row.names = FALSE)

# Model diagnostics for IV regressions to get first stage F-statistics

sum_tix <- summary(ticket_iv.xxx, diagnostics = TRUE)
sum_arr <- summary(arrested_iv.xxx, diagnostics = TRUE)
sum_arx <- summary(arrestedx_iv.xxx, diagnostics = TRUE)
sum_sea <- summary(searched_iv.xxx, diagnostics = TRUE)
sum_veh <- summary(vehicle_iv.xxx, diagnostics = TRUE)
sum_dri <- summary(driver_iv.xxx, diagnostics = TRUE)
sum_for <- summary(force_iv.xxx, diagnostics = TRUE)
sum_fox <- summary(forcex_iv.xxx, diagnostics = TRUE)

f_stats <- as.data.frame(c(sum_tix[[12]][7], sum_arr[[12]][7], sum_arx[[12]][7], sum_sea[[12]][7],
                           sum_veh[[12]][7], sum_dri[[12]][7], sum_for[[12]][7], sum_fox[[12]][7]))

colnames(f_stats) <- c('F_STAT')

write.csv(f_stats, paste0(direc, 'results/f_stats.txt'), row.names = FALSE)

# Cleaning the crashes data

# Filter for 2022 data

ax <- ax %>% filter(Crash.Year == 2022)

# Create a date column that matches STOP_DATE

ax.dates <- c()

for (i in 1:nrow(ax)) {
  
  print(i)
  ax.dates <- c(ax.dates, strsplit(ax$Crash.Date[i], ' ')[[1]][1])
  
}

ax$Date <- ax.dates

# Convert ax to a spatial data.frame

ax <- ax %>% filter(is.na(x) == FALSE) %>% filter(is.na(y) == FALSE)
axe <- st_as_sf(ax, coords = c('x', 'y'))

# Linking observations to FIPS via tigris shapefiles

cos <- counties(state = 'VA')
cos$GEOID <- as.integer(cos$GEOID)

axe <- st_set_crs(axe, st_crs(cos))

inside <- st_within(axe$geometry, cos$geometry)

innards <- c()

for (i in 1:nrow(axe)) {
  
  print(i)
  innards <- c(innards, inside[[i]][1])
  
}

a.fips <- c()

for (i in 1:nrow(axe)) {
  
  print(i)
  a.fips <- c(a.fips, cos$GEOID[innards[i]])
  
}

axe$FIPS <- a.fips

# Bringing in PM and other data from data to axe

a.pm <- c()
a.wind <- c()
a.speed <- c()
a.temp <- c()
a.rain <- c()
a.week <- c()
a.dow <- c()

for (i in 1:nrow(axe)) {
  
  print(i)
  
  tmp <- data %>% filter(STOP_DATE == axe$Date[i])
  tmp <- tmp %>% filter(FIPS.x == axe$FIPS[i])
  
  a.pm <- c(a.pm, tmp$PMX[1])
  a.wind <- c(a.wind, tmp$Wind[1])
  a.speed <- c(a.speed, tmp$Speed[1])
  a.temp <- c(a.temp, tmp$TEMP[1])
  a.rain <- c(a.rain, tmp$Rain[1])
  a.week <- c(a.week, tmp$WEEK[1])
  a.dow <- c(a.dow, tmp$DOW[1])
  
}

axe$PMX <- a.pm
axe$Wind <- a.wind
axe$Speed <- a.speed
axe$TEMP <- a.temp
axe$Rain <- a.rain
axe$WEEK <- a.week
axe$DOW <- a.dow

# Creating county-day level counts

locs <- unique(axe$FIPS)
days <- unique(axe$Date)
alocs <- c()
adays <- c()
axes <- c()
apmx <- c()
awind <- c()
aspeed <- c()
atemp <- c()
arain <- c()
aweek <- c()
adow <- c()

for (l in locs) {
  
  print(l)
  
  tmp <- axe %>% filter(FIPS == l)
  
  for (d in days) {
    
    tmp2 <- tmp %>% filter(Date == d)
    
    alocs <- c(alocs, l)
    adays <- c(adays, d)
    axes <- c(axes, nrow(tmp2))
    apmx <- c(apmx, mean(tmp2$PMX, na.rm = TRUE))
    awind <- c(awind, mean(tmp2$Wind, na.rm = TRUE))
    aspeed <- c(aspeed, mean(tmp2$Speed, na.rm = TRUE))
    atemp <- c(atemp, mean(tmp2$TEMP, na.rm = TRUE))
    arain <- c(arain, mean(tmp2$Rain, na.rm = TRUE))
    aweek <- c(aweek, mean(tmp2$WEEK, na.rm = TRUE))
    adow <- c(adow, mean(tmp2$DOW, na.rm = TRUE))
    
  }
  
}

ax.reg <- as.data.frame(cbind(axes, apmx, awind, aspeed, atemp, arain, aweek, adow))

colnames(ax.reg) <- c('Accidents', 'PMX', 'Wind', 'Speed', 'Temp', 'Rain', 'Week', 'DOW')

ax.reg$FIPS <- alocs
ax.reg$Date <- adays

ax.reg$Icy <- as.integer(ax.reg$Temp < 32) * ax.reg$Rain
ax.reg$Wet <- ax.reg$Rain + 2*ax.reg$Icy
ax.reg <- ax.reg[which(complete.cases(ax.reg)),]

# I should add stops data, too

bab.ybottle.stops <- c()

for (i in 1:nrow(ax.reg)) {
  
  print(i)
  tmp <- data %>% filter(STOP_DATE == ax.reg$Date[i]) %>% filter(FIPS.x == ax.reg$FIPS[i])
  bab.ybottle.stops <- c(bab.ybottle.stops, tmp$Stops[1])

}

ax.reg$Stops <- bab.ybottle.stops

# Creating a month FE

mos <- c()

for (i in 1:nrow(ax.reg)) {
  
  print(i)
  mos <- c(mos, strsplit(ax.reg$Date[i], '/')[[1]][1])
  
}

ax.reg$Month <- mos

# Remove outliers with more than 100 stops/day

ax.reg2 <- ax.reg[which(ax.reg$Stops <= 100),]

# Driver behavior regressions

a1 <- glm(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2, family = 'poisson')
a2 <- glm.nb(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2)
a3 <- lm(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2)
a4 <- ivreg(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = ax.reg2)

a1x <- coeftest(a1, vcov = vcovCL, cluster = ~FIPS)
a2x <- coeftest(a2, vcov = vcovCL, cluster = ~FIPS)
a3x <- coeftest(a3, vcov = vcovCL, cluster = ~FIPS)
a4x <- coeftest(a4, vcov = vcovCL, cluster = ~FIPS)

s1 <- glm(Stops ~ PMX +  Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2, family = 'poisson')
s2 <- glm.nb(Stops ~ PMX +  Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2)
s3 <- lm(Stops ~ PMX + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW), data = ax.reg2)
s4 <- ivreg(Stops ~ PMX + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = ax.reg2)

s1x <- coeftest(s1, vcov = vcovCL, cluster = ~FIPS)
s2x <- coeftest(s2, vcov = vcovCL, cluster = ~FIPS)
s3x <- coeftest(s3, vcov = vcovCL, cluster = ~FIPS)
s4x <- coeftest(s4, vcov = vcovCL, cluster = ~FIPS)

write.csv(stargazer(a1, a2, a3, a4, s1, s2, s3, s4, type = 'text', omit = c('Month', 'DOW', 'FIPS')), paste0(direc, 'results/robust_unadj.txt'), row.names = FALSE)

write.csv(stargazer(a1x, a2x, a3x, a4x, s1x, s2x, s3x, s4x, type = 'text', omit = c('Month', 'DOW', 'FIPS')), paste0(direc, 'results/robust.txt'), row.names = FALSE)

# Model diagnostics for IV regressions to get first stage F-statistics

sum_a <- summary(a4, diagnostics = TRUE)
sum_s <- summary(s4, diagnostics = TRUE)

f_stats <- as.data.frame(c(sum_a[[12]][7], sum_s[[12]][7]))

colnames(f_stats) <- c('F_STAT')

write.csv(f_stats, paste0(direc, 'results/f_stats_robust.txt'), row.names = FALSE)

# Driver behavior regressions with Month x FIPS fixed effects

a1 <- glm(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2, family = 'poisson')
a2 <- glm.nb(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2)
a3 <- lm(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2)
a4 <- ivreg(Accidents ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = ax.reg2)

a1x <- coeftest(a1, vcov = vcovCL, cluster = ~FIPS)
a2x <- coeftest(a2, vcov = vcovCL, cluster = ~FIPS)
a3x <- coeftest(a3, vcov = vcovCL, cluster = ~FIPS)
a4x <- coeftest(a4, vcov = vcovCL, cluster = ~FIPS)

s1 <- glm(Stops ~ PMX +  Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2, family = 'poisson')
s2 <- glm.nb(Stops ~ PMX +  Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2)
s3 <- lm(Stops ~ PMX + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW), data = ax.reg2)
s4 <- ivreg(Stops ~ PMX + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = ax.reg2)

s1x <- coeftest(s1, vcov = vcovCL, cluster = ~FIPS)
s2x <- coeftest(s2, vcov = vcovCL, cluster = ~FIPS)
s3x <- coeftest(s3, vcov = vcovCL, cluster = ~FIPS)
s4x <- coeftest(s4, vcov = vcovCL, cluster = ~FIPS)

write.csv(stargazer(a1, a2, a3, a4, s1, s2, s3, s4, type = 'text', omit = c('Month', 'DOW', 'FIPS')), paste0(direc, 'results/robust_unadj_2.txt'), row.names = FALSE)

write.csv(stargazer(a1x, a2x, a3x, a4x, s1x, s2x, s3x, s4x, type = 'text', omit = c('Month', 'DOW', 'FIPS')), paste0(direc, 'results/robust_2.txt'), row.names = FALSE)

# Model diagnostics for IV regressions to get first stage F-statistics

sum_a <- summary(a4, diagnostics = TRUE)
sum_s <- summary(s4, diagnostics = TRUE)

f_stats <- as.data.frame(c(sum_a[[12]][7], sum_s[[12]][7]))

colnames(f_stats) <- c('F_STAT')

write.csv(f_stats, paste0(direc, 'results/f_stats_robust_2.txt'), row.names = FALSE)

# Placebo testing

# Creating data for placebo tests

data2 <- data[,c('TICKETED', 'ARRESTED', 'SEARCHED', 'VEHICLE_SEARCHED', 'PERSON_SEARCHED',
                 'FORCE', 'PMX', 'Stops', 'REASON.FOR.STOP', 'MINOR', 'TEMP', 'Rain', 
                 'RACE', 'ETHNICITY', 'GENDER', 'ENGLISH.SPEAKING', 'RESIDENCY',
                 'AGENCY.NAME', 'JURISDICTION', 'Month', 'WEEK', 'DOW', 'Wind', 'Speed')]

data2 <- data2[which(complete.cases(data2)),]

set.seed(42024)

new.ids <- sample.int(nrow(data2), nrow(data2))

data2$TICKETED_P <- data2$TICKETED[new.ids]
data2$ARRESTED_P <- data2$ARRESTED[new.ids]
data2$SEARCHED_P <- data2$SEARCHED[new.ids]
data2$VEHICLE_SEARCHED_P <- data2$VEHICLE_SEARCHED[new.ids]
data2$PERSON_SEARCHED_P <- data2$PERSON_SEARCHED[new.ids]
data2$FORCE_P <- data2$FORCE[new.ids]

set.seed(3704558)

new.ids2 <- sample.int(nrow(data2), nrow(data2))

data2$PMX_P <- data2$PMX[new.ids2]

# Placebo tests with randomized outcomes

# Running regressions for ticketed as an outcome conditional on being stopped

ticket_iv.xxx <- ivreg(TICKETED_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xticket_iv.xxx <- coeftest(ticket_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being stopped

arrested_iv.xxx <- ivreg(ARRESTED_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                         | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xarrested_iv.xxx <- coeftest(arrested_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being searched

arrestedx_iv.xxx <- ivreg(ARRESTED_P ~ PMX + log(Stops) + log(SEARCHED_P) + factor(REASON.FOR.STOP) + MINOR
                          + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                          + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                          | . - PMX + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data2[which(data2$SEARCHED_P == 1),])

xarrestedx_iv.xxx <- coeftest(arrestedx_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for being searched in any capacity as an outcome conditional on being stopped

searched_iv.xxx <- ivreg(SEARCHED_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                         | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xsearched_iv.xxx <- coeftest(searched_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the vehicle being searched as an outcome conditional on being stopped

vehicle_iv.xxx <- ivreg(VEHICLE_SEARCHED_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                        + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                        + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                        | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xvehicle_iv.xxx <- coeftest(vehicle_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the driver being searched as an outcome conditional on being stopped

driver_iv.xxx <- ivreg(PERSON_SEARCHED_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xdriver_iv.xxx <- coeftest(driver_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being stopped

force_iv.xxx <- ivreg(FORCE_P ~ PMX + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                      + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                      + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                      | . - PMX + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xforce_iv.xxx <- coeftest(force_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being arrested

forcex_iv.xxx <- ivreg(FORCE_P ~ PMX + log(Stops) + log(ARRESTED_P) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data2[which(data2$ARRESTED_P == 1),])

xforcex_iv.xxx <- coeftest(forcex_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Saving results

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_P1.txt'), row.names = FALSE)

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_tex_P1.txt'), row.names = FALSE)

write.csv(stargazer(ticket_iv.xxx, arrested_iv.xxx, arrestedx_iv.xxx, searched_iv.xxx, vehicle_iv.xxx, driver_iv.xxx,
                    force_iv.xxx, forcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_unadj_P1.txt'), row.names = FALSE)

# Placebo tests with randomized pollution

# Running regressions for ticketed as an outcome conditional on being stopped

ticket_iv.xxx <- ivreg(TICKETED ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xticket_iv.xxx <- coeftest(ticket_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being stopped

arrested_iv.xxx <- ivreg(ARRESTED ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                         | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xarrested_iv.xxx <- coeftest(arrested_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for arrested as an outcome conditional on being searched

arrestedx_iv.xxx <- ivreg(ARRESTED ~ PMX_P + log(Stops) + log(SEARCHED_P) + factor(REASON.FOR.STOP) + MINOR
                          + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                          + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                          | . - PMX_P + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data2[which(data2$SEARCHED_P == 1),])

xarrestedx_iv.xxx <- coeftest(arrestedx_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for being searched in any capacity as an outcome conditional on being stopped

searched_iv.xxx <- ivreg(SEARCHED ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                         + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                         + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                         | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xsearched_iv.xxx <- coeftest(searched_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the vehicle being searched as an outcome conditional on being stopped

vehicle_iv.xxx <- ivreg(VEHICLE_SEARCHED ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                        + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                        + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                        | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xvehicle_iv.xxx <- coeftest(vehicle_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the driver being searched as an outcome conditional on being stopped

driver_iv.xxx <- ivreg(PERSON_SEARCHED ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xdriver_iv.xxx <- coeftest(driver_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being stopped

force_iv.xxx <- ivreg(FORCE ~ PMX_P + log(Stops) + factor(REASON.FOR.STOP) + MINOR
                      + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                      + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                      | . - PMX_P + factor(Wind)*factor(JURISDICTION) + Speed + factor(WEEK) + factor(DOW), data = data2)

xforce_iv.xxx <- coeftest(force_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Running regressions for the cop using force as an outcome conditional on being arrested

forcex_iv.xxx <- ivreg(FORCE ~ PMX_P + log(Stops) + log(ARRESTED_P) + factor(REASON.FOR.STOP) + MINOR
                       + TEMP + I(TEMP^2) + Rain + factor(RACE) + factor(ETHNICITY) + factor(GENDER)
                       + factor(ENGLISH.SPEAKING) + factor(RESIDENCY) + factor(AGENCY.NAME)*factor(Month) + factor(JURISDICTION)
                       | . - PMX_P + factor(Wind) + Speed + factor(WEEK) + factor(DOW), data = data2[which(data2$ARRESTED_P == 1),])

xforcex_iv.xxx <- coeftest(forcex_iv.xxx, vcov = vcovCL, cluster = ~AGENCY.NAME)

# Saving results

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_P2.txt'), row.names = FALSE)

write.csv(stargazer(xticket_iv.xxx, xarrested_iv.xxx, xarrestedx_iv.xxx, xsearched_iv.xxx, xvehicle_iv.xxx, xdriver_iv.xxx,
                    xforce_iv.xxx, xforcex_iv.xxx, omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_tex_P2.txt'), row.names = FALSE)

write.csv(stargazer(ticket_iv.xxx, arrested_iv.xxx, arrestedx_iv.xxx, searched_iv.xxx, vehicle_iv.xxx, driver_iv.xxx,
                    force_iv.xxx, forcex_iv.xxx, type = 'text', omit = c('AGENCY.NAME', 'JURISDICTION', 'Month')),
          paste0(direc, 'results/pm_iv_unadj_P2.txt'), row.names = FALSE)

# Figures for the paper

# Histogram - stops

ggplot(ax.reg2, aes(x = Stops)) +
  theme_bw() +
  theme(axis.line = element_line(color = 'black'),
        panel.grid.minor = element_blank(),
        panel.background = element_blank()) +
  ggtitle('Histogram for Stops per County-Day') +
  xlab('Stops') +
  ylab('Frequency') +
  geom_histogram(color = 'black', fill = 'blue4', bins = max(ax.reg2$Stops)+1) +
  theme(plot.title = element_text(hjust = 0.5)) +
  ylim(c(0, 1500))

# Histogram - accidents

ggplot(ax.reg2, aes(x = Accidents)) +
  theme_bw() +
  theme(axis.line = element_line(color = 'black'),
        panel.grid.minor = element_blank(),
        panel.background = element_blank()) +
  ggtitle('Histogram for Accidents per County-Day') +
  xlab('Accidents') +
  ylab('Frequency') +
  geom_histogram(color = 'black', fill = 'purple4', bins = max(ax.reg2$Accidents)+1) +
  theme(plot.title = element_text(hjust = 0.5)) +
  ylim(c(0, 3000))

# Leaflet - the final sample

va$GEOID <- as.integer(va$GEOID)

va$SAMPLE <- ifelse(va$GEOID %in% ax.reg2$FIPS, 1, 0)

p1 <- colorNumeric(palette = c('white', 'red4'), domain = va$SAMPLE)

leaflet(va$geometry) %>%
  addTiles() %>%
  addPolygons(weight = 1.0, smoothFactor = 1.0, opacity = 1.0, fillOpacity = va$SAMPLE, color = 'black', fillColor = p1(va$SAMPLE))

# Leaflet - high PM days per county

hpm <- c()

for (c in unique(va$GEOID)) {
  
  print(c)
  tmp <- ax.reg2 %>% filter(FIPS == c)
  hpm <- c(hpm, sum(tmp$PMX))
  
}

va$HPM <- hpm

p2 <- colorNumeric(palette = 'Reds', domain = va$HPM)

leaflet(va$geometry) %>%
  addTiles() %>%
  addPolygons(weight = 1.0, smoothFactor = 1.0, opacity = 1.0, fillOpacity = va$SAMPLE, color = 'black', fillColor = p2(va$HPM)) %>%
  addLegend(position = 'topleft', pal = p2, values = va$HPM, title = 'High PM Days', opacity = 1)

# Leaflet - agencies per county

ags <- c()

for (c in unique(va$GEOID)) {
  
  print(c)
  tmp <- data %>% filter(FIPS.x == c)
  ags <- c(ags, length(unique(tmp$AGENCY.NAME)))
  
}

va$AGS <- ags

p3 <- colorNumeric(palette = 'Blues', domain = va$AGS)

leaflet(va$geometry) %>%
  addTiles() %>%
  addPolygons(weight = 1.0, smoothFactor = 1.0, opacity = 1.0, fillOpacity = va$SAMPLE, color = 'black', fillColor = p3(va$AGS)) %>%
  addLegend(position = 'topleft', pal = p3, values = va$AGS, title = 'Agencies', opacity = 1)

# Leaflet - Accidents

dents <- c()

for (c in unique(va$GEOID)) {
  
  print(c)
  tmp <- ax.reg2 %>% filter(FIPS == c)
  ifelse(nrow(tmp > 0), dents <- c(dents, mean(tmp$Accidents, na.rm = TRUE)), dents <- c(dents, 0))
  
}

va$DENTS <- dents

p4 <- colorNumeric(palette = 'Oranges', domain = va$DENTS)

leaflet(va$geometry) %>%
  addTiles() %>%
  addPolygons(weight = 1.0, smoothFactor = 1.0, opacity = 1.0, fillOpacity = va$SAMPLE, color = 'black', fillColor = p4(va$DENTS)) %>%
  addLegend(position = 'topleft', pal = p4, values = va$DENTS, title = 'Mean Daily Accidents', opacity = 1)

# Leaflet - Stops

stop <- c()

for (c in unique(va$GEOID)) {
  
  print(c)
  tmp <- ax.reg2 %>% filter(FIPS == c)
  ifelse(nrow(tmp > 0), stop <- c(stop, mean(tmp$Stops, na.rm = TRUE)), stop <- c(stop, 0))
  
}

va$STOP <- stop

p5 <- colorNumeric(palette = 'Purples', domain = va$STOP)

leaflet(va$geometry) %>%
  addTiles() %>%
  addPolygons(weight = 1.0, smoothFactor = 1.0, opacity = 1.0, fillOpacity = va$SAMPLE, color = 'black', fillColor = p5(va$STOP)) %>%
  addLegend(position = 'topleft', pal = p5, values = va$STOP, title = 'Mean Daily Traffic Stops', opacity = 1)

# Summary statistics

data$Asian <- as.integer(data$RACE == 'Asian or Native Hawaiian or Other Pacific Islander')
data$Black <- as.integer(data$RACE == 'Black or African American')
data$Native <- as.integer(data$RACE == 'American Indian or Alaska Native')
data$White <- as.integer(data$RACE == 'White')
data$Hispanic <- as.integer(data$ETHNICITY == 'Hispanic or Latino')
data$Male <- as.integer(data$GENDER == 'Male')

yerp <- c('TICKETED', 'ARRESTED', 'SEARCHED', 'VEHICLE_SEARCHED', 'PERSON_SEARCHED', 'PMX', 'PM',
          'Asian', 'Black', 'Hispanic', 'Native', 'White', 'Male', 'TEMP', 'Rain', 'MINOR')

st <- data[,which(colnames(data) %in% yerp)]
st <- st[complete.cases(st),]
st <- st[,c(6,5,4,3,2,10,8,1,9,11,12,13,14,15,16,7)]

cn <- c('Ticketed', 'Arrested', 'Searched (Any)', 'Driver Searched', 'Vehicle Searched', 'High PM Day', 'PM (ug/m3)',
        'Temperature (F)', 'Rainy Day', 'Asian', 'Black', 'Native American', 'White', 'Hispanic', 'Male', 'Minor')

colnames(st) <- cn

datasummary_skim(st, fmt = '%.3f')

# Composition of stops analysis data prep

uniqons <- sort(unique(data$FIPS.x))
uniqdates <- sort(unique(data$Date))
uniqages <- sort(unique(data$AGENCY.NAME))

c.pm <- c()
c.wind <- c()
c.speed <- c()
c.temp <- c()
c.rain <- c()
c.mon <- c()
c.week <- c()
c.dow <- c()
c.co <- c()
c.age <- c()
c.date <- c()
c.stops <- c()
c.tv <- c()
c.ev <- c()
c.cp <- c()

for (f in uniqons) {
  
  print(f)
  tmp <- data %>% filter(FIPS.x == f)
  
  for (x in uniqages) {
    
    xtmp <- tmp %>% filter(AGENCY.NAME == x)
    
    if (nrow(xtmp) > 0) {
      
      for (d in uniqdates) {
        
        dxtmp <- xtmp %>% filter(Date == d)
        ass <- dxtmp %>% filter(REASON.FOR.STOP == 'Traffic Violation')
        butt <- dxtmp %>% filter(REASON.FOR.STOP == 'Equipment Violation')
        duke <- dxtmp %>% filter(REASON.FOR.STOP == 'Checkpoint')
        
        if (nrow(dxtmp) > 0) {
          
          c.pm <- c(c.pm, dxtmp$PMX[1])
          c.wind <- c(c.wind, dxtmp$Wind[1])
          c.speed <- c(c.speed, dxtmp$Speed[1])
          c.temp <- c(c.temp, dxtmp$TEMP[1])
          c.rain <- c(c.rain, dxtmp$Rain[1])
          c.week <- c(c.week, dxtmp$WEEK[1])
          c.mon <- c(c.mon, dxtmp$Month[1])
          c.dow <- c(c.dow, dxtmp$DOW[1])
          c.co <- c(c.co, f)
          c.age <- c(c.age, x)
          c.date <- c(c.date, d)
          c.stops <- c(c.stops, nrow(dxtmp))
          c.tv <- c(c.tv, nrow(ass) / nrow(dxtmp))
          c.ev <- c(c.ev, nrow(butt) / nrow(dxtmp))
          c.cp <- c(c.cp, nrow(duke) / nrow(dxtmp))
          
        }
        
      }
      
    }
    
  }
  
}

i.hate.naming.shit <- as.data.frame(cbind(c.pm, c.wind, c.speed, c.temp, c.rain, c.mon,
                                          c.week, c.dow, c.co, c.stops, c.tv, c.ev, c.cp))

colnames(i.hate.naming.shit) <- c('PMX', 'Wind', 'Speed', 'Temp', 'Rain', 'Month',
                                  'Week', 'DOW', 'FIPS', 'Stops', 'TV', 'EV', 'CP')

i.hate.naming.shit$Icy <- as.integer(i.hate.naming.shit$Temp < 32) * i.hate.naming.shit$Rain
i.hate.naming.shit$Wet <- i.hate.naming.shit$Rain + 2*i.hate.naming.shit$Icy
i.hate.naming.shit$Agency <- c.age
i.hate.naming.shit$Date <- c.date

i.hate.naming.shit <- i.hate.naming.shit[which(complete.cases(i.hate.naming.shit)),]

# Composition of stops analysis regressions

z1 <- ivreg(TV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) + factor(Agency) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit)
z2 <- ivreg(EV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) + factor(Agency) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit)
z3 <- ivreg(CP ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) + factor(Agency) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit)

z1x <- coeftest(z1, vcov = vcovCL, cluster = ~Agency)
z2x <- coeftest(z2, vcov = vcovCL, cluster = ~Agency)
z3x <- coeftest(z3, vcov = vcovCL, cluster = ~Agency)

z1xx <- coeftest(z1, vcov = vcovCL, cluster = ~FIPS + Date)
z2xx <- coeftest(z2, vcov = vcovCL, cluster = ~FIPS + Date)
z3xx <- coeftest(z3, vcov = vcovCL, cluster = ~FIPS + Date)

# Saving results

write.csv(stargazer(z1, z2, z3, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
          paste0(direc, 'results/composition_unadj.txt'), row.names = FALSE)

write.csv(stargazer(z1x, z1xx, z2x, z2xx, z3x, z3xx, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
          paste0(direc, 'results/composition.txt'), row.names = FALSE)

# Model diagnostics for IV regressions to get first stage F-statistics

sum_z1 <- summary(z1, diagnostics = TRUE)
sum_z2 <- summary(z2, diagnostics = TRUE)
sum_z3 <- summary(z3, diagnostics = TRUE)

zf_stats <- as.data.frame(c(sum_z1[[12]][7], sum_z2[[12]][7], sum_z3[[12]][7]))

colnames(zf_stats) <- c('F_STAT')

write.csv(zf_stats, paste0(direc, 'results/f_stats_composition.txt'), row.names = FALSE)

# Composition of stops analysis data prep #2

c.pm <- c()
c.wind <- c()
c.speed <- c()
c.temp <- c()
c.rain <- c()
c.mon <- c()
c.week <- c()
c.dow <- c()
c.co <- c()
c.date <- c()
c.stops <- c()
c.tv <- c()
c.ev <- c()
c.cp <- c()

for (f in uniqons) {
  
  print(f)
  tmp <- data %>% filter(FIPS.x == f)
  
  for (d in uniqdates) {
    
    dxtmp <- tmp %>% filter(Date == d)
    ass <- dxtmp %>% filter(REASON.FOR.STOP == 'Traffic Violation')
    butt <- dxtmp %>% filter(REASON.FOR.STOP == 'Equipment Violation')
    duke <- dxtmp %>% filter(REASON.FOR.STOP == 'Checkpoint')
    
    if (nrow(dxtmp) > 0) {
      
      c.pm <- c(c.pm, dxtmp$PMX[1])
      c.wind <- c(c.wind, dxtmp$Wind[1])
      c.speed <- c(c.speed, dxtmp$Speed[1])
      c.temp <- c(c.temp, dxtmp$TEMP[1])
      c.rain <- c(c.rain, dxtmp$Rain[1])
      c.week <- c(c.week, dxtmp$WEEK[1])
      c.mon <- c(c.mon, dxtmp$Month[1])
      c.dow <- c(c.dow, dxtmp$DOW[1])
      c.co <- c(c.co, f)
      c.date <- c(c.date, d)
      c.stops <- c(c.stops, nrow(dxtmp))
      c.tv <- c(c.tv, nrow(ass) / nrow(dxtmp))
      c.ev <- c(c.ev, nrow(butt) / nrow(dxtmp))
      c.cp <- c(c.cp, nrow(duke) / nrow(dxtmp))
      
    }
    
  }
    
}

i.hate.naming.shit.2 <- as.data.frame(cbind(c.pm, c.wind, c.speed, c.temp, c.rain, c.mon,
                                          c.week, c.dow, c.co, c.stops, c.tv, c.ev, c.cp))

colnames(i.hate.naming.shit.2) <- c('PMX', 'Wind', 'Speed', 'Temp', 'Rain', 'Month',
                                    'Week', 'DOW', 'FIPS', 'Stops', 'TV', 'EV', 'CP')

i.hate.naming.shit.2$Icy <- as.integer(i.hate.naming.shit.2$Temp < 32) * i.hate.naming.shit.2$Rain
i.hate.naming.shit.2$Wet <- i.hate.naming.shit.2$Rain + 2*i.hate.naming.shit.2$Icy
i.hate.naming.shit.2$Date <- c.date

i.hate.naming.shit.2 <- i.hate.naming.shit.2[which(complete.cases(i.hate.naming.shit.2)),]

# Composition of stops analysis regressions

z1 <- ivreg(TV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
z2 <- ivreg(EV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
z3 <- ivreg(CP ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)

zz1 <- ivreg(TV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
zz2 <- ivreg(EV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
zz3 <- ivreg(CP ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)

z1x <- coeftest(z1, vcov = vcovCL, cluster = ~FIPS)
z2x <- coeftest(z2, vcov = vcovCL, cluster = ~FIPS)
z3x <- coeftest(z3, vcov = vcovCL, cluster = ~FIPS)

zz1x <- coeftest(zz1, vcov = vcovCL, cluster = ~FIPS)
zz2x <- coeftest(zz2, vcov = vcovCL, cluster = ~FIPS)
zz3x <- coeftest(zz3, vcov = vcovCL, cluster = ~FIPS)

# Saving results

write.csv(stargazer(z1, zz1, z2, zz2, z3, zz3, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
          paste0(direc, 'results/composition_unadj_2.txt'), row.names = FALSE)

write.csv(stargazer(z1x, zz1x, z2x, zz2x, z3x, zz3x, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
          paste0(direc, 'results/composition_2.txt'), row.names = FALSE)

# Model diagnostics for IV regressions to get first stage F-statistics

sum_z1 <- summary(z1, diagnostics = TRUE)
sum_z2 <- summary(z2, diagnostics = TRUE)
sum_z3 <- summary(z3, diagnostics = TRUE)

sum_zz1 <- summary(zz1, diagnostics = TRUE)
sum_zz2 <- summary(zz2, diagnostics = TRUE)
sum_zz3 <- summary(zz3, diagnostics = TRUE)

zzf_stats <- as.data.frame(c(sum_z1[[12]][7], sum_z2[[12]][7], sum_z3[[12]][7],
                             sum_zz1[[12]][7], sum_zz2[[12]][7], sum_zz3[[12]][7]))

colnames(zzf_stats) <- c('F_STAT')

write.csv(zzf_stats, paste0(direc, 'results/f_stats_composition_2.txt'), row.names = FALSE)

# Distribution of PM observations alongside regulatory standard

ggplot(data, aes(x = PM)) +
  geom_density(fill = 'aquamarine4', alpha = 0.666, bw = 'nrd') +
  theme_bw() +
  ggtitle('Density Function for Particulate Matter (PM)') +
  ylab('Density') +
  xlab('PM (micrograms per cubic meter)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_vline(xintercept = 15) + 
  xlim(c(0,40))

ggplot(data, aes(x = PM)) +
  geom_histogram(fill = 'aquamarine4', alpha = 0.666, n = 40) +
  theme_bw() +
  ggtitle('Histogram for Particulate Matter (PM)') +
  ylab('Frequency') +
  xlab('PM (micrograms per cubic meter)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_vline(xintercept = 15) + 
  xlim(c(0,40))

# Calculate baseline probabilities and changes

dat0 <- data %>% filter(PMX == 0) %>% filter(!is.na(Wind))
dat1 <- data %>% filter(PMX == 1) %>% filter(!is.na(Wind))
dat2 <- data %>% filter(!is.na(Wind))

dat0x <- dat0 %>% filter(SEARCHED == 1)
dat1x <- dat1 %>% filter(SEARCHED == 1)
dat2x <- dat2 %>% filter(SEARCHED == 1)

col0 <- c(mean(dat0$TICKETED), mean(dat0$ARRESTED), mean(dat0x$ARRESTED),
          mean(dat0$SEARCHED), mean(dat0$VEHICLE_SEARCHED), mean(dat0$PERSON_SEARCHED))

col1 <- c(mean(dat1$TICKETED), mean(dat1$ARRESTED), mean(dat1x$ARRESTED),
          mean(dat1$SEARCHED), mean(dat1$VEHICLE_SEARCHED), mean(dat1$PERSON_SEARCHED))

col2 <- c(mean(dat2$TICKETED), mean(dat2$ARRESTED), mean(dat2x$ARRESTED),
          mean(dat2$SEARCHED), mean(dat2$VEHICLE_SEARCHED), mean(dat2$PERSON_SEARCHED))

colb <- c(-0.009, 0.003, -0.071, 0.004, 0.003, 0.003)

dat.df <- as.data.frame(cbind(col0, col1, col2, colb))

dat.df$colpct <- dat.df$colb / dat.df$col0

dat.df

# > dat.df
# col0       col1       col2   colb      colpct
# 1 0.62592255 0.63373424 0.62788265 -0.009 -0.01437878
# 2 0.01527326 0.01742058 0.01586380  0.003  0.19642170
# 3 0.44207067 0.44717995 0.44383167 -0.071 -0.16060780
# 4 0.02165373 0.02252175 0.02191816  0.004  0.18472570
# 5 0.01550812 0.01511195 0.01542759  0.003  0.19344700
# 6 0.01593871 0.01680562 0.01619752  0.003  0.18822100

# Wind speed and direction visualization for exclusion restriction

i.hate.naming.shit.2$Wind_MPH <- i.hate.naming.shit.2$Speed * 2.23693629 # Convert m/s to mi/hr

ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  theme_bw() +
  ggtitle('Density Function for Daily Mean Wind Speed') +
  ylab('Density') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  xlim(c(0,30))

ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  geom_histogram(fill = 'purple', alpha = 0.666, bins = 15) +
  theme_bw() +
  ggtitle('Histogram for Daily Mean Wind Speed') +
  ylab('Frequency') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5))

ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 0),], aes(x = Wind_MPH)) +
  geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  theme_bw() +
  ggtitle('Density Function for Daily Mean Wind Speed (0-90)') +
  ylab('Density') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  xlim(c(0,30))

ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 1),], aes(x = Wind_MPH)) +
  geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  theme_bw() +
  ggtitle('Density Function for Daily Mean Wind Speed (90-180)') +
  ylab('Density') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  xlim(c(0,30))

ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 2),], aes(x = Wind_MPH)) +
  geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  theme_bw() +
  ggtitle('Density Function for Daily Mean Wind Speed (180-270)') +
  ylab('Density') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  xlim(c(0,30))

ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 3),], aes(x = Wind_MPH)) +
  geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  theme_bw() +
  ggtitle('Density Function for Daily Mean Wind Speed (270-360)') +
  ylab('Density') +
  xlab('Daily Mean Wind Speed (miles per hour)') +
  theme(plot.title = element_text(hjust = 0.5)) +
  xlim(c(0,30))

> 
  > write.csv(stargazer(z1x, z1xx, z2x, z2xx, z3x, z3xx, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
              +           paste0(direc, 'results/composition.txt'), row.names = FALSE)

========================================================================
  Dependent variable:                    
  -----------------------------------------------------------
  
  (1)       (2)       (3)       (4)       (5)       (6)   
------------------------------------------------------------------------
  PMX            0.006     0.006    -0.006    -0.006    -0.0001   -0.0001 
(0.006)   (0.006)   (0.006)   (0.006)   (0.001)   (0.001) 

log(Stops)    -0.001    -0.001    -0.001    -0.001   0.001***  0.001*** 
  (0.003)   (0.003)   (0.003)   (0.002)  (0.0004)   (0.001) 

Temp          -0.002*  -0.002**    0.001     0.001     0.001    0.001*  
  (0.001)   (0.001)   (0.001)   (0.001)  (0.0003)  (0.0003) 

I(Temp2)      0.00001  0.00001*  -0.00001  -0.00001  -0.00000  -0.00000*
  (0.00001) (0.00001) (0.00001) (0.00001) (0.00000) (0.00000)

factor(Wet)1   0.001     0.001    -0.0003   -0.0003   -0.001   -0.001** 
  (0.002)   (0.002)   (0.002)   (0.002)   (0.001)  (0.0004) 

factor(Wet)3  -0.003    -0.003    -0.001    -0.001     0.003     0.003  
(0.010)   (0.011)   (0.009)   (0.011)   (0.003)   (0.003) 

Constant     0.799***  0.799***  0.259***  0.259***   -0.058*   -0.058  
(0.033)   (0.078)   (0.052)   (0.058)   (0.031)   (0.051) 

========================================================================
  ========================================================================
  Note:                                        *p<0.1; **p<0.05; ***p<0.01
> 
  > write.csv(stargazer(zz1x, zz2x, zz3x, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
              +           paste0(direc, 'results/composition_2.txt'), row.names = FALSE)

==========================================
  Dependent variable:     
  -----------------------------
  
  (1)       (2)       (3)   
------------------------------------------
  PMX            0.004    -0.005     0.001  
(0.006)   (0.006)   (0.001) 

log(Stops)    -0.003     0.002    0.001** 
  (0.003)   (0.003)   (0.001) 

Temp          -0.0004   -0.0001    0.001  
(0.001)   (0.001)  (0.0004) 

I(Temp2)      0.00000   0.00000  -0.00001 
(0.00001) (0.00001) (0.00000)

factor(Wet)1  -0.003     0.004   -0.001** 
  (0.003)   (0.003)  (0.0004) 

factor(Wet)3  -0.004     0.001     0.004  
(0.012)   (0.012)   (0.003) 

Constant     0.946***  0.065***   -0.011  
(0.022)   (0.017)   (0.010) 

==========================================
  ==========================================
  Note:          *p<0.1; **p<0.05; ***p<0.01
> 
  > sum_zz1 <- summary(zz1, diagnostics = TRUE)
> sum_zz2 <- summary(zz2, diagnostics = TRUE)
> sum_zz3 <- summary(zz3, diagnostics = TRUE)
> 
  > zzf_stats <- as.data.frame(c(sum_zz1[[12]][7], sum_zz2[[12]][7], sum_zz3[[12]][7]))
> 
  > colnames(zzf_stats) <- c('F_STAT')
> 
  > zzf_stats
F_STAT
1 14.65524
2 14.65524
3 14.65524
> write.csv(zzf_stats, paste0(direc, 'results/f_stats_composition_2.txt'), row.names = FALSE)
> 
  > 
  > z1 <- ivreg(TV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> z2 <- ivreg(EV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> z3 <- ivreg(CP ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month) + factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> 
  > zz1 <- ivreg(TV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> zz2 <- ivreg(EV ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> zz3 <- ivreg(CP ~ PMX + log(Stops) + Temp + I(Temp^2) + factor(Wet) + factor(Month)*factor(FIPS) + factor(DOW) | . - PMX + factor(Wind)*factor(FIPS) + Speed + factor(Week), data = i.hate.naming.shit.2)
> 
  > z1x <- coeftest(z1, vcov = vcovCL, cluster = ~FIPS)
> z2x <- coeftest(z2, vcov = vcovCL, cluster = ~FIPS)
> z3x <- coeftest(z3, vcov = vcovCL, cluster = ~FIPS)
> 
  > zz1x <- coeftest(zz1, vcov = vcovCL, cluster = ~FIPS)
> zz2x <- coeftest(zz2, vcov = vcovCL, cluster = ~FIPS)
> zz3x <- coeftest(zz3, vcov = vcovCL, cluster = ~FIPS)
> 
  > stargazer(z1x, zz1x, z2x, zz2x, z3x, zz3x, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency'))

========================================================================
  Dependent variable:                    
  -----------------------------------------------------------
  
  (1)       (2)       (3)       (4)       (5)       (6)   
------------------------------------------------------------------------
  PMX            0.004     0.004    -0.005    -0.005     0.001     0.001  
(0.006)   (0.006)   (0.006)   (0.006)   (0.001)   (0.001) 

log(Stops)    -0.003     0.001     0.002    -0.003    0.001**   0.002** 
  (0.003)   (0.003)   (0.003)   (0.003)   (0.001)   (0.001) 

Temp          -0.0004   -0.001    -0.0001   0.0005     0.001    0.0002  
(0.001)   (0.001)   (0.001)   (0.001)  (0.0004)  (0.0002) 

I(Temp2)      0.00000   0.00000   0.00000  -0.00000  -0.00001  -0.00000 
(0.00001) (0.00001) (0.00001) (0.00001) (0.00000) (0.00000)

factor(Wet)1  -0.003    -0.002     0.004     0.003   -0.001**   -0.0004 
(0.003)   (0.003)   (0.003)   (0.003)  (0.0004)  (0.0004) 

factor(Wet)3  -0.004    -0.002     0.001     0.001     0.004     0.001  
(0.012)   (0.012)   (0.012)   (0.012)   (0.003)   (0.001) 

Constant     0.946***  0.915***  0.065***  0.094***   -0.011    -0.009* 
  (0.022)   (0.015)   (0.017)   (0.014)   (0.010)   (0.004) 

========================================================================
  ========================================================================
  Note:                                        *p<0.1; **p<0.05; ***p<0.01
> write.csv(stargazer(z1, zz1, z2, zz2, z3, zz3, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
            +           paste0(direc, 'results/composition_unadj_2.txt'), row.names = FALSE)

=====================================================================================================================================
  Dependent variable:                                               
  -----------------------------------------------------------------------------------------------------------------
  TV                                    EV                                    CP                  
(1)                (2)                (3)                (4)                (5)                (6)        
-------------------------------------------------------------------------------------------------------------------------------------
  PMX                       0.004              0.004              -0.005             -0.005             0.001              0.001       
(0.007)            (0.007)            (0.007)            (0.007)            (0.002)            (0.002)      

log(Stops)              -0.003***            0.001              0.002             -0.003**           0.001***           0.002***     
  (0.001)            (0.002)            (0.001)            (0.002)            (0.0003)           (0.0004)     

Temp                     -0.0004             -0.001            -0.0001             0.0005            0.001***            0.0002      
(0.001)            (0.001)            (0.001)            (0.001)            (0.0001)           (0.0002)     

I(Temp2)                 0.00000            0.00000            0.00000            -0.00000         -0.00001***          -0.00000     
(0.00001)          (0.00001)          (0.00001)          (0.00001)          (0.00000)          (0.00000)     

factor(Wet)1              -0.003             -0.002             0.004*             0.003              -0.001            -0.0004      
(0.003)            (0.003)            (0.003)            (0.003)            (0.001)            (0.001)      

factor(Wet)3              -0.004             -0.002             0.001              0.001              0.004              0.001       
(0.010)            (0.010)            (0.009)            (0.009)            (0.002)            (0.002)      

Constant                 0.946***           0.915***           0.065***           0.094***          -0.011***            -0.009      
(0.017)            (0.031)            (0.016)            (0.030)            (0.004)            (0.007)      

-------------------------------------------------------------------------------------------------------------------------------------
  Observations              15,817             15,817             15,817             15,817             15,817             15,817      
R2                        0.180              0.248              0.184              0.254              0.068              0.124       
Adjusted R2               0.177              0.220              0.180              0.225              0.064              0.090       
Residual Std. Error 0.135 (df = 15746) 0.131 (df = 15236) 0.132 (df = 15746) 0.128 (df = 15236) 0.032 (df = 15746) 0.032 (df = 15236)
=====================================================================================================================================
  Note:                                                                                                     *p<0.1; **p<0.05; ***p<0.01
> 
  > write.csv(stargazer(z1x, zz1x, z2x, zz2x, z3x, zz3x, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency')),
              +           paste0(direc, 'results/composition_2.txt'), row.names = FALSE)

========================================================================
  Dependent variable:                    
  -----------------------------------------------------------
  
  (1)       (2)       (3)       (4)       (5)       (6)   
------------------------------------------------------------------------
  PMX            0.004     0.004    -0.005    -0.005     0.001     0.001  
(0.006)   (0.006)   (0.006)   (0.006)   (0.001)   (0.001) 

log(Stops)    -0.003     0.001     0.002    -0.003    0.001**   0.002** 
  (0.003)   (0.003)   (0.003)   (0.003)   (0.001)   (0.001) 

Temp          -0.0004   -0.001    -0.0001   0.0005     0.001    0.0002  
(0.001)   (0.001)   (0.001)   (0.001)  (0.0004)  (0.0002) 

I(Temp2)      0.00000   0.00000   0.00000  -0.00000  -0.00001  -0.00000 
(0.00001) (0.00001) (0.00001) (0.00001) (0.00000) (0.00000)

factor(Wet)1  -0.003    -0.002     0.004     0.003   -0.001**   -0.0004 
(0.003)   (0.003)   (0.003)   (0.003)  (0.0004)  (0.0004) 

factor(Wet)3  -0.004    -0.002     0.001     0.001     0.004     0.001  
(0.012)   (0.012)   (0.012)   (0.012)   (0.003)   (0.001) 

Constant     0.946***  0.915***  0.065***  0.094***   -0.011    -0.009* 
  (0.022)   (0.015)   (0.017)   (0.014)   (0.010)   (0.004) 

========================================================================
  ========================================================================
  Note:                                        *p<0.1; **p<0.05; ***p<0.01
> 
  > sum_z1 <- summary(z1, diagnostics = TRUE)
> sum_z2 <- summary(z2, diagnostics = TRUE)
> sum_z3 <- summary(z3, diagnostics = TRUE)
> 
  > sum_zz1 <- summary(zz1, diagnostics = TRUE)
> sum_zz2 <- summary(zz2, diagnostics = TRUE)
> sum_zz3 <- summary(zz3, diagnostics = TRUE)
> 
  > zzf_stats <- as.data.frame(c(sum_z1[[12]][7], sum_z2[[12]][7], sum_z3[[12]][7],
                                 +                              sum_zz1[[12]][7], sum_zz2[[12]][7], sum_zz3[[12]][7]))
> 
  > colnames(zzf_stats) <- c('F_STAT')
> 
  > write.csv(zzf_stats, paste0(direc, 'results/f_stats_composition_2.txt'), row.names = FALSE)
> 
  > zzf_stats
F_STAT
1 14.65524
2 14.65524
3 14.65524
4 14.81473
5 14.81473
6 14.81473
> nrow(i.hate.naming.shit.2)
[1] 15817
> unique(i.hate.naming.shit.2$FIPS)
[1] 51001 51003 51013 51015 51017 51025 51031 51035 51041 51047 51049 51053 51057 51059 51061
[16] 51069 51081 51085 51087 51089 51093 51095 51097 51105 51107 51109 51117 51121 51131 51135
[31] 51137 51155 51173 51177 51179 51183 51191 51195 51199 51550 51590 51650 51683 51700 51710
[46] 51770 51800 51810
> unique(i.hate.naming.shit.2$Date)
[1] "2022-01-02" "2022-01-05" "2022-01-07" "2022-01-08" "2022-01-10" "2022-01-11" "2022-01-12"
[8] "2022-01-13" "2022-01-14" "2022-01-15" "2022-01-16" "2022-01-18" "2022-01-19" "2022-01-20"
[15] "2022-01-21" "2022-01-22" "2022-01-23" "2022-01-24" "2022-01-25" "2022-01-26" "2022-01-27"
[22] "2022-01-28" "2022-01-30" "2022-01-31" "2022-02-01" "2022-02-02" "2022-02-03" "2022-02-04"
[29] "2022-02-05" "2022-02-06" "2022-02-07" "2022-02-08" "2022-02-09" "2022-02-10" "2022-02-11"
[36] "2022-02-12" "2022-02-13" "2022-02-14" "2022-02-15" "2022-02-16" "2022-02-17" "2022-02-18"
[43] "2022-02-19" "2022-02-20" "2022-02-21" "2022-02-22" "2022-02-23" "2022-02-24" "2022-02-25"
[50] "2022-02-26" "2022-02-27" "2022-02-28" "2022-03-01" "2022-03-02" "2022-03-03" "2022-03-04"
[57] "2022-03-05" "2022-03-06" "2022-03-07" "2022-03-09" "2022-03-10" "2022-03-11" "2022-03-12"
[64] "2022-03-13" "2022-03-14" "2022-03-15" "2022-03-16" "2022-03-17" "2022-03-18" "2022-03-19"
[71] "2022-03-20" "2022-03-21" "2022-03-22" "2022-03-23" "2022-03-25" "2022-03-26" "2022-03-27"
[78] "2022-03-28" "2022-03-29" "2022-03-30" "2022-03-31" "2022-04-01" "2022-04-02" "2022-04-03"
[85] "2022-04-04" "2022-04-05" "2022-04-06" "2022-04-07" "2022-04-08" "2022-04-09" "2022-04-10"
[92] "2022-04-11" "2022-04-12" "2022-04-13" "2022-04-14" "2022-04-15" "2022-04-16" "2022-04-17"
[99] "2022-04-18" "2022-04-19" "2022-04-20" "2022-04-21" "2022-04-22" "2022-04-23" "2022-04-24"
[106] "2022-04-25" "2022-04-26" "2022-04-27" "2022-04-28" "2022-04-29" "2022-04-30" "2022-05-01"
[113] "2022-05-02" "2022-05-03" "2022-05-04" "2022-05-05" "2022-05-06" "2022-05-07" "2022-05-08"
[120] "2022-05-09" "2022-05-10" "2022-05-11" "2022-05-12" "2022-05-13" "2022-05-14" "2022-05-15"
[127] "2022-05-16" "2022-05-17" "2022-05-18" "2022-05-19" "2022-05-21" "2022-05-22" "2022-05-23"
[134] "2022-05-24" "2022-05-25" "2022-05-26" "2022-05-27" "2022-05-28" "2022-05-29" "2022-05-30"
[141] "2022-05-31" "2022-06-01" "2022-06-02" "2022-06-03" "2022-06-04" "2022-06-05" "2022-06-07"
[148] "2022-06-08" "2022-06-09" "2022-06-10" "2022-06-11" "2022-06-12" "2022-06-13" "2022-06-14"
[155] "2022-06-15" "2022-06-16" "2022-06-17" "2022-06-18" "2022-06-19" "2022-06-20" "2022-06-21"
[162] "2022-06-22" "2022-06-23" "2022-06-24" "2022-06-25" "2022-06-26" "2022-06-27" "2022-06-28"
[169] "2022-06-29" "2022-06-30" "2022-07-01" "2022-07-02" "2022-07-03" "2022-07-04" "2022-07-05"
[176] "2022-07-06" "2022-07-07" "2022-07-08" "2022-07-09" "2022-07-10" "2022-07-11" "2022-07-12"
[183] "2022-07-13" "2022-07-14" "2022-07-15" "2022-07-16" "2022-07-17" "2022-07-18" "2022-07-19"
[190] "2022-07-20" "2022-07-21" "2022-07-22" "2022-07-23" "2022-07-24" "2022-07-25" "2022-07-26"
[197] "2022-07-27" "2022-07-28" "2022-07-29" "2022-07-30" "2022-07-31" "2022-08-01" "2022-08-02"
[204] "2022-08-03" "2022-08-04" "2022-08-05" "2022-08-06" "2022-08-07" "2022-08-08" "2022-08-09"
[211] "2022-08-10" "2022-08-11" "2022-08-12" "2022-08-13" "2022-08-14" "2022-08-15" "2022-08-16"
[218] "2022-08-17" "2022-08-18" "2022-08-19" "2022-08-20" "2022-08-21" "2022-08-22" "2022-08-23"
[225] "2022-08-24" "2022-08-25" "2022-08-26" "2022-08-27" "2022-08-28" "2022-08-29" "2022-08-30"
[232] "2022-08-31" "2022-09-01" "2022-09-02" "2022-09-03" "2022-09-04" "2022-09-05" "2022-09-06"
[239] "2022-09-07" "2022-09-08" "2022-09-09" "2022-09-10" "2022-09-11" "2022-09-12" "2022-09-13"
[246] "2022-09-14" "2022-09-15" "2022-09-16" "2022-09-17" "2022-09-18" "2022-09-19" "2022-09-20"
[253] "2022-09-21" "2022-09-22" "2022-09-23" "2022-09-24" "2022-09-25" "2022-09-26" "2022-09-27"
[260] "2022-09-28" "2022-09-29" "2022-09-30" "2022-10-01" "2022-10-02" "2022-10-03" "2022-10-04"
[267] "2022-10-05" "2022-10-06" "2022-10-07" "2022-10-08" "2022-10-09" "2022-10-10" "2022-10-11"
[274] "2022-10-12" "2022-10-13" "2022-10-14" "2022-10-15" "2022-10-16" "2022-10-18" "2022-10-19"
[281] "2022-10-20" "2022-10-21" "2022-10-22" "2022-10-23" "2022-10-24" "2022-10-25" "2022-10-26"
[288] "2022-10-27" "2022-10-28" "2022-10-29" "2022-10-30" "2022-10-31" "2022-11-01" "2022-11-02"
[295] "2022-11-03" "2022-11-04" "2022-11-05" "2022-11-06" "2022-11-07" "2022-11-08" "2022-11-09"
[302] "2022-11-10" "2022-11-11" "2022-11-12" "2022-11-13" "2022-11-14" "2022-11-15" "2022-11-16"
[309] "2022-11-17" "2022-11-18" "2022-11-19" "2022-11-20" "2022-11-21" "2022-11-22" "2022-11-23"
[316] "2022-11-24" "2022-11-25" "2022-11-26" "2022-11-27" "2022-11-28" "2022-11-29" "2022-11-30"
[323] "2022-12-01" "2022-12-02" "2022-12-03" "2022-12-04" "2022-12-05" "2022-12-06" "2022-12-07"
[330] "2022-12-08" "2022-12-09" "2022-12-10" "2022-12-11" "2022-12-12" "2022-12-13" "2022-12-14"
[337] "2022-12-15" "2022-12-16" "2022-12-17" "2022-12-18" "2022-12-19" "2022-12-20" "2022-12-21"
[344] "2022-12-22" "2022-12-23" "2022-12-24" "2022-12-25" "2022-12-26" "2022-12-27" "2022-12-28"
[351] "2022-12-29" "2022-12-30" "2022-12-31" "2022-01-04" "2022-01-06" "2022-01-09" "2022-01-17"
[358] "2022-01-29" "2022-03-08" "2022-03-24" "2022-05-20" "2022-06-06" "2022-10-17" "2022-01-03"
> nrow(i.hate.naming.shit.2) / unique(i.hate.naming.shit.2$Date)
Error in nrow(i.hate.naming.shit.2)/unique(i.hate.naming.shit.2$Date) : 
  non-numeric argument to binary operator

> nrow(i.hate.naming.shit.2) / length(unique(i.hate.naming.shit.2$Date))
[1] 43.4533
> stargazer(z1, z2, z3 type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency'))
Error: unexpected symbol in "stargazer(z1, z2, z3 type"

> stargazer(z1, z2, z3, type = 'text', omit = c('Month', 'FIPS', 'DOW', 'Agency'))

================================================================
  Dependent variable:      
  -------------------------------
  TV        EV         CP     
(1)       (2)        (3)    
----------------------------------------------------------------
  PMX                                0.004    -0.005      0.001   
(0.007)   (0.007)    (0.002)  

log(Stops)                       -0.003***   0.002    0.001***  
  (0.001)   (0.001)   (0.0003)  

Temp                              -0.0004   -0.0001   0.001***  
  (0.001)   (0.001)   (0.0001)  

I(Temp2)                          0.00000   0.00000  -0.00001***
  (0.00001) (0.00001)  (0.00000) 

factor(Wet)1                      -0.003    0.004*     -0.001   
(0.003)   (0.003)    (0.001)  

factor(Wet)3                      -0.004     0.001      0.004   
(0.010)   (0.009)    (0.002)  

Constant                         0.946***  0.065***   -0.011*** 
  (0.017)   (0.016)    (0.004)  

----------------------------------------------------------------
  Observations                      15,817    15,817     15,817   
R2                                 0.180     0.184      0.068   
Adjusted R2                        0.177     0.180      0.064   
Residual Std. Error (df = 15746)   0.135     0.132      0.032   
================================================================
  Note:                                *p<0.1; **p<0.05; ***p<0.01
> length(unique(i.hate.naming.shit.2$FIPS))
[1] 48
> hist(i.hate.naming.shit.2$Wind)
> hist(i.hate.naming.shit.2$Speed)
> library(noaastnr)
Error in library(noaastnr) : there is no package called ‘noaastnr’

> install.packages('noaastnr')
> xxx <- get_stations_info()
Error in get_stations_info() : 
  could not find function "get_stations_info"

> library(noaastnr)
Error in library(noaastnr) : there is no package called ‘noaastnr’

> install.packages('noaastnr')
> install.packages("noaastnr")
> library(noaastnr)
Error in library(noaastnr) : there is no package called ‘noaastnr’

> devtools::install_github("UBC-MDS/noaastnr")
Downloading GitHub repo UBC-MDS/noaastnr@HEAD
These packages have more recent versions available.
It is recommended to update all of them.
Which would you like to update?
  
  1: All                            
2: CRAN packages only             
3: None                           
4: vctrs   (0.7.3 -> 0.7.4) [CRAN]
5: stringi (1.8.7 -> 1.8.9) [CRAN]
6: purrr   (1.2.2 -> 1.3.0) [CRAN]
7: S7      (0.2.2 -> 1.0.1) [CRAN]
8: ggplot2 (4.0.3 -> 4.0.5) [CRAN]
9: curl    (7.1.0 -> 8.3.0) [CRAN]

Enter one or more numbers, or an empty line to skip updates: 1
vctrs    (0.7.3 -> 0.7.4 ) [CRAN]
stringi  (1.8.7 -> 1.8.9 ) [CRAN]
nanonext (NA    -> 1.10.4) [CRAN]
lobstr   (NA    -> 1.2.2 ) [CRAN]
mirai    (NA    -> 2.7.4 ) [CRAN]
carrier  (NA    -> 0.4.0 ) [CRAN]
purrr    (1.2.2 -> 1.3.0 ) [CRAN]
S7       (0.2.2 -> 1.0.1 ) [CRAN]
ggplot2  (4.0.3 -> 4.0.5 ) [CRAN]
curl     (7.1.0 -> 8.3.0 ) [CRAN]
Installing 10 packages: vctrs, stringi, nanonext, lobstr, mirai, carrier, purrr, S7, ggplot2, curl
Warning: package ‘ggplot2’ is in use and will not be installed
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/vctrs_0.7.4.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/stringi_1.8.9.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/nanonext_1.10.4.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/lobstr_1.2.2.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/mirai_2.7.4.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/carrier_0.4.0.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/purrr_1.3.0.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/S7_1.0.1.zip'
trying URL 'https://cran.rstudio.com/bin/windows/contrib/4.6/curl_8.3.0.zip'
package ‘vctrs’ successfully unpacked and MD5 sums checked
Warning: cannot remove prior installation of package ‘vctrs’
Warning: restored ‘vctrs’
package ‘stringi’ successfully unpacked and MD5 sums checked
Warning: cannot remove prior installation of package ‘stringi’
Warning: restored ‘stringi’
package ‘nanonext’ successfully unpacked and MD5 sums checked
package ‘lobstr’ successfully unpacked and MD5 sums checked
package ‘mirai’ successfully unpacked and MD5 sums checked
package ‘carrier’ successfully unpacked and MD5 sums checked
package ‘purrr’ successfully unpacked and MD5 sums checked
Warning: cannot remove prior installation of package ‘purrr’
Warning: restored ‘purrr’
package ‘S7’ successfully unpacked and MD5 sums checked
Warning: cannot remove prior installation of package ‘S7’
Warning: restored ‘S7’
package ‘curl’ successfully unpacked and MD5 sums checked
Warning: cannot remove prior installation of package ‘curl’
Warning: restored ‘curl’

The downloaded binary packages are in
C:\Users\macary\AppData\Local\Temp\RtmpSM6jjo\downloaded_packages
── R CMD build ──────────────────────────────────────────────────────────────────────────────────
✔  checking for file 'C:\Users\macary\AppData\Local\Temp\RtmpSM6jjo\remotes7b904d5d727e\UBC-MDS-2020-21-noaastnr-70ef5af/DESCRIPTION' (453ms)
─  preparing 'noaastnr': (2.5s)
✔  checking DESCRIPTION meta-information ... 
─  checking for LF line-endings in source and make files and shell scripts (536ms)
─  checking for empty or unneeded directories
Omitted 'LazyData' from DESCRIPTION
─  building 'noaastnr_0.3.1.tar.gz'

* installing *source* package 'noaastnr' ...
** this is package 'noaastnr' version '0.3.1'
** using staged installation
** R
** byte-compile and prepare package for lazy loading
** help
*** installing help indices
** building package indices
** installing vignettes
** testing if installed package can be loaded from temporary location
** testing if installed package can be loaded from final location
** testing if installed package keeps a record of temporary installation path
* DONE (noaastnr)

> library(noaastnr)
> xxx <- get_stations_info()
trying URL 'ftp://ftp.ncei.noaa.gov/pub/data/noaa/isd-history.txt'
Content type 'unknown' length 2967101 bytes (2.8 MB)
> xxx <- xxx[which(xxx$state == 'VA'),]
> xxx$end_year <- substr(xxx$end, 1, 4)
> xxx <- xxx[which(xxx$end_year >= 2022),]
> 
  > xxx
# A tibble: 64 × 12
usaf   wban  station_name country state call  latitude longitude elevation start              
<chr>  <chr> <chr>        <chr>   <chr> <chr> <chr>    <chr>     <chr>     <dttm>             
  1 720278 03704 EMPORIA-GRE… US      VA    KEMV  +36.687  -077.483  +0038.7   2006-01-01 00:00:00
2 720285 03734 MIDDLE PENI… US      VA    KFYJ  +37.521  -076.765  +0007.3   2006-01-01 00:00:00
3 720297 03730 WILLIAMSBUR… US      VA    KJGG  +37.239  -076.716  +0014.9   2006-01-01 00:00:00
4 720317 03735 STAFFORD RE… US      VA    KRMN  +38.398  -077.456  +0064.6   2006-01-01 00:00:00
5 720498 00153 CHESTERFIEL… US      VA    KFCI  +37.400  -077.517  +0072.2   2010-05-17 00:00:00
6 720499 00154 HAMPTON ROA… US      VA    KPVG  +36.783  -076.450  +0007.0   2011-05-03 00:00:00
7 720501 00155 TAPPAHANNOC… US      VA    KXSA  +37.850  -076.883  +0041.2   2009-01-01 00:00:00
8 720768 00274 LEE COUNTY … US      VA    K0VG  +36.654  -083.218  +0430.1   2010-09-21 00:00:00
9 720777 99999 LAWRENCEVIL… US      VA    KLVL  +36.773  -077.794  +0100.3   2014-06-25 00:00:00
10 722167 03718 ORANGE COUN… US      VA    KOMH  +38.247  -078.046  +0143.0   2006-01-01 00:00:00
# ℹ 54 more rows
# ℹ 2 more variables: end <dttm>, end_year <chr>
# ℹ Use `print(n = ...)` to see more rows
> weather_data <- as.data.frame(NULL)
> 
  > for (i in 1:5) {
    +     
      +     s <- paste(xxx$usaf[i], xxx$wban[i], sep = '-')
      +     print(s)
      +     tmp <- get_weather_data(s, 2022)
      +     tmp$latitude <- rep(xxx$latitude[i], nrow(tmp))
      +     tmp$longitude <- rep(xxx$longitude[i], nrow(tmp))
      +     weather_data <- rbind(weather_data, tmp)
      +     
        + }
[1] "720278-03704"
[1] "720285-03734"
[1] "720297-03730"
[1] "720317-03735"
[1] "720498-00153"
> 
  > weather_data
# A tibble: 99,257 × 8
stn          datetime            air_temp atm_press wind_spd wind_dir latitude longitude
<chr>        <dttm>                 <dbl>     <dbl>    <dbl>    <dbl> <chr>    <chr>    
  1 720278-03704 2022-01-01 00:15:00      130        NA      2.1      120 +36.687  -077.483 
2 720278-03704 2022-01-01 00:35:00      130        NA      1.5      120 +36.687  -077.483 
3 720278-03704 2022-01-01 00:55:00      129        NA      1.5      120 +36.687  -077.483 
4 720278-03704 2022-01-01 01:15:00      128        NA      1.5      120 +36.687  -077.483 
5 720278-03704 2022-01-01 01:35:00      127        NA      2.1      110 +36.687  -077.483 
6 720278-03704 2022-01-01 01:55:00      127        NA      0         NA +36.687  -077.483 
7 720278-03704 2022-01-01 02:15:00      130        NA      1.5       90 +36.687  -077.483 
8 720278-03704 2022-01-01 02:35:00      131        NA      0         NA +36.687  -077.483 
9 720278-03704 2022-01-01 02:55:00      131        NA      2.1      140 +36.687  -077.483 
10 720278-03704 2022-01-01 03:15:00      134        NA      2.6      130 +36.687  -077.483 
# ℹ 99,247 more rows
# ℹ Use `print(n = ...)` to see more rows
> ?noaastnr
No documentation for ‘noaastnr’ in specified packages and libraries:
  you could try ‘??noaastnr’
> data$Wind
[1] NA  2 NA  2  2  2 NA NA  2  2 NA NA NA NA NA  2  2 NA NA NA NA NA NA  2 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  2 NA NA  2  2 NA NA  2 NA  2  2 NA  2  2  2 NA  2  2 NA  2  2  2  2 NA NA
[91]  2 NA NA  2 NA NA NA  2 NA NA  2  2 NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[121]  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  1  2  1  1  1 NA  2  2  1  2  2
[151]  2  2 NA  2  2 NA NA  2  2 NA  2  2  2  2  2  2  2  2  2 NA NA NA NA  2  2  2  2  2  2  2
[181] NA  2  2  2  1 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  1  1  1  2  2 NA  2  2  2  2  2  2  2  2 NA NA  2  1  2  2  2  2  2 NA  2  2
[241] NA NA NA NA NA NA NA NA NA NA  2  2 NA  1  2 NA  2  2 NA  2  1  2  2  1  1  2  2 NA NA  2
[271] NA  2  2  2  1 NA  1  2  1  1  2  1  2  1  1  2  1  1  1  1  1  1  1  1 NA  2 NA  2  2  2
[301]  2  2  2  2  2  2  2  2  2  2  1  1  1  1  1  1  1  1  1  1 NA  2 NA NA NA NA NA NA NA NA
[331]  1 NA NA  2 NA  2 NA NA  2  2  2  2  2  2 NA NA  1 NA NA  1  1 NA NA NA  1 NA NA NA NA  1
[361]  1 NA NA NA  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  1  1  1  1  2  2  1  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  2  2  1 NA  1  1  1 NA  1  2
[421] NA  2 NA  2 NA NA  1 NA NA NA  2 NA NA  2 NA  2  2  2  2  2  2  2 NA NA NA NA NA NA  2  2
[451]  2 NA  1 NA  2 NA NA NA NA  2  2  2  2 NA  2  2 NA NA  2  2  2  2  2  2  2  2 NA NA  2  2
[481]  2 NA  2 NA NA NA NA NA  2  2  2  2  2  2  2  2  2 NA  2 NA NA  2 NA NA NA NA  1 NA  2 NA
[511]  2  2 NA NA  2  2 NA  2  2 NA  2  2  2  2  2  2  2  2 NA  2  2  2  2 NA NA NA  2  1 NA NA
[541]  2 NA  2 NA NA NA  2 NA  2 NA NA  2  2  2 NA NA  2 NA  2  2  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  1  2  2 NA NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[601]  2  2  2  2  2 NA  2 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  2  2  2  2  2  2
[631]  2  2  2  2  2  2 NA NA NA NA NA NA NA  2  2 NA NA  2  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  2 NA  2 NA  2  2  2 NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA NA  2 NA  2  2 NA  2  2 NA  2  2  2
[721] NA NA NA NA NA  2 NA NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA  2 NA  1 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2  2  2  2
[781]  2  2 NA  2  2  2 NA  2  2  2  2 NA NA NA NA  2 NA NA NA NA NA  2 NA  2  2  2  2  1 NA  2
[811] NA NA NA NA NA  2  2  2 NA  2  2  2 NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2 NA  2
[841]  2  2  2  2  2  2 NA  1 NA  2  1 NA NA  2  2  2  2 NA NA NA NA NA NA NA NA  2 NA NA  2  2
[871] NA NA  2  2 NA  2 NA  2  2  2 NA NA NA NA NA  2 NA  2  2  2  2  2  2  2 NA  2 NA NA NA NA
[901]  2  2 NA NA  2  2 NA NA  2 NA NA NA NA NA NA NA NA  2  2  2  2 NA  2 NA NA NA NA NA NA  2
[931]  2 NA NA  2  2  2  2  2  2  2  2  2 NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2
[961]  2 NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2 NA NA NA NA NA  2
[991]  2  2 NA  2 NA NA  2 NA  2  2
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$Wind_MPH <- data$Wind * 2.23693629 # Convert m/s to mi/hr
> hist(data$Wind_MPH)
> hist(data$WDSP)
> i.hate.naming.shit.2$Wind_MPH <- i.hate.naming.shit.2$Wind * 2.23693629 # Convert m/s to mi/hr
> hist(i.hate.naming.shit.2$WDSP)
Error in hist.default(i.hate.naming.shit.2$WDSP) : 'x' must be numeric

> hist(i.hate.naming.shit.2$Wind_MPH)
> data$Wind
[1] NA  2 NA  2  2  2 NA NA  2  2 NA NA NA NA NA  2  2 NA NA NA NA NA NA  2 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  2 NA NA  2  2 NA NA  2 NA  2  2 NA  2  2  2 NA  2  2 NA  2  2  2  2 NA NA
[91]  2 NA NA  2 NA NA NA  2 NA NA  2  2 NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[121]  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  1  2  1  1  1 NA  2  2  1  2  2
[151]  2  2 NA  2  2 NA NA  2  2 NA  2  2  2  2  2  2  2  2  2 NA NA NA NA  2  2  2  2  2  2  2
[181] NA  2  2  2  1 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  1  1  1  2  2 NA  2  2  2  2  2  2  2  2 NA NA  2  1  2  2  2  2  2 NA  2  2
[241] NA NA NA NA NA NA NA NA NA NA  2  2 NA  1  2 NA  2  2 NA  2  1  2  2  1  1  2  2 NA NA  2
[271] NA  2  2  2  1 NA  1  2  1  1  2  1  2  1  1  2  1  1  1  1  1  1  1  1 NA  2 NA  2  2  2
[301]  2  2  2  2  2  2  2  2  2  2  1  1  1  1  1  1  1  1  1  1 NA  2 NA NA NA NA NA NA NA NA
[331]  1 NA NA  2 NA  2 NA NA  2  2  2  2  2  2 NA NA  1 NA NA  1  1 NA NA NA  1 NA NA NA NA  1
[361]  1 NA NA NA  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  1  1  1  1  2  2  1  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  2  2  1 NA  1  1  1 NA  1  2
[421] NA  2 NA  2 NA NA  1 NA NA NA  2 NA NA  2 NA  2  2  2  2  2  2  2 NA NA NA NA NA NA  2  2
[451]  2 NA  1 NA  2 NA NA NA NA  2  2  2  2 NA  2  2 NA NA  2  2  2  2  2  2  2  2 NA NA  2  2
[481]  2 NA  2 NA NA NA NA NA  2  2  2  2  2  2  2  2  2 NA  2 NA NA  2 NA NA NA NA  1 NA  2 NA
[511]  2  2 NA NA  2  2 NA  2  2 NA  2  2  2  2  2  2  2  2 NA  2  2  2  2 NA NA NA  2  1 NA NA
[541]  2 NA  2 NA NA NA  2 NA  2 NA NA  2  2  2 NA NA  2 NA  2  2  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  1  2  2 NA NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[601]  2  2  2  2  2 NA  2 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  2  2  2  2  2  2
[631]  2  2  2  2  2  2 NA NA NA NA NA NA NA  2  2 NA NA  2  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  2 NA  2 NA  2  2  2 NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA NA  2 NA  2  2 NA  2  2 NA  2  2  2
[721] NA NA NA NA NA  2 NA NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA  2 NA  1 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2  2  2  2
[781]  2  2 NA  2  2  2 NA  2  2  2  2 NA NA NA NA  2 NA NA NA NA NA  2 NA  2  2  2  2  1 NA  2
[811] NA NA NA NA NA  2  2  2 NA  2  2  2 NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2 NA  2
[841]  2  2  2  2  2  2 NA  1 NA  2  1 NA NA  2  2  2  2 NA NA NA NA NA NA NA NA  2 NA NA  2  2
[871] NA NA  2  2 NA  2 NA  2  2  2 NA NA NA NA NA  2 NA  2  2  2  2  2  2  2 NA  2 NA NA NA NA
[901]  2  2 NA NA  2  2 NA NA  2 NA NA NA NA NA NA NA NA  2  2  2  2 NA  2 NA NA NA NA NA NA  2
[931]  2 NA NA  2  2  2  2  2  2  2  2  2 NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2
[961]  2 NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2 NA NA NA NA NA  2
[991]  2  2 NA  2 NA NA  2 NA  2  2
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$WDSP
[1]    NA  16.2    NA   5.9  16.2   7.6    NA    NA   5.9   7.6    NA    NA    NA    NA    NA
[16]   1.9   4.2    NA    NA    NA    NA    NA    NA   6.2    NA    NA    NA    NA    NA    NA
[31]    NA    NA    NA    NA    NA    NA    NA    NA   4.2   4.2   4.2   4.2   4.2   4.2   4.2
[46]   4.2    NA    NA    NA   2.6    NA    NA    NA    NA   2.6   4.0   2.6   2.6   2.6   4.0
[61]    NA   2.6   4.0    NA    NA   6.9    NA    NA   5.9   4.0    NA    NA   2.6    NA   2.6
[76]   4.0    NA   4.0   4.5   4.6    NA   4.5   4.5    NA   6.9   6.2   4.5   4.5    NA  10.6
[91]   7.9    NA    NA  16.2  10.6    NA  10.6  16.2    NA    NA   5.9   5.9    NA    NA    NA
[106]   4.6   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[121]   6.7   6.7   6.7   6.7   6.9   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[136]   6.7   6.7   6.7   6.7   3.9   4.6   3.9   3.9   3.9    NA   4.7   4.7   3.9   6.7   6.7
[151]   6.7   6.7    NA   6.7   6.7    NA    NA   6.7   6.7    NA   6.7   5.9   5.9   5.9   5.9
[166]   5.9   5.9   5.9   5.9    NA    NA    NA    NA   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[181]    NA   6.7   6.7   6.7   3.8   1.8    NA    NA    NA    NA    NA    NA    NA    NA    NA
[196]    NA    NA    NA   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2
[211]   4.2   4.2   4.2   4.2 999.9 999.9 999.9   4.6   6.7    NA   6.2   6.2   6.2   1.9   5.9
[226]   8.5   6.2   0.0    NA    NA  10.2   9.3  10.2  10.2   9.9   9.9   9.9   1.8   9.9   0.0
[241]   1.8    NA    NA    NA    NA    NA    NA    NA   1.8    NA   5.9   0.0    NA   2.1   0.0
[256]    NA   9.9   6.2    NA   4.0   5.0   4.0   8.2   9.3   9.3   6.2   4.2    NA    NA   3.1
[271]    NA   8.2   9.9   8.2   5.0    NA   9.3   6.2   9.3   5.0   6.2   9.3   6.2   5.0   5.0
[286]   8.5   3.9   3.9   3.9   3.9   3.9   3.9   3.9   3.9    NA   4.0    NA   4.0  10.2  10.2
[301]  10.2  10.2  10.2  10.2  10.2  10.2  10.2  10.2   4.0   4.0   3.9   3.9   3.9   3.9   3.9
[316]   3.9   3.9   3.9   3.9   3.9    NA   4.0    NA    NA    NA    NA    NA    NA    NA    NA
[331]   7.9    NA    NA   6.2    NA   2.2    NA    NA   2.2   2.2   4.0   4.0   4.2   4.2    NA
[346]    NA   1.9    NA    NA   1.9   1.9    NA    NA    NA   1.9    NA    NA    NA    NA   1.9
[361]   1.9    NA    NA    NA   0.0   0.0    NA   2.2   2.2   0.0   0.0   0.0   0.0   0.0   0.0
[376]   0.0   0.0   0.0   3.9   3.9   3.9   3.9   0.0   0.0   3.9   0.0   0.0   0.0   0.0   0.0
[391]    NA    NA   4.2   4.2   4.2    NA   4.7   4.2   4.2   4.2   4.7    NA   4.2    NA    NA
[406]    NA    NA   4.7    NA    NA   9.9   9.9   5.0    NA   7.9   5.0   7.9    NA   7.9   6.2
[421]    NA   6.2    NA   4.7    NA    NA   1.9    NA    NA    NA   2.2    NA    NA   2.2    NA
[436]   4.0   6.2   6.2   6.2   6.2   6.2   6.2    NA    NA    NA    NA    NA    NA   5.9   5.9
[451]   5.9    NA   1.9    NA   2.2    NA    NA    NA    NA   4.7   6.7   4.2   5.9    NA   4.7
[466]   4.2    NA    NA   6.7   0.0   4.6   8.5  16.2   4.6   4.6   8.5    NA    NA  16.2   8.2
[481]  10.2   1.8   5.9    NA    NA    NA    NA    NA   5.9   5.9   5.9   4.6   4.6   4.6   5.9
[496]   5.9   6.2    NA   6.4    NA    NA   2.6    NA    NA    NA    NA   9.3    NA  10.2    NA
[511]   4.6   1.9    NA   1.8   7.9   2.2    NA   2.2   2.2    NA  16.2   2.2   2.2   2.2   5.9
[526]  16.2   7.9   5.9    NA   5.9  16.2   5.9   6.2    NA    NA    NA   5.9   3.8    NA    NA
[541]   6.4    NA   5.9    NA    NA    NA  16.2    NA   2.6    NA    NA   4.7   2.6   2.0    NA
[556]    NA   1.0    NA   6.4   6.4   2.0    NA   5.0   2.7   2.7   2.7   2.7   2.7   2.7   2.7
[571]   2.7   2.7    NA    NA   4.5   3.2   5.3    NA    NA   2.7   2.7   5.9    NA   6.0  10.7
[586]   7.6   7.6   7.6   2.7   6.0   8.2   6.0   6.0   6.0   6.0   6.0   6.0   6.0   8.2   6.0
[601]   8.2   2.7   7.6   4.8   6.4    NA   6.4    NA    NA   5.0   2.6    NA   3.4    NA   3.4
[616]   7.2   7.2   7.2   7.2   7.2   3.4   7.2    NA    NA   1.0   1.0   1.0   1.0   1.0   6.4
[631]   1.0   1.0   1.0   1.0   7.6   7.6    NA    NA    NA    NA    NA    NA    NA   3.2   3.2
[646]    NA    NA   5.0   3.2    NA    NA    NA    NA    NA    NA    NA   3.2   3.2    NA    NA
[661]    NA    NA    NA   2.0    NA    NA   2.0   4.7   5.0   2.6    NA   4.7   5.0   5.0    NA
[676]    NA    NA   5.0    NA    NA    NA   5.0    NA    NA    NA    NA    NA   3.2    NA    NA
[691]   5.0   5.0   7.6   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0
[706]   1.0   7.6    NA   5.0   4.7    NA   5.0   2.6    NA   2.0   2.0    NA   5.0   5.0   5.0
[721]    NA    NA    NA    NA    NA   6.0    NA    NA    NA    NA   5.0    NA    NA    NA    NA
[736]    NA    NA    NA    NA    NA   3.9    NA    NA   5.0    NA   4.5    NA    NA    NA    NA
[751]    NA    NA    NA    NA    NA    NA    NA    NA   3.9   3.9   4.8   4.8   4.8   4.8   4.8
[766]   4.8   5.0   4.8   4.8   4.8   4.8   4.8   4.8   4.8    NA   5.0   4.8   4.8   6.0   6.0
[781]   3.9   3.9    NA   3.9   5.0   3.9    NA   3.9   5.7   3.9   3.9    NA    NA    NA    NA
[796]   5.0    NA    NA    NA    NA    NA   3.9    NA 999.9   5.0   3.9   3.9   4.5    NA   6.0
[811]    NA    NA    NA    NA    NA   3.2   3.2   3.2    NA   6.0   6.0   6.0    NA    NA    NA
[826]    NA    NA    NA    NA    NA    NA    NA   2.0   6.0   6.0   6.0   6.0   6.0    NA   6.0
[841]   6.0   6.0   6.0   6.0   6.0   3.2    NA   4.5    NA   3.2   4.5    NA    NA   4.8   1.0
[856]   1.0   8.2    NA    NA    NA    NA    NA    NA    NA    NA   4.8    NA    NA  10.7  10.7
[871]    NA    NA   4.8  10.7    NA   6.4    NA   7.6   6.9   5.2    NA    NA    NA    NA    NA
[886]   6.0    NA   6.0   4.8   4.8   4.8   6.0   6.0  10.7    NA   6.0    NA    NA    NA    NA
[901]   6.9   6.4    NA    NA   4.8   1.0    NA    NA   2.0    NA    NA    NA    NA    NA    NA
[916]    NA    NA  10.7   5.0   5.0   3.9    NA   3.9    NA    NA    NA    NA    NA    NA 999.9
[931] 999.9   9.9    NA   5.2 999.9 999.9 999.9 999.9 999.9 999.9 999.9 999.9    NA 999.9 999.9
[946] 999.9    NA   9.0   9.0  12.7   7.2   9.0  12.7  10.1   9.0   9.0   9.0   9.0   9.0   9.0
[961]   6.4    NA    NA   6.6   8.1   9.0   9.0   9.0   9.0  12.7   6.4  10.0   6.6   6.4   6.4
[976]   6.4  13.0  10.0  10.1  12.7   8.1    NA   6.4   9.0    NA    NA    NA    NA    NA   4.8
[991]   4.8   4.8    NA   4.8    NA    NA   9.0    NA   9.0   9.0
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$Speed
[1] NA  8 NA  6  8  4 NA NA  5  4 NA NA NA NA NA  2  2 NA NA NA NA NA NA  3 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  3 NA NA  6  2 NA NA  2 NA  2  2 NA  2  1  2 NA  1  1 NA  3  3  1  1 NA NA
[91]  6 NA NA  8 NA NA NA  8 NA NA  6  6 NA NA NA  2  3  3  3  3  3  3  3  3  3  3  3  3  3  3
[121]  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  2  2  2  2  2 NA  2  2  2  3  3
[151]  3  3 NA  3  3 NA NA  3  3 NA  3  6  6  6  6  6  6  6  6 NA NA NA NA  3  3  3  3  3  3  3
[181] NA  3  3  3  2 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  3  3  3  2  3 NA  3  3  3  2  6  4  3  2 NA NA  4  4  4  4  4  4  4 NA  4  2
[241] NA NA NA NA NA NA NA NA NA NA  6  2 NA  2  2 NA  4  3 NA  3  3  3  3  4  4  3  2 NA NA  3
[271] NA  3  4  3  3 NA  4  3  4  3  3  4  3  3  3  4  2  2  2  2  2  2  2  2 NA  2 NA  2  4  4
[301]  4  4  4  4  4  4  4  4  2  2  2  2  2  2  2  2  2  2  2  2 NA  2 NA NA NA NA NA NA NA NA
[331]  3 NA NA  3 NA  3 NA NA  3  3  2  2  2  2 NA NA  2 NA NA  2  2 NA NA NA  2 NA NA NA NA  2
[361]  2 NA NA NA  2  2 NA  3  3  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  4  4  3 NA  3  3  3 NA  3  3
[421] NA  3 NA  2 NA NA  2 NA NA NA  3 NA NA  3 NA  2  3  3  3  3  3  3 NA NA NA NA NA NA  6  6
[451]  6 NA  2 NA  3 NA NA NA NA  2  3  2  6 NA  2  2 NA NA  3  2  2  4  8  2  2  4 NA NA  8  3
[481]  4 NA  6 NA NA NA NA NA  6  6  6  2  2  2  6  6  3 NA  6 NA NA  2 NA NA NA NA  4 NA  4 NA
[511]  2  2 NA NA  6  3 NA  3  3 NA  8  3  3  3  5  8  6  6 NA  6  8  5  3 NA NA NA  5  2 NA NA
[541]  6 NA  5 NA NA NA  8 NA  2 NA NA  3  2  2 NA NA  3 NA  3  3  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  3  2  3 NA NA  2  2  3 NA  3  4  3  3  3  2  3  4  3  3  3  3  3  3  3  4  3
[601]  4  2  3  3  3 NA  3 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  3  3  3  3  3  3
[631]  3  3  3  3  3  3 NA NA NA NA NA NA NA  2  2 NA NA  3  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  3 NA  2 NA  3  3  3 NA NA NA  3 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA NA  3 NA  3  2 NA  2  2 NA  3  3  3
[721] NA NA NA NA NA  3 NA NA NA NA  3 NA NA NA NA NA NA NA NA NA  3 NA NA  3 NA  3 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA  3  3  3  3  3
[781]  3  3 NA  3  3  3 NA  3  3  3  3 NA NA NA NA  3 NA NA NA NA NA  3 NA  5  3  3  3  3 NA  3
[811] NA NA NA NA NA  2  2  2 NA  3  3  3 NA NA NA NA NA NA NA NA NA NA  2  3  3  3  3  3 NA  3
[841]  3  3  3  3  3  2 NA  3 NA  2  3 NA NA  3  3  3  4 NA NA NA NA NA NA NA NA  3 NA NA  4  4
[871] NA NA  3  4 NA  3 NA  3  3  2 NA NA NA NA NA  3 NA  3  3  3  3  3  3  4 NA  3 NA NA NA NA
[901]  3  3 NA NA  3  3 NA NA  2 NA NA NA NA NA NA NA NA  4  3  3  3 NA  3 NA NA NA NA NA NA  5
[931]  5 NA NA  2  5  5  5  5  5  5  5  5 NA  5  5  5 NA  4  4  5  4  4  5  4  4  4  4  4  4  4
[961]  3 NA NA  3  4  4  4  4  4  5  3  7  3  3  3  3  6  7  4  5  4 NA  3  4 NA NA NA NA NA  3
[991]  3  3 NA  3 NA NA  4 NA  4  4
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> hist(data$Speed)
> data$Speed
[1] NA  8 NA  6  8  4 NA NA  5  4 NA NA NA NA NA  2  2 NA NA NA NA NA NA  3 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  3 NA NA  6  2 NA NA  2 NA  2  2 NA  2  1  2 NA  1  1 NA  3  3  1  1 NA NA
[91]  6 NA NA  8 NA NA NA  8 NA NA  6  6 NA NA NA  2  3  3  3  3  3  3  3  3  3  3  3  3  3  3
[121]  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  2  2  2  2  2 NA  2  2  2  3  3
[151]  3  3 NA  3  3 NA NA  3  3 NA  3  6  6  6  6  6  6  6  6 NA NA NA NA  3  3  3  3  3  3  3
[181] NA  3  3  3  2 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  3  3  3  2  3 NA  3  3  3  2  6  4  3  2 NA NA  4  4  4  4  4  4  4 NA  4  2
[241] NA NA NA NA NA NA NA NA NA NA  6  2 NA  2  2 NA  4  3 NA  3  3  3  3  4  4  3  2 NA NA  3
[271] NA  3  4  3  3 NA  4  3  4  3  3  4  3  3  3  4  2  2  2  2  2  2  2  2 NA  2 NA  2  4  4
[301]  4  4  4  4  4  4  4  4  2  2  2  2  2  2  2  2  2  2  2  2 NA  2 NA NA NA NA NA NA NA NA
[331]  3 NA NA  3 NA  3 NA NA  3  3  2  2  2  2 NA NA  2 NA NA  2  2 NA NA NA  2 NA NA NA NA  2
[361]  2 NA NA NA  2  2 NA  3  3  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  4  4  3 NA  3  3  3 NA  3  3
[421] NA  3 NA  2 NA NA  2 NA NA NA  3 NA NA  3 NA  2  3  3  3  3  3  3 NA NA NA NA NA NA  6  6
[451]  6 NA  2 NA  3 NA NA NA NA  2  3  2  6 NA  2  2 NA NA  3  2  2  4  8  2  2  4 NA NA  8  3
[481]  4 NA  6 NA NA NA NA NA  6  6  6  2  2  2  6  6  3 NA  6 NA NA  2 NA NA NA NA  4 NA  4 NA
[511]  2  2 NA NA  6  3 NA  3  3 NA  8  3  3  3  5  8  6  6 NA  6  8  5  3 NA NA NA  5  2 NA NA
[541]  6 NA  5 NA NA NA  8 NA  2 NA NA  3  2  2 NA NA  3 NA  3  3  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  3  2  3 NA NA  2  2  3 NA  3  4  3  3  3  2  3  4  3  3  3  3  3  3  3  4  3
[601]  4  2  3  3  3 NA  3 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  3  3  3  3  3  3
[631]  3  3  3  3  3  3 NA NA NA NA NA NA NA  2  2 NA NA  3  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  3 NA  2 NA  3  3  3 NA NA NA  3 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA NA  3 NA  3  2 NA  2  2 NA  3  3  3
[721] NA NA NA NA NA  3 NA NA NA NA  3 NA NA NA NA NA NA NA NA NA  3 NA NA  3 NA  3 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA  3  3  3  3  3
[781]  3  3 NA  3  3  3 NA  3  3  3  3 NA NA NA NA  3 NA NA NA NA NA  3 NA  5  3  3  3  3 NA  3
[811] NA NA NA NA NA  2  2  2 NA  3  3  3 NA NA NA NA NA NA NA NA NA NA  2  3  3  3  3  3 NA  3
[841]  3  3  3  3  3  2 NA  3 NA  2  3 NA NA  3  3  3  4 NA NA NA NA NA NA NA NA  3 NA NA  4  4
[871] NA NA  3  4 NA  3 NA  3  3  2 NA NA NA NA NA  3 NA  3  3  3  3  3  3  4 NA  3 NA NA NA NA
[901]  3  3 NA NA  3  3 NA NA  2 NA NA NA NA NA NA NA NA  4  3  3  3 NA  3 NA NA NA NA NA NA  5
[931]  5 NA NA  2  5  5  5  5  5  5  5  5 NA  5  5  5 NA  4  4  5  4  4  5  4  4  4  4  4  4  4
[961]  3 NA NA  3  4  4  4  4  4  5  3  7  3  3  3  3  6  7  4  5  4 NA  3  4 NA NA NA NA NA  3
[991]  3  3 NA  3 NA NA  4 NA  4  4
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$Wind
[1] NA  2 NA  2  2  2 NA NA  2  2 NA NA NA NA NA  2  2 NA NA NA NA NA NA  2 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  2 NA NA  2  2 NA NA  2 NA  2  2 NA  2  2  2 NA  2  2 NA  2  2  2  2 NA NA
[91]  2 NA NA  2 NA NA NA  2 NA NA  2  2 NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[121]  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  1  2  1  1  1 NA  2  2  1  2  2
[151]  2  2 NA  2  2 NA NA  2  2 NA  2  2  2  2  2  2  2  2  2 NA NA NA NA  2  2  2  2  2  2  2
[181] NA  2  2  2  1 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  1  1  1  2  2 NA  2  2  2  2  2  2  2  2 NA NA  2  1  2  2  2  2  2 NA  2  2
[241] NA NA NA NA NA NA NA NA NA NA  2  2 NA  1  2 NA  2  2 NA  2  1  2  2  1  1  2  2 NA NA  2
[271] NA  2  2  2  1 NA  1  2  1  1  2  1  2  1  1  2  1  1  1  1  1  1  1  1 NA  2 NA  2  2  2
[301]  2  2  2  2  2  2  2  2  2  2  1  1  1  1  1  1  1  1  1  1 NA  2 NA NA NA NA NA NA NA NA
[331]  1 NA NA  2 NA  2 NA NA  2  2  2  2  2  2 NA NA  1 NA NA  1  1 NA NA NA  1 NA NA NA NA  1
[361]  1 NA NA NA  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  1  1  1  1  2  2  1  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  2  2  1 NA  1  1  1 NA  1  2
[421] NA  2 NA  2 NA NA  1 NA NA NA  2 NA NA  2 NA  2  2  2  2  2  2  2 NA NA NA NA NA NA  2  2
[451]  2 NA  1 NA  2 NA NA NA NA  2  2  2  2 NA  2  2 NA NA  2  2  2  2  2  2  2  2 NA NA  2  2
[481]  2 NA  2 NA NA NA NA NA  2  2  2  2  2  2  2  2  2 NA  2 NA NA  2 NA NA NA NA  1 NA  2 NA
[511]  2  2 NA NA  2  2 NA  2  2 NA  2  2  2  2  2  2  2  2 NA  2  2  2  2 NA NA NA  2  1 NA NA
[541]  2 NA  2 NA NA NA  2 NA  2 NA NA  2  2  2 NA NA  2 NA  2  2  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  1  2  2 NA NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[601]  2  2  2  2  2 NA  2 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  2  2  2  2  2  2
[631]  2  2  2  2  2  2 NA NA NA NA NA NA NA  2  2 NA NA  2  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  2 NA  2 NA  2  2  2 NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA NA  2 NA  2  2 NA  2  2 NA  2  2  2
[721] NA NA NA NA NA  2 NA NA NA NA  2 NA NA NA NA NA NA NA NA NA  2 NA NA  2 NA  1 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2  2  2  2
[781]  2  2 NA  2  2  2 NA  2  2  2  2 NA NA NA NA  2 NA NA NA NA NA  2 NA  2  2  2  2  1 NA  2
[811] NA NA NA NA NA  2  2  2 NA  2  2  2 NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2 NA  2
[841]  2  2  2  2  2  2 NA  1 NA  2  1 NA NA  2  2  2  2 NA NA NA NA NA NA NA NA  2 NA NA  2  2
[871] NA NA  2  2 NA  2 NA  2  2  2 NA NA NA NA NA  2 NA  2  2  2  2  2  2  2 NA  2 NA NA NA NA
[901]  2  2 NA NA  2  2 NA NA  2 NA NA NA NA NA NA NA NA  2  2  2  2 NA  2 NA NA NA NA NA NA  2
[931]  2 NA NA  2  2  2  2  2  2  2  2  2 NA  2  2  2 NA  2  2  2  2  2  2  2  2  2  2  2  2  2
[961]  2 NA NA  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2 NA  2  2 NA NA NA NA NA  2
[991]  2  2 NA  2 NA NA  2 NA  2  2
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$WDSP
[1]    NA  16.2    NA   5.9  16.2   7.6    NA    NA   5.9   7.6    NA    NA    NA    NA    NA
[16]   1.9   4.2    NA    NA    NA    NA    NA    NA   6.2    NA    NA    NA    NA    NA    NA
[31]    NA    NA    NA    NA    NA    NA    NA    NA   4.2   4.2   4.2   4.2   4.2   4.2   4.2
[46]   4.2    NA    NA    NA   2.6    NA    NA    NA    NA   2.6   4.0   2.6   2.6   2.6   4.0
[61]    NA   2.6   4.0    NA    NA   6.9    NA    NA   5.9   4.0    NA    NA   2.6    NA   2.6
[76]   4.0    NA   4.0   4.5   4.6    NA   4.5   4.5    NA   6.9   6.2   4.5   4.5    NA  10.6
[91]   7.9    NA    NA  16.2  10.6    NA  10.6  16.2    NA    NA   5.9   5.9    NA    NA    NA
[106]   4.6   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[121]   6.7   6.7   6.7   6.7   6.9   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[136]   6.7   6.7   6.7   6.7   3.9   4.6   3.9   3.9   3.9    NA   4.7   4.7   3.9   6.7   6.7
[151]   6.7   6.7    NA   6.7   6.7    NA    NA   6.7   6.7    NA   6.7   5.9   5.9   5.9   5.9
[166]   5.9   5.9   5.9   5.9    NA    NA    NA    NA   6.7   6.7   6.7   6.7   6.7   6.7   6.7
[181]    NA   6.7   6.7   6.7   3.8   1.8    NA    NA    NA    NA    NA    NA    NA    NA    NA
[196]    NA    NA    NA   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2   4.2
[211]   4.2   4.2   4.2   4.2 999.9 999.9 999.9   4.6   6.7    NA   6.2   6.2   6.2   1.9   5.9
[226]   8.5   6.2   0.0    NA    NA  10.2   9.3  10.2  10.2   9.9   9.9   9.9   1.8   9.9   0.0
[241]   1.8    NA    NA    NA    NA    NA    NA    NA   1.8    NA   5.9   0.0    NA   2.1   0.0
[256]    NA   9.9   6.2    NA   4.0   5.0   4.0   8.2   9.3   9.3   6.2   4.2    NA    NA   3.1
[271]    NA   8.2   9.9   8.2   5.0    NA   9.3   6.2   9.3   5.0   6.2   9.3   6.2   5.0   5.0
[286]   8.5   3.9   3.9   3.9   3.9   3.9   3.9   3.9   3.9    NA   4.0    NA   4.0  10.2  10.2
[301]  10.2  10.2  10.2  10.2  10.2  10.2  10.2  10.2   4.0   4.0   3.9   3.9   3.9   3.9   3.9
[316]   3.9   3.9   3.9   3.9   3.9    NA   4.0    NA    NA    NA    NA    NA    NA    NA    NA
[331]   7.9    NA    NA   6.2    NA   2.2    NA    NA   2.2   2.2   4.0   4.0   4.2   4.2    NA
[346]    NA   1.9    NA    NA   1.9   1.9    NA    NA    NA   1.9    NA    NA    NA    NA   1.9
[361]   1.9    NA    NA    NA   0.0   0.0    NA   2.2   2.2   0.0   0.0   0.0   0.0   0.0   0.0
[376]   0.0   0.0   0.0   3.9   3.9   3.9   3.9   0.0   0.0   3.9   0.0   0.0   0.0   0.0   0.0
[391]    NA    NA   4.2   4.2   4.2    NA   4.7   4.2   4.2   4.2   4.7    NA   4.2    NA    NA
[406]    NA    NA   4.7    NA    NA   9.9   9.9   5.0    NA   7.9   5.0   7.9    NA   7.9   6.2
[421]    NA   6.2    NA   4.7    NA    NA   1.9    NA    NA    NA   2.2    NA    NA   2.2    NA
[436]   4.0   6.2   6.2   6.2   6.2   6.2   6.2    NA    NA    NA    NA    NA    NA   5.9   5.9
[451]   5.9    NA   1.9    NA   2.2    NA    NA    NA    NA   4.7   6.7   4.2   5.9    NA   4.7
[466]   4.2    NA    NA   6.7   0.0   4.6   8.5  16.2   4.6   4.6   8.5    NA    NA  16.2   8.2
[481]  10.2   1.8   5.9    NA    NA    NA    NA    NA   5.9   5.9   5.9   4.6   4.6   4.6   5.9
[496]   5.9   6.2    NA   6.4    NA    NA   2.6    NA    NA    NA    NA   9.3    NA  10.2    NA
[511]   4.6   1.9    NA   1.8   7.9   2.2    NA   2.2   2.2    NA  16.2   2.2   2.2   2.2   5.9
[526]  16.2   7.9   5.9    NA   5.9  16.2   5.9   6.2    NA    NA    NA   5.9   3.8    NA    NA
[541]   6.4    NA   5.9    NA    NA    NA  16.2    NA   2.6    NA    NA   4.7   2.6   2.0    NA
[556]    NA   1.0    NA   6.4   6.4   2.0    NA   5.0   2.7   2.7   2.7   2.7   2.7   2.7   2.7
[571]   2.7   2.7    NA    NA   4.5   3.2   5.3    NA    NA   2.7   2.7   5.9    NA   6.0  10.7
[586]   7.6   7.6   7.6   2.7   6.0   8.2   6.0   6.0   6.0   6.0   6.0   6.0   6.0   8.2   6.0
[601]   8.2   2.7   7.6   4.8   6.4    NA   6.4    NA    NA   5.0   2.6    NA   3.4    NA   3.4
[616]   7.2   7.2   7.2   7.2   7.2   3.4   7.2    NA    NA   1.0   1.0   1.0   1.0   1.0   6.4
[631]   1.0   1.0   1.0   1.0   7.6   7.6    NA    NA    NA    NA    NA    NA    NA   3.2   3.2
[646]    NA    NA   5.0   3.2    NA    NA    NA    NA    NA    NA    NA   3.2   3.2    NA    NA
[661]    NA    NA    NA   2.0    NA    NA   2.0   4.7   5.0   2.6    NA   4.7   5.0   5.0    NA
[676]    NA    NA   5.0    NA    NA    NA   5.0    NA    NA    NA    NA    NA   3.2    NA    NA
[691]   5.0   5.0   7.6   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0   1.0
[706]   1.0   7.6    NA   5.0   4.7    NA   5.0   2.6    NA   2.0   2.0    NA   5.0   5.0   5.0
[721]    NA    NA    NA    NA    NA   6.0    NA    NA    NA    NA   5.0    NA    NA    NA    NA
[736]    NA    NA    NA    NA    NA   3.9    NA    NA   5.0    NA   4.5    NA    NA    NA    NA
[751]    NA    NA    NA    NA    NA    NA    NA    NA   3.9   3.9   4.8   4.8   4.8   4.8   4.8
[766]   4.8   5.0   4.8   4.8   4.8   4.8   4.8   4.8   4.8    NA   5.0   4.8   4.8   6.0   6.0
[781]   3.9   3.9    NA   3.9   5.0   3.9    NA   3.9   5.7   3.9   3.9    NA    NA    NA    NA
[796]   5.0    NA    NA    NA    NA    NA   3.9    NA 999.9   5.0   3.9   3.9   4.5    NA   6.0
[811]    NA    NA    NA    NA    NA   3.2   3.2   3.2    NA   6.0   6.0   6.0    NA    NA    NA
[826]    NA    NA    NA    NA    NA    NA    NA   2.0   6.0   6.0   6.0   6.0   6.0    NA   6.0
[841]   6.0   6.0   6.0   6.0   6.0   3.2    NA   4.5    NA   3.2   4.5    NA    NA   4.8   1.0
[856]   1.0   8.2    NA    NA    NA    NA    NA    NA    NA    NA   4.8    NA    NA  10.7  10.7
[871]    NA    NA   4.8  10.7    NA   6.4    NA   7.6   6.9   5.2    NA    NA    NA    NA    NA
[886]   6.0    NA   6.0   4.8   4.8   4.8   6.0   6.0  10.7    NA   6.0    NA    NA    NA    NA
[901]   6.9   6.4    NA    NA   4.8   1.0    NA    NA   2.0    NA    NA    NA    NA    NA    NA
[916]    NA    NA  10.7   5.0   5.0   3.9    NA   3.9    NA    NA    NA    NA    NA    NA 999.9
[931] 999.9   9.9    NA   5.2 999.9 999.9 999.9 999.9 999.9 999.9 999.9 999.9    NA 999.9 999.9
[946] 999.9    NA   9.0   9.0  12.7   7.2   9.0  12.7  10.1   9.0   9.0   9.0   9.0   9.0   9.0
[961]   6.4    NA    NA   6.6   8.1   9.0   9.0   9.0   9.0  12.7   6.4  10.0   6.6   6.4   6.4
[976]   6.4  13.0  10.0  10.1  12.7   8.1    NA   6.4   9.0    NA    NA    NA    NA    NA   4.8
[991]   4.8   4.8    NA   4.8    NA    NA   9.0    NA   9.0   9.0
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> data$Speed
[1] NA  8 NA  6  8  4 NA NA  5  4 NA NA NA NA NA  2  2 NA NA NA NA NA NA  3 NA NA NA NA NA NA
[31] NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2 NA NA NA  2 NA NA NA NA  2  2  2  2  2  2
[61] NA  2  2 NA NA  3 NA NA  6  2 NA NA  2 NA  2  2 NA  2  1  2 NA  1  1 NA  3  3  1  1 NA NA
[91]  6 NA NA  8 NA NA NA  8 NA NA  6  6 NA NA NA  2  3  3  3  3  3  3  3  3  3  3  3  3  3  3
[121]  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  2  2  2  2  2 NA  2  2  2  3  3
[151]  3  3 NA  3  3 NA NA  3  3 NA  3  6  6  6  6  6  6  6  6 NA NA NA NA  3  3  3  3  3  3  3
[181] NA  3  3  3  2 NA NA NA NA NA NA NA NA NA NA NA NA NA  2  2  2  2  2  2  2  2  2  2  2  2
[211]  2  2  2  2  3  3  3  2  3 NA  3  3  3  2  6  4  3  2 NA NA  4  4  4  4  4  4  4 NA  4  2
[241] NA NA NA NA NA NA NA NA NA NA  6  2 NA  2  2 NA  4  3 NA  3  3  3  3  4  4  3  2 NA NA  3
[271] NA  3  4  3  3 NA  4  3  4  3  3  4  3  3  3  4  2  2  2  2  2  2  2  2 NA  2 NA  2  4  4
[301]  4  4  4  4  4  4  4  4  2  2  2  2  2  2  2  2  2  2  2  2 NA  2 NA NA NA NA NA NA NA NA
[331]  3 NA NA  3 NA  3 NA NA  3  3  2  2  2  2 NA NA  2 NA NA  2  2 NA NA NA  2 NA NA NA NA  2
[361]  2 NA NA NA  2  2 NA  3  3  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2  2
[391] NA NA  2  2  2 NA  2  2  2  2  2 NA  2 NA NA NA NA  2 NA NA  4  4  3 NA  3  3  3 NA  3  3
[421] NA  3 NA  2 NA NA  2 NA NA NA  3 NA NA  3 NA  2  3  3  3  3  3  3 NA NA NA NA NA NA  6  6
[451]  6 NA  2 NA  3 NA NA NA NA  2  3  2  6 NA  2  2 NA NA  3  2  2  4  8  2  2  4 NA NA  8  3
[481]  4 NA  6 NA NA NA NA NA  6  6  6  2  2  2  6  6  3 NA  6 NA NA  2 NA NA NA NA  4 NA  4 NA
[511]  2  2 NA NA  6  3 NA  3  3 NA  8  3  3  3  5  8  6  6 NA  6  8  5  3 NA NA NA  5  2 NA NA
[541]  6 NA  5 NA NA NA  8 NA  2 NA NA  3  2  2 NA NA  3 NA  3  3  2 NA NA  2  2  2  2  2  2  2
[571]  2  2 NA NA  3  2  3 NA NA  2  2  3 NA  3  4  3  3  3  2  3  4  3  3  3  3  3  3  3  4  3
[601]  4  2  3  3  3 NA  3 NA NA NA  2 NA  2 NA  2  2  2  2  2  2  2  2 NA NA  3  3  3  3  3  3
[631]  3  3  3  3  3  3 NA NA NA NA NA NA NA  2  2 NA NA  3  2 NA NA NA NA NA NA NA  2  2 NA NA
[661] NA NA NA  2 NA NA  2  3 NA  2 NA  3  3  3 NA NA NA  3 NA NA NA NA NA NA NA NA NA  2 NA NA
[691] NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA NA  3 NA  3  2 NA  2  2 NA  3  3  3
[721] NA NA NA NA NA  3 NA NA NA NA  3 NA NA NA NA NA NA NA NA NA  3 NA NA  3 NA  3 NA NA NA NA
[751] NA NA NA NA NA NA NA NA  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 NA  3  3  3  3  3
[781]  3  3 NA  3  3  3 NA  3  3  3  3 NA NA NA NA  3 NA NA NA NA NA  3 NA  5  3  3  3  3 NA  3
[811] NA NA NA NA NA  2  2  2 NA  3  3  3 NA NA NA NA NA NA NA NA NA NA  2  3  3  3  3  3 NA  3
[841]  3  3  3  3  3  2 NA  3 NA  2  3 NA NA  3  3  3  4 NA NA NA NA NA NA NA NA  3 NA NA  4  4
[871] NA NA  3  4 NA  3 NA  3  3  2 NA NA NA NA NA  3 NA  3  3  3  3  3  3  4 NA  3 NA NA NA NA
[901]  3  3 NA NA  3  3 NA NA  2 NA NA NA NA NA NA NA NA  4  3  3  3 NA  3 NA NA NA NA NA NA  5
[931]  5 NA NA  2  5  5  5  5  5  5  5  5 NA  5  5  5 NA  4  4  5  4  4  5  4  4  4  4  4  4  4
[961]  3 NA NA  3  4  4  4  4  4  5  3  7  3  3  3  3  6  7  4  5  4 NA  3  4 NA NA NA NA NA  3
[991]  3  3 NA  3 NA NA  4 NA  4  4
[ reached 'max' / getOption("max.print") -- omitted 601878 entries ]
> hist(data$Speed)
> i.hate.naming.shit.2$Wind_MPH <- i.hate.naming.shit.2$Speed * 2.23693629 # Convert m/s to mi/hr
> hist(i.hate.naming.shit.2$Wind_MPH)
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 'nrd') +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 'nrd0') +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_histogram(fill = 'purple', alpha = 0.666, n = 40) +
  +     theme_bw() +
  +     ggtitle('Histogram for Daily Mean Wind Speed') +
  +     ylab('Frequency') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
`stat_bin()` using `bins = 30`. Pick better value `binwidth`.
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_histogram(fill = 'purple', alpha = 0.666, n = 20) +
  +     theme_bw() +
  +     ggtitle('Histogram for Daily Mean Wind Speed') +
  +     ylab('Frequency') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
`stat_bin()` using `bins = 30`. Pick better value `binwidth`.
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_histogram(fill = 'purple', alpha = 0.666) +
  +     theme_bw() +
  +     ggtitle('Histogram for Daily Mean Wind Speed') +
  +     ylab('Frequency') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
`stat_bin()` using `bins = 30`. Pick better value `binwidth`.
> 
  > hist(i.hate.naming.shit.2$Wind_MPH)
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_histogram(fill = 'purple', alpha = 0.666, n = 15) +
  +     theme_bw() +
  +     ggtitle('Histogram for Daily Mean Wind Speed') +
  +     ylab('Frequency') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
`stat_bin()` using `bins = 30`. Pick better value `binwidth`.
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_histogram(fill = 'purple', alpha = 0.666, bins = 15) +
  +     theme_bw() +
  +     ggtitle('Histogram for Daily Mean Wind Speed') +
  +     ylab('Frequency') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> 
  > max(i.hate.naming.shit.2$Wind_MPH)
[1] 29.08017
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 'nrd0') +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5)) +
  +     geom_vline(xintercept = 15) + 
  +     xlim(c(0,30))
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 2) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> xlim(c(0,30))
<ScaleContinuousPosition>
  Range:  
  Limits:    0 --   30
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1.5) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> xlim(c(0,30))
<ScaleContinuousPosition>
  Range:  
  Limits:    0 --   30
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> xlim(c(0,30))
<ScaleContinuousPosition>
  Range:  
  Limits:    0 --   30
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 0.666) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> xlim(c(0,30))
<ScaleContinuousPosition>
  Range:  
  Limits:    0 --   30
> 
  > ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5))
> xlim(c(0,30))
<ScaleContinuousPosition>
  Range:  
  Limits:    0 --   30
> 
  > unique(i.hate.naming.shit.2$Wind)
[1] 2 3 1 0
> ggplot(i.hate.naming.shit.2, aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5)) +
  +     xlim(c(0,30))
> 
  > ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 0),], aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed (0-90)') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5)) +
  +     xlim(c(0,30))
> 
  > ggplot(i.hate.naming.shit.2[which(i.hate.naming.shit.2$Wind == 1),], aes(x = Wind_MPH)) +
  +     geom_density(fill = 'purple', alpha = 0.666, bw = 1) +
  +     theme_bw() +
  +     ggtitle('Density Function for Daily Mean Wind Speed (90-180)') +
  +     ylab('Density') +
  +     xlab('Daily Mean Wind Speed (miles per hour)') +
  +     theme(plot.title = element_text(hjust = 0.5)) +
  +     xlim(c(0,30))

#   > mean(i.hate.naming.shit.2$Wind_MPH)
# [1] 6.249194
# > summary(i.hate.naming.shit.2$Wind_MPH)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.000   4.474   4.474   6.249   6.711  29.080 
# > quantile(i.hate.naming.shit.2$Wind_MPH, .9)
# 90% 
# 8.947745 
# > quantile(i.hate.naming.shit.2$Wind_MPH, .95)
# 95% 
# 11.18468 
# > quantile(i.hate.naming.shit.2$Wind_MPH, .99)
# 99% 
# 15.65855 

