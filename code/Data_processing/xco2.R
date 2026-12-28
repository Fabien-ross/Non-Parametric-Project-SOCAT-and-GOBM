library(dplyr)
library(ncdf4)
library(CFtime)
library(lubridate)
library(ggplot2)

getwd()
#setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")
setwd("~/Documents/Politecnico di Milano/NS/Non-Parametric-Project-SOCAT-and-GOBM")

# DATA SETS
xco2 <- read.table(
  "datasets/xco2.txt",
  header = TRUE,
  comment.char = "#",
)
xco2_total <- read.table(
  "datasets/xco2_total.txt",
  header = TRUE,
  comment.char = "#",
)

socat_roads <- read.csv("datasets/socat_roads.csv") %>%
  mutate(date = as.Date(date)) %>%
  filter(fco2 <= 1000)

socat <- read.csv("datasets/socat_clean.csv") %>%
  mutate(date = as.Date(date)) %>%
  filter(fco2 <= 1000)

gobm_roads <- read.csv("datasets/gobm_roads.csv") %>%
  mutate(date = as.Date(date)) %>%
  filter(fco2 <= 1000)

gobm <- read.csv("datasets/gobm_clean.csv") %>%
  mutate(date = as.Date(date)) 

sum(is.na(socat),is.na(socat_roads),is.na(xco2_total),is.na(xco2))

# %%%%%%%%%%%%%%%%%%%%% XCO2 total / SOCAT
date_range_total <- range(socat$date, na.rm = TRUE)

xco2_monthly_total <- xco2_total %>%
  mutate(date = make_date(year, month, 1)) %>%
  filter(date >= date_range_total[1], date <= date_range_total[2]) %>%
  group_by(date) %>%
  summarise(mean_score = mean(value, na.rm = TRUE), .groups = "drop")

sum(is.na(xco2_monthly_total))

socat_xco2 <- socat %>%
  left_join(xco2_monthly_total, by = "date") %>%
  mutate(target = fco2 - mean_score)

sum(is.na(socat_xco2))

ggplot(socat_xco2, aes(x = date, y = target)) +
  geom_line() +
  geom_line(aes(y = fco2), color = "steelblue")

fwrite(socat_xco2,"datasets/socat_xco2.csv")

# %%%%%%%%%%%%%%%%%%%%% XCO2 PATHS / SOCAT
date_range <- range(socat_roads$date, na.rm = TRUE)

xco2_monthly <- xco2 %>%
  mutate(date = make_date(year, month, 1)) %>%
  filter(date >= date_range[1], date <= date_range[2]) %>%
  group_by(date) %>%
  summarise(mean_score = mean(value, na.rm = TRUE), .groups = "drop")

socat_xco2_roads <- socat_roads %>%
  left_join(xco2_monthly, by = "date") %>%
  mutate(target = fco2 - mean_score)

ggplot(socat_xco2, aes(x = date, y = target)) +
  geom_line() +
  geom_line(aes(y = fco2), color = "steelblue")

fwrite(socat_xco2_roads,"datasets/socat_xco2_roads.csv")

socat_xco2_roads %>%
  mutate(month = factor(month(date), levels = 1:12, labels = month.abb)) %>%
  ggplot(aes(x = date, y = target, color = month)) +
  geom_line(aes(group = 1), color = "grey70", linewidth = 0.4) +
  geom_point(size = 1.8) +
  labs(x = "Year", y = "xCO2 (value)", color = "Month") +
  theme_minimal()
       



# %%%%%%%%%%%%%%%%%%%%% XCO2 total / GOBM
date_range_total <- range(gobm$date, na.rm = TRUE)

xco2_monthly_total <- xco2_total %>%
  mutate(date = make_date(year, month, 1)) %>%
  filter(date >= date_range_total[1], date <= date_range_total[2]) %>%
  group_by(date) %>%
  summarise(mean_score = mean(value, na.rm = TRUE), .groups = "drop")

sum(is.na(xco2_monthly_total))

gobm_xco2 <- gobm %>%
  left_join(xco2_monthly_total, by = "date") %>%
  mutate(target = sfco2 - mean_score)

sum(is.na(gobm_xco2))

ggplot(gobm_xco2, aes(x = date, y = target)) +
  geom_line() +
  geom_line(aes(y = sfco2), color = "steelblue")

fwrite(gobm_xco2,"datasets/gobm_xco2.csv")

# %%%%%%%%%%%%%%%%%%%%% XCO2 PATHS / GOBM
date_range <- range(gobm_roads$date, na.rm = TRUE)

xco2_monthly <- xco2 %>%
  mutate(date = make_date(year, month, 1)) %>%
  filter(date >= date_range[1], date <= date_range[2]) %>%
  group_by(date) %>%
  summarise(mean_score = mean(value, na.rm = TRUE), .groups = "drop")

gobm_xco2_roads <- gobm_roads %>%
  left_join(xco2_monthly, by = "date") %>%
  mutate(target = fco2 - mean_score)

ggplot(gobm_xco2, aes(x = date, y = target)) +
  geom_line() +
  geom_line(aes(y = fco2), color = "steelblue")

fwrite(gobm_xco2_roads,"datasets/gobm_xco2_roads.csv")

gobm_xco2_roads %>%
  mutate(month = factor(month(date), levels = 1:12, labels = month.abb)) %>%
  ggplot(aes(x = date, y = target, color = month)) +
  geom_line(aes(group = 1), color = "grey70", linewidth = 0.4) +
  geom_point(size = 1.8) +
  labs(x = "Year", y = "xCO2 (value)", color = "Month") +
  theme_minimal()



       
       
       
