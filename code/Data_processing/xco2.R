library(dplyr)
library(ncdf4)
library(CFtime)
library(lubridate)
library(ggplot2)

getwd()
#setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")
setwd("~/Documents/Politecnico di Milano/NS/Non-Parametric-Project-SOCAT-and-GOBM")

# %%%%%%%%%%%%%%%%%%%%% XCO2

xco2 <- read.table(
  "datasets/xco2.txt",
  header = TRUE,
  comment.char = "#",
)
socat_roads <- read.csv("datasets/socat_roads.csv") %>%
  mutate(date = as.Date(date)) %>%
  filter(fco2 <= 1000)

date_range <- range(socat_roads$date, na.rm = TRUE)

xco2_monthly <- xco2 %>%
  mutate(date = make_date(year, month, 1)) %>%
  filter(date >= date_range[1], date <= date_range[2]) %>%
  group_by(date) %>%
  summarise(mean_score = mean(value, na.rm = TRUE), .groups = "drop")

socat_xco2_roads <- socat_roads %>%
  left_join(xco2_monthly, by = "date") %>%
  mutate(target = fco2 - mean_score)

ggplot(socat_xco2_roads, aes(date, target ) + 
         geom_line() + 
         geom_line(aes(date, fco2))
       )

fwrite(socat_xco2_roads,"datasets/socat_xco2_roads.csv")

socat_xco2_roads %>%
  mutate(month = factor(month(date), levels = 1:12, labels = month.abb)) %>%
  ggplot(aes(x = date, y = target, color = month)) +
  geom_line(aes(group = 1), color = "grey70", linewidth = 0.4) +
  geom_point(size = 1.8) +
  labs(x = "Year", y = "xCO2 (value)", color = "Month") +
  theme_minimal()
       



       
       
       
