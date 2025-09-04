# pi comparison

pi_summary <- read.csv("~/Desktop/Bvan/pi_summary.csv")

library(ggplot2)
library(ggpubr)

ggplot(pi_summary, aes(x = full, y = terpenoid_filtered)) +
  geom_point(color = "darkgreen", size = 2) +
  geom_smooth(method = "lm", color = "blue", se = FALSE) +
  stat_cor(method = "pearson", label.x = min(pi_summary$full, na.rm = TRUE),
           label.y = max(pi_summary$terpenoid_filtered, na.rm = TRUE),
           aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~"))) +
  labs(
    x = "Genome-wide π",
    y = "Terpenoid gene π"
  ) +
  theme_minimal()
