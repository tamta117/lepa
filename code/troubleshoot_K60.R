# compare different n distributions for K60 ch2
library(tidyverse)

# read in data
old <- read.table("slim/output/ch2/log/archive/112826_gd_K60_olddist.txt", header = T)
new <- read.table("slim/output/ch2/log/archive/113026_gd_K60_newdist_trueSD.txt", header = T)
newsd <- read.table("slim/output/ch2/log/archive/113026_gd_K60_newdist_01SD.txt", header = T)
newmu <- read.table("slim/output/ch2/log/archive/120126_gd_K60_newdist_05mu.txt", header = T)

# histogram
ggplot(bind_rows(old, new, newsd, newmu, .id = "id") %>% filter(tick != 1))+
  geom_histogram(aes(n, group = factor(id), fill = factor(id), color = factor(id)), alpha = 0.2, position = "identity")+
  scale_color_discrete(labels = c("runif(0.2, 0.68)", "rnorm(0.4390, 0.1732607)", "rnorm(0.4390, 0.1)", "rnorm(0.5, 0.1)"))+
  scale_fill_discrete(labels = c("runif(0.2, 0.68)", "rnorm(0.4390, 0.1732607)", "rnorm(0.4390, 0.1)", "rnorm(0.5, 0.1)"))+
  theme_minimal()+
  theme(legend.title = element_blank())+
  labs(x = "Population size",
       title = "Population size at different first-year survival distributions")
ggplot(bind_rows(old, new, newsd, .id = "id") %>% filter(tick != 1))+
  geom_histogram(aes(n, group = factor(id), fill = factor(id), color = factor(id)), alpha = 0.2, position = "identity")+
  theme_minimal()+
  theme(legend.title = element_blank())+
  labs(x = "Population size",
       title = "Population size at different first-year survival distributions")
# newmu has the longest tail
ggsave("figures/K60_n.png", dpi = 300)

# compare to K30
k30 <- read.table("slim/output/ch2/log/gd.txt", header = T)%>%
  filter(tick != 1)
