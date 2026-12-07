# plot offspring

# format F1 data -----------------------------------------------------------------------------------------------------------

# add in parent data
het <- read.table("filter/maf/maf0.1_thin.het", header = T)%>%
  janitor::clean_names()%>%
  mutate(ho = (n_nm - o_hom) / 430782)%>%
  separate(iid, into = c("iid", "remove"), sep = "_")
roh <- read.table("filter/maf/maf0.1_thin.hom.indiv", header = T)%>% # same parameters as offspring roh plink run
  janitor::clean_names()%>%
  mutate(roh = (kb*1000) / 2.47e9)%>%
  separate(iid, into = c("iid", "remove"), sep = "_")
f1 <- read.table("slim/output/offspring/log/120226_50_gd.txt", header = T)%>%
  separate_wider_regex(pair, c(p1 = ".*", "_", p2 = ".*", ":", remove = ".*"), cols_remove = F)%>%
  separate(pair, into = c("pair", "remove"), sep = ":")%>%
  left_join(select(het, c(iid, p1_ho = ho)), by = c("p1" = "iid"))%>%
  left_join(select(het, c(iid, p2_ho = ho)), by = c("p2" = "iid"))%>%
  left_join(select(roh, c(iid, p1_roh = roh)), by = c("p1" = "iid"))%>%
  left_join(select(roh, c(iid, p2_roh = roh)), by = c("p2" = "iid"))

# format F1 data -----------------------------------------------------------------------------------------------------------

# add in parent data
f2 <- read.table("slim/output/offspring/log/120226_75_gd.txt", header = T)%>%
  separate_wider_delim(pair, names = c("p1", "p2"), delim = "_", too_many = "merge", cols_remove = F)%>%
  separate(p2, into = c("p2", "remove"), sep = ":", remove = F)%>%
  left_join(select(het, c(iid, p1_ho = ho)), by = c("p1" = "iid"))%>%
  left_join(select(f1, c(pair, p2_ho = ho)), by = c("p2" = "pair"))%>%
  left_join(select(roh, c(iid, p1_roh = roh)), by = c("p1" = "iid"))%>%
  left_join(select(f1, c(pair, p2_roh = froh)), by = c("p2" = "pair"))
  
# bind f1 and f2
gd <- bind_rows(f1, f2, .id = "f")

# calculate mean gd values for parents
mean <- gd%>%
  group_by(f)%>%
  summarise(p1_ho = mean(p1_ho),
            p2_ho = mean(p2_ho),
            p1_roh = mean(p1_roh),
            p2_roh = mean(p2_roh))
all <- left_join(het, roh, by = c("fid", "iid"))%>%
  mutate(f = if_else(fid %in% c("ranch", "refuge"), "wild", "zoo"))%>%
  filter(!grepl("F", iid))%>%
  select(f, pair = iid, ho, roh)%>%
  bind_rows(select(gd, c(f, pair, ho, roh = froh)))
write.table(all, "slim/output/offspring/log/offspring_parent_gd.txt", row.names = F, col.names = T, quote = F, sep = "\t")

# plot ---------------------------------------------------------------------------------------------------------------------

library(ggbreak)
library(showtext)

# set theme
font_add(family = "montserrat",
         regular = "fonts/Montserrat/static/Montserrat-Regular.ttf",
         bold = "fonts/Montserrat/static/Montserrat-Medium.ttf")
showtext_auto()
theme_set(theme_minimal(base_family = "montserrat"))
background_color = "#D6D3CE"
theme_update(text = element_text(color = "#4d4637", size = 60),
             axis.text = element_text(color = "#4d4637", size = 50),
             axis.title.x = element_text(margin = margin(t = 16, unit = "pt")),
             axis.title.y = element_text(margin = margin(r = 18, unit = "pt")),
             axis.ticks = element_blank(),
             legend.key = element_rect(fill = NA, color = NA),
             legend.position = "none",
             legend.background = element_rect(fill = background_color, color = NA),
             plot.background = element_rect(fill = background_color, color = background_color),
             panel.background = element_rect(fill = background_color, color = background_color),
             panel.grid = element_blank(),
             panel.border = element_rect(colour = "#D6D3CE", fill = NA),
             plot.margin = margin(20, 40, 20, 40))

# violin plots
(ho_plot <- ggplot()+
    geom_hline(yintercept = seq(0.2, 0.5, by = 0.1), color = "#aba9a5", linewidth = 0.2)+
    geom_violin(data = all, aes(f, ho, color = f, fill = f), alpha = 0.5, scale = "width")+
    scale_x_discrete(limits = c("zoo", "wild", "1", "2"), labels = c("zoo", "wild", "50%", "75%"))+
    scale_color_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
    scale_fill_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
    labs(x = "Stocks",
         y = expression(Observed ~ heterozygosity ~ (H[o]))))
ggsave("figures/offspring_ho.png", dpi = 300)
# define scales for roh
# anything below 0.0029 is transformed 
transform <- scales::trans_new(name = "split_scale", 
                               transform = function(y) { ifelse(y >= 0.0029, y, 0.0029 + (y - 0.0029) * 100) }, # values below 0.0029 is transformed into negative values (basically expands y-axis scale from 0 to 0.0029)
                               inverse = function(y) { ifelse(y >= 0.0029, y, 0.0029 + (y - 0.0029) / 100) }) # reverse the transformation to get original values, used to label plot
ggplot()+
  geom_hline(yintercept = c(seq(0, 0.003, by = 0.001), seq(0.1, 0.5, by = 0.1)), color = "#aba9a5", linewidth = 0.2)+
  geom_violin(data = all, aes(f, roh, color = f, fill = f), alpha = 0.5, adjust = 1.5, scale = "width")+
  scale_x_discrete(limits = c("zoo", "wild", "1", "2"), labels = c("zoo", "wild", "50%", "75%"))+
  scale_color_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  scale_fill_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  labs(x = "Stocks",
       y = expression(Proportion ~ of ~ ROH ~ (F[ROH])))+
  scale_y_continuous(trans = transform, breaks = c(seq(0, 0.003, by = 0.001), seq(0.1, 0.5, by = 0.1)))
ggsave("figures/offspring_roh.png", dpi = 300)

# density plots
ggplot(all, aes(ho, group = f, color = f, fill = f)) +
  geom_vline(xintercept = seq(0.2, 0.5, by = 0.1), color = "#aba9a5", linewidth = 0.2) +
  annotate("segment", x = 0.12, xend = 0.53, y = seq(0, 40, by = 10), yend = seq(0, 40, by = 10), color = "#aba9a5", linewidth = 0.2) +
  geom_density(alpha = 0.5)+
  scale_color_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  scale_fill_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  annotate("label", x = 0.52, y = 33, label = "50%", hjust = 0, color = "#4d93a3", fill = "#F7F6F4", alpha = 0.7, label.padding = unit(0.15, "lines"), label.r = unit(0.04, "lines"), size = 20)+
  annotate("label", x = 0.37, y = 30, label = "75%", hjust = 0, color = "#00647c", fill = "#F7F6F4", alpha = 0.6, label.padding = unit(0.15, "lines"), label.r = unit(0.04, "lines"), size = 20)+
  annotate("label", x = 0.29, y = 10.5, label = "wild male", hjust = 0, color = "#767830", fill = "#F7F6F4", alpha = 0.7, label.padding = unit(0.15, "lines"), label.r = unit(0.04, "lines"), size = 20)+
  annotate("label", x = 0.23, y = 40, label = "zoo female", hjust = 0, color = "#7f4467", fill = "#F7F6F4", alpha = 0.6, label.padding = unit(0.15, "lines"), label.r = unit(0.04, "lines"), size = 20)+
  labs(x = expression(Observed ~ Heterozygosity ~ (H[o])),
       y = "Density",
       color = "Proportion of Texas ancestry",
       fill = "Proportion of Texas ancestry")+
  scale_x_continuous(breaks = seq(0.2, 0.5, by = 0.1), expand = c(0, 0))+
  coord_cartesian(xlim = c(0.12, 0.6))
ggsave("figures/offspring_ho.png", dpi = 300)
ggplot(all, aes(roh, group = f, color = f, fill = f)) +
  annotate("segment", x = seq(0, 0.5, by = 0.1), xend = seq(0, 0.5, by = 0.1), y = 0, yend = 35, color = "#aba9a5", linewidth = 0.2) +
  annotate("segment", x = 0, xend = 0.52, y = seq(0, 30, by = 10), yend = seq(0, 30, by = 10), color = "#aba9a5", linewidth = 0.2) +
  geom_density(alpha = 0.5)+
  scale_color_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  scale_fill_manual(values = c("#4d93a3", "#00647c", "#767830", "#7f4467"))+
  annotate("label", x = 0.015, y = 32, label = "50%", hjust = 0, color = "#4d93a3", fill = "#F7F6F4", alpha = 0.7, label.padding = unit(0.3, "lines"), label.r = unit(0.12, "lines"))+
  annotate("label", x = 0.11, y = 25, label = "75%", hjust = 0, color = "#00647c", fill = "#F7F6F4", alpha = 0.6, label.padding = unit(0.3, "lines"), label.r = unit(0.12, "lines"))+
  annotate("label", x = 0.38, y = 3.5, label = "wild male", hjust = 0, color = "#767830", fill = "#F7F6F4", alpha = 0.7, label.padding = unit(0.3, "lines"), label.r = unit(0.12, "lines"))+
  annotate("label", x = 0.035, y = 10, label = "zoo female", hjust = 0, color = "#7f4467", fill = "#F7F6F4", alpha = 0.6, label.padding = unit(0.3, "lines"), label.r = unit(0.12, "lines"))+
  labs(x = expression(Proportion ~ of ~ ROH ~ (F[ROH])),
       y = "Density",
       color = "Proportion of Texas ancestry",
       fill = "Proportion of Texas ancestry")+
  scale_x_continuous(expand = c(0, 0))+
  coord_cartesian(ylim = c(0, 33))
