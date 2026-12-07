# check local allele freq
library(tidyverse)

# create cluster file
wild <- read.table("odata/wild.txt")
zoo <- read.table("odata/zoo.txt")
cluster <- bind_rows(wild, zoo %>% mutate(V2 = as.character(V2)), .id = "cluster")%>%
  mutate(cluster = if_else(cluster == "1", "wild", "zoo"))%>%
  relocate(cluster, .after = V2)%>%
  write.table("odata/family_cluster.txt", row.names = F, col.names = F, quote = F, sep = "\t")

# run af for wild and zoo
system("plink --bfile filter/maf/maf0.1_thin --freq --within odata/family_cluster.txt --out filter/maf/maf0.1_thin")

# read in af outputs
af <- read.table("filter/maf/maf0.1_thin.frq.strat", header = T)%>%
  janitor::clean_names()%>%
  select(1:6)%>%
  pivot_wider(names_from = clst, values_from = maf)
obshom <- filter(af, wild == 0 & zoo == 1)
# 7287 variants

# check with fst
system("plink --bfile filter/maf/maf0.1_thin --fst --within odata/family_cluster.txt --out filter/maf/maf0.1_thin")
fst <- read.table("filter/maf/maf0.1_thin_wmzf.fst", header = T)%>%
  janitor::clean_names()%>%
  filter(fst == 1)
# 7915 variants

# find which ones are in fst but not in af
new <- anti_join(fst, obshom, by = c("chr", "snp"))
# basically where af = 0.01 -- was not accounted for earlier because we filtered for 0

# find shared loci between fst and af
same <- semi_join(af, fst, by = c("chr", "snp"))
ggplot(same, aes(wild, zoo))+
  geom_point()

# check that REF/ALT matches bim
bim <- read.table("filter/maf/maf0.1_thin.bim")%>%
  semi_join(same, by = c("V1" = "chr", "V2" = "snp"))%>%
  mutate(REF = same$a2,
         ALT = same$a1)
length(which(bim$V6 == bim$REF)) # 7915
# final outliers = 7915 where REF is predominant in wild (0-0.08) and not found in zoo

# export outliers
write.table(select(bim, c("chr" = "V1", "snp" = "V2", REF, ALT)), "filter/maf/maf0.1_thin_outliers.txt", row.names = F, col.names = T, quote = F, sep = "\t")

# calculate baseline local af
af <- read.table("filter/maf/maf0.1_thin.frq.strat", header = T)%>%
  janitor::clean_names()%>%
  select(1:6)%>%
  semi_join(fst, by = c("chr", "snp"))%>%
  mutate(af = 1 - maf)%>%
  group_by(clst)%>%
  summarise(mean = mean(af))
# ranch: 0.9970284  
# refuge: 0.9999242

# add local af to 50% and 75% offspring -----------------------------------------------------------------------------------------------

# read in data
gd <- read.table("slim/output/offspring/log/best75_gd.txt", header = T)
outliers <- read.table("filter/maf/maf0.1_thin_outliers.txt", header = T)

# run af
system("plink --bfile slim/output_vcf/offspring/best/best50 --freq --family --out slim/output/offspring/gd/best50")
system("plink --bfile slim/output_vcf/offspring/best/best75 --freq --family --out slim/output/offspring/gd/best75")

# calculate laf
laf <- read.table("slim/output/offspring/gd/best75.frq.strat", header = T)%>%
  janitor::clean_names()%>%
  semi_join(outliers, by = c("chr", "snp"))%>%
  left_join(outliers, by = c("chr", "snp"))%>%
  mutate(af = if_else(REF == a2, 1 - maf, maf))%>%
  summarise(laf = mean(af))
# 50% = 0.5, literally
# 75% = 0.7501502