# make parents for offspring sim
library(tidyverse)

# 50% --------------------------------------------------------------------------------------------------------------------------------

# read in data
sex <- read.table("odata/lepa_update_sex.txt")
fam <- read.table("filter/maf/maf0.1_thin.fam")%>%
  filter(V2 != "LO03M")

# find males and females
female <- semi_join(fam, subset(sex, V3 == 2), by = "V2")%>%
  filter(V1 %in% c("generic", "brazilian"))
male <- semi_join(fam, subset(sex, V3 == 1), by = "V2")%>%
  filter(V1 %in% c("ranch", "refuge"))

# make pairs
pairs <- crossing(female = female$V2, male = male$V2)%>%
  separate(male, into = c("male2", "remove"), sep = "_", remove = F)%>%
  mutate(pair = paste0(male2, "_", female))

# export pairs
write.table(select(pairs, 5), "filter/maf/offspring/50_parents.txt", row.names = F, col.names = F, quote = F, sep = "\t")
for (i in seq(1, nrow(pairs), by = 1)) {
  export <- filter(fam, V2 %in% c(pairs[i, 1], pairs[i, 2]))%>%
    select(1:2)%>%
    write.table("filter/maf/offspring/parents.txt", row.names = F, col.names = F, quote = F, sep = "\t")
  system(paste0("plink2 --bfile filter/maf/maf0.1_thin --keep filter/maf/offspring/parents.txt --export vcf-4.2 --out filter/maf/offspring/50/", pairs[i, 5]))
  file.remove(paste0("filter/maf/offspring/50/", pairs[i, 5], ".log"))
}

# 75% --------------------------------------------------------------------------------------------------------------------------------

# read in data
female <- read.table("slim/output_vcf/offspring/best/best50_parent.fam")%>%
  filter(V1 == "p1")
sex <- read.table("odata/lepa_update_sex.txt")
male <- read.table("filter/maf/maf0.1_thin.fam")%>%
  semi_join(subset(sex, V3 == 1), by = "V2")%>%
  filter(V1 %in% c("ranch", "refuge"))

# make pairs
pairs <- crossing(male = male$V2, female = female$V2)

# sample pairs
n_offspring <- round(792 / nrow(male)) # 23
total <- (n_offspring * nrow(male)) - 792 # -10
sample <- slice_sample(pairs, n = n_offspring, by = male)
# still need 10 more

# join both sample df
final_sample <- anti_join(pairs, sample, by = "female")%>% # find females that have not been used
  slice_sample(n = 1, by = female)%>% # sample 1 pair for each new female
  slice_sample(n = 10)%>% # randomly sample 10 pairs
  bind_rows(sample)%>% # join with already sampled pairs
  separate(male, into = c("male2", "remove"), sep = "_", remove = F)%>% # remove _25 from ID
  mutate(pair = paste0(male2, "_", female))%>% # make pair name
  separate(pair, into = c("pair", "remove"), sep = ":") # remove everything after : (from SLIM)

# make merge list for 50%
files <- data.frame(tools::file_path_sans_ext(list.files(path = "slim/output_vcf/offspring/best/50", pattern = "\\.bed$", full.names = T)))%>%
  write.table("slim/files/offspring/best50_parent.txt", row.names = F, col.names = F, quote = F)

# merge best 50% only
files <- data.frame(tools::file_path_sans_ext(list.files(path = "slim/output_vcf/offspring/best/50", pattern = "\\.bed$", full.names = T)))%>%
  slice(-1)%>%
  write.table("slim/files/offspring/best50.txt", row.names = F, col.names = F, quote = F)
system("plink --bfile slim/output_vcf/offspring/best/50/E13M_751 --merge-list slim/files/offspring/best50.txt --make-bed --out slim/output_vcf/offspring/best/best50")

# merge best 50% and wild males
system("plink --bfile filter/maf/maf0.1_thin --keep odata/wild_male.txt --make-bed --out filter/maf/maf0.1_thin_wild_male")
system("plink --bfile slim/output_vcf/offspring/best/best50 --bmerge filter/maf/maf0.1_thin_wild_male --geno 0 --make-bed --out slim/output_vcf/offspring/best/best50_parent")
# 0 variants removed, 430782 total

# export pairs
write.table(final_sample, "filter/maf/offspring/75_parents.txt", row.names = F, col.names = F, quote = F, sep = "\t") # for prosperity
fam <- read.table("slim/output_vcf/offspring/best/best50_parent.fam")
for (i in seq(1, nrow(final_sample), by = 1)) {
  export <- filter(fam, V2 %in% c(final_sample$male[i], final_sample$female[i]))%>%
    select(1:2)%>%
    write.table("filter/maf/offspring/parents.txt", row.names = F, col.names = F, quote = F, sep = "\t")
  system(paste0("plink2 --bfile slim/output_vcf/offspring/best/best50_parent --keep filter/maf/offspring/parents.txt --export vcf-4.2 --out filter/maf/offspring/75/", final_sample$pair[i]))
  file.remove(paste0("filter/maf/offspring/75/", final_sample$pair[i], ".log"))
}
