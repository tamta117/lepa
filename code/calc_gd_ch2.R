# automate logging GD
suppressPackageStartupMessages(library(tidyverse, quietly = T))

# define arguments
args <- commandArgs(trailingOnly = TRUE)
file <- args[1]
iter <- args[2]
mig_rate <- args[3]
sup <- args[4]
f <- args[5]
k <- args[6]

# set constants
tick <- str_extract(file, "\\d+")

#### local af -----------------------------------------------------------------------------------------------------------
system(paste0("plink --bfile slim/output_vcf/ch2/", file, " --freq --family --out slim/output/ch2/gd/", file))
outliers <- read.table("filter/maf/maf0.1_thin_outliers.txt", header = T)
af <- read.table(paste0("slim/output/ch2/gd/", file, ".frq.strat"), header = T)%>%
  janitor::clean_names()%>%
  semi_join(outliers, by = c("chr", "snp"))%>%
  left_join(outliers, by = c("chr", "snp"))%>%
  mutate(af = if_else(REF == a2, 1 - maf, maf))%>%
  summarise(laf = mean(af))

#### het ----------------------------------------------------------------------------------------------------------------
het <- read.table(paste0("slim/output/ch2/gd/", file, ".het")) %>%
  mutate(ho = (V5 - V3) / 430782)%>%
  summarise(ho = mean(ho),
            n = n())

#### FROH ----------------------------------------------------------------------------------------------------------------
roh <- tryCatch(read.table(paste0("slim/output/ch2/gd/", file, "_roh.txt")), error = function(e) {
  if (grepl("no lines available in input", conditionMessage(e), fixed = T)) { data.frame(roh = NA) }})
if (ncol(roh) > 1) {
  colnames(roh) <- c("type", "sample", "chromosome", "start", "end", "length_bp", "n_markers", "quality")
  roh <- roh%>%
    filter(quality >= 30 & length_bp >= 5000000)%>%
    group_by(sample)%>%
    summarise(bp_sum = sum(length_bp))%>%
    mutate(FROH = bp_sum / 2.47e9)%>%
    summarise(roh = mean(FROH))
}

#### log file ------------------------------------------------------------------------------------------------------------
log <- bind_cols(af, het, roh)%>%
  mutate(iter = iter,
         sup = sup,
         m = mig_rate,
         tick = tick,
         f = f,
         k = k)%>%
  select(iter, f, k, m, sup, tick, n, ho, roh, laf)
outfile <- "slim/output/ch2/log/gd.txt"
write.table(log, outfile, append = T, row.names = F, col.names = !file.exists(outfile), sep = "\t", quote = F)
