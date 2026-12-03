# automate logging GD results
suppressPackageStartupMessages(library(tidyverse, quietly = T))

# set constants
args <- commandArgs(trailingOnly = TRUE)
pair <- args[1]
f <- args[2]

#### het ----------------------------------------------------------------------------------------------------------------

het <- read.table(paste0("slim/output/offspring/gd/", f, "/", pair, ".het")) 

#### FROH ----------------------------------------------------------------------------------------------------------------

roh <- read.table(paste0("slim/output/offspring/gd/", f, "/", pair, ".hom.indiv"), header = T) 

#### find average indv ---------------------------------------------------------------------------------------------------

best <- left_join(het, roh, by = c("V2" = "IID"))%>%
  mutate(ho = (V5 - V3) / 430782,
         ho_diff = abs(ho - mean(ho)),
         froh = (KB*1000) / 2.47e9,
         froh_diff = abs(froh - mean(froh)),
         sum = ho_diff + froh_diff)%>%
  arrange(sum)

#### write subset file ---------------------------------------------------------------------------------------------------
txt <- best[1,1:2]
write.table(txt, paste0("slim/output/offspring/best/", f, "/", pair, ".txt"), row.names = F, col.names = F, quote = F)

#### write gd log --------------------------------------------------------------------------------------------------------
log <- best %>%
  slice(1)%>%
  select(pair = V2, ho, froh)
outfile <- paste0("slim/output/offspring/log/120226_", f, "_gd.txt")
write.table(log, outfile, append = T, row.names = F, col.names = !file.exists(outfile), sep = "\t", quote = F)