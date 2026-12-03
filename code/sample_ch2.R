# sample founders and supplement for ch2
suppressPackageStartupMessages(library(tidyverse, quietly = T))

# define arguments
args <- commandArgs(trailingOnly = TRUE)
m <- as.numeric(args[1])
sup <- as.numeric(args[2])
f <- args[3]

# sample offspring to ensure unique parents
fam <- read.table(paste0("slim/files/all", f, "_parents.txt"))
if (f == 50) {
  unique_dad <- sample(unique(fam$V3), 4) # sample 4 unique parent one
  repeat {
    sample <- fam%>%
      filter(V3 %in% unique_dad)%>%
      slice_sample(n = 1, by = V3) # sample 1 from each parent one
    if (n_distinct(sample$V4 == 4)) { break } # if there are 4 unique parent two, break
  }
} else {
  unique_dad <- sample(unique(fam$V3), 4) # sample 4 unique parent one
  repeat {
    sample <- fam%>%
      filter(V3 %in% unique_dad)%>%
      slice_sample(n = 1, by = V3) # sample 1 from each parent one
    if (any(sample$V3 %in% sample$V4) == F) { break } # if none of parent 1 = any of F1 parent 1, break
  }
}
founders <- select(sample, 1:2)
write.table(founders, "slim/files/ch2/founders.txt", row.names = F, col.names = F, quote = F, sep = "\t")

# sample founders
system(paste0("plink2 --bfile slim/input_vcf/offspring/all", f, " --keep slim/files/ch2/founders.txt --silent --export vcf-4.2 --make-bed --out slim/input_vcf/ch2/founders"))

# sample supplement (no founders)
n <- m * (60 / sup)
supplements <- anti_join(fam, founders, by = "V2")%>%
  slice_sample(n = n)%>%
  select(1:2)%>%
  write.table("slim/files/ch2/supplements.txt", row.names = F, col.names = F, quote = F, sep = "\t")
system(paste0("plink2 --bfile slim/input_vcf/offspring/all", f, " --keep slim/files/ch2/supplements.txt --silent --export vcf-4.2 --make-bed --out slim/input_vcf/ch2/supplements"))
