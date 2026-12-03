# post processing for slim output vcf
suppressPackageStartupMessages(library(tidyverse, quietly = T))
suppressPackageStartupMessages(library(genio, quietly = T))

# define arguments
args <- commandArgs(trailingOnly = TRUE)
file <- args[1]
f <- args[2]

# read in data
gt <- read.table(paste0("slim/output_vcf/offspring/raw/", f, "/", file, "_gt.txt"))
old_bim <- read.table("filter/maf/maf0.1_thin.bim")

# write new bim
# lost <- anti_join(old_bim, gt, by = c("V1", "V4" = "V2"))
# same <- semi_join(old_bim, gt, by = c("V1", "V4" = "V2"))
# new_bim <- bind_rows(same, lost)%>%
#   arrange(V1, V4)
# write.table(new_bim, paste0("slim/output_vcf/offspring/bfile/", f, "/", file, ".bim"), row.names = F, col.names = F, quote = F)
write.table(old_bim, paste0("slim/output_vcf/offspring/bfile/", f, "/", file, ".bim"), row.names = F, col.names = F, quote = F)

# attach lost loci to new bed
lost <- anti_join(old_bim, gt, by = c("V1", "V4" = "V2"))
new_bed <- gt %>%
  semi_join(old_bim, by = c("V1", "V2" = "V4"))%>%
  bind_rows(select(lost, c(V1, V2 = V4)))%>%
  arrange(V1, V2)

# log file if nloci != 430782
if (nrow(new_bed) != 430782) {
  missing <- anti_join(old_bim, new_bed, by = c("V1", "V4" = "V2"))%>%
    mutate(pair = file)%>%
    select(pair, snp = V2)%>%
    write.table("slim/output/offspring/log/50_missingloci.txt", append = T, row.names = F, col.names = !file.exists("slim/output/offspring/log/50_missingloci.txt"), sep = "\t", quote = F)
}

# fix gt format and write new bed
final_bed <- new_bed%>%
  select(-c(1:4))%>%
  mutate(across(everything(), ~ case_when(is.na(.) | .x == "0|0" ~ "0",
                                          .x %in% c("1|1", "2|2", "1|2", "2|1") ~ "2",
                                          .x %in% c("0|1", "1|0", "2|0", "0|2") ~ "1") |>
                  as.integer(.)))
write_bed(paste0("slim/output_vcf/offspring/bfile/", f, "/", file, ".bed"), as.matrix(final_bed))  

# write new fam
new_fam <- data.frame(fid = "p1",
                      iid = paste0(file, ":", seq(1, ncol(final_bed))),
                      V3 = 0,
                      V4 = 0,
                      V5 = 0,
                      V6 = -9)
write.table(new_fam, paste0("slim/output_vcf/offspring/bfile/", f, "/", file, ".fam"), row.names = F, col.names = F, quote = F)
