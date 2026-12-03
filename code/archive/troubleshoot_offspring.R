# troubleshoot offspring sim shenanigans

# check multiallelic variants in old bim
bim <- read.table("filter/maf/maf0.1_thin.bim")
badsnp <- read.table("slim/output_vcf/offspring/best/best50_parent-merge.missnp") # 1550
inbim <- semi_join(bim, badsnp, by = c("V2" = "V1")) # 119

# let's see which pair has the badsnps
bad <- list()
for (i in files) {
  print(paste0("Checking ", i))
  bim <- read.table(paste0("slim/output_vcf/offspring/best/50/", i, ".bim"))
  bad_bim <- semi_join(bim, inbim, by = "V2")%>%
    filter(V5 != inbim$V5 | V6 != inbim$V6)
  if (nrow(bad_bim) > 0) {
    print(paste0("BAD: ", i))
    bed <- data.frame(genio::read_bed(paste0("slim/output_vcf/offspring/best/50/", i, ".bed"), n_ind = 1, m_loci = nrow(bim)))%>%
      mutate(V2 = bim$V2)%>%
      filter(V2 %in% bad_bim$V2)
    bad[[i]] <- bind_cols(bad_bim, select(bed, gt = 1))
  } else { print(paste0("Good: ", i))}
} # expecting 119 individuals --> output 114 individuals
# check E13M_840
bad_bim <- filter(bad_bim, V5 != inbim$V5)
# bad snp is 7_65586941
# it was 0/0 in both parents, random mutation introduced a C ALT and was not detected in post-processing script because it's technically not "lost"
# let's remove all new mutations, fix inbim mutations to their old REF/ALT + change their gt to 0/0

# remove new mutations
bim <- read.table("filter/maf/maf0.1_thin.bim")%>%
  select(2)%>%
  write.table("slim/output_vcf/offspring/troubleshoot/old_bim.txt", row.names = F, col.names = F, quote = F)
for (i in files) {
  system(paste0("plink --bfile slim/output_vcf/offspring/best/50/", i, " --extract slim/output_vcf/offspring/troubleshoot/old_bim.txt --make-bed --out slim/output_vcf/offspring/best/50/", i))
  remove <- list.files(path = "slim/output_vcf/offspring/best/50/", pattern = "~$", full.names = T)
  file.remove(remove)
}

# check which bim has less than 430782
kms <- list()
old_bim <- read.table("filter/maf/maf0.1_thin.bim")
for (i in files) {
  print(paste0("Checking ", i))
  bim <- read.table(paste0("slim/output_vcf/offspring/best/50/", i, ".bim"))
  if (nrow(bim) != 430782) {
    missing <- anti_join(old_bim, bim, by = "V2")
    kms[[i]] <- data.frame(pair = i,
                           snp = missing$V2)
  }
}

# check if all bad f1 is 0/0
mutant <- keep(bad, ~ any(.x$gt != 0)) # LAO04M_803 is 1/0
# let's change it to 0

# problem: some bim are less than 430782
for (i in seq(1, length(files))) {
  bim <- read.table(paste("slim/output_vcf/offspring/best/50/", files[i], ".bim"))
  if (nrow(bim) < 430782) {
    log <- read.table("slim/output/offspring/log/120126_50_gd.txt", header = T)%>%
      slice(i)%>%
      mutate(fid = "p1")%>%
      select(fid, pair)%>%
      write.table(paste0("slim/files/offspring/", files[i], ".txt"), row.names = F, col.names = F, quote = F, sep = "\t")
    system(paste0("plink --bfile slim/output_vcf/offspring/bfile/50/", files[i], " --keep slim/files/offspring/", files[i], ".txt --make-bed --out slim/output_vcf/offspring/best/50/", files[i]))
  }
}

# update inbim snps to og REF/ALT
old_bim <- read.table("filter/maf/maf0.1_thin.bim")
for (i in names(bad)) {
  print(paste0("Working on ", i))
  bim <- read.table(paste0("slim/output_vcf/offspring/best/50/", i, ".bim"))%>%
    mutate(V5 = if_else(V2 %in% bad[[i]]$V2, old_bim$V5[match(old_bim$V2, bad[[i]]$V2)], V5),
           V6 = if_else(V2 %in% bad[[i]]$V2, old_bim$V6[match(old_bim$V2, bad[[i]]$V2)], V6))
  write.table(bim, paste0("slim/output_vcf/offspring/best/50/", i, ".bim"), row.names = F, col.names = F, quote = F, sep = "\t")
  if (i == names(mutant)) {
    bed <- data.frame(gt = genio::read_bed(paste0("slim/output_vcf/offspring/best/50/", i, ".bed"), n_ind = 1, m_loci = nrow(bim)))%>%
      mutate(V2 = bim$V2,
             gt = if_else(V2 %in% bad[[i]][2], 0, gt))%>%
      select(gt)
    genio::write_bed(paste0("slim/output_vcf/offspring/best/50/", i, ".bed"), as.matrix(bed))
    file.remove(paste0("slim/output_vcf/offspring/best/50/", i, ".bed~"))
  }
  file.remove(paste0("slim/output_vcf/offspring/best/50/", i, ".bim~"))
}

#### problem: merged file has 8 variants removed from geno 0 -------------------------------------------------------------------------------------
# let's figure out which variants they are
fam <- read.table("slim/output_vcf/offspring/best/best50.fam")
bim <- read.table("slim/output_vcf/offspring/best/best50.bim")
na_bed <- data.frame(genio::read_bed("slim/output_vcf/offspring/best/best50.bed", n_ind = 792, m_loci = 430782))%>%
  set_names(fam$V2)%>%
  select(where(~ any(is.na(.x))))%>%
  mutate(snp = bim$V2)%>%
  filter(if_any(everything(), is.na))

# check their bims and beds
fam <- read.table("slim/output_vcf/offspring/bfile/50/E32M_849.fam")
bim <- read.table("slim/output_vcf/offspring/bfile/50/E32M_849.bim")
bed <- data.frame(genio::read_bed("slim/output_vcf/offspring/bfile/50/E32M_849.bed", n_ind = 100, m_loci = 430782))%>%
  set_names(fam$V2)%>%
  # select(where(~ any(is.na(.x))))%>%
  mutate(snp = bim$V2)%>%
  filter(if_any(everything(), is.na))
# we're missing 2:1 and 1:2 in processing script -- basically both alleles are ALT --> make them all 1/1

# set prolematic individuals to 1/1 aka 2
new_bed <- data.frame(genio::read_bed("slim/output_vcf/offspring/best/best50.bed", n_ind = 792, m_loci = 430782))%>%
  mutate(across(everything(), ~ if_else(is.na(.), 2, .)))

# check for any residual NAs
any(is.na(new_bed))

# write new bed
genio::write_bed("slim/output_vcf/offspring/best/best50.bed", as.matrix(new_bed))

# try geno 0
system("plink --bfile slim/output_vcf/offspring/best/best50 --geno 0 --make-bed --out slim/output_vcf/offspring/troubleshoot/best50_geno")
# 0 variants removed