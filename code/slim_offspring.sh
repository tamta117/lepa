#!/bin/bash

# exit if a command exits with a non-zero status (aka failed)
set -e

# set constants
f=50
parent_dir="filter/maf/offspring/${f}"
slim_code="slim/code/120126_offspring.slim"
format_code="code/process_slim_vcf_offspring.R"
calcgd_code="code/calc_gd_offspring.R"

for file in "$parent_dir"/*; do

# clean up file name
# #: removes prefix up to first character of interest
# ##: removes prefix up to last character of interest
# %: removes suffix after last character of interest
filename="${file##*/}" # removes everything up to final /
filename="${filename%.*}" # removes everything after .

echo "====================================================="
echo "Starting simulation for ${filename}"
echo "====================================================="

# run slim
echo -e "\nRunning SLiM"
slim -d "pair='${filename}'" -d "f='${f}'" ${slim_code}

# extract genotypes and samples
echo -e "\nExtract samples and genotype..."
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "slim/output_vcf/offspring/raw/${f}/${filename}.vcf" > "slim/output_vcf/offspring/raw/${f}/${filename}_gt.txt"

# format output VCF
echo -e "\nFormatting VCFs"
Rscript ${format_code} ${filename} ${f}

# calculate het
echo -e "\nCalculating heterozygosity for ${filename}"
if ! plink2 --bfile "slim/output_vcf/offspring/bfile/${f}/${filename}" --silent --freq --out "slim/output/offspring/gd/${f}/${filename}"; then
echo "====================== plink freq for ${filename} failed ======================"
exit
fi
if ! plink2 --bfile "slim/output_vcf/offspring/bfile/${f}/${filename}" --silent --het --read-freq "slim/output/offspring/gd/${f}/${filename}.afreq" --out "slim/output/offspring/gd/${f}/${filename}"; then
echo "====================== plink het for ${filename} failed ======================"
exit
fi

# calculate ROH
echo -e "\nCalculating ROH for ${filename}"
if ! plink --bfile "slim/output_vcf/offspring/bfile/${f}/${filename}" --silent --homozyg --homozyg-gap 1000 --homozyg-window-snp 100 --homozyg-kb 500 --homozyg-snp 50 --homozyg-window-het 3 --homozyg-het 20 --homozyg-window-threshold 0.02 --out "slim/output/offspring/gd/${f}/${filename}"; then
echo "====================== plink ROH for ${filename} failed ======================"
exit
fi

# find best offspring
echo -e "\nLogging results"
Rscript ${calcgd_code} ${filename} ${f}

# subset best offspring
echo -e "\nSubsetting best offspring"
plink2 --bfile "slim/output_vcf/offspring/bfile/${f}/${filename}" --silent --allow-extra-chr --chr-set 17 --keep "slim/output/offspring/best/${f}/${filename}.txt" --make-bed --out "slim/output_vcf/offspring/best/${f}/${filename}"

# remove files
# rm slim/output_vcf/offspring/raw/${f}/${filename}*
# rm slim/output_vcf/offspring/processed/${f}/${filename}*
rm slim/output/offspring/gd/${f}/${filename}*
rm slim/output/offspring/best/${f}/${filename}*
# rm filter/maf/offspring/${f}/${filename}*
done

echo -e "\nAll iterations finished\n"