#!/bin/bash

# exit if a command exits with a non-zero status (aka failed)
set -e

# set constants
niter=500
m=1
sup=1
f=50
k=30
sample_code="code/sample_ch2.R"
founder_gd="code/calc_gd_founders.R"
slim_code="slim/code/101526_ch2.slim"
format_code="code/process_slim_vcf_ch2.R"
calcgd_code="code/calc_gd_ch2.R"

for i in $(seq 1 $niter); do
echo "====================================================="
echo "Iteration $i for ch2 ${f}% m = ${m} sup = ${sup}"
echo "====================================================="

# sample founders and supplements
echo -e "\nSampling founders and supplements..."
Rscript ${sample_code} ${m} ${sup} ${f}

# log results
echo -e "\nLogging results for founders..."
Rscript ${founder_gd} ${i} ${m} ${sup} ${f} ${k}

# run slim - specify migration rate
echo -e "\nRunning SLiM..."
slim -d k=${k} -d iter=${i} -d mig_rate=${m} -d sup=${sup} ${slim_code}

# # continue to next iteration if extinct
if [ ! -f slim/output_vcf/ch2/*.vcf ]; then
echo -e "\nExtinct before tick 11, starting next iteration..."
continue
fi

# loop through output folder
for file in slim/output_vcf/ch2/*.vcf; do
filename=$(basename "$file" .vcf)

# extract samples and gt
echo -e "\nExtract samples and genotype..."
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "slim/output_vcf/ch2/${filename}.vcf" > "slim/output_vcf/ch2/${filename}_gt.txt"
bcftools query -l "slim/output_vcf/ch2/${filename}.vcf" > "slim/output_vcf/ch2/${filename}_samples.txt"

# format output VCF
echo -e "\nStitching VCFs..."
Rscript ${format_code} ${filename}

# calculate het
echo -e "\nCalculating heterozygosity..."
if ! plink2 --bfile "slim/output_vcf/ch2/${filename}" --silent --freq --out "slim/output/ch2/gd/${filename}"; then
echo "====================== plink freq failed ======================"
exit
fi
if ! plink2 --bfile "slim/output_vcf/ch2/${filename}" --silent --het --read-freq "slim/output/ch2/gd/${filename}.afreq" --out "slim/output/ch2/gd/${filename}"; then
echo "====================== plink het failed ======================"
exit
fi

# calculate ROH
echo -e "\nCalculating ROH..."
if ! bcftools roh -G30 -e - --rec-rate 1.1e-8 "slim/output_vcf/ch2/${filename}.vcf" -Or -o "slim/output/ch2/gd/${filename}_roh.txt"; then
echo "====================== bcftools ROH failed ======================"
exit
fi

# log results
echo -e "\nLogging results..."
Rscript ${calcgd_code} ${filename} ${i} ${m} ${sup} ${f} ${k}

# remove file
rm slim/output_vcf/ch2/${filename}*
rm slim/output/ch2/gd/${filename}*
done

rm slim/input_vcf/ch2/*
done

echo -e "\nAll iterations finished\n"