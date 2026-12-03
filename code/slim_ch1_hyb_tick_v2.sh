#!/bin/bash

# exit if a command exits with a non-zero status (aka failed)
set -e

# set constants
niter=500
sup=1
m=1
slim_code="slim/code/090226_ch1_hyb"
format_code="code/process_slim_vcf_hyb_v2.R"
calcgd_code="code/calc_gd_for_slim_hyb_tick.R"
rscript="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
plink1="/c/Users/kutlt017/Documents/plink_win64_20250819/plink.exe"
plink2="/c/Users/kutlt017/Documents/plink2_win64_20260504/plink2.exe"

for i in $(seq 1 $niter); do
echo "====================================================="
echo "Starting iteration $i for hyb duration ${duration}"
echo "====================================================="

# run slim - specify migration rate
echo -e "\nRunning SLiM..."
slim -d duration=${duration} -d iter=${i} ${slim_code}

# continue to next iteration if extinct
if [ ! -f "slim/output_vcf/ch1/hyb21.vcf" ]; then
echo -e "\nPopulation extinct, starting next iteration..."
continue
fi

for t in $(seq 21 20 61); do
file="hyb${t}"
# extract samples and gt
echo -e "\nExtract samples and genotype..."
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "slim/output_vcf/ch1/${file}.vcf" > "slim/output_vcf/ch1/${file}_gt.txt"
bcftools query -l "slim/output_vcf/ch1/${file}.vcf" > "slim/output_vcf/ch1/${file}_samples.txt"

# format output VCF
echo -e "\nStitching VCFs..."
"$rscript" ${format_code} ${file}

# calculate het
echo -e "\nCalculating heterozygosity..."
if ! "$plink2" --bfile "slim/output_vcf/ch1/${file}" --silent --freq --out "slim/output/ch1/gd/${file}"; then
echo "====================== plink freq failed ======================"
exit
fi
if ! "$plink2" --bfile "slim/output_vcf/ch1/${file}" --silent --het --read-freq "slim/output/ch1/gd/${file}.afreq" --out "slim/output/ch1/gd/${file}"; then
echo "====================== plink het failed ======================"
exit
fi

# calculate pi
echo -e "\nCalculating pi..."
if ! vcftools --vcf "slim/output_vcf/ch1/${file}.vcf" --window-pi 150000 --out "slim/output/ch1/gd/${file}" 2>/dev/null; then
echo "====================== vcftools pi failed ======================"
exit
fi

# calculate ROH
echo -e "\nCalculating ROH..."
if ! bcftools roh -G30 -e - --rec-rate 1.1e-8 "slim/output_vcf/ch1/${file}.vcf" -Or -o "slim/output/ch1/gd/${file}_roh.txt"; then
echo "====================== bcftools ROH failed ======================"
exit
fi

# log results
echo -e "\nLogging results..."
"$rscript" ${calcgd_code} ${file} ${i} ${duration} ${m} ${sup}

# remove file
rm "slim/output_vcf/ch1/${file}.vcf"
done
done

echo -e "\nAll iterations finished\n"