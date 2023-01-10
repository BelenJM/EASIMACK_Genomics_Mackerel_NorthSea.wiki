# Preliminary filtering steps 
```
module load tools
module load ngs
module load perl/5.24.0
module load vcftools/0.1.16
# Script to filter the VCF:
# Based on filtering process from Manuzzi et al. (in prep.) and discussions with Alice Manuzzi and Romina Henriques.


# Copy the vcf file from the stacks folder
cd ../steps/filtering_vcf/
cp /home/projects/dp_00007/people/bmen/Mackerel/steps/stacks/populations.snps.vcf .

# 1. Only keep bi-allelic SNPs
vcftools --vcf populations.snps.vcf --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --out 1.biallelic
# 2. Filter out indels
vcftools --vcf 1.biallelic.recode.vcf --remove-indels --recode --recode-INFO-all --out 2.noIndels
# 3a. Filter out snps with a Minor Allele Frequency (MAF) below 0.05:
vcftools --vcf 2.noIndels.recode.vcf --maf 0.05 --recode --recode-INFO-all --out 3a.maf5
# 3b. Filter out snps with a Minor Allele Frequency (MAF) below 0.01:
vcftools --vcf 2.noIndels.recode.vcf --maf 0.01 --recode --recode-INFO-all --out 3b.maf1

# 4.MAC
vcftools --vcf 3a.maf5.recode.vcf --mac 2 --out 4.mac2 --recode
# 5. Max missing data
vcftools --vcf 4.mac2.recode.vcf --max-missing 0.8 --out 5.maxMiss80 --recode

# Some stats so we can correct the maximum missing data:
vcftools --vcf 4.mac2.recode.vcf --depth --out 4.mac2
vcftools --vcf 4.mac2.recode.vcf --missing-indv --out 4.mac2
vcftools --vcf 4.mac2.recode.vcf --site-depth --out 4.mac2
```