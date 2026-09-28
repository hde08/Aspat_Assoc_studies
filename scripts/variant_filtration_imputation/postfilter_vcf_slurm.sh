#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/variant_filtration_imputation/postfilter_vcf_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms
#SBATCH --partition=local

### JOB NAME
#SBATCH 

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/postfilter_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/postfilter_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=123       	# job array

### Ressources

# This job's working directory :
echo Working Directory is $SLURM_SUBMIT_DIR
export PBS_O_WORKDIR=$SLURM_SUBMIT_DIR

echo Running on host `hostname`
echo Time is `date`
echo Directory is `pwd`
echo NTASKS $SLURM_NTASKS

echo This job runs on the following processors :
##PBS_NODEFILE=`srun hostname`
PBS_NODEFILE=$SLURM_SUBMIT_DIR/node_list_$SLURM_JOB_ID.txt
printf '%s\n' `srun hostname` > $PBS_NODEFILE
export PBS_NODEFILE=$PBS_NODEFILE

###echo `cat $SLURM_JOB_NODELIST`
#`scontrol show hostnames $SLURM_JOB_NODELIST`

NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`
echo This job has allocated $NPROCS cpus
echo This job has allocated $NNODES servers

### Ressources : Load compatible java version
#module load gcc-11.4.1/jdk/17.0.2_openjdk-rplh5ry


# This job's working directory :
echo Working Directory is $PBS_O_WORKDIR
cd $PBS_O_WORKDIR

ulimit -s unlimited

rm $PBS_NODEFILE

################################################################################
########### 1. Filtration of SNP following imputation ###############
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=15
MISS=30
FILT="_DP3_allrelated"

IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"

IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed.vcf.gz"

#1.1 Filtration of related individuals and sites with MAF<0.05
KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"

#Convert txt files of samples ID to plink format 
awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${KEEP_SAMPLES}" > "${KEEP_SAMPLES/filelist/plinkformat.filelist}"

NEW_FILT="_relat0.2"
FILTERED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_imputed"
FILTERED_MAF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_imputed_maf0.05"

FILTERED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed"
FILTERED_MAF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed_maf0.05"
FILTERED_MAF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed_nomaf"

##Remove related individuals
plink --vcf "${IMPUTED_VCF}" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --out "${FILTERED_VCF}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 

#Safe alternative to preserve phasing
#bcftools view \
#    -S "${KEEP_SAMPLES}" \
#    -i 'MAF>0.05' \
#    -Oz -o "${FILTERED_MAF_VCF}.vcf.gz" \
#    "$IMPUTED_VCF"

bcftools view \
    -S "${KEEP_SAMPLES}" \
    -Oz -o "${FILTERED_MAF_VCF}.vcf.gz" \
    "$IMPUTED_VCF"

#
##rm "${FILTERED_VCF}.log"
##rm "${FILTERED_VCF}.nosex"
#
##Compute distribution of hwe statistic
#plink --vcf "${FILTERED_VCF}.vcf.gz" --allow-extra-chr --out "${FILTERED_VCF}" \
# --hardy --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#
##Remove sites with MAF<0.05
# plink --vcf "${FILTERED_VCF}.vcf.gz" --allow-extra-chr --maf 0.05 --out "${FILTERED_MAF_VCF}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#rm "${FILTERED_MAF_VCF}.log"
#rm "${FILTERED_MAF_VCF}.nosex"
#
##1.2 Filtration of sites with max genotype frequency >0.95
#FILTERED_MAF_GF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_imputed_maf0.05_gf95"
#
#FILTERED_MAF_GF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95"
#
##Compute genotype frequencies for each site
#plink --vcf "${FILTERED_MAF_VCF}.vcf.gz" --allow-extra-chr --freqx --out "${FILTERED_MAF_VCF}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#rm "${FILTERED_MAF_VCF}.log"
#rm "${FILTERED_MAF_VCF}.nosex"
#    
###Extract bed file with sites that have max genotype frequency < 95%
#awk 'NR>1 {
#    total = $5 + $6 + $7;
#    if (total == 0) next;
#    max_gf = ($5 > $6 ? ($5 > $7 ? $5 : $7) : ($6 > $7 ? $6 : $7)) / total;
#    if (max_gf > 0.95) {
#        # Extract the chromosome and start position from $2 (e.g., scaffold_1:13381264[Aspat])
#        chrom = substr($2, 1, index($2, ":") - 1);  # Extract chromosome (before the colon)
#        start = substr($2, index($2, ":") + 1, index($2, "[") - index($2, ":") - 1);  # Extract start position
#        # Print the chromosome, start position, and end position (start + 1)
#        print chrom "\t" start "\t" start+1;
#    }
#}' "${FILTERED_MAF_VCF}.frqx" > "${FILTERED_MAF_VCF}_exclude_variants.bed"
#
#
##Use bed file to filter out sites
#vcftools --gzvcf "${FILTERED_MAF_VCF}.vcf.gz" --exclude-bed "${FILTERED_MAF_VCF}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${FILTERED_MAF_GF_VCF}.vcf.gz"
#
##Convert to raw format for importing in R
#plink --vcf "${FILTERED_MAF_GF_VCF}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${FILTERED_MAF_GF_VCF}"
#
#rm "${FILTERED_MAF_GF_VCF}.log"
#rm "${FILTERED_MAF_GF_VCF}.nosex"
#rm "${FILTERED_MAF_VCF}_exclude_variants.bed"
#rm "${FILTERED_MAF_VCF}.frqx"
    
#Final notes on number of retained individuals and SNPs across datasets after applying MAF and genotype frequency filters 
#Group1 : 624 samples / GQ20, 30mis : 301,039 SNPs / GQ15, 30mis : 2,070,076 SNPs
#Group2 : 133 samples / GQ20, 30mis : 349,451 SNPs / GQ15, 30mis : 2,164,409 SNPs
#Group3 : 157 samples / GQ20, 30mis : 1,514,506 SNPs / GQ15, 30mis : 3,784,696 SNPs
#Group4 : 67 samples  / GQ20, 30mis : 1,289,340 SNPs / GQ15, 30mis : 3,460,858 SNPs

#Put here new sample sizes 

################################################################################
########### 2. Filtration of pooled datasets                     ###############
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=15
MISS=30
FILT="_DP3_allrelated"

IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed.vcf.gz"

#1.1 Filtration of related individuals and sites with MAF<0.05
#Also directly remove other PCA outliers from Group2 that were too much releated

#cat "${INDIR}${BASE}_filtered_2_relat0.2_Group1.filelist.txt" "${INDIR}${BASE}_filtered_2_relat0.2_Group2.filelist.txt" > "${INDIR}${BASE}_filtered_2_relat0.2_Group12.filelist.txt"
#
#cat "${INDIR}${BASE}_filtered_2_relat0.2_Group12.filelist.txt" | grep -v "RRAP_ECT01_2022_Aspat_FITR_1683" | grep -v "RRAP_ECT01_2022_Aspat_CBLM_1634" > tmp.txt
#
#mv tmp.txt "${INDIR}${BASE}_filtered_2_relat0.2_Group12.filelist.txt"
#
#cat "${INDIR}${BASE}_filtered_2_relat0.2_Group1.filelist.txt" "${INDIR}${BASE}_filtered_2_relat0.2_Group2.filelist.txt" "${INDIR}${BASE}_filtered_2_relat0.2_Group3.filelist.txt" > "${INDIR}${BASE}_filtered_2_relat0.2_Group123.filelist.txt"
#
#cat "${INDIR}${BASE}_filtered_2_relat0.2_Group123.filelist.txt" | grep -v "RRAP_ECT01_2022_Aspat_FITR_1683" | grep -v "RRAP_ECT01_2022_Aspat_CBLM_1634" > tmp.txt
#
#mv tmp.txt "${INDIR}${BASE}_filtered_2_relat0.2_Group123.filelist.txt"


KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"

#Convert txt files of samples ID to plink format 
awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${KEEP_SAMPLES}" > "${KEEP_SAMPLES/filelist/plinkformat.filelist}"

NEW_FILT="_relat0.2"

FILTERED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed"
FILTERED_MAF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed_maf0.05"

##Remove related individuals
plink --vcf "${IMPUTED_VCF}" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --out "${FILTERED_VCF}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 

#Safe alternative to preserve phasing
#bcftools view \
#    -S "${KEEP_SAMPLES}" \
#    -i 'MAF>0.05' \
#    -Oz -o "${FILTERED_MAF_VCF}.vcf.gz" \
#    "$IMPUTED_VCF"

#
#rm "${FILTERED_VCF}.log"
#rm "${FILTERED_VCF}.nosex"

#Compute distribution of hwe statistic
plink --vcf "${FILTERED_VCF}.vcf.gz" --allow-extra-chr --out "${FILTERED_VCF}" \
 --hardy --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 


#Remove sites with MAF<0.05
 plink --vcf "${FILTERED_VCF}.vcf.gz" --allow-extra-chr --maf 0.05 --out "${FILTERED_MAF_VCF}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 

rm "${FILTERED_MAF_VCF}.log"
rm "${FILTERED_MAF_VCF}.nosex"

#1.2 Filtration of sites with max genotype frequency >0.95
FILTERED_MAF_GF_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${NEW_FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95"

#Compute genotype frequencies for each site
plink --vcf "${FILTERED_MAF_VCF}.vcf.gz" --allow-extra-chr --freqx --out "${FILTERED_MAF_VCF}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

rm "${FILTERED_MAF_VCF}.log"
rm "${FILTERED_MAF_VCF}.nosex"
    
##Extract bed file with sites that have max genotype frequency < 95%
awk 'NR>1 {
    total = $5 + $6 + $7;
    if (total == 0) next;
    max_gf = ($5 > $6 ? ($5 > $7 ? $5 : $7) : ($6 > $7 ? $6 : $7)) / total;
    if (max_gf > 0.95) {
        # Extract the chromosome and start position from $2 (e.g., scaffold_1:13381264[Aspat])
        chrom = substr($2, 1, index($2, ":") - 1);  # Extract chromosome (before the colon)
        start = substr($2, index($2, ":") + 1, index($2, "[") - index($2, ":") - 1);  # Extract start position
        # Print the chromosome, start position, and end position (start + 1)
        print chrom "\t" start "\t" start+1;
    }
}' "${FILTERED_MAF_VCF}.frqx" > "${FILTERED_MAF_VCF}_exclude_variants.bed"


#Use bed file to filter out sites
vcftools --gzvcf "${FILTERED_MAF_VCF}.vcf.gz" --exclude-bed "${FILTERED_MAF_VCF}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${FILTERED_MAF_GF_VCF}.vcf.gz"

#Convert to raw format for importing in R
plink --vcf "${FILTERED_MAF_GF_VCF}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${FILTERED_MAF_GF_VCF}"

#Prune SNPs in large LD for RDA analyses
vcftools --gzvcf "${FILTERED_MAF_VCF}.vcf.gz" --exclude-bed "${FILTERED_MAF_VCF}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${FILTERED_MAF_GF_VCF}.vcf.gz"

LD=0.9
plink --vcf "${FILTERED_MAF_GF_VCF}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 $LD --out "${FILTERED_MAF_GF_VCF}_LD${LD}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

plink --vcf "${FILTERED_MAF_GF_VCF}.vcf.gz" --allow-extra-chr --extract "${FILTERED_MAF_GF_VCF}_LD${LD}.prune.in" --out "${FILTERED_MAF_GF_VCF}_LD${LD}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 

plink --bfile "${FILTERED_MAF_GF_VCF}_LD${LD}" --allow-extra-chr --recode A --const-fid --out "${FILTERED_MAF_GF_VCF}_LD${LD}"

#Group1, GQ15, r2<0.9 : 1,555,085 SNPs
#Group3, GQ15, r2<0.9 : 2,368,099 SNPs
#Group4, GQ15, r2<0.9 : 1,868,721 SNPs


rm "${FILTERED_MAF_GF_VCF}.log"
rm "${FILTERED_MAF_GF_VCF}.nosex"
rm "${FILTERED_MAF_VCF}_exclude_variants.bed"
rm "${FILTERED_MAF_VCF}.frqx"

#Group12 : 755 samples  GQ15, 30mis : 1,741,053 SNPs
#Group123 : 912 samples  GQ15, 30mis : 1,699,912 SNPs

