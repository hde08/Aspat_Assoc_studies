#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/GEA_pipeline_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GEA

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gea_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gea_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1,3,4  	# job array 1-6%2      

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


rm $PBS_NODEFILE

###############################################################################################
########### 1. Detect loci associated with environmental gradients using RDA ##################
###############################################################################################

#This script enables to run a GEA pipeline composed of several steps, all in one go in order to automatize the process in a faster and more convenient way. The script can be refined to be ran across multiple populations and parameters setting in an efficient way. 

#1.1 Perform genome scans based on RDA 

G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
GQ=15 #Genotype quality filter
MISS=30 #Missingness filter before imputation
analysis="multivariate" #Type of RDA (multivariate/univariate)
vars="DHW_max" #Predictors considered in the RDA model, only relevant if type=="univariate"
vars="SST_mean"
vars="DHW_max,SST_mean"
axes=2 #Number of RDA axes retained to detect outlier loci 
filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information

#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}'))"

#1.1.1 Dense SNP regions with many correlated SNPs cause issue in the RDA framework causing extreme SNP loadings. 
#To prevent this we first downsample the most dense SNP region prior to performing the analysis 
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9"
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}'))"

#1.2 Perform a RDA with environmental permutations to generate a null distribution
#G=3
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9"
#permut=${SLURM_ARRAY_TASK_ID}
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA_permutation.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}',permutation='${permut}'))"

#1.3 As an alternative perform the GEA using univariate method Kendall Thau 
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/kendall_thau.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', vars = '${vars}',filt='${filt}'))"

#Perform permutations with the Kendall thau method
#G=4
#permut=${SLURM_ARRAY_TASK_ID}
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/kendall_thau_permutation.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', vars = '${vars}',filt='${filt}',permutation='${permut}'))"

###############################################################################################
########### 2. Aggregate SNP scores using the WZA method                     ##################
###############################################################################################

#Use the pvalues from the RDA to apply the WZA method (Booker 2023)
#We observe LD decays rapidly within each population (r2<0.2 within 1-2kb). Following autho's recommandation we compute windows scores based on a window size larger than LD decay (5kb) and compare the results to other window sizes (10 and 20 kb). 

#2.1 First we compute the WZA for the real data
#G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#analysis="multivariate" #Type of RDA (multivariate/univariate)
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
#method="RDA"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#RDA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $RDA_OUTPUT \
#  $WZA_OUTPUT \
#  F \
#  $method
#  
#done


#2.2 Then we compute it for RDA based on environmental permutations
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#analysis="multivariate" #Type of RDA (multivariate/univariate)
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
#method="RDA"
#
#G=4
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#permut=${SLURM_ARRAY_TASK_ID}
#
#RDA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_permut${permut}.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_permut${permut}_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $RDA_OUTPUT \
#  $WZA_OUTPUT \
#  T \
#  $method
#done

#2.3 Apply the WZA method by gene rather than by genomic window 
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#analysis="multivariate" #Type of RDA (multivariate/univariate)
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
#method="RDA"
#
#G=${SLURM_ARRAY_TASK_ID}
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#RDA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues.txt"
#
#WZA_FILE="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_permut${permut}_WZA_format_Gene.csv"
#  
#WZA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_Gene.csv"
#
#SIZE=0
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_Gene_slurm.sh \
#$SIZE \
#$VCF \
#$WZA_FILE \
#$RDA_OUTPUT \
#$WZA_OUTPUT \
#F \
#$method












#2.3 Apply the WZA method to the output of Kendall thau correlation
#G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information
#method="kendall"
#vars="DHW_max"
##vars="SST_mean"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#KENDALL_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $KENDALL_OUTPUT \
#  $WZA_OUTPUT \
#  "F" \
#  $method
#  
#done


#Aggregate by gene for kendall thau
GQ=15 #Genotype quality filter
MISS=30 #Missingness filter before imputation
analysis="multivariate" #Type of RDA (multivariate/univariate)
filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information
method="kendall"
vars="DHW_max"
#vars="SST_mean"
G=${SLURM_ARRAY_TASK_ID}

VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"

KENDALL_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}.txt"

WZA_FILE="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_WZA_format_Gene.csv"
  
WZA_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_Gene.csv"

SIZE=0

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_Gene_slurm.sh \
$SIZE \
$VCF \
$WZA_FILE \
$KENDALL_OUTPUT \
$WZA_OUTPUT \
F \
$method

#Same for permutations 
#G=4
#permut=${SLURM_ARRAY_TASK_ID}
#
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information
#method="kendall"
#vars="DHW_max"
#vars="SST_mean"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#KENDALL_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_permut${permut}_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $KENDALL_OUTPUT \
#  $WZA_OUTPUT \
#  "T" \
#  $method
#  
#done

#Extract significant SNPs in one population in other population to look at their allelic frequencies
INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/"
GENO_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

GROUP_LIST=(1 3 4)

for G in "${GROUP_LIST[@]}"; do
    for G2 in "${GROUP_LIST[@]}"; do

            BED="${INDIR}RDA_DHW_max_SST_mean_Group${G2}_signif_SNPs.bed"

            VCF="${GENO_DIR}aspat_clean_all_chr_SNP_GQ15_30mis_imiss_allrelated_Group${G}_shapeit5_phased_beagle_imputed.vcf.gz"

            OUT="${INDIR}RDA_signifSNPs_Group${G}_identifiedIn_Group${G2}"

            echo "Group${G}: SNPs identified in Group${G2}"

            bcftools view \
                -R "$BED" \
                "$VCF" \
                -Oz \
                -o "${OUT}.vcf.gz"

            bcftools index -t "${OUT}.vcf.gz"

            plink \
            --vcf "${OUT}.vcf.gz" \
            --const-fid \
            --allow-extra-chr \
            --keep-allele-order \
            --set-missing-var-ids @:#[Aspat] \
            --recode A \
            --out "$OUT"
            
            rm "${OUT}.vcf.gz"
            rm "${OUT}.vcf.gz.tbi"
            rm "${OUT}.nosex"
            rm "${OUT}.log"

    done
done
