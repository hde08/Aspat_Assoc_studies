#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/variant_filtration_imputation/format_geno_pheno_files_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms
#SBATCH --partition=local

### JOB NAME
#SBATCH 

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=5G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/reformat_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/reformat_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=12     	# job array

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

##########################################################################################
########### 1. Prepare files for quantitative genetics analyses            ###############
##########################################################################################

#Required input files
#1. Genotypes in vcf format
#2. Phenotypes in ped format

#If formatting for GWAS
GENO_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

#If formatting for heritability estimates
#GENO_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"

PHENO_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Phenotypic_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=15
MISS=30
FILT="_DP3_allrelated"

TRAIT="Chlorophyll"
METRIC="ED25_raw"
#METRIC="ED50_raw"
#METRIC="6C_BLUE"

#METRIC="ED25_sitecentered_RINT"
#METRIC="ED25_sitecentered_raw"
#METRIC="ED25_raw"
#METRIC="ED25_sitecentered_raw"
#METRIC="6C_sitecentered_raw"

#TRAIT="In_situ_MIG"
#METRIC="raw"
###
#TRAIT="In_situ_mortality"
#METRIC="binary"


#File for GWAS
VCF="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_sp_bg_imputed_maf0.05_gf95"

#File for heritability estimates
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_DP3_maf0.01_hwe_relat0.2_Group${G}"

#Joint filtering of both GBR populations 
#G=12
#VCF="aspat_clean_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group${G}"

#OUTPUT="aspat_SNP_GQ${GQ}_${MISS}mis_relat0.2_Group${G}_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"

#Output for heritability estimates
#OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

#Output for GWAS
OUTPUT="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"

#Joint filtering of both GBR populations 
#OUTPUT="aspat_clean_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group12_${TRAIT}_${METRIC}"
#
#OUTPUT="aspat_clean_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group12_${TRAIT}_${METRIC}"


#1. Convert input vcf file to bed format 

#For the Central/Northern GBR population (=Group1), HICK and ST CRISPIN sites are removed for the acute stress data as tests failed at these sites, and retaining them in the bed file might influence the results through the kinship matrix 
#For other populations, individual with missing data are used to compute the kinship matrix but are not considered in the association tests. 


#if [[ ( "$G" == "1" || "$G" == "12" || "$G" == "123" ) && "$TRAIT" == "Chlorophyll" ]]; then
#  echo "C/N GBR population, remove HICKS and ST CRISPIN sites where there is no phenotype data"
#  
#  bcftools query -l "${GENO_DIR}${VCF}.vcf.gz" \
#  | grep -E "HICK|STCR" \
#  | awk '{print "0", $1}' \
#  > "${OUTDIR}remove_HICK_STCR.txt"
#  
#  plink --vcf "${GENO_DIR}${VCF}.vcf.gz" --remove "${OUTDIR}remove_HICK_STCR.txt" --allow-extra-chr --const-fid --recode --out "${OUTDIR}${VCF}"
#  
#else
#  echo "Not C/N GBR data and acute stress data, process normally "
#  
#  plink --vcf "${GENO_DIR}${VCF}.vcf.gz" --allow-extra-chr --const-fid --recode --out "${OUTDIR}${VCF}"
#  
#fi

#2. Insert phenotype values in the ped file 

#{ head -n 1 "${PHENO_DIR}${TRAIT}_${METRIC}_Group1.txt"; \
#  tail -n +2 "${PHENO_DIR}${TRAIT}_${METRIC}_Group1.txt"; \
#  tail -n +2 "${PHENO_DIR}${TRAIT}_${METRIC}_Group2.txt"; } \
#> "${PHENO_DIR}${TRAIT}_${METRIC}_Group12.txt"


PHENOTYPE="${PHENO_DIR}${TRAIT}_${METRIC}_Group${G}.txt"
GENOTYPE="${OUTDIR}${VCF}.ped"


#For each line in the ped file, replace the phenotype dummy value by the corresponding value in phenotype file 
awk -F "[[:space:]]+" '
FNR==NR {
    key = $1 "_" $2
    pheno[key] = $3
    next
}
{
    key = $1 "_" $2
    if (key in pheno) {
        $6 = pheno[key]
    }
    printf "%s %s %s %s %s %s", $1, $2, $3, $4, $5, $6
    for (i = 7; i <= NF; i++) {
        printf " %s", $i
    }
    printf "\n"
}' "$PHENOTYPE" "$GENOTYPE" > "${OUTDIR}${OUTPUT}.ped"


#Recreate corresponding bim,bed and fam file
plink --ped "${OUTDIR}${OUTPUT}.ped" --map "${OUTDIR}${VCF}.map" --allow-extra-chr --const-fid --make-bed --out "${OUTDIR}${OUTPUT}"

rm "${OUTDIR}${OUTPUT}.nosex"
rm "${OUTDIR}${OUTPUT}.log"

###Generate the same bim,bed, fam files with different levels of missing data (for heritability estimates)
#
#NEW_OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_10mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"
#
#plink --bfile "${OUTDIR}${OUTPUT}" --allow-extra-chr --geno 0.1 --make-bed --out "${OUTDIR}${NEW_OUTPUT}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*
#
#cp "${OUTDIR}${OUTPUT}.fam" "${OUTDIR}${NEW_OUTPUT}.fam"
#cp "${OUTDIR}${OUTPUT}.ped" "${OUTDIR}${NEW_OUTPUT}.ped"
#
#NEW_OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_05mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"
#
#plink --bfile "${OUTDIR}${OUTPUT}" --allow-extra-chr --geno 0.05 --make-bed --out "${OUTDIR}${NEW_OUTPUT}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*
#
#cp "${OUTDIR}${OUTPUT}.fam" "${OUTDIR}${NEW_OUTPUT}.fam"
#cp "${OUTDIR}${OUTPUT}.ped" "${OUTDIR}${NEW_OUTPUT}.ped"
#
#rm "${OUTDIR}${OUTPUT}.fam" "${OUTDIR}${NEW_OUTPUT}.nosex"
#rm "${OUTDIR}${OUTPUT}.fam" "${OUTDIR}${NEW_OUTPUT}.log"
#
##Verify the output using head (check phenotype value corresponds to value in original phenotype file ) 
##awk '{print $2, $6}' aspat_SNP_GQ15_30mis_relat0.2_Group2_imputed_maf0.05_gf95_Chlorophyll_ED25_RINT.ped | tail
#








