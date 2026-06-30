#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Heritability/h2_GCTA_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms 
#SBATCH --partition=local

### JOB NAME
#SBATCH -J h2

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/h2_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/h2_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=4		# number of cores per job

#SBATCH --array=1-3%3     	# job array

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
########### 1. Compute traits heritability using GREML #########################
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/heritability/"
COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"

G=${SLURM_ARRAY_TASK_ID}
GQ=15
MISS=30

TRAIT="Chlorophyll"
METRIC="ED25_RINT"
#METRIC="ED25_sitecentered_RINT"
#METRIC="ED50_sitecentered_raw"
METRIC="ED25_sitecentered_raw"

METRIC="ED25_raw"
#METRIC="9C_raw"
METRIC="6C_sitecentered_raw"

TRAIT="In_situ_MIG"
METRIC="raw"
#
TRAIT="In_situ_mortality"
METRIC="binary"

BIM="aspat_SNP_GQ${GQ}_${MISS}mis_relat0.2_Group${G}_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ20_10mis_DP10_maf0.05_hwe_allrelated_Group${G}_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group${G}_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ15_20mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ15_10mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ15_05mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

BIM="aspat_clean_all_chr_SNP_GQ20_20mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

#BIM="aspat_clean_all_chr_SNP_GQ20_10mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"
#
#BIM="aspat_clean_all_chr_SNP_GQ20_05mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

#BIM="aspat_clean_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group12_${TRAIT}_${METRIC}"

#1. Convert bim file to GCTA-compatible format  
sed 's/\[Aspat\]//g' "${INDIR}${BIM}.bim" > "${INDIR}${BIM}.greml.bim"

awk 'BEGIN{OFS="\t"} {gsub(/scaffold_/,"",$1); print}' \
"${INDIR}${BIM}.greml.bim" \
> "${INDIR}${BIM}.greml.tmp.bim"

#Replace the original .bim with the cleaned version
mv "${INDIR}${BIM}.greml.tmp.bim" "${INDIR}${BIM}.greml.bim"

#Copy the other files 
cp "${INDIR}${BIM}.fam" "${INDIR}${BIM}.greml.fam"
cp "${INDIR}${BIM}.ped" "${INDIR}${BIM}.greml.ped"
cp "${INDIR}${BIM}.bed" "${INDIR}${BIM}.greml.bed"


#2. Compute the genomic relationship matrix 
gcta64 --bfile "${INDIR}${BIM}.greml" --maf 0.05 --make-grm --out "${INDIR}${BIM}.greml" --thread-num 4


#Create the .phen file 
awk '{print $1, $2, $6}' "${INDIR}${BIM}.ped" > "${INDIR}${BIM}.phen"

#Compute narrow-sense heritability 
gcta64 --grm "${INDIR}${BIM}.greml" \
       --pheno "${INDIR}${BIM}.phen" \
       --reml \
       --out "${OUTDIR}${BIM}_h2"
       
#Compute narrow-sense heritability, including covariates 
COVAR="SST_peak"
COVAR="Symb_PCo2_Symb_PCo3"
COVAR="SST_peak_Symb_PCo2_Symb_PCo3"

gcta64 --grm "${INDIR}${BIM}.greml" \
       --pheno "${INDIR}${BIM}.phen" \
       --reml \
       --out "${OUTDIR}${BIM}_covar_${COVAR}_h2" \
       --qcovar "${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_${COVAR}.txt"
       
#Compute narrow-sense heritability, including covariates and reef as categorical covariate
COVAR="SST_peak"
COVAR="Symb_PCo2_Symb_PCo3"

gcta64 --grm "${INDIR}${BIM}.greml" \
       --pheno "${INDIR}${BIM}.phen" \
       --reml \
       --out "${OUTDIR}${BIM}_covariate_${COVAR}_locationID_h2" \
       --qcovar "${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_${COVAR}.txt" \
       --covar "${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_locationID.txt"

#Just controlling for locationID
gcta64 --grm "${INDIR}${BIM}.greml" \
       --pheno "${INDIR}${BIM}.phen" \
       --reml \
       --out "${OUTDIR}${BIM}_covariate_locationID_h2" \
       --covar "${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_locationID.txt"
       


#Fit several covariance matrix to estimate symbiont contribution to the overall phenotype
#printf "%s\n%s\n" \
#"${INDIR}${BIM}.greml" \
#"${INDIR}${BIM}.symbiont.greml" \
#> "${INDIR}${BIM}.mgrm.txt"
#
##Only symbiont
#gcta64 --grm "${INDIR}${BIM}.symbiont.greml" \
#       --pheno "${INDIR}${BIM}.phen" \
#       --reml \
#       --out "${OUTDIR}${BIM}_symbiont_h2"
#       
##Host and symbiont at the same time 
#gcta64 \
#  --mgrm "${INDIR}${BIM}.mgrm.txt" \
#  --pheno "${INDIR}${BIM}.phen" \
#  --reml \
#  --out "${OUTDIR}${BIM}_host_symbiont_partition"


#Estimate heritability jointly for both GBR populations -> Does not work 

#3. Try to perform LD pruning before to computing the GRM 
plink --bfile "${INDIR}${BIM}" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${INDIR}${BIM}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

plink --bfile "${INDIR}${BIM}" --allow-extra-chr --extract "${INDIR}${BIM}_LD0.2.prune.in" --out "${INDIR}${BIM}_LD0.2" --make-bed --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

#3.1. Convert bim file to GCTA-compatible format  
sed 's/\[Aspat\]//g' "${INDIR}${BIM}_LD0.2.bim" > "${INDIR}${BIM}_LD0.2.greml.bim"

awk 'BEGIN{OFS="\t"} {gsub(/scaffold_/,"",$1); print}' \
"${INDIR}${BIM}_LD0.2.greml.bim" \
> "${INDIR}${BIM}_LD0.2.greml.tmp.bim"

#Replace the original .bim with the cleaned version
mv "${INDIR}${BIM}_LD0.2.greml.tmp.bim" "${INDIR}${BIM}_LD0.2.greml.bim"

#Copy the other files 
cp "${INDIR}${BIM}_LD0.2.fam" "${INDIR}${BIM}_LD0.2.greml.fam"
cp "${INDIR}${BIM}_LD0.2.ped" "${INDIR}${BIM}_LD0.2.greml.ped"
cp "${INDIR}${BIM}_LD0.2.bed" "${INDIR}${BIM}_LD0.2.greml.bed"


#2. Compute the genomic relationship matrix 
gcta64 --bfile "${INDIR}${BIM}_LD0.2.greml" --maf 0.05 --make-grm --out "${INDIR}${BIM}_LD0.2.greml" --thread-num 4


#Create the .phen file 
awk '{print $1, $2, $6}' "${INDIR}${BIM}.ped" > "${INDIR}${BIM}_LD0.2.phen"

#Compute narrow-sense heritability 
gcta64 --grm "${INDIR}${BIM}_LD0.2.greml" \
       --pheno "${INDIR}${BIM}_LD0.2.phen" \
       --reml \
       --out "${OUTDIR}${BIM}_LD0.2_h2"
       
#4. Try reducing missingness before computing the GRM 
BIM_NEW="aspat_clean_all_chr_SNP_GQ20_10mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

plink --bfile "${INDIR}${BIM}" --allow-extra-chr --geno 0.1 --make-bed --out "${INDIR}${BIM_NEW}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*

cp "${INDIR}${BIM}.fam" "${INDIR}${BIM_NEW}.fam"
cp "${INDIR}${BIM}.ped" "${INDIR}${BIM_NEW}.ped"

BIM_NEW="aspat_clean_all_chr_SNP_GQ20_05mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

plink --bfile "${INDIR}${BIM}" --allow-extra-chr --geno 0.05 --make-bed --out "${INDIR}${BIM_NEW}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*

cp "${INDIR}${BIM}.fam" "${INDIR}${BIM_NEW}.fam"
cp "${INDIR}${BIM}.ped" "${INDIR}${BIM_NEW}.ped"

BIM_NEW="aspat_clean_all_chr_SNP_GQ15_10mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

plink --bfile "${INDIR}${BIM}" --allow-extra-chr --geno 0.1 --make-bed --out "${INDIR}${BIM_NEW}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*

cp "${INDIR}${BIM}.fam" "${INDIR}${BIM_NEW}.fam"
cp "${INDIR}${BIM}.ped" "${INDIR}${BIM_NEW}.ped"


BIM_NEW="aspat_clean_all_chr_SNP_GQ15_05mis_DP3_maf0.01_hwe_relat0.2_Group${G}_${TRAIT}_${METRIC}"

plink --bfile "${INDIR}${BIM}" --allow-extra-chr --geno 0.05 --make-bed --out "${INDIR}${BIM_NEW}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]*

cp "${INDIR}${BIM}.fam" "${INDIR}${BIM_NEW}.fam"
cp "${INDIR}${BIM}.ped" "${INDIR}${BIM_NEW}.ped"

#       
#       
##Test including covariates
#
##Convert covariates to the correct format 
#
##Get family and individuals ID from fam file 
#cut -d' ' -f1,2 ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml.fam > ids.txt
#
##Remove intercept from the GEMMA formated covariate file 
#awk '{print $2, $3, $4}' "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}.txt" > cov_no_intercept.txt
#
##Assemble together to create the GCTA covariate file 
#paste ids.txt cov_no_intercept.txt > ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_covar.txt
#
##Run the heritability analysis with these covariates
#gcta64 --grm ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml \
#       --pheno ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml.phen \
#       --reml \
#       --qcovar ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_covar.txt \
#       --out ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_covar_h2
#
#
##For binary traits re-encode as 0/1
#awk '{
#  if($3==1) $3=0
#  else if($3==2) $3=1
#  print
#}' ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml.phen \
#> ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_binary.phen
#
##Perform the heritability analysis on the liability scale 
#gcta64 --grm ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml \
#       --pheno ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_binary.phen \
#       --reml \
#       --prevalence 0.5 \
#       --out ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_h2
#       
##Covariates including SST peak for mortality 
#awk 'NR>1 {print 0, $1, $3, $4, $5}' "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Mortality_Group${G}_relat${r}.txt" > "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Mortality_Group${G}_relat${r}_greml_covar.txt"
#
##Run binary GREML with covariates 
#gcta64 --grm ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml \
#       --pheno ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_binary.phen \
#       --reml \
#       --prevalence 0.5 \
#       --qcovar "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Mortality_Group${G}_relat${r}_greml_covar.txt" \
#       --out ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_greml_covar_h2
#       
