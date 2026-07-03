#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/GEMMA_bootstrap.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=nea-sms
###R740xd

#SBATCH --partition=local

### JOB NAME
#SBATCH -J GEMMA_BOOT

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=100G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gemma_boot%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gemma_boot%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-100%10      	# job array 1-6%2      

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


#Run GEMMA v0.98.5 Linear models and Linear mixed models for GWAS 
#This script is used to perform jacknifing and evaluate the accuracy of a PGS at predicting acute stress response 

#Two types of cross-validation are used
#Train/Test 80/20 split, 100 random bootstrap
#Leave one reef out approach, a more robust of way to testing the transferability of results to other populations 

#For the linear mixed model, the kinship matrix is-recomputed on the train dataset 

echo "Running analysis with rvalue = $r"
echo "Running analysis with model = $m"
echo "Running analysis with phenotype = $p"
echo "Running analysis with GQ = $g"

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
BASE="aspat_clean"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/GEMMA_bootstrap/GQ20/"
INDEX=${SLURM_ARRAY_TASK_ID}
#Association studies by genomic clusters
#G=1
#GQ="15"
#r="0.2"
#m="lm"
#p="quantile_normalized"
#g=$GQ
#TRAIT="Chlorophyll_ED50"

#GWAS on natural bleaching and mortality traits
#GQ="15"
#G="1"
#r="0.2"
#m="lm"
#p="binary"
#g=$GQ
#TRAIT="In_situ_mortality"

GQ="15"
G="1"
r="0.2"
m="lm"
p="untransformed"
g=$GQ
TRAIT="In_situ_bleaching"

#1. Method 1 -> Split the dataset into a random train and test set (80/20)
PED="${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}.ped"
FAM="${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}.fam"
MAP="${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.map"

TRAIN_PED="${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}"
TEST_PED="${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TEST_${INDEX}"

#Remove individuals with missing phenotypes
awk '$6 != -9' "$PED" | shuf > ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}.ped

# Count non-missing individuals
N_VALID=$(wc -l < ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}.ped)
N_TRAIN=$(( N_VALID * 80 / 100 ))
N_TEST=$(( N_VALID - N_TRAIN ))

#Create the binary files only once 
plink --ped ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}.ped --map ${MAP} --allow-extra-chr --const-fid --make-bed --out ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}

# Split into train and test
head -n $N_TRAIN ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}.fam | awk '{print $2}' > ${OUTDIR}/train_keep_${G}_${INDEX}_${TRAIT}_${p}.txt
tail -n $N_TEST ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}.fam | awk '{print $2}' > ${OUTDIR}/test_keep_${G}_${INDEX}_${TRAIT}_${p}.txt

#Set test individuals phenotypes to missing so that they are not use to perform the GWAS
OUTPUT_PED="${OUTDIR}/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}.ped"
awk 'NR==FNR {ids[$1]; next} ($2 in ids) {$6 = -9} {print}' ${OUTDIR}/test_keep_${G}_${INDEX}_${TRAIT}_${p}.txt "$PED" > "$OUTPUT_PED"

#Make the binary files for this new dataset 
plink --ped ${OUTPUT_PED} --allow-no-sex --map ${MAP} --allow-extra-chr --const-fid --make-bed --out "${OUTDIR}/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}"
 
##Compute kinship matrix from all dataset 
/home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} -gk 1 -outdir ${OUTDIR} -o ${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}




#4. Run a linear mixed effect model controling for additional covariates
#Also add symbionts and DHW collection as covariates

#4.1 Make sure the covariate file is ordered as the ped file
#COVARIATE="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Group${G}_relat${r}.txt"
#
#awk '
#FNR==NR {
#    order[FNR] = $2      # Store IIDs in order from PED file (column 2)
#    next
#}
#FNR==1 { next }          # Skip header from covariate file
#{
#    cov[$1] = $0         # Store covariate line keyed by IID
#}
#END {
#    for (i = 1; i <= length(order); i++) {
#        iid = order[i]
#        if (iid in cov) {
#            print cov[iid]
#        }
#    }
#}
#' "${OUTPUT_PED}" "$COVARIATE" > ${OUTDIR}ordered_covariates_noheader_Group${G}_GQ${g}_${INDEX}_${p}.txt

#There is no ongoing DHW in Group3, thus all covariates columns have O values, which is causing an issue when running the model, therefore we will drop this column
#We also drop it for non acute stress data as irrelevant 
#if [ "$G" = "3" ]|| [ "$TRAIT" != "Chlorophyll_ED50" ]; then
#  echo "Group is Group3, dropping 4th column (DHW)"
#  awk '{print $2, $3, $4,$5}' ${OUTDIR}ordered_covariates_noheader_Group${G}_GQ${g}_${INDEX}_${p}.txt > "${OUTDIR}Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}_${INDEX}.txt"
#else
#  echo "Group is not Group3"
#  awk '{$1=""; sub(/^ /, ""); print}' ${OUTDIR}ordered_covariates_noheader_Group${G}_GQ${g}_${INDEX}_${p}.txt > "${OUTDIR}Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}_${INDEX}.txt"
#fi
#
#rm ${OUTDIR}ordered_covariates_noheader_Group${G}_GQ${g}_${INDEX}_${p}.txt


if [ "$m" = "lm" ]; then
  #Run a univariate standard linear model 
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} -lm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_lm_TRAIN_${INDEX}
  elif [ "$m" = "lmm" ]; then
  #Run a linear mixed effect model 
  #This includes a kinship matrix
  #We use the same kinship matrix across bootstrap 
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} -k ${OUTDIR}/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}.cXX.txt -lmm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_lmm_TRAIN_${INDEX}
  
  elif [ "$m" = "lmm_covar" ]; then
  #4.2 Run the same model as above including this file as covariates
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} -k ${OUTDIR}/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}.cXX.txt -c "${OUTDIR}Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}_${INDEX}.txt" -lmm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_lmm_covar_TRAIN_${INDEX}
  else
  echo "Mis-specified model: $m"
fi

#5. Perform LD clumping on the results
#This way correlated SNPs are removed from the PGS computation

#Reformat output of GEMMA in PLINK format 
awk 'BEGIN {OFS="\t"}
NR==1 { 
  for (i=1; i<=NF; i++) {
    if ($i == "rs") $i = "SNP";
    if ($i == "p_wald") $i = "P";
  }
  print; 
  next
}
{ print }' ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}.assoc.txt > ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt

#Perform LD clumping 
plink --bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} \
  --allow-extra-chr \
  --allow-no-sex \
  --clump ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt \
  --clump-p1 1e-2 \
  --clump-p2 1e-1 \
  --clump-r2 0.5 \
  --clump-kb 250 \
  --out ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}
  
#Save top SNPs to use in Random Forest
cp ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_${INDEX}.assoc.txt
 
  
#Compute PGS for test dataset and save along observed variables 

#Extract index SNPs after LD clumping 


#Computing PRS for different number of SNPs (50, 100, 500, 1000, 2000, 3000)
NUM_SNPS=$(awk 'NR>1 { print $3 }' ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}.clumped | wc -l)

N_SNP_LIST=(10 50 100 500 1000 2000 3000)
for N in "${N_SNP_LIST[@]}"; do
  if (( N < NUM_SNPS )); then
    awk 'NR>1 { print $3 }' ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}.clumped | head -n $N > ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${N}snps.txt

  #Predict all values 
  #Missing values (missing dataset) are automatically predicted
    if [ "$m" == "lmm" ]; then
    plink --bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} \
        --allow-extra-chr \
        --allow-no-sex \
        --score ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt 2 5 8 header \
        --extract ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${N}snps.txt \
        --out ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_TEST_${INDEX}_PRS_${N}
    else
    plink --bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} \
        --allow-extra-chr \
        --allow-no-sex \
        --score ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt 2 6 9 header \
        --extract ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${N}snps.txt \
        --out ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_TEST_${INDEX}_PRS_${N}
    fi
  fi
  
      
done

#Compute using all available SNPs
awk 'NR>1 { print $3 }' ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}.clumped > ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${NUM_SNPS}snps.txt
if [ "$m" == "lmm" ]; then
    plink --bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} \
      --allow-extra-chr \
      --allow-no-sex \
      --score ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt 2 5 8 header \
      --extract ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${NUM_SNPS}snps.txt \
      --out ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_TEST_${INDEX}_PRS_${NUM_SNPS}
else
    plink --bfile ${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX} \
      --allow-extra-chr \
      --allow-no-sex \
      --score ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_plinkformat.assoc.txt 2 6 9 header \
      --extract ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}_clumped_${NUM_SNPS}snps.txt \
      --out ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_TEST_${INDEX}_PRS_${NUM_SNPS}
fi





#Remove all unecessary files
rm ${OUTDIR}filtered_no_missing_${G}_${INDEX}_${p}*
rm ${OUTDIR}/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_TRAIN_${INDEX}*
rm "${OUTDIR}Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}_${INDEX}.txt"
rm ${OUTDIR}Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_${m}_TRAIN_${INDEX}*
rm ${OUTDIR}*.log
rm ${OUTDIR}*.nosex
rm ${OUTDIR}*.nopred
rm ${OUTDIR}/train_keep_${G}_${INDEX}_${TRAIT}_${p}.txt
rm ${OUTDIR}/test_keep_${G}_${INDEX}_${TRAIT}_${p}.txt
