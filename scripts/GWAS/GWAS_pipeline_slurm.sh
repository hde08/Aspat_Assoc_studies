#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GWAS_pipeline_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GWAS

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gwas_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gwas_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1,2,3 	# job array 1-6%2      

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
########### 1. Perform GWAS with phenotypic traits                           ##################
###############################################################################################

#Preliminary formatting of files following GEMMA format performed with the script format_geno_peno_slurm.sh 
#GEMMA takes as input files in plink format (bed,bim,fam)

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"

G=${SLURM_ARRAY_TASK_ID}

MISS=30
GQ=15
FILT="_relat0.2"

TRAIT="Chlorophyll"
METRIC="ED25_raw"
#METRIC="ED50_raw"
#METRIC="6C_BLUE"


#TRAIT="In_situ_MIG"
#METRIC="raw"
##
#TRAIT="In_situ_mortality"
#METRIC="binary"

INPUT_FILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"
INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"

#1. Filter out SNPs with Hardy Weinberg p-values below 1e-10
#plink \
#  --bfile "${INDIR}${INPUT_FILE}" \
#  --allow-extra-chr \
#  --hwe 1e-10 \
#  --make-bed \
#  --const-fid \
#  --out "${INDIR}${INPUT_FILE_HWE}"
#  
#rm "${INDIR}${INPUT_FILE_HWE}.nosex"
#rm "${INDIR}${INPUT_FILE_HWE}.log"


#Final notes on number of retained individuals and SNPs across datasets after applying HWE filters 
#Group1 : 624 samples / GQ20, 30mis : 175,527 SNPs / GQ15, 30mis : 2,027,852 SNPs
#Group2 : 133 samples / GQ20, 30mis : 283,762 SNPs / GQ15, 30mis : 2,103,034 SNPs
#Group3 : 157 samples / GQ20, 30mis : 1,449,265 SNPs / GQ15, 30mis : 3,707,542 SNPs

#In Group2, based on PCA results on the GRM there are some outliers, i.e., individuals with genomic relationship above 0.05 that fall outside the distribution of the genome wide average
#To limit impact of these individuals on the GWAS output only 1 individual per pair is retained

#Excluded samples : 
#-RRAP_ECT01_2022_Aspat_CBLM_1634
#-RRAP_ECT01_2022_Aspat_FITR_1683
#
#

#if [ "$G" == "2" ]; then
#
#  plink \
#  --bfile "${INDIR}${INPUT_FILE_HWE}" \
#  --remove "${INDIR}Group2_grm_outliers.txt" \
#  --allow-extra-chr \
#  --make-bed \
#  --const-fid \
#  --out "${INDIR}${INPUT_FILE_HWE}_grm_filtered"
#  
#  rm "${INDIR}${INPUT_FILE_HWE}_grm_filtered.nosex"
#  rm "${INDIR}${INPUT_FILE_HWE}_grm_filtered.log"
#  
#  mv "${INDIR}${INPUT_FILE_HWE}_grm_filtered.fam" "${INDIR}${INPUT_FILE_HWE}.fam"
#  mv "${INDIR}${INPUT_FILE_HWE}_grm_filtered.bim" "${INDIR}${INPUT_FILE_HWE}.bim"
#  mv "${INDIR}${INPUT_FILE_HWE}_grm_filtered.bed" "${INDIR}${INPUT_FILE_HWE}.bed"
#
#fi

if [[ "$G" == "12" || "$G" == "123" ]]; then

  INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"

fi

#1.1 Filter out individuals that share stronger genomic relationship


  
#2. Run a GWAS in GEMMA on the specified population and trait 


##2.1 Run a simple linear model with no structure correction
#MODEL="lm"
#COVAR_FILE=""
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
#
###2.2 Run a linear mixed models including structure correction through a genomic relationship matrix
#MODEL="lmm"
#COVAR_FILE=""
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"

#2.3 Run a linear mixed models including structure correction through a genomic relationship matrix & covariates
#MODEL="lmm_covar"
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_locationID_GEMMA.txt"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
  
#if [ "$TRAIT" == "In_situ_mortality" ]; then
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_SST_peak_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#else
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#fi
#
#
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"


#if [ "$TRAIT" == "In_situ_mortality" ]; then
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_SST_peak_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
#else
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
#fi
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"

#if [ "$TRAIT" == "In_situ_mortality" ]; then
#  MODEL="lmm_covar"
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Depth_SST_peak_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
#
#fi
#  
#  
#if [ "$TRAIT" == "In_situ_MIG" ]; then
#  MODEL="lmm_covar"
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Depth_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
#  
#  MODEL="lmm_covar"
#  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Depth_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
#fi

#Models using DHW collection rather than Reef Site
#MODEL="lmm_covar"
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_DHW_collection_GEMMA.txt"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
#  
#MODEL="lmm_covar"
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_DHW_collection_GEMMA.txt"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL"
  

#3. Compute genome-wide significance

#3.1 Compute the number of independent SNPs per population
#LD=0.1
#plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --indep-pairwise 200 20 $LD --out "${INDIR}${INPUT_FILE_HWE}_LD$LD" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --extract "${INDIR}${INPUT_FILE_HWE}_LD$LD.prune.in" --out "${INDIR}${INPUT_FILE_HWE}_LD$LD" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 
#
#num_snps=$(cat "${INDIR}${INPUT_FILE_HWE}_LD$LD.bim" | grep -v '^[#;]' | wc -l)
#
##echo -e "Group\tGQ\tLD_correlation_threshold\tTrait_metric\tNumber_indep_SNPs" > "${OUTDIR}/Independent_SNPs_number.txt"
#echo -e "Group${G}\t${GQ}\t$LD\t${TRAIT}_${METRIC}\t${num_snps}" >> "${OUTDIR}/Independent_SNPs_number.txt"

#3.2 Compute genome-wide significance from the permutation approach 
#PERMUTATION_DIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/permutations/"
#SIGNIFICANCE_DIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/significance/"
#
#G=${SLURM_ARRAY_TASK_ID}
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
#MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_locationID"
#MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_DHW_collection"
#MODEL="lmm_covar_Symb_PCo2_Symb_PCo3"
#
##TRAIT="In_situ_MIG"
##METRIC="raw"
##MODEL="lmm_covar_Depth_Symb_PCo2_Symb_PCo3"
##
##TRAIT="In_situ_mortality"
##METRIC="binary"
##MODEL="lmm_covar_Depth_SST_peak_Symb_PCo2_Symb_PCo3"
#
#OUTFILE="${SIGNIFICANCE_DIR}Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_minpvalues.txt"
#
##Initialize file 
#> "${OUTFILE}"
#
#for FILE in ${PERMUTATION_DIR}aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}_permut*_${MODEL}.assoc.txt
#do
#
#    echo "Processing ${FILE}"
#
#    awk '
#    NR == 1 { next }
#    $12 ~ /^[0-9.eE+-]+$/ && $12+0 > 0 {
#        if (min == "" || $12+0 < min)
#            min = $12+0
#    }
#    END {
#        if (min == "")
#            print "NA"
#        else
#            print min
#    }
#    ' "${FILE}" >> "${OUTFILE}"
#
#done
#
#echo "Results written to ${OUTFILE}"


#3.3 Estimate average LDscore using LD score program
#module load conda
#conda activate ldsc
#
#python /home/hdenis/Programs/ldsc/ldsc.py \
#        --bfile "${INDIR}${INPUT_FILE_HWE}" \
#        --l2 \
#        --ld-wind-kb 1000 \
#        --out ${OUTDIR}ldscore/${INPUT_FILE_HWE}
#        
##Compute mean LD score
#zcat ${OUTDIR}ldscore/${INPUT_FILE_HWE}.l2.ldscore.gz | \
#awk 'NR>1 {sum+=$4; n++} END {print sum/n}'


#4. Aggregate GWAS results by windows using the WZA method (see GEA script)

#G=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
#MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_locationID"
##MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_DHW_collection"
##MODEL="lmm_covar_Symb_PCo2_Symb_PCo3"
##
##TRAIT="In_situ_MIG"
##METRIC="raw"
##MODEL="lmm_covar_Depth_Symb_PCo2_Symb_PCo3"
###
##TRAIT="In_situ_mortality"
##METRIC="binary"
##MODEL="lmm_covar_Depth_SST_peak_Symb_PCo2_Symb_PCo3"
#
#
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#GWAS_OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}_${MODEL}.assoc.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $GWAS_OUTPUT \
#  $WZA_OUTPUT \
#  F \
#  
#done

#Aggregate WZA results at gene level

G=${SLURM_ARRAY_TASK_ID}

MISS=30
GQ=15
FILT="_relat0.2"

TRAIT="Chlorophyll"
METRIC="ED25_raw"
MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_locationID"

VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"

GWAS_OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}_${MODEL}.assoc.txt"

SIZE=0

WZA_FILE="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_locus_pvalues_WZA_Gene_format.csv"
  
WZA_OUTPUT="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_WZA_Gene.csv"

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/WZA_Gene_slurm.sh \
  $SIZE \
  $VCF \
  $WZA_FILE \
  $GWAS_OUTPUT \
  $WZA_OUTPUT \
  F



#5. Perform permutations for the selected model

#5.1 Permutation for the acute traits 
#PERMUT=${SLURM_ARRAY_TASK_ID}
#
#G=3
#MISS=30
#GQ=15
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
#
#INPUT_FILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_DHW_collection_GEMMA.txt"
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#MODEL="lmm_covar"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA_permutations.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL" \
#  "$PERMUT"

#5.2 Permutation for in-situ MIG 
#PERMUT=${SLURM_ARRAY_TASK_ID}
#
#G=1
#MISS=30
#GQ=15
#
#TRAIT="In_situ_MIG"
#METRIC="raw"
#
#INPUT_FILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Depth_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#MODEL="lmm_covar"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA_permutations.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL" \
#  "$PERMUT"
  

#5.3 Permutation for in-situ Mortality
#TRAIT="In_situ_mortality"
#METRIC="binary"
#PERMUT=${SLURM_ARRAY_TASK_ID}
#
#G=1
#MISS=30
#GQ=15
#
#TRAIT="In_situ_mortality"
#METRIC="binary"
#
#INPUT_FILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Depth_SST_peak_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#MODEL="lmm_covar"
#
#bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA_permutations.sh \
#  "$TRAIT" \
#  "$METRIC" \
#  "$INPUT_FILE_HWE" \
#  "$COVAR_FILE" \
#  "$MODEL" \
#  "$PERMUT"


#5. Apply the WZA method to permutations 
#G=1
#PERMUT=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
#MODEL="lmm_covar_Symb_PCo2_Symb_PCo3_locationID"
##
#TRAIT="In_situ_MIG"
#METRIC="raw"
#MODEL="lmm_covar_Depth_Symb_PCo2_Symb_PCo3"
#
#TRAIT="In_situ_mortality"
#METRIC="binary"
#MODEL="lmm_covar_Depth_SST_peak_Symb_PCo2_Symb_PCo3"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#GWAS_OUTPUT="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}_permut${PERMUT}_${MODEL}.assoc.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_permut${PERMUT}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="GWAS_Group${G}_GQ${GQ}_${TRAIT}_${METRIC}_${MODEL}_permut${PERMUT}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $GWAS_OUTPUT \
#  $WZA_OUTPUT \
#  T
#  
#done
