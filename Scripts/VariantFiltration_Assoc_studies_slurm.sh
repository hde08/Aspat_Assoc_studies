#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/VariantFiltration_Assoc_studies_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=R740xd
#SBATCH --partition=local

### JOB NAME
#SBATCH 

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=50G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/varfilt_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/varfilt_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4       	# job array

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

#12.4.3 Filtration for Association studies (Dataset V3)
#In this step, each population is filtered independently in each lineage using 3 different thresholds 0%, 5% and 20% and we record the number of SNPs in each case
#Technical replicates were discarded
#Colonies that were clear outliers in the population genomic analyses were also removed 
#Colonies with high similarity (lenient threshold, relatedness > 0.4) were also discarded 

#Two datasets were used for these analyses in order to find a tradeoff between SNPs density and the accuracy of individual genotypes, filtration for both is performed below 
#One dataset retaining genotypes with GQ>15 (lenient filtering)
#One dataset retaining genotypes with GQ>20 (stringent filtering)



REMOVE_FILES="${INDIR}${BASE}_all_chr_SNP_filtered_2_clones_technical_replicates_lenient_pcaoutliers.txt"
G=${SLURM_ARRAY_TASK_ID}
POP=(${INDIR}${BASE}_filtered2_Group${G}.filelist.txt)

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/"
BASE="aspat_clean"
OUTDIR="${INDIR}GWAS_files/"

#There was initially an issue with the filtration at this step (inclusion of masking around INDELS which had been removing almost all sites in scaffold1 although those INDELS are not necessarily and issue and had low confidence)
#Thus filtration was repeated for the scaffold1 only and it was replaced in the original file 

#These files have been rectified (files before and after the imputation)
#/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/aspat_clean_all_chr_SNP_filtered_2_20mis_nomaf_Group${i}.vcf.gz i=1-4
#/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/aspat_clean_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${i}.vcf.gz i=1-4


## 1. Pre-imputation filtration 



#Filtration
#min-meanDP=5
#max-meanDP=15
#maf>0.05
#max genotype frequency > 95% 
#missing = 0, 05 and 20% 
#bi-allelic sites 

#Previous command (including masking around INDELs)
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 15 --min-alleles 2 --max-alleles 2 --maf 0.05 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}.vcf.gz"

#Corrected command 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 15 --min-alleles 2 --max-alleles 2 --maf 0.05 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"


#Genotypes are then imputed using BEAGLE v5.5
#see script Impute_beagle.sh 

##2. Post-imputation filtration

#MAF>0.05
#Max Geno frequency <95%
#LD filtration to compute covariance matrix (not needed)

##Remove related individuals as they are causing issues in the population structure (for GEA)
##Remove samples that were down-sampled in silico
##Filter for maf and max genotype frequency

#First we run this analysis on the original lenient threshold used >0.4
#Then we change this threshold so that the PCA does not show any structure (>0.2 threshold as previously used) 

#Create a plink file to remove related individuals in a more stringent manner (<0.2)
#For this we pick individuals from each file and remove all of them that were not present in the previously filtered dataset (>0.2) of manuscript on global population structure
POP_STRINGENT=${INDIR}${BASE}_filtered2_Group${G}_noclones.filelist.txt

GQL=(15 20)
RELAT=("0.2" "0.4")
for r in ${RELAT[@]};
  do
  for g in ${GQL[@]};
    do
    
    #Here a filtration step to retain specific set of samples can be included (e.g. removing related individuals using different thresholds)
    #No relat file 
    
    if [ ${r} == "0.2" ]; then
      echo "Use stringent filter on individuals relatedness"
      
      #Get samples kept in the lenient file 
      bcftools query -l "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" > tmp.txt
      #Keep only samples present in both files 
      comm -12 <(sort $POP_STRINGENT) <(sort  tmp.txt) > ${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}.filelist.txt
      rm tmp.txt 
      #Convert to plink format for quicker filtration
      awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}.filelist.txt" > "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt"
      
      plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" --allow-extra-chr --keep "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_relat${r}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
      
      
    else
      echo "Use lenient filter on individuals relatedness"
      
      bcftools query -l "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" > ${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}.filelist.txt
      awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}.filelist.txt" > "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt"
      
      plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" --allow-extra-chr --keep "${OUTDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_relat${r}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
    fi

    #Filter for MAF using Plink 
    plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --maf 0.05 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
  
    #Filter for max genotype frequency using plink 
    
    #Compute genotype frequencies for each file 
    plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
    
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
    }' "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.frqx" > "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}_exclude_variants.bed"
    
    #Use bed file to filter out sites
    vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.vcf.gz" --exclude-bed "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz"
    
    #Get final number of SNPs in filtered file
    zcat "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" | grep -v '^[#;]' | wc -l
    #Get final number of individuals in filtered file 
    bcftools query -l "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" | wc -l 
    
    #Remove intermediate files 
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.vcf.gz"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.frqx"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}_exclude_variants.bed"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_relat${r}.vcf.gz"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.nosex"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_relat${r}.log"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.nosex"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.log"
    
    #Convert final file to raw format to be read in R
    plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}"
    
    #Perform LD filtering for population structure
    #this file can be used to compute a covariance matrix using R scriot Compute_SNP_cov_matrix.R
    plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
    
    plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --extract "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2.prune.in" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
    
    #Remove intermediate files 
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2.nosex"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2.log"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2.prune.out"
    rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD0.2.prune.in"
  
  done
done


#Get number of individuals in VCF file (1128)
#cd /nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/
#zcat aspat_clean_all_chr_SNP_filtered_1.vcf.gz | grep -m1 "^#CHROM" | cut -f 10- | tr "\t" "\n"  | wc -l

#Get number of SNPs in VCF file () 
#zcat aspat_clean_all_chr_SNP_filtered_1.vcf.gz | grep -v '^[#;]' | wc -l

#zcat "${INDIR}${BASE}_all_chr_SNP_filtered_2_20mis_reseqindividuals.vcf.gz" | grep -v '^[#;]' | wc -l






####### Filtering (post imputation)











#Steps to correct the previous filtration error for scaffold 1

#Re-filter with maf filter for chromosome 1 (without masking around INDELS, those were not masked in other chromosomes)
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --chr scaffold_1 --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --chr scaffold_1 --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_scaffold1_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"


#Replace scaffold 1 in imputed vcf file 
#G=1
#GQL=(15 20)
#for g in ${GQL[@]};
#  do
#  tabix "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz"
#  
#  #Create temporary file with all data but scaffold1
#  REGION="scaffold_2,scaffold_3,scaffold_4,scaffold_5,scaffold_6,scaffold_7,scaffold_8,scaffold_9,scaffold_10,scaffold_11,scaffold_12,scaffold_13,scaffold_14"
#  bcftools view -Oz -r $REGION "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz" > non_scaffold1${G}.vcf.gz
#  
#  
#  #Keep only individuals in common between the two files 
#   bcftools query -l "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" > file1_samples.txt
#   bcftools query -l non_scaffold1${G}.vcf.gz > file2_samples.txt
#   comm -12 <(sort file1_samples.txt) <(sort file2_samples.txt) > file3_samples.txt
#   
#   vcftools --gzvcf non_scaffold1${G}.vcf.gz --keep file3_samples.txt --recode --recode-INFO-all --stdout | bgzip -c > non_scaffold1${G}_updated.vcf.gz
#   
#   vcftools --gzvcf "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" --keep file3_samples.txt --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz"
#   
#  tabix "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz"
#  tabix non_scaffold1${G}_updated.vcf.gz
#  
#  bcftools concat -a -Oz non_scaffold1${G}_updated.vcf.gz "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz" | \
#bcftools sort -Oz -o "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz"
#
#
#
#  #Check number of SNPs in the corrected file is correct
#  zcat "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz" | grep -v '^[#;]' | wc -l
#  bcftools query -l "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz" | wc -l
#
#  #Remove intermediate files 
#  rm file1_samples.txt
#  rm file2_samples.txt
#  rm file3_samples.txt
#  rm non_scaffold1${G}_updated.vcf.gz
#  rm non_scaffold1${G}.vcf.gz
#  rm out.log
#  rm "${INDIR}GWAS_files/Imputed_files/scaffold_1/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz"
#  rm non_scaffold1${G}_updated.vcf.gz.tbi
#
#  #Replace previous file with new file (downsampled individuals have been removed)
#  mv "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_updated.vcf.gz" "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz"
#
## Index the new VCF
#  tabix "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz"
#  
#  
#  
#  
#done 


#Moove previous files that had incorrect scaffold1
mv *downsampled* withdownsampled_files






#Repeat post filtering filtration for scaffold 1

#
#GQL=(15 20)
#for g in ${GQL[@]};
#  do
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" --allow-extra-chr --keep "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt" --out "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#  
#  #Filter for MAF and genotype frequency 
#plink --vcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat.vcf.gz" --allow-extra-chr --maf 0.05 --out "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#  #Filter for max genotype frequency 
#  
#  #Compute genotype frequencies for each file 
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#  
#  ##Extract bed file with sites that have max genotype frequency < 95%
#  awk 'NR>1 {
#      total = $5 + $6 + $7;
#      if (total == 0) next;
#      max_gf = ($5 > $6 ? ($5 > $7 ? $5 : $7) : ($6 > $7 ? $6 : $7)) / total;
#      if (max_gf > 0.95) {
#          # Extract the chromosome and start position from $2 (e.g., scaffold_1:13381264[Aspat])
#          chrom = substr($2, 1, index($2, ":") - 1);  # Extract chromosome (before the colon)
#          start = substr($2, index($2, ":") + 1, index($2, "[") - index($2, ":") - 1);  # Extract start position
#          # Print the chromosome, start position, and end position (start + 1)
#          print chrom "\t" start "\t" start+1;
#      }
#  }' "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.frqx" > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"
#  
#  #Use bed file to filter out sites
#  vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.vcf.gz" --exclude-bed "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  #Get final number of SNPs in filtered file
#  zcat "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" | grep -v '^[#;]' | wc -l
#  
#  #Remove intermediate files 
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.vcf.gz"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.frqx"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat.vcf.gz"
#  
#  #Replace scaffold 1 in the file to include missing sites (need also to replace in file for pixy)
#  tabix "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  REGION="scaffold_2,scaffold_3,scaffold_4,scaffold_5,scaffold_6,scaffold_7,scaffold_8,scaffold_9,scaffold_10,scaffold_11,scaffold_12,scaffold_13,scaffold_14"
#  bcftools view -Oz -r $REGION "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" > non_scaffold1.vcf.gz
#  
#  tabix non_scaffold1.vcf.gz
#  
#  bcftools query -l non_scaffold1.vcf.gz > tmp.txt
#  
#  vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --keep tmp.txt --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  tabix "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#
#  bcftools concat -a -Oz non_scaffold1.vcf.gz "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz" | \
#  bcftools sort -Oz -o "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  # Index the new VCF
#  bcftools index "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  # Clean up temporary file
#  rm non_scaffold1.vcf.gz
#  
#  #Replace previous file with updated file 
#  mv "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz" "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  
#  
#  #Convert final file to raw format to be read in R
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}"
##  
##  #Perform LD filtering for population structure
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
##  
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --extract "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2.prune.in" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#done
#

#### TRASH Previous versionf of fitlrations used 

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 15 --min-alleles 2 --max-alleles 2 --maf 0.05 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.95 --min-meanDP 5 --max-meanDP 15 --min-alleles 2 --max-alleles 2 --maf 0.05 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 1 --min-meanDP 5 --max-meanDP 15 --min-alleles 2 --max-alleles 2 --maf 0.05 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_Group${G}.vcf.gz"


#Filter for LD the file with 20% missingness to repeat PCA analysis on this subset of samples
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#      
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}.vcf.gz" --allow-extra-chr --extract "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}_LD0.2.prune.in" --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}_LD0.2.vcf.gz" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 


#Try running without the maf filter
#Increasing max-meanDP to 20  
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.95 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_indivmiss.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 1 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}.vcf.gz"




#Filter sites were the max genotype frequency is > 95%

#Compute genotype frequencies for each file 
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
##Extract bed file with sites that have max genotype frequency < 95%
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}_exclude_variants.bed"
#
#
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}_exclude_variants.bed"
#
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}_exclude_variants.bed"
#
##Use bed file to filter vcf file 
#vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_05mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_0mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
#
##Count the number of samples and SNPs in each file and save the info
##echo -e "Group\tMissingness\tN_SNPs\tN_INDIVS" >> "${OUTDIR}Group_vcf_statistics.txt"
#
#MISS=(0 05 20)
#for M in ${MISS[@]};
#    do
#    N_SNPs=$(zcat "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_${M}mis_nomaf_maxGenofreq95_Group${G}.vcf.gz" | grep -v '^[#;]' | wc -l)
#    N_INDIV=$(zcat "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_${M}mis_nomaf_maxGenofreq95_Group${G}.vcf.gz" | grep -m1 "^#CHROM" | cut -f 10- | tr "\t" "\n"  | wc -l)
#    echo -e "Group${G}\t${M}\t${N_SNPs}\t${N_INDIV}" >> "${OUTDIR}Group_vcf_statistics_nomaf.txt"
#done

## Same filtering but for genotype quality GQ>15
#bcftools reheader -s "${INDIR}${BASE}_all_chr_SNP_filtered_1_correct_sample_names.txt" "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" > "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15_reheader.vcf.gz"
#mv "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15_reheader.vcf.gz" "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz"


#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.95 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated_GQ15.vcf.gz" --remove "${REMOVE_FILES}" --keep "${POP}" --exclude-bed "${INDIR}${BASE}_all_chr_mask_indel.bed" --remove-filtered-all --mac 1 --max-missing 0.7 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}.vcf.gz"
#
#
##Compute genotype frequencies for each file 
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

#Extract bed file with sites that have max genotype frequency < 95%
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}_exclude_variants.bed"
#
#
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}_exclude_variants.bed"
#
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
#}' "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.frqx" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}_exclude_variants.bed"

#Use bed file to filter vcf file 
#vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_05mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
##vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz" --exclude-bed "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_maxGenofreq95_Group${G}.vcf.gz"
#
#
##Count the number of samples and SNPs in each file and save the info
##echo -e "Group\tMissingness\tN_SNPs\tN_INDIVS" >> "${OUTDIR}Group_vcf_statistics.txt"
#
#MISS=(30)
#for M in ${MISS[@]};
#    do
#    N_SNPs=$(zcat "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_${M}mis_nomaf_maxGenofreq95_Group${G}.vcf.gz" | grep -v '^[#;]' | wc -l)
#    N_INDIV=$(zcat "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_${M}mis_nomaf_maxGenofreq95_Group${G}.vcf.gz" | grep -m1 "^#CHROM" | cut -f 10- | tr "\t" "\n"  | wc -l)
#    echo -e "Group${G}\t${M}\t${N_SNPs}\t${N_INDIV}" >> "${OUTDIR}Group_vcf_statistics_nomaf_GQ15.txt"
#done
#
#
##Re filter vcf files to remove related individuals (the lenient threshold was too lenient)
#      
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}_LD0.2.vcf.gz" --allow-extra-chr --keep "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt" --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_20mis_Group${G}_LD0.2_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#
####### Filtering (post imputation)
##Remove related individuals as they are causing issues in the population structure (for GEA)
##Remove samples that were down-sampled in silico
##Filter for maf and max genotype frequency

#Repeat post filtering filtration for scaffold 1

#
#GQL=(15 20)
#for g in ${GQL[@]};
#  do
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}.vcf.gz" --allow-extra-chr --keep "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt" --out "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#  
#  #Filter for MAF and genotype frequency 
#plink --vcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat.vcf.gz" --allow-extra-chr --maf 0.05 --out "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#  #Filter for max genotype frequency 
#  
#  #Compute genotype frequencies for each file 
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#  
#  ##Extract bed file with sites that have max genotype frequency < 95%
#  awk 'NR>1 {
#      total = $5 + $6 + $7;
#      if (total == 0) next;
#      max_gf = ($5 > $6 ? ($5 > $7 ? $5 : $7) : ($6 > $7 ? $6 : $7)) / total;
#      if (max_gf > 0.95) {
#          # Extract the chromosome and start position from $2 (e.g., scaffold_1:13381264[Aspat])
#          chrom = substr($2, 1, index($2, ":") - 1);  # Extract chromosome (before the colon)
#          start = substr($2, index($2, ":") + 1, index($2, "[") - index($2, ":") - 1);  # Extract start position
#          # Print the chromosome, start position, and end position (start + 1)
#          print chrom "\t" start "\t" start+1;
#      }
#  }' "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.frqx" > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"
#  
#  #Use bed file to filter out sites
#  vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.vcf.gz" --exclude-bed "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  #Get final number of SNPs in filtered file
#  zcat "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" | grep -v '^[#;]' | wc -l
#  
#  #Remove intermediate files 
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.vcf.gz"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat.frqx"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_Group${G}_norelat_exclude_variants.bed"
#  rm "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_Group${G}_norelat.vcf.gz"
#  
#  #Replace scaffold 1 in the file to include missing sites (need also to replace in file for pixy)
#  tabix "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  REGION="scaffold_2,scaffold_3,scaffold_4,scaffold_5,scaffold_6,scaffold_7,scaffold_8,scaffold_9,scaffold_10,scaffold_11,scaffold_12,scaffold_13,scaffold_14"
#  bcftools view -Oz -r $REGION "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" > non_scaffold1.vcf.gz
#  
#  tabix non_scaffold1.vcf.gz
#  
#  bcftools query -l non_scaffold1.vcf.gz > tmp.txt
#  
#  vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --keep tmp.txt --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  tabix "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#
#  bcftools concat -a -Oz non_scaffold1.vcf.gz "${OUTDIR}Imputed_files/${BASE}_scaffold1_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz" | \
#  bcftools sort -Oz -o "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  # Index the new VCF
#  bcftools index "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz"
#  
#  # Clean up temporary file
#  rm non_scaffold1.vcf.gz
#  
#  #Replace previous file with updated file 
#  mv "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_updated.vcf.gz" "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
#  
#  
#  
#  #Convert final file to raw format to be read in R
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}"
##  
##  #Perform LD filtering for population structure
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
##  
#  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --extract "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2.prune.in" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#done
#
##
###Replace scaffold 1 in the other file (GQ20)
##tabix "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz"
##
##REGION="scaffold_2,scaffold_3,scaffold_4,scaffold_5,scaffold_6,scaffold_7,scaffold_8,scaffold_9,scaffold_10,scaffold_11,scaffold_12,scaffold_13,scaffold_14"
##bcftools view -Oz -r $REGION "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" > non_scaffold1${G}.vcf.gz
##
##tabix non_scaffold1${G}.vcf.gz
##
##bcftools query -l non_scaffold1${G}.vcf.gz > tmp.txt
##
##vcftools --gzvcf "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" --keep tmp.txt --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz"
##
##tabix "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz"
##
##bcftools concat -a -Oz non_scaffold1${G}.vcf.gz "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz" | \
##bcftools sort -Oz -o "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz"
##
### Index the new VCF
##bcftools index "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz"
##
### Clean up temporary file
##rm non_scaffold1${G}.vcf.gz
##
###Replace previous file with updated file 
##mv "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}_updated.vcf.gz" "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz"
##
##
###Replace scaffold 1 in the other file (GQ15)
##tabix "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"
##
##REGION="scaffold_2,scaffold_3,scaffold_4,scaffold_5,scaffold_6,scaffold_7,scaffold_8,scaffold_9,scaffold_10,scaffold_11,scaffold_12,scaffold_13,scaffold_14"
##bcftools view -Oz -r $REGION "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz" > non_scaffold1${G}.vcf.gz
##
##tabix non_scaffold1${G}.vcf.gz
##
##tabix "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"
##
##bcftools concat -a -Oz non_scaffold1${G}.vcf.gz "${INDIR}GWAS_files/${BASE}_scaffold1_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz" | \
##bcftools sort -Oz -o "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}_updated.vcf.gz"
##
### Index the new VCF
##bcftools index "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}_updated.vcf.gz"
##
### Clean up temporary file
##rm non_scaffold1.vcf.gz
##
###Replace previous file with updated file 
##mv "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}_updated.vcf.gz" "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ15_20mis_nomaf_Group${G}.vcf.gz"
#
##Replace scaffold in imputed file 
#
##
##
##GQL=(15 20)
##G=1
##for g in ${GQL[@]};
##  do
##  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz" --allow-extra-chr --keep "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
##  
##  #Filter for MAF and genotype frequency 
##plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}_norelat.vcf.gz" --allow-extra-chr --maf 0.05 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
##
##  #Filter for max genotype frequency 
##  
##  #Compute genotype frequencies for each file 
##  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.vcf.gz" --allow-extra-chr --freqx --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
##  
##  ##Extract bed file with sites that have max genotype frequency < 95%
##  awk 'NR>1 {
##      total = $5 + $6 + $7;
##      if (total == 0) next;
##      max_gf = ($5 > $6 ? ($5 > $7 ? $5 : $7) : ($6 > $7 ? $6 : $7)) / total;
##      if (max_gf > 0.95) {
##          # Extract the chromosome and start position from $2 (e.g., scaffold_1:13381264[Aspat])
##          chrom = substr($2, 1, index($2, ":") - 1);  # Extract chromosome (before the colon)
##          start = substr($2, index($2, ":") + 1, index($2, "[") - index($2, ":") - 1);  # Extract start position
##          # Print the chromosome, start position, and end position (start + 1)
##          print chrom "\t" start "\t" start+1;
##      }
##  }' "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.frqx" > "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat_exclude_variants.bed"
##  
##  #Use bed file to filter out sites
##  vcftools --gzvcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.vcf.gz" --exclude-bed "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat_exclude_variants.bed"  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz"
##  
##  #Get final number of SNPs in filtered file
##  zcat "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" | grep -v '^[#;]' | wc -l
##  
##  #Remove intermediate files 
##  rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.vcf.gz"
##  rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat.frqx"
##  rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_withdownsampled_Group${G}_norelat_exclude_variants.bed"
##  rm "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_nomaf_withdownsampled_Group${G}_norelat.vcf.gz"
##  
##  #Convert final file to raw format to be read in R
##  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --recode A --const-fid --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}"
##  
##  #Perform LD filtering for population structure
##  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 0.2 --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
##  
##  plink --vcf "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" --allow-extra-chr --extract "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2.prune.in" --out "${OUTDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_LD0.2" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
##
##done
##
##
##
#









#Think about correcting sample names in vcf file 
#Add filtering details in final VCF header 