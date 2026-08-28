#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/variant_filtration_imputation/prefilter_vcf_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=nea-sms
#SBATCH --partition=lake

### JOB NAME
#SBATCH -J PREFILT

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=30G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/prefilter_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/prefilter_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1     	# job array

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
########### 1. Filtration of SNP outputted by GATK GenotypeGVCFs ###############
################################################################################

INDIR="/tgt_bck2/data_lecellier/WGS_GBR_NC_data/Vcf_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
BASE="aspat_clean"

###1.1 Select variable sites from all sites VCF file 
#Note note the "${INDIR}${BASE}_all_chr_reheader.vcf.gz" corresponds to a concatenated version of the two separate GBR/NC VCF files accessible through EVA
#RECOVER_2023_Aspat_allchr_allsites.vcf.gz
#RRAP_ECT01_2022_Aspat_allchr_allsites.vcf.gz
#start=`date +%s`
#echo "Outputting variable sites" 
#
#singularity exec --bind /tgt_bck2/data_lecellier:/tgt_bck2/data_lecellier,/nvme/disk0/lecellier_data:/nvme/disk0/lecellier_data /home/hdenis/gatk_latest.sif gatk --java-options "-Xmx260g" SelectVariants --variant "${INDIR}${BASE}_all_chr_reheader.vcf.gz" --output "${OUTDIR}${BASE}_all_chr_SNP.vcf.gz" --select-type-to-include SNP
#
#echo Execution time was `expr $(( ($end - $start) / 60))` minutes.

#NOTE: This step outputted 92,885,427 SNPs

###1.2 Annotate variant sites outputted by GATK (PASS filter if match condition)

#https://gatk.broadinstitute.org/hc/en-us/articles/360035531112--How-to-Filter-variants-either-with-VQSR-or-by-hard-filtering
#https://gatk.broadinstitute.org/hc/en-us/articles/360035890471-Hard-filtering-germline-short-variants
#QD : Quality by depth : variant confidence (from the QUAL field) divided by the unfiltered depth of non-hom-ref samples.
#QUAL : Variant quality (values below 30 have already been assigned a Lowqual fields by GenotypeGvcfs)
#FS : Fisher strand : Phred-scaled probability that there is strand bias at this site
#MQ : Mapping quality : Root mean square mapping quality over all the reads at the site
#MQRankSum : Mapping quality rank sum test : Compares the mapping qualities of the reads supporting the reference allele and the alternate allele
#ReadPosRankSum : Read position rank sum test : Compares whether the positions of the reference and alternate alleles are different within the reads
#GQ : Genotype quality : Quality of genotype call (for each sample)
#DP : Genotype depth : Unfiltered number of reads supporting genotype call usefull as no call genotypes are marked as 0/0 instead of ./. in gatk version prior to 4.6.0.0 : https://gatk.broadinstitute.org/hc/en-us/articles/6012243429531-GenotypeGVCFs-and-the-death-of-the-dot-obsolete-as-of-GATK-4-6-0-0

#start=`date +%s`
#echo "Annotating VCF"
#singularity exec --bind /nvme/disk0/lecellier_data:/nvme/disk0/lecellier_data /home/hdenis/gatk_latest.sif gatk --java-options "-Xmx260g"   VariantFiltration \
#    -V "${INDIR}${BASE}_all_chr_SNP.vcf.gz" \
#    -filter "QD < 2.0" --filter-name "QD2" \
#    -filter "FS > 50.0" --filter-name "FS50" \
#    -filter "MQ < 40.0" --filter-name "MQ40" \
#    -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
#    -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
#    -filter "SOR > 3.0" --filter-name "SOR3" \
#    -G-filter "DP < 1.0" -G-filter-name "DP1" \
#    -G-filter "GQ < 15.0" -G-filter-name "GQ15" \
#    -O "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" \
#    --set-filtered-genotype-to-no-call true \
#    --verbosity ERROR
#end=`date +%s`
#echo Execution time was `expr $(( ($end - $start) / 60))` minutes. 
#
#NOTE: the -G-filter "GQ < 15.0" -G-filter-name "GQ15" \ is used for visualization but is redundant with later filtering --minGQ performed with vcftools in later steps 


###1.3 Filter out SNPs that don't have the PASS filter
#start=`date +%s`
#echo "Outputting SNP with PASS filter"
#
##tabix -p vcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz"
#
#singularity exec --bind /tgt_bck2/data_lecellier:/tgt_bck2/data_lecellier,/nvme/disk0/lecellier_data:/nvme/disk0/lecellier_data /home/hdenis/gatk_latest.sif gatk --java-options "-Xmx260g" SelectVariants --variant "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --output "${OUTDIR}${BASE}_all_chr_SNP_filtered_1.vcf.gz" --exclude-filtered --verbosity ERROR
#
#tabix -p vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_1.vcf.gz"
#
#end=`date +%s`
#echo Execution time was `expr $(( ($end - $start) / 60))` minutes. 

#NOTE: This step outputted 47,438,630 SNPs 


###1.4 Remove outlier samples previously identified and low quality samples 

##1.4.1 Compute individual missingness
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_1.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_1_miss" --threads 8 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_1.nosex"

#NOTE : Individuals with >75% missingness (10) are removed from subsequent steps 

REMOVE_SAMPLES="${OUTDIR}outlier_low_quality_technical_replicates_samples.filelist.txt"


################################################################################
########### 2. Filtration of SNP and genotypes using vcftools ##################
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"

#2.1 Filter each population (i.e., genomic clusters ) independently
#See results in previous publication : https://doi.org/10.1101/2025.10.14.682263 (Preprint)
#First lenient filtration to identify and remove clones 

#2.1.1 Filtration with GQ>20 filter (stringent)
G=${SLURM_ARRAY_TASK_ID}

#POP=(${INDIR}${BASE}_filtered_1_Group${G}.filelist.txt) 
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_1.vcf.gz" --remove "${REMOVE_SAMPLES}" --keep "${POP}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --max-missing 0.5 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}.vcf.gz"
#
#NSNPs=$(zcat "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}.vcf.gz"| grep -v '^[#;]' | wc -l)
#echo "$NSNPs"

#NOTE : Group1 : 640 samples, 5,656,752 SNPs / Group 2 : 174 samples, 4,103,280 SNPs / Group 3 : X samples, X SNPs / Group4 : 85 samples, 6,053,337 SNPs 

#2.1.2 Compute relatedness among samples within each group
#Filter out individuals with relatedness >0.2 (retain one representative with lowest missingness) 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}.vcf.gz" --relatedness --out "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}"

#REMOVE_SAMPLES="${INDIR}${BASE}_filtered_1_related0.2_Group${G}.filelist.txt"
#
#
##2.1.3 Perform more stringent filtration with GQ>20, missingness < 30% after removing related individuals
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}.vcf.gz" --remove "${REMOVE_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}.vcf.gz"
#
##Re-check individual missingness to confirm they are no big outliers 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}.vcf.gz" --allow-extra-chr --out "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_miss" --threads 8 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_miss.nosex"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_miss.log"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_miss.lmiss"
#
#
##NOTE GQ20 /20mis : Group1 : 630 samples, 511,847 SNPs / Group 2 : 137 samples, 330,985 SNPs / Group 3 : 169 samples, 608,769 SNPs / Group4 : 73 samples, 445,808 SNPs 
#
#
##2.1.4 Perform PCA in R to confirm that there is no remaining population structure 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}.vcf.gz" --allow-extra-chr --maf 0.05 --indep-pairwise 200 20 0.2 --out "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}.vcf.gz" --allow-extra-chr --extract "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}.prune.in" --out "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}.nosex"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}.log"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}.prune.out"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_LD0.2_Group${G}.prune.in"

#Rscript /home/hdenis/Github/Aspat_Assoc_studies/scripts/pop_structure/Compute_cov_matrix.R ${G} 

#2.1.5 Remove a few more outlier samples with high missingness and use a 30% missingness filter instead
#if [ "$G" = "1" ] || [ "$G" = "3" ]; then
#  THRES=30
#else 
#  THRES=25
#fi
#
#cat "${INDIR}${BASE}_filtered_1_related0.2_Group${G}.filelist.txt" "${INDIR}${BASE}_filered2_remove_individuals_Group${G}_${THRES}mis.txt" > "${INDIR}${BASE}_remove_all_${G}.txt"
#
#REMOVE_SAMPLES="${INDIR}${BASE}_remove_all_${G}.txt"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_GQ20_50mis_Group${G}.vcf.gz" --remove "${REMOVE_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz"
#
#rm $REMOVE_SAMPLES

#NOTE GQ20 /30mis : Group1 : 624 samples, 1,113,036 SNPs / Group 2 : 133 samples, 768,545 SNPs / Group 3 : 157 samples, 2,838,687 SNPs / Group4 : 67 samples, 2,299,285 SNPs 
  
#Re-compute individual missingness to ensure they are no strong outliers 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}.vcf.gz" --allow-extra-chr --out "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}_miss" --threads 8 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}_miss.nosex"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}_miss.log"
#rm "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}_miss.lmiss"

#Print out a summary of individual missingness distribution 
#awk 'NR>1 {
#  x[NR-1]=$6
#}
#END {
#  n=asort(x)
#  print "min:", x[1]
#  print "Q1:", x[int(0.25*n)]
#  print "median:", x[int(0.5*n)]
#  print "Q3:", x[int(0.75*n)]
#  print "max:", x[n]
#}' "${INDIR}${BASE}_all_chr_SNP_GQ20_30mis_Group${G}_miss.imiss"

#2.1.6 Remove the few individuals with high missingness for the 20% missingness filtered dataset as well
#if [ "$G" = "1" ] || [ "$G" = "3" ]; then
#  THRES=30
#else 
#  THRES=25
#fi
#
#cat "${INDIR}${BASE}_filtered_1_related0.2_Group${G}.filelist.txt" "${INDIR}${BASE}_filered2_remove_individuals_Group${G}_${THRES}mis.txt" > "${INDIR}${BASE}_remove_all_${G}.txt"
#
#REMOVE_SAMPLES="${INDIR}${BASE}_remove_all_${G}.txt"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}.vcf.gz" --remove "${REMOVE_SAMPLES}" --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_imiss_Group${G}.vcf.gz"
#
#rm $REMOVE_SAMPLES

#2.1.7 Create the same datasets with GQ>15 filter and both 20% and 30% missing data 
INDIR="/tgt_bck2/data_lecellier/WGS_GBR_NC_data/Vcf_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
BASE="aspat_clean"

G=${SLURM_ARRAY_TASK_ID}

#KEEP_SAMPLES="${OUTDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_20mis_imiss_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_Group${G}.vcf.gz"
#
##Also refilter the GQ20 datasets to be more lenien wit max-meanDP
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_imiss_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz"

#Final notes on number of retained individuals and SNPs across datasets
#Group1 : 624 samples / GQ20, 20mis : 607,563 SNPs / GQ20, 30mis : 1,207,161 SNPs / GQ15, 20mis : 1,970,907 SNPs / GQ15, 30mis : 7,749,215 SNPs
#Group2 : 133 samples / GQ20, 20mis : 398,995 SNPs/ GQ20, 30mis : 828,710 SNPs/ GQ15, 20mis :  1,566,483 SNPs/ GQ15, 30mis : 4,990,186 SNPs
#Group3 : 157 samples / GQ20, 20mis : 841,650 SNPs / GQ20, 30mis : 2,941,425 SNPs/ GQ15, 20mis : 6,736,909 SNPs / GQ15, 30mis : 10,417,067 SNPs
#Group4 : 67 samples  / GQ20, 20mis : 726,277 SNPs / GQ20, 30mis : 2,374,332 SNPs / GQ15, 20mis : 4,335,036 SNPs / GQ15, 30mis : 6,696,524 SNPs

#2.1.8 Repeat the same process but retain related individuals for imputation and remove them afterwards 

#cat ${OUTDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt ${OUTDIR}${BASE}_filtered_1_related0.2_Group${G}.filelist.txt > ${OUTDIR}${BASE}_filtered_2_Group${G}.filelist.txt

KEEP_SAMPLES="${OUTDIR}${BASE}_filtered_2_Group${G}.filelist.txt"

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_20mis_imiss_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_allrelated_Group${G}.vcf.gz"

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minQ 30 --max-missing 0.9 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_10mis_imiss_allrelated_Group${G}.vcf.gz"
#
##Also refilter the GQ20 datasets to be more lenien wit max-meanDP
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_imiss_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_allrelated_Group${G}.vcf.gz"


#2.1.9 Perform the same filtration but include a minDP filter for genotypes

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_DP3_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group${G}.vcf.gz"

#For comparison 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 5 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_DP5_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 5 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP5_allrelated_Group${G}.vcf.gz"

#For comparison 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 8 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_DP8_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 8 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP8_allrelated_Group${G}.vcf.gz"

#Without the DP3 filter 
#Group1 : 634 samples / GQ20, 2 0mis : X SNPs / GQ20, 30mis : 1,261,907 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 7,786,775 SNPs
#Group2 : 170 samples / GQ20, 20mis : X SNPs/ GQ20, 30mis : 841,792 SNPs/ GQ15, 20mis :  X SNPs/ GQ15, 30mis : 5,030,552 SNPs
#Group3 : 160 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 2,888,733 SNPs/ GQ15, 20mis : X SNPs / GQ15, 30mis : 10,050,181 SNPs
#Group4 : 79 samples  / GQ20, 20mis : X SNPs / GQ20, 30mis : 1,918,811 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 6,471,738 SNPs

#With the DP3 filter 
#Group1 : 634 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 1,207,554 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 7,748,751 SNPs
#Group2 : 170 samples / GQ20, 20mis : X SNPs/ GQ20, 30mis : 837,554 SNPs/ GQ15, 20mis :  X SNPs/ GQ15, 30mis : 4,994,788 SNPs
#Group3 : 160 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 2,875,140 SNPs/ GQ15, 20mis : X SNPs / GQ15, 30mis : 10,389,508 SNPs
#Group4 : 79 samples  / GQ20, 20mis : X SNPs / GQ20, 30mis : 1,906,540  SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 6,451,837 SNPs

#With the DP5 filter 
#Group1 : 634 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 1,210,849 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 7,056,443 SNPs
#Group2 : 170 samples / GQ20, 20mis : X SNPs/ GQ20, 30mis : 779,208 SNPs/ GQ15, 20mis :  X SNPs/ GQ15, 30mis : 4,443,149 SNPs
#Group3 : 160 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 2,606,518 SNPs/ GQ15, 20mis : X SNPs / GQ15, 30mis : 10,050,181 SNPs
#Group4 : 79 samples  / GQ20, 20mis : X SNPs / GQ20, 30mis : 1,676,794 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 6,168,038 SNPs

#With the DP8 filter 
#Group1 : 634 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 795,123 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 847,122 SNPs
#Group2 : 170 samples / GQ20, 20mis : X SNPs/ GQ20, 30mis : 502,173 SNPs/ GQ15, 20mis :  X SNPs/ GQ15, 30mis : 542,088 SNPs
#Group3 : 160 samples / GQ20, 20mis : X SNPs / GQ20, 30mis : 926,412 SNPs/ GQ15, 20mis : X SNPs / GQ15, 30mis : 999,687 SNPs
#Group4 : 79 samples  / GQ20, 20mis : X SNPs / GQ20, 30mis : 596,247 SNPs / GQ15, 20mis : X SNPs / GQ15, 30mis : 645,818 SNPs

#2.1.8.9 Compute minor allele frequency distribution 
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_allrelated_Group${G}.vcf.gz" --allow-extra-chr --freq --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_allrelated_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_allrelated_Group${G}.vcf.gz" --allow-extra-chr --freq --out "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_allrelated_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

#2.1.10 Produce .raw file for export in R (MAF>0.05 and no related individuals for Fst estimates)
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz" --allow-extra-chr --maf 0.05  --recode A --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}_maf0.05" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]

##Produce pop file for locationID 
#bcftools query -l "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz" | \
#awk '{
#    sample=$1
#    tmp=sample
#    sub(/.*2023_/, "", tmp)
#    sub(/.*Aspat_/, "", tmp)      
#    sub(/_[^_]*$/, "", tmp)      
#    
#    print 0, sample, tmp
#}' > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.locationID.txt"
#
##Compute Fst among reefs
#plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz" --allow-extra-chr --maf 0.05 --fst --within "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.locationID.txt" --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}_maf0.05" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]


#Very stringent filtering to test for h2 estimates

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 10 --minQ 30 --max-missing 0.9 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --maf 0.05 --hwe 1e-6 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_10mis_DP10_maf0.05_hwe_allrelated_Group${G}.vcf.gz"

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 5 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --maf 0.05 --hwe 1e-6 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_DP5_maf0.05_hwe_allrelated_Group${G}.vcf.gz"

#KEEP_SAMPLES="${OUTDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 3 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --maf 0.01 --hwe 1e-8 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_DP3_maf0.01_hwe_relat0.2_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 3 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --maf 0.01 --hwe 1e-8 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_20mis_DP3_maf0.01_hwe_relat0.2_Group${G}.vcf.gz"

################################################################################
########### 3. Joint filtration of populations  ################################
################################################################################

#Annotate 
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group1.vcf.gz"
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group2.vcf.gz"
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group3.vcf.gz"
#
##To ensure there are no SNPs that are 100% missing in one of the population resulting in poor imputation, the intersection of previously filtered file is taken then used to filter the original vcf file
#
##Intersection of both GBR population
#bcftools isec -n=2 -w 1 \
#    "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group1.vcf.gz" "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group2.vcf.gz" \
#    -Oz -p "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group12_intersection"
#    
##List of sites in common 
#bcftools query -f '%CHROM\t%POS\n' "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group12_intersection/0000.vcf.gz" > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group12_intersection/common_sites.txt"
#
##List of files in the two GBR populations 
#cat "${OUTDIR}${BASE}_filtered_2_Group1.filelist.txt" \
#    "${OUTDIR}${BASE}_filtered_2_Group2.filelist.txt" \
#    > "${OUTDIR}${BASE}_filtered_2_Group12.filelist.txt"
#    
##Extract samples and sites intersection
#bcftools view \
#    -T "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group12_intersection/common_sites.txt" \
#    -S "${OUTDIR}${BASE}_filtered_2_Group12.filelist.txt" \
#    "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" \
#    -Oz \
#    -o "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group12.vcf.gz"
    

#Same for the three populations

bcftools isec -n=3 -w 1 \
    "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group1.vcf.gz" "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group2.vcf.gz" "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group3.vcf.gz" \
    -Oz -p "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group123_intersection"
    
#List of sites in common 
bcftools query -f '%CHROM\t%POS\n' "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group123_intersection/0000.vcf.gz" > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group123_intersection/common_sites.txt"

#List of files in the two GBR populations 
cat "${OUTDIR}${BASE}_filtered_2_Group1.filelist.txt" \
    "${OUTDIR}${BASE}_filtered_2_Group2.filelist.txt" \
    "${OUTDIR}${BASE}_filtered_2_Group3.filelist.txt" \
    > "${OUTDIR}${BASE}_filtered_2_Group123.filelist.txt"
    
#Extract samples and sites intersection
bcftools view \
    -T "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group123_intersection/common_sites.txt" \
    -S "${OUTDIR}${BASE}_filtered_2_Group123.filelist.txt" \
    "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" \
    -Oz \
    -o "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group123.vcf.gz"
    
#With the DP3 filter 
#Group12 : 804 samples / GQ15, 30mis : 3,702,044 SNPs
#Group123 : 964 samples / GQ15, 30mis : 2,901,471 X SNPs

    
##########" TRASH 

#
#
#    
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${OUTDIR}${BASE}_filtered_2_Group12.filelist.txt" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --maf 0.01 --hwe 1e-6 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_20mis_DP5_maf0.01_hwe_allrelated_Group12.vcf.gz"

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group${G}.vcf.gz"



#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_DP3_allrelated_Group${G}.vcf.gz"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --minDP 3 --minQ 30 --max-missing 0.7 --min-meanDP 5 --max-meanDP 30 --min-alleles 2 --max-alleles 2  --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ15_30mis_imiss_DP3_allrelated_Group${G}.vcf.gz"


















########### TRASH 

#Create bed file with sites with DP < 5 to remove a posteriori and avoid runnning the pipeline again





#NEXT STEP: Use this VCF file as input for imputation step 


#////////////////////////////////////////////////////////////////

#Alternative : Check whether filtering directly from the large VCF file yields a greater number of SNPs 
#INDIR="/tgt_bck2/data_lecellier/WGS_GBR_NC_data/Vcf_files/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
#BASE="aspat_clean"
#
#G=${SLURM_ARRAY_TASK_ID}
#
##bcftools query -l "${OUTDIR}${BASE}_all_chr_SNP_GQ20_30mis_imiss_Group${G}.vcf.gz" > "${OUTDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#KEEP_SAMPLES="${OUTDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --remove-filtered-all --minGQ 20 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_vcftools_filtered.vcf.gz"

#NOTE GQ20 /30mis : Group1 : 624 samples, 516,400 SNPs / Group 2 : 133 samples, 341,804 SNPs / Group 3 : 157 samples, 743,192 SNPs / Group4 : 67 samples, 654,833 SNPs 

#For comparison remove the --remove-filtered-all to check number of SNPs retained just vcftools 

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_annotated.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-indels --minGQ 20 --mac 1 --minQ 30 --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_Group${G}_vcftools_filtered_only.vcf.gz"

#Not really a super alternative 

#////////////////////////////////////////////////////////////////


#2.1.2 Filtration with GQ>15 (lenient)

#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_1.vcf.gz" --keep "${POP}" --remove-indels --remove-filtered-all --minGQ 15 --mac 1 --max-missing 0.7 --min-meanDP 5 --max-meanDP 20 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ15_30mis_Group${G}.vcf.gz"


##2.2 Filter populations (i.e., genomic clusters) jointly 
##See results in previous publication : https://doi.org/10.1101/2025.10.14.682263 (Preprint)
#
##2.2.1 
#
#
##NOTE: Outputs of this script used by the impute and phasing scripts 
#
#
#Need to filter out and clones or individuals with >0.2 relatedness before imputation, filter first with lenient filtering 50% missingness, then reperform more strict filtering and check relatedness among individuals then do imputation  
#
#Before imputation also run a quick PCA / pop structure to confirm we did not retain any related individuals 
#
#
#
