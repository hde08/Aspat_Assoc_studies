#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/Pi_pixy_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=R740xd
#SBATCH --partition=local

### JOB NAME
#SBATCH -J pixy

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=100G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/pixy_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/pixy_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=4		# number of cores per job

#SBATCH --array=1,3,4        	# job array 1-14%4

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

#Scripts to compute nucleotide diversity (pi) in pixy 1.2.10.beta2 for each population
#We use a window size of 100kb (comparable to the size used for WZA analyses)
SIZE=100000

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/Pi/"

BASE="aspat_clean"

G=${SLURM_ARRAY_TASK_ID}
GQ=20

#Use the same set of samples used to perform GEA analyses
#bcftools query -l "${INDIR}GWAS_files/Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}.vcf.gz" > "${OUTDIR}Group${G}.filelist.txt"
KEEP_SAMPLES="${INDIR}GWAS_files/Imputed_files/${BASE}_filtered2_Group${G}_relat0.2.filelist.txt"


#Filter invariant sites for same amount of missingnes (<20%) and to retain the same set of samples
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_NOVARIATION_filtered_1.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-filtered-all --max-missing 0.8 --min-meanDP 5 --max-meanDP 20 --max-maf 0 --remove-filtered-all --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}.vcf.gz" 
#
#vcftools --gzvcf "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" --keep "${KEEP_SAMPLES}" --remove-filtered-all --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_relat0.2.vcf.gz"
##
#bcftools query -l "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_relat0.2.vcf.gz" > tmp.txt
##
#vcftools --gzvcf "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}.vcf.gz" --keep tmp.txt --remove-filtered-all --remove-filtered-all --recode --recode-INFO-all --stdout | bgzip -c > "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}_relat0.2.vcf.gz"
#
#rm tmp.txt
#rm "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}.vcf.gz" 
#
#
##
#
##Concatenate invariant and variant sites
#tabix "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}_relat0.2.vcf.gz"
#tabix "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_relat0.2.vcf.gz"
###
#bcftools concat --allow-overlaps "${INDIR}GWAS_files/${BASE}_all_chr_NOVARIATION_filtered_2_20mis_Group${G}_relat0.2.vcf.gz"  "${INDIR}GWAS_files/${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_relat0.2.vcf.gz" -O z -o "${INDIR}GWAS_files/${BASE}_all_chr_allsites_filtered_2_GQ20_Group${G}_relat0.2.vcf.gz"
###
#tabix "${INDIR}GWAS_files/${BASE}_all_chr_allsites_filtered_2_GQ20_Group${G}_relat0.2.vcf.gz"
#
#bcftools query -l "${INDIR}GWAS_files/${BASE}_all_chr_allsites_filtered_2_GQ20_Group${G}_relat0.2.vcf.gz" > "${OUTDIR}Group${G}_GQ${GQ}_relat0.2.filelist.txt"


#Run pixy
source activate pixy
#
#awk -v G="Group${G}" '{print $0 "\t" G}' "${OUTDIR}Group${G}_GQ${GQ}_relat0.2.filelist.txt" > "${OUTDIR}Group${G}_popfile_pixy_GQ${GQ}_relat0.2.txt"

cd "${OUTDIR}"
pixy --stats pi --vcf "${INDIR}GWAS_files/${BASE}_all_chr_allsites_filtered_2_GQ20_Group${G}_relat0.2.vcf.gz" --populations "${OUTDIR}Group${G}_popfile_pixy_GQ${GQ}_relat0.2.txt" --window_size $SIZE --n_cores 4 --output_prefix Group${G}_GQ${GQ}_relat0.2

