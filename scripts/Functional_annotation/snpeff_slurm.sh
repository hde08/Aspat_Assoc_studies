#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Functional_annotation/snpeff_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J SNPEFF

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=50G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/snpeff_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/snpeff_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4  	# job array 1-6%2      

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
########### 1. Annotate variants from VCF files using snpeff                   ################
###############################################################################################

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"


module load conda
conda activate snpeff

#1. Annotate VCF files used in GWAS (GEAs are the same with some minor LD pruning)


INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/functional_annotations/SNPeff/"
SNPEFF_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/SNPeff_data/"

G=${SLURM_ARRAY_TASK_ID}
GQ=15 #Genotype quality filter
MISS=30 #Missingness filter before imputation
filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information

VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"


##1.1 Create SnpEff database dabase
#mkdir "${SNPEFF_DIR}data/Amil_scaffolds_final_v3"
#
#cp "${REFDIR}${REF}.fa" "${SNPEFF_DIR}data/Amil_scaffolds_final_v3/sequences.fa"
#cp "${REFDIR}${REF}.gtf" "${SNPEFF_DIR}data/Amil_scaffolds_final_v3/genes.gtf"
#
#cp /home/hdenis/conda_envs/snpeff/share/snpeff-5.4.0c-0/snpEff.config "${SNPEFF_DIR}" #And annotate file manually
#
##1.2 Build the database
cd "${SNPEFF_DIR}"
#
#snpEff build \
#    -c snpEff.config \
#    -noCheckCds \
#    -noCheckProtein \
#    -gtf22 \
#    -v \
#    Amil_scaffolds_final_v3
    
#1.3 Annotate vcf file
snpEff \
    -c snpEff.config \
    -v \
    Amil_scaffolds_final_v3 \
    "${INDIR}${VCF}.vcf.gz" \
    > "${OUTDIR}${VCF}.snpeff.vcf"
    
#1.5 Save to simple txt format for input in R 
bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\n' \
    "${OUTDIR}${VCF}.snpeff.vcf" \
    > "${OUTDIR}${VCF}.snpeff.txt"







