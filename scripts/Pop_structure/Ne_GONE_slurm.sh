#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/pop_structure/Ne_GONE_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms 
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GONE

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=5G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gone_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gone_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4     	# job array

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
########### 1. Compute past Ne using GONE software            ##################
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/Ne/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=20
MISS=20
FILT="_allrelated"

VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_allrelated_Group${G}"
FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_maf0.05_hwe"


#1.1 Filtration of related individuals and sites with MAF<0.05 and convert to the correct format 
KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"

#Convert txt files of samples ID to plink format 
awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${KEEP_SAMPLES}" > "${KEEP_SAMPLES/filelist/plinkformat.filelist}"

plink --vcf "${VCF}.vcf.gz" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --maf 0.05 --hwe 1e-6 midp --out "${FILTERED_VCF}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 

#Make ped and map file 
plink --bfile "${FILTERED_VCF}" --recode --out "${FILTERED_VCF}" --allow-extra-chr --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 

rm "${FILTERED_VCF}.log"
rm "${FILTERED_VCF}.nosex"

#1.2 Launch GONE
/home/hdenis/Programs/GONE_install/GONE/GONE-master/Linux/script_GONE.sh "${FILTERED_VCF}"


