#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/busco_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=R740xd
#SBATCH --partition=local

### JOB NAME
#SBATCH -J BUSCO

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=50G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/busco_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/busco_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=4		# number of cores per job

#SBATCH --array=1        	# job array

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

#Run BUSCO assembly analyses on reference genomes

source activate busco2

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/BUSCO/"

REF=("Amil_scaffolds_final_v3.fa" "Aspathulata_wellcome_sanger_ncbi_dataset/GCA_964019555.1_jaAcrSpat14.1_genomic.fna" "Aspathulata_ncbi_dataset/data/GCA_031770025.1/GCA_031770025.1_AGI_CSIRO_Aspa_v1_genomic.fna") 

for R in ${REF[@]};
  do
  R_short="${R##*/}"
  R_short="${R_short%%.*}"
  busco -i "${INDIR}${R}" -l cnidaria_odb12 -o "${R_short}" -m genome --cpu 4 --out_path "${OUTDIR}"
done

conda deactivate 


