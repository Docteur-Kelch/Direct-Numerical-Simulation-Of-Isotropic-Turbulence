#!/bin/bash
#SBATCH --job-name=ns3d            # name of the job
#SBATCH -A avl@cpu                  # directive
#SBATCH --time=00:10:00             # maximum execution time requested (HH:MM:SS)
#SBATCH --ntasks=1                  # nombre de tâche (un unique processus ici)
#SBATCH --cpus-per-task=8           # nombre de threads OpenMP
##SBATCH --partition=prepost
#SBATCH --hint=nomultithread        # on réserve des coeurs physiques et non logiques
#SBATCH --output=omp%j.out          # nom du fichier de sortie
#SBATCH --error=omp%j.out           # nom du fichier d'erreur (ici commun avec la sortie)

cd $WORK/NS3D-MASTER-01

cp $HOME/CodeNS3D_f90_Master/ns3d .
pwd

module load netcdf/4.7.2-mpi netcdf-fortran/4.5.2-mpi intel-mkl/2019.5

export OMP_NUM_THREADS=8

export OMP_PLACES=cores

./ns3d

ls -l
