#!/bin/bash
#
# usage: sbatch -n <ntasks> run/taylor_green_vortex/launch.sh <resolution> <iters>
#
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1900M
#SBATCH --constraint=ib&EPYC_7742
#SBATCH --hint=nomultithread
#SBATCH --exclusive

echo "JobID : $SLURM_JOB_ID"
echo "Nodes : $SLURM_JOB_NODELIST"
echo

export OMP_NUM_THREADS=1
srun --cpu-bind=cores bin/taylor_green_vortex/run "$@"
