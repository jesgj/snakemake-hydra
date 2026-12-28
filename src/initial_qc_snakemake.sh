#!/bin/bash
#SBATCH --job-name=skm # Nombre del trabajo
#SBATCH --output=skm-%j.out # Archivo de salida
#SBATCH --error=skm-%j.err # Archivo de errores
#SBATCH --partition=standard # Partición donde ejecutar el trabajo
#SBATCH --nodes=1 # Número de nodos
#SBATCH --ntasks-per-node=1 # Número de procesos/tareas por nodo
#SBATCH --cpus-per-task=22 # Número de núcleos por proceso/tarea
#SBATCH --mem=26G
#SBATCH --time=06:00:00 # Tiempo máximo de ejecución (horas:minutos:segundos)

# HYDRA_CORES permite reducir el paralelismo dentro de la reserva de Slurm.
allocated=${SLURM_CPUS_PER_TASK-22}
cores=${HYDRA_CORES-$allocated}
if ! [[ $allocated =~ ^[1-9][0-9]{0,8}$ && $cores =~ ^[1-9][0-9]{0,8}$ ]] || (( cores > allocated )); then
    echo "Use positive CPU counts with HYDRA_CORES <= SLURM_CPUS_PER_TASK ($allocated)." >&2
    exit 2
fi

# run snakemake
pixi run --locked snakemake --cores "$cores" -s Snakefile --until chip_cr_fastqc_raw_pe --latency-wait 60 --printshellcmds
