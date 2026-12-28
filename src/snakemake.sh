#!/bin/bash
#SBATCH --job-name=skm # Nombre del trabajo
#SBATCH --output=skm-%j.out # Archivo de salida
#SBATCH --error=skm-%j.err # Archivo de errores
#SBATCH --partition=standard # Partición donde ejecutar el trabajo
#SBATCH --nodes=1 # Número de nodos
#SBATCH --ntasks-per-node=1 # Número de procesos/tareas por nodo
#SBATCH --cpus-per-task=64 # Número de núcleos por proceso/tarea
#SBATCH --time=48:00:00 # Tiempo máximo de ejecución (horas:minutos:segundos)

# HYDRA_CORES permite reducir el paralelismo dentro de la reserva de Slurm.
allocated=${SLURM_CPUS_PER_TASK-26}
cores=${HYDRA_CORES-$allocated}
if ! [[ $allocated =~ ^[1-9][0-9]{0,8}$ && $cores =~ ^[1-9][0-9]{0,8}$ ]] || (( cores > allocated )); then
    echo "Use positive CPU counts with HYDRA_CORES <= SLURM_CPUS_PER_TASK ($allocated)." >&2
    exit 2
fi

# run snakemake
#pixi run --locked snakemake --cores "$cores" --until wgbs_picard_collect_alignment_metrics_filtered --printshellcmds --latency-wait 60

pixi run --locked snakemake all --cores "$cores" --printshellcmds --latency-wait 60
