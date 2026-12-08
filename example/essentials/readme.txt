
#To run

Have all the specified needed inputs in the README.md ready in their respective locations

conda deactivate

module load python/3.10/modulefile

tsp -N 2 snakemake --snakefile ../../Snakefile --profile ../../profiles/slurm -c 2  essentials

