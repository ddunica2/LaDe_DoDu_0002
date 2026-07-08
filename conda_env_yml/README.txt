# Note: scrublet env wasn't used for this subcluster analysis, but was used upstream
# on the main whole dataset

# Conda environment files
This folder contains conda YAML files used to document/recreate the analysis environments.

Files:

- scrublet_env.yml : conda environment used for Scrublet/Python analysis
- seurat_env.yml   : conda environment used for Seurat/R analysis
- *seurat_env_explicit.txt   : explicit conda package specification for the Scrublet/Python environment. 
- *scrublet_env_explicit.txt : explicit conda package specification for the Seurat/R environment. 

*These record the exact conda package builds/URLs used to create the environment and are intended for near-exact recreation on the same platform.

These files were generated using:
SEURAT_ENV=/exports/igmm/eddie/ddunica2-proj/donncha_conda_envs/seurat_env
SCRUBLET_ENV=/exports/igmm/eddie/ddunica2-proj/donncha_conda_envs/scrublet_env
conda env export -p $SCRUBLET_ENV  > scrublet_env.yml
conda env export -p $SEURAT_ENV > seurat_env.yml
conda list -p $SEURAT_ENV --explicit > seurat_env_explicit.txt
conda list -p $SCRUBLET_ENV --explicit > scrublet_env_explicit.txt


# Recreate environments from YAML files

Rcreate the Scrublet environment with:

conda env create -p /path/to/new/scrublet_env -f scrublet_env.yml

Then activate it with:

conda activate /path/to/new/scrublet_env


Tecreate the Seurat environment with:

conda env create -p /path/to/new/seurat_env -f seurat_env.yml

Then activate it with:

conda activate /path/to/new/seurat_env

# Notes

The YAML files recreate the conda environments by resolving package dependencies from the listed channels.
For the closest possible recreation on the same Linux platform, use the explicit spec files if provided, e.g.:

conda create -p /path/to/new/scrublet_env --file scrublet_env_explicit.txt
conda create -p /path/to/new/seurat_env --file seurat_env_explicit.txt

The explicit files are less portable but more exact. The YAML files are usually easier to share across systems.
