# Stage 2 environment = stage-1 Python env (scripts/env.sh) + R 4.4.2 with glmnet in a project-local library.
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
source $P/scripts/env.sh
module load R/4.4.2-gfbf-2024a >/dev/null 2>&1
export R_LIBS_USER=$P/env/Rlib
mkdir -p $R_LIBS_USER
Rscript -e 'quit(status=!requireNamespace("glmnet",quietly=TRUE))' 2>/dev/null || \
  Rscript -e 'install.packages("glmnet", lib=Sys.getenv("R_LIBS_USER"), repos="https://cloud.r-project.org", Ncpus=4)'
