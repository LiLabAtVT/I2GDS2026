# Source this before running any python step:  source scripts/env.sh
module load scikit-learn/1.5.2-gfbf-2024a matplotlib/3.9.2-gfbf-2024a Python-bundle-PyPI/2024.06-GCCcore-13.3.0 >/dev/null 2>&1
P=/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject
[ -d $P/env ] || { python -m venv --system-site-packages $P/env && $P/env/bin/pip install -q openpyxl; }
source $P/env/bin/activate
