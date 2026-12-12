# Pancreatic cancer risk prediction in the China Kadoorie Biobank

Analysis code for *Development and geographic internal-external validation of a competing-risk model for pancreatic cancer in 0.5 million Chinese adults* (PONE-D-26-55866).

## Data

Obtain approval through the [CKB Data Access System](https://www.ckbiobank.org/data-access). Place `merged_dataset.csv` and `value_definitions.csv` in a private input directory. Required fields are listed in `analysis/cohort.py`. Keep participant data and the working directory outside this repository.

## Run

- Python 3.12.7 with numpy, pandas, scipy, numba, matplotlib and Pillow.
- R 4.4.3 with data.table, fastcmprsk, riskRegression, ranger, prodlim, survival, ggplot2 and splines. Put `Rscript` on PATH or supply `--rscript`.
- For the original plots, use Python 3.8.20 with matplotlib 3.7.5, numpy 1.24.3, pandas 2.0.3 and Pillow 10.4.0.

```sh
python run.py --raw "/path/to/input" --work "/path/to/work" --plot-python "/path/to/plot/python"
```

The pipeline runs the original analyses followed by the revision analyses. See `results/revision/` for revised estimates and tables and `results/control/` for versions and logs under the work directory. Use `python run.py --help` for individual stages.
