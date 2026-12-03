# T-Cell Epitope Immunogenicity Classifier

I started this project to learn how to train and evaluate classifiers on data I knew from biochemistry. My question was whether a short peptide sequence gives enough information to predict the outcome of a T-cell assay. The random forest ranked the test peptides best of the three models I tried, but at the default threshold it missed about three quarters of the positive examples.

## Data and labels

A T cell can recognize a peptide displayed on a cell surface by an MHC molecule. An assay records whether a response was detected under a particular set of experimental conditions. A peptide can have different results across hosts, alleles, or assays. [T-cell and B-cell biology](https://www.ncbi.nlm.nih.gov/books/NBK459471/) · [Antigen presentation](https://www.ncbi.nlm.nih.gov/books/NBK26926/)

The original benchmark (V1) uses positive and negative T-cell assay exports from IEDB and CEDAR, downloaded November 3, 2025. I kept the peptide, source, and reported outcome. Of the 308,790 rows, 2,359 failed the sequence checks. Among the remaining rows, 26,204 peptides appeared in both outcome lists. I set their 63,301 rows aside because the exports alone couldn't explain the disagreements. Removing duplicates left 199,860 peptides, of which 47,602 were 8 to 11 residues long. [Export details](data/README.md) · [Cleaning audit](audit/PILOT_REPORT.md)

## Benchmark results

I padded each sequence to 11 positions, one-hot encoded it, and fit logistic regression, a random forest, and a small 1D convolutional neural network (CNN). All three used balanced class weights. The stratified random test split contained 9,521 peptides, including 2,830 positives.

| Model | Accuracy | ROC-AUC | Average precision |
| --- | ---: | ---: | ---: |
| Logistic regression | 0.5959 | 0.6337 | 0.4234 |
| Random forest | 0.7531 | 0.7024 | 0.5705 |
| CNN | 0.5973 | 0.6519 | 0.4642 |

The positive fraction of the test set was 0.297, the baseline for average precision. The forest reached 0.5705. At a threshold of 0.5 its positive predictions had 0.779 precision and 0.236 recall. Its training accuracy was 1.0. I used this test set several times, including for a threshold sweep, so I treat these numbers as exploratory. [Evaluation notebook](notebooks/04_evaluation.ipynb)

Logistic regression put the most weight on position 11. For every peptide shorter than 11 residues, that position contains padding. The forest spread its importance more evenly across positions 1 through 8. This made me cautious about interpreting a high coefficient as a biological effect. On 9-residue peptides, masking position 2 and the final residue reduced ROC-AUC by 0.024 for logistic regression and 0.028 for the forest. The comparison still needs controls at other positions. [Model interpretation](notebooks/05_interpretation.ipynb) · [Ablation notebook](notebooks/06_anchor_ablation.ipynb)

![Random forest feature importance aggregated by peptide position](outputs/rf_importance_aggregated.png)

The table reports the run saved in the evaluation notebook. In a fresh run of all seven notebooks, the logistic regression and forest metrics matched to four decimal places. The CNN's ROC-AUC moved from 0.6519 to 0.6540 despite the fixed seed.

## Follow-up with the assay records

For V2 I went back to IEDB for the individual observations behind the 54,448 peptides in the pool before conflicts were removed. The retrieval yielded 157,300 observations. Keeping the study, host, restriction, and assay fields made it possible to look into disagreements that V1 handled by dropping the peptide. [Retrieval report](audit/retrieval/full/STATUS.md) · [Data dictionary](audit/DATA_DICTIONARY.md)

The primary V2 task uses human class I IFN-gamma ELISPOT observations. The resulting population has 8,544 labeled peptides across 760 studies, with 48.5% positive. A further 1,101 peptides have mixed observations and stay unlabeled. Pooling several functional assays gives more examples, but a positive result then covers several different readouts.

One study accounted for 52.7% of eligible ELISPOT observations. All 5,636 of its peptides had negative outcomes. The task specification sets out how to measure the effect of including that study. The next step is to fix the study and sequence splits before fitting a V2 model. [V2 task specification](audit/V2_TASK_SPEC.md)

## Running the notebooks

Use Python 3.11. From the repository root, create the environment and install the dependencies.

```bash
python3.11 -m venv venv
source venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab ipykernel
jupyter lab
```

Select the project environment as the notebook kernel. The processed V1 inputs are included. Run notebooks 01 through 06 in numerical order from the [notebooks directory](notebooks/). Notebook 03 writes the model files used by 04 and 05. [Notebook 07](notebooks/07_pilot_validation.ipynb) checks the saved metadata pilot against its source tables.

To rebuild the processed CSVs from the original exports, run `python src/fix_headers.py`, `python src/prepare_data.py`, and `python src/clean_data.py` in that order from the repository root. The V1 benchmark records the input file checksums. [V1 benchmark](audit/v1/V1_BENCHMARK.md) · [Checksums](audit/v1/SHA256SUMS.txt)
