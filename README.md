# T-Cell Epitope Immunogenicity Classifier

A personal project: can you predict T-cell assay outcomes from peptide sequence alone, and if a model does find signal, what is it actually keying on? I started this to learn an ML pipeline end to end on data I understand from my biochemistry background. It is a learning project, not a tool anyone should use.

## What is being predicted

The label is a curated positive or negative T-cell assay outcome, taken from IEDB and CEDAR exports. That is narrower than immunogenicity. A database negative means no response was detected under one set of experimental conditions, not that the peptide can never provoke one in another host, HLA background or assay. I also drop the HLA allele, so nothing here separates MHC presentation from TCR recognition.

I kept the name because it is what the field calls the task, but the operational target is the assay outcome.

## Biological background

T cells recognise infected or abnormal cells when their receptors bind a short peptide displayed on the cell surface by an MHC molecule. Peptide-MHC binding is an early step and is not sufficient for a response on its own [1]. Knowing which peptides provoke T-cell responses matters for vaccine design, autoimmunity, drug safety and neoantigen discovery [2].

## Setup

Binary classification from sequence only, no allele. I keep 8 to 11mers, the typical MHC class I range [3], right-pad to 11 and one-hot encode to 231 features. Three models in increasing complexity: logistic regression as a linear baseline, a random forest, and a small 1D CNN. All use balanced class weights, which for Keras means a dict computed from the training labels rather than the sklearn string.

Evaluation so far is a stratified random holdout, which is the weak point and the reason for the V2 work below.

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

Notebooks run on the project venv kernel, Python 3.11. Run `src/fix_headers.py`, then `prepare_data.py`, then `clean_data.py`, then notebooks 01 through 06.

## Data

T-cell assay exports from [IEDB](https://www.iedb.org/) and [CEDAR](https://cedar.iedb.org), positives and negatives as separate files, pulled 2025-11-03. The modeling table keeps only peptide, source and label. Host species, allele and assay subtype are not carried through yet.

Cleaning drops non-standard amino acid characters, then deduplicates. Where the same peptide appears with both labels I drop it rather than majority-voting, because a majority vote across incompatible experimental contexts is not a label. That cost a lot of data:

| Step | Count |
|------|------:|
| Raw combined rows | 308,790 |
| Invalid sequences removed | 2,359 |
| Peptides appearing in both lists | 26,504 |
| Rows removed at the conflict stage | 63,301 |
| Cleaned unique peptides | ~199,860 |
| After the 8 to 11mer filter | ~47,602 |
| Negative to positive ratio | ~2.49:1 |

Dropping conflicts makes a cleaner benchmark, but it throws away the peptides whose behaviour depends on context, which are arguably the interesting ones. V2 keeps assay-level provenance instead.

## Results

Stratified random test set, n = 9,521, positive rate 0.297:

| Model | Accuracy | ROC-AUC | Average precision |
|-------|----------|---------|-------------------|
| Logistic regression | 0.596 | 0.634 | 0.423 |
| Random forest | 0.753 | 0.702 | 0.571 |
| CNN | 0.597 | 0.652 | 0.464 |

Random forest ranks best, with average precision 1.9 times the prevalence baseline, so there is real within-dataset ranking signal. It is not the best model at every operating point: at threshold 0.5 it has high positive precision (0.78) but recall of 0.24, so it misses three quarters of the labeled positives, while the CNN has better recall and F1 there. Random forest train accuracy is 1.0, which needs regularisation work.

The CNN not beating logistic regression by much is unsurprising on a positional one-hot encoding of an 11-residue window. There is not much for convolutions to find that the linear model cannot.

These numbers are exploratory. I have already looked at this test set repeatedly, including a threshold sweep, so it is no longer an untouched holdout and reshuffling the split would not make it one. Future model and encoding choices should go through development folds.

## What the models learned

The two models disagree about which positions matter, which turned out to be the most useful result in the project.

Logistic regression puts most weight at the end of the sequence, with positions 11, 10, 2 and 9 ranking highest by summed absolute coefficient. The random forest spreads importance almost evenly over positions 1 to 8 and ranks 10 and 11 last.

The logistic regression ranking is hard to read as biology. Right-padding means position 11 is the padding token for every peptide shorter than an 11mer, so weight there is partly encoding length. Position 2 ranking third is consistent with P2 being a primary class I anchor, and tryptophan shows up repeatedly among the strongest positive coefficients, but the random forest does not reproduce an anchor-dominated pattern at all.

The anchor ablation in notebook 06 fits this. Masking P2 and the final residue on the 9mer subset costs 0.024 AUC for logistic regression and 0.028 for the random forest, so most of the predictive signal survives removing the anchors. The CNN drops only 0.014, but see the reproducibility note below before reading much into that difference. My reading is that the encoding is mixing length effects into positional signal rather than that I have isolated TCR-contact signal. Centre-padding anchored on P2 and the C-terminal residue is the next thing to try.

The ablation still needs control masks on equal numbers of non-anchor positions, so I can tell whether masking the anchors costs more than masking any two positions. Until then it shows information removal, not mechanism.

![Logistic regression coefficients by position and amino acid](outputs/lr_coefficient_heatmap.png)

![Random forest importance aggregated by position](outputs/rf_importance_aggregated.png)

![Random forest importance by position and amino acid](outputs/rf_importance_heatmap.png)

## V2: recovering provenance before picking a task

V1 is frozen. The V1 label is too loose to support a claim about generalisation, so rather than tune models on it I went back for the assay-level records.

I retrieved IEDB T-cell observations for all 54,448 valid 8 to 11mers in the pre-conflict pool, giving 157,300 observations with no unresolved IDs. Two of my earlier reportings were wrong and are corrected in the audit: `WICLLQFAY` and `VQSAKYWNL` have no eligible human evidence under the functional subsets, because their records are tetramer or binding assays that cannot supply a functional label.

The primary task is written down in `audit/V2_TASK_SPEC.md` before any V2 feature matrix or fit exists: given a human 8 to 11mer with annotated class I restriction, predict a positive IFN-gamma ELISPOT response in a study and sequence neighbourhood not seen in training. That leaves 8,544 labeled peptides at a positive fraction of 0.485 across 760 studies. Pooled functional response would give 77% more peptides at a similar balance, and I kept it as a secondary because more data does not buy construct validity.

Mixed observations stay unlabeled. No any-positive-wins rule and no majority vote. That sets aside 1,101 peptides, and I report that count next to every result.

Two things the split work turned up. One all-negative vaccinia study, reference 1001865, accounts for 52.7% of eligible ELISPOT observations and about 39% of baseline labeled peptides. All 5,636 of its peptides are negative, so holding it out gives a single-class test set with undefined AUC. It is excluded from the primary population and its effect is predeclared as an inclusion stress test instead. And random study sampling swings the test positive fraction from 0.139 to 0.651 at the same target size, so the split has to be stratified on study positive rate and fixed before the first fit.

No fold assignment, feature matrix or model exists for V2 yet, and no V2 labels are written.

## Known limitations

The V1 label definition and the V1 evaluation design are the two real problems, and the V2 workstream above exists to fix them. Beyond those:

- The encoding needs right-padding compared against terminally aligned padding, with metrics broken out by length.
- The random forest needs regularisation, weighting and calibration tuned on validation folds. Impurity importances are a training diagnostic; validation permutation importance over whole position blocks would be better.
- The anchor ablation needs the control masks described above, plus a length-only baseline.

The CNN is not reproducible run to run. `tf.random.set_seed` is called, but re-executing the notebooks moves its test AUC by about 0.003 and its anchor-ablation delta from 0.024 to 0.014, while logistic regression and random forest reproduce to four decimals. TensorFlow needs more than a seed for determinism, and until I pin it the CNN numbers should be read as one draw rather than a fixed result. Any comparison that turns on a difference smaller than about 0.01 AUC is not safe to make with the CNN.

A transformer is not the priority. The encoding and the label are.

## Layout

```
data/processed/   combined_raw, combined_cleaned, features.npz
src/              V1 data preparation
scripts/          IEDB retrieval, feasibility, split diagnostics, audits
audit/            retrieval outputs, epitope pool, RETRIEVAL_SPEC, V2_TASK_SPEC
notebooks/        01 EDA through 06 anchor ablation
outputs/          figures and saved models
```

## References

[1] Cano RLE, Lopera HDE. Introduction to T and B lymphocytes. In: Anaya JM et al., eds. *Autoimmunity: From Bench to Bedside*. El Rosario University Press; 2013. https://www.ncbi.nlm.nih.gov/books/NBK459471/

[2] Xu Z et al. Applying artificial intelligence for cancer immunotherapy. *Acta Pharm Sin B.* 2021;11(11):3393-3405. https://doi.org/10.1016/j.apsb.2021.02.007

[3] Alberts B et al. *Molecular Biology of the Cell.* 4th ed. Garland Science; 2002. T Cells and MHC Proteins. https://www.ncbi.nlm.nih.gov/books/NBK26926/

Methods papers I have been reading for the V2 design, not AUC comparators, since endpoints and splits differ: Calis et al. 2013 (PLOS Comp Biol); PRIME and PRIME2.0; TRAP (Genome Medicine 2023); Montefusco-Pereira 2026 on leakage-safe IEDB evaluation; MUNIS (Nat Mach Intell 2025).
