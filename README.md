# Clinical Drug Toxicity (MoleculeNet ClinTox): Validated ML Pipeline

**Data:** ClinTox, 1431 cleaned molecules after RDKit parsing, salt stripping and deduplication.
**Target:** CT_TOX = 1 (failed clinical trials for toxicity), 85 molecules = 5.9%.
`FDA_APPROVED` is excluded from the features because it is strongly tied to the target and would leak the answer.
**Evaluation:** 5-fold stratified CV grouped by Bemis-Murcko scaffold (no shared scaffolds between train and test folds).

## Pipeline
1. RDKit organic and polarity descriptors, functional-group counts and 2048-bit Morgan fingerprints (radius 2)
2. Weak 1-feature baseline vs 5 classifiers (scaler fitted inside each fold)
3. Isolation Forest (300 trees, contamination=0.08, random_state=42) on peer-relative z-scores, fitted out-of-fold
4. Welch t-test and Fisher exact test on held-out folds, plus a supervised audit of the flags

## Benchmark (mean ± sd over 5 folds; PR-AUC chance level = 0.059)
| Model | ROC_AUC | PR_AUC | Recall_toxic |
|---|---|---|---|
| Weak baseline (MW) | 0.603 ± 0.040 | 0.088 ± 0.031 | 0.000 ± 0.000 |
| Logistic Regression | 0.884 ± 0.035 | 0.387 ± 0.095 | 0.525 ± 0.069 |
| KNN | 0.721 ± 0.063 | 0.183 ± 0.096 | 0.000 ± 0.000 |
| MLP | 0.445 ± 0.019 | 0.058 ± 0.012 | 0.000 ± 0.000 |
| Decision Tree | 0.825 ± 0.039 | 0.248 ± 0.033 | 0.707 ± 0.154 |
| Random Forest | 0.909 ± 0.031 | 0.499 ± 0.091 | 0.154 ± 0.063 |

Best model by PR-AUC: **Random Forest**. The weak baseline (MW only) reaches PR-AUC 0.088 ± 0.031.

## Are failed toxic drugs structural outliers?
Out-of-fold flags: 111/1431. Anomaly score was never given the label.

- Welch t-test on the anomaly score: CT_TOX 0.396 vs rest 0.394, Cohen's d = 0.04, p = 7.11e-01 (NOT below 0.001); Mann-Whitney p = 1.31e-01
- Flag rate: CT_TOX 9.4% vs rest 7.7% (Fisher exact p = 3.36e-01, odds ratio 1.25; NOT below 0.001)

Features whose class means differ at Bonferroni-adjusted p < 0.001: `nCharged` (d=-1.15), `fr_quatN` (d=-0.96), `cLogP` (d=0.44)

Features differing most between classes (Welch t-test, Bonferroni-adjusted p):

| feature | mean_tox | mean_rest | cohens_d | p_bonf |
|---|---|---|---|---|
| nCharged | 0.059 | 1.008 | -1.15 | 0.0 |
| fr_quatN | 0.012 | 0.481 | -0.96 | 0.0 |
| AromRings | 1.953 | 1.361 | 0.468 | 0.006 |
| fr_Ar_N | 1.224 | 0.583 | 0.465 | 0.013 |
| cLogP | 2.382 | 1.196 | 0.438 | 0.0 |
| nN | 3.412 | 2.328 | 0.39 | 0.041 |
| HBA | 6.129 | 4.888 | 0.317 | 0.069 |
| MolMR | 114.011 | 96.66 | 0.307 | 0.256 |

## Supervised audit of the flags (raw descriptors -> flags, out-of-fold)
Recall 0.703 | Precision 0.918 | ROC-AUC 0.986 | PR-AUC 0.905 (chance 0.078)

Raw descriptors reproduce most flags, so the outlier flags largely re-express information already in the base features. Their value lies in the held-out toxicity tests in the previous cell, not in novelty of input information.

## Limitations
- Only 85 positive molecules, so fold-to-fold variance is large; treat differences between models within one standard deviation as ties.
- CT_TOX is a clinical-trial label drawn from a database, not a mechanism of toxicity. Outlier status shows structural difference, not causation.
- p-values are not corrected for multiple testing across the headline tests; the feature table uses Bonferroni.

## Files
`fig1_descriptor_distributions.png`, `fig2_model_benchmark.png`, `fig3_anomaly_analysis.png`, `fig4_shap_toxicity_drivers.png`

