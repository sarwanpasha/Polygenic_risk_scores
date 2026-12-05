# Polygenic risk scores for Alzheimer's disease from case-control and cognitive GWAS

Code for training genome-wide association studies (GWAS), building polygenic risk scores (PRS) with six single-trait and four
multi-trait methods, and evaluating them for Alzheimer's disease (AD), neuropathology and biomarker outcomes, and cognition.
The same in-fold model selection and evaluation is applied to every score, so methods and training phenotypes can be compared on
equal terms.

The repository has two parts:

* `examples/`: a self-contained **minimum working example** for every method on simulated (dummy) data, plus small Python helpers
  for scoring and evaluation. Start here.
* `scripts/`: the analysis pipeline as run on the study data (SLURM cluster). Paths are replaced by placeholders
  (`/path/to/...`), and no data are included.

## Methods

| Step | Method / tool | Setting used in the pipeline |
|---|---|---|
| GWAS | PLINK 2.0 | logistic regression for AD (Firth fallback), linear regression for cognitive scores; age, sex, 10 within-set PCs; MAF >= 0.01 |
| Heritability, genetic correlation | LD score regression | LD scores from the ancestry-matched reference panel |
| Clumping and thresholding | PRSice-2 v2.3.5 | r2 0.1 within 250 kb, test genotypes as LD reference, 250 P value thresholds |
| Penalized regression | lassosum2 (bigsnpr) | delta {0.001, 0.01, 0.1, 1} x 20 lambda (80 models) |
| Bayesian, continuous shrinkage | PRS-CS (auto) | global shrinkage learned from the data; 1000 Genomes LD blocks of the matching ancestry |
| Bayesian, point-normal prior | LDpred2-grid (bigsnpr) | p: 21 values 1e-5 to 1; h2 x {0.3, 0.7, 1, 1.4}; sparse and non-sparse (168 models) |
| Bayesian, functional annotations | SBayesRC (GCTB 2.5.5) | BaselineLD v2.2 annotations; eigen-decomposed LD matrices of the matching ancestry |
| Bayesian, heritability model | MegaPRS (LDAK) | LDAK heritability model; hyper-parameters by pseudo cross-validation of the summary statistics |
| Multi-trait | MTAG, then PRS-CS | AD + memory + executive function + language GWAS |
| Multi-trait | wMT-SBLUP (SMTpred) | weighted combination of single-trait PRS-CS scores (h2, rg, N from LD score regression) |
| Multi-trait | mtPGS | genetic covariance from LD score regression; clumping pre-step r2 0.2, p 1e-6 |
| Multi-trait | mr.mash-rss (mr.mashr) | per LD block; canonical and data-driven prior covariances |
| Overlap with external GWAS | MetaSubtract approach | a fraction of the test cohort's own GWAS is subtracted, estimated from the LD score regression cross-trait intercept |
| Relatedness | KING (PLINK 2) | kinship >= 0.354 duplicates; >= 0.177 first-degree relatives |

All methods keep the APOE region (scores without the APOE region, chromosome 19: 43.9-45.9 Mb in GRCh38, are computed separately
for association analyses). Each ancestry group uses its own LD reference panel.

### Evaluation (`examples/evaluate_prs.py`, `scripts/05_scoring_and_evaluation/323_v2_auc.py`)

1. Each score is residualized on genetic principal components within the test set, standardized, and multiplied by its expected
   sign so that higher values mean higher expected AD risk (+1 for AD scores, -1 for scores of better cognitive performance).
2. Test participants are split once into five stratified folds (fixed seed). For methods with several candidate models
   (PRSice-2, lassosum2, LDpred2-grid), the model with the highest AUC in the four training folds scores the held-out fold, so no
   model is chosen on the people it is evaluated on. Out-of-fold scores are pooled. The same folds are used for every score.
3. AUC with DeLong 95% confidence intervals; odds ratio per SD from a logistic regression of the outcome on the pooled score.
4. Base model (outcome ~ age + sex + APOE e4) and full model (base + score), fitted in the training folds and evaluated in the
   held-out fold; full versus base and pairs of scores in the same people are compared with the paired DeLong test.
5. Benjamini-Hochberg correction within each set of comparisons.

## Quick start: minimum working examples on dummy data

Requirements: Python 3 with `numpy`, `scipy`, `pandas` (and `h5py` for the PRS-CS reference); R with `bigsnpr`, `data.table`
and `mr.mashr`; and the tools listed below. Each example script can be run on its own after step 0.

```bash
cd examples
./00_prepare_dummy_data.sh          # simulate genotypes, phenotypes, LD reference panel, GWAS summary statistics
./02_prsice2.sh                     # one method: fit, score in the test set, evaluate (AD score vs memory score)
./run_all_examples.sh               # all methods, then a summary table
```

`simulate_data.py` creates 3,000 participants and a 1,000-person LD reference panel with 4,400 variants on 22 chromosomes in
LD blocks, an AD outcome (with one large-effect "APOE-like" variant), three correlated cognitive scores, age, sex, an APOE e4 count
and principal components; it splits participants 70/30 into training and test sets and writes GWAS summary statistics for the
training set. All data are synthetic.

| Script | Method | Tool needed (environment variable) |
|---|---|---|
| `00_prepare_dummy_data.sh` | simulation, tool-specific summary statistics, LD references, LD score regression | Python only |
| `01_gwas_plink2.sh` | GWAS commands used on real data | PLINK 2 (`PLINK2`) |
| `02_prsice2.sh` | clumping and thresholding | PRSice-2 (`PRSICE`) |
| `03_lassosum2_ldpred2.sh` | lassosum2 and LDpred2-grid | R package bigsnpr |
| `04_prscs.sh` | PRS-CS-auto | PRScs.py (`PRSCS`) |
| `05_sbayesrc.sh` | SBayesRC | GCTB (`GCTB`) |
| `06_megaprs.sh` | MegaPRS | LDAK (`LDAK`) |
| `07_mtag.sh` | MTAG -> PRS-CS | mtag.py (`MTAG`, Python 2.7 as `MTAG_PY`), PRScs.py |
| `08_wmt_sblup.sh` | wMT-SBLUP | smtpred.py (`SMTPRED`, Python 2.7 as `SMTPRED_PY`) |
| `09_mtpgs.sh` | mtPGS | mtPGS binary (`MTPGS`), PLINK 1.9 (`PLINK`) |
| `10_mrmash.sh` | mr.mash-rss | R package mr.mashr |
| `evaluate_prs.py` | in-fold model selection, AUC, DeLong tests, odds ratios, base and full models | Python only |
| `score_prs.py` | scoring per-allele weights in PLINK 1 genotypes | Python only |

With real data, replace the simulated LD references with the reference files published for each tool (for example the PRS-CS
1000 Genomes panels, the SBayesRC eigen-decomposed LD matrices and BaselineLD annotations, and LDSC LD scores for MTAG).

## Pipeline scripts (`scripts/`)

The scripts are numbered in the order they were developed; the folders group them by step. Most Python scripts read the shared
configuration in `scripts/00_config/c7cfg.py` (training GWAS, test sets, LD panels). Cluster jobs were submitted with SLURM
(`sbatch`); resource requests in the `#SBATCH` lines are specific to the original cluster.

| Folder | Content |
|---|---|
| `00_config` | shared configuration and task lists |
| `01_data_preparation` | phenotypes, training and test sets per cohort and ancestry group, genotypes on HapMap3 variants, principal components, LD reference panels, relatedness (KING) checks, 70/30 split for ADSP African American participants |
| `02_gwas_and_summary_statistics` | training GWAS (PLINK 2) and harmonized summary statistics |
| `03_external_gwas` | preparation of external AD GWAS and Pan-UK Biobank cognition GWAS, sample-overlap checks, fractional MetaSubtract |
| `04_prs_methods` | the ten PRS methods (fitting) and driver scripts |
| `05_scoring_and_evaluation` | scoring in each test set, in-fold model selection and AUC, base and full models, multi-trait checks |
| `06_association_analyses` | associations with cognition and APOE e4 in cohorts analyzed without clinical diagnosis |

Data are not included. Access to the cohorts is through each study's data-sharing process (for example NIAGADS for ADSP, LONI for
ADNI, and dbGaP for FHS, WHI and MESA), and external GWAS summary statistics are available from the original publications.

## Software

PLINK 2.0 and 1.9; PRSice-2 2.3.5; R 4.5 with bigsnpr, bigstatsr, data.table and mr.mashr; GCTB 2.5.5; LDAK 7.01; PRS-CS;
MTAG 1.0.8 (Python 2.7); SMTpred (Python 2.7); mtPGS; Python 3 with numpy, scipy, pandas and statsmodels.

## References

Tools and methods (please cite the original publications when using them):

* **PLINK 2.0**: Chang CC, Chow CC, Tellier LC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience*. 2015;4:7.
* **KING kinship**: Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM. Robust relationship inference in genome-wide association studies. *Bioinformatics*. 2010;26(22):2867-2873.
* **LD score regression**: Bulik-Sullivan BK, Loh PR, Finucane HK, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nat Genet*. 2015;47(3):291-295.
* **PRSice-2**: Choi SW, O'Reilly PF. PRSice-2: Polygenic Risk Score software for biobank-scale data. *GigaScience*. 2019;8(7):giz082.
* **bigsnpr**: Privé F, Aschard H, Ziyatdinov A, Blum MGB. Efficient analysis of large-scale genome-wide data with two R packages: bigstatsr and bigsnpr. *Bioinformatics*. 2018;34(16):2781-2787.
* **lassosum2**: Privé F, Arbel J, Aschard H, Vilhjálmsson BJ. Identifying and correcting for misspecifications in GWAS summary statistics and polygenic scores. *HGG Adv*. 2022;3(4):100136.
* **LDpred2**: Privé F, Arbel J, Vilhjálmsson BJ. LDpred2: better, faster, stronger. *Bioinformatics*. 2021;36(22-23):5424-5431.
* **PRS-CS**: Ge T, Chen CY, Ni Y, Feng YA, Smoller JW. Polygenic prediction via Bayesian regression and continuous shrinkage priors. *Nat Commun*. 2019;10(1):1776.
* **SBayesRC**: Zheng Z, Liu S, Sidorenko J, et al. Leveraging functional genomic annotations and genome coverage to improve polygenic prediction of complex traits within and between ancestries. *Nat Genet*. 2024;56(5):767-777.
* **BaselineLD annotations**: Gazal S, Finucane HK, Furlotte NA, et al. Linkage disequilibrium-dependent architecture of human complex traits shows action of negative selection. *Nat Genet*. 2017;49(10):1421-1427.
* **MegaPRS (LDAK)**: Zhang Q, Privé F, Vilhjálmsson B, Speed D. Improved genetic prediction of complex traits from individual-level data or summary statistics. *Nat Commun*. 2021;12(1):4192.
* **MTAG**: Turley P, Walters RK, Maghzian O, et al. Multi-trait analysis of genome-wide association summary statistics using MTAG. *Nat Genet*. 2018;50(2):229-237.
* **wMT-SBLUP (SMTpred)**: Maier RM, Zhu Z, Lee SH, et al. Improving genetic prediction by leveraging genetic correlations among human diseases and traits. *Nat Commun*. 2018;9(1):989.
* **mtPGS**: Xu C, Ganesh SK, Zhou X. mtPGS: leverage multiple correlated traits for accurate polygenic score construction. *Am J Hum Genet*. 2023;110(10):1673-1689.
* **mr.mash**: Morgante F, Carbonetto P, Wang G, Zou Y, Sarkar A, Stephens M. A flexible empirical Bayes approach to multivariate multiple regression, and its improved accuracy in predicting multi-tissue gene expression from genotypes. *PLoS Genet*. 2023;19(7):e1010539.
* **MetaSubtract**: Nolte IM. Metasubtract: an R-package to analytically produce leave-one-out meta-analysis GWAS summary statistics. *Bioinformatics*. 2020;36(16):4521-4522.
* **LD blocks**: Berisa T, Pickrell JK. Approximately independent linkage disequilibrium blocks in human populations. *Bioinformatics*. 2016;32(2):283-285.
* **1000 Genomes reference**: The 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature*. 2015;526(7571):68-74.
* **DeLong test**: DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. *Biometrics*. 1988;44(3):837-845.
* **Benjamini-Hochberg**: Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc Series B Stat Methodol*. 1995;57(1):289-300.

External GWAS used by the pipeline:

* Uffelmann E, Wightman DP, Bahrami S, et al. Alzheimer's disease genetics converges on microglial and neuronal dysregulation. *Nature*. 2026. doi:10.1038/s41586-026-11206-y.
* Bellenguez C, Castillo Morales A, Amin N, et al. Consensus meta-analysis of genome-wide association studies for Alzheimer's disease and related dementias. *Nat Genet*. 2026;58(6):1214-1225.
* Karczewski KJ, Gupta R, Kanai M, et al. Pan-UK Biobank genome-wide association analyses enhance discovery and resolution of ancestry-enriched effects. *Nat Genet*. 2025;57(10):2408-2417.

## License

MIT (see `LICENSE`).
