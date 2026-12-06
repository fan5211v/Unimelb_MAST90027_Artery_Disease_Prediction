# Unimelb MAST90027 Artery Disease Prediction

## Acknowledgement

I would like to extend my sincere gratitude to the Unimelb MAST90027 2022S2 teaching team for providing the task description and data that this project builds on.

## Project Introduction

This project asks **how well six patient characteristics can predict artery disease**, using data of 110 patients who underwent coronary artery bypass graft surgery. Two outcomes are measured on the arteries taken from each patient: medial calcification of the radial artery (RA) and intimal abnormality of the internal thoracic artery (ITA). Together they define four groups of patients. The project studies the **association** of each outcome with the characteristics using **logistic regression**, and compares **two logistic models**, a **multinomial model** and a **baseline** that ignores the characteristics, with **repeated cross validation**. It is implemented in R.

## Data

The data has 110 patients and no missing values. Only the columns used in this project are kept.

| Column        | Description |
|---------------|-------------|
| `age`         | Age of the patient in years |
| `gender`      | Gender of the patient, coded 0/1 as in the source file (89% are 1) |
| `diabetes`    | Diabetes (1 = yes) |
| `ever_smoked` | Ever smoked (1 = yes) |
| `pvd`         | Peripheral vascular disease (1 = yes) |
| `cvd`         | Cerebrovascular disease (1 = yes) |
| `ra`          | Medial calcification of the radial artery (1 = yes) |
| `ita`         | Intimal abnormality of the internal thoracic artery (1 = yes) |

**The data is not included in this repository**, because it contains clinical records of patients and I did not find a licence that allows redistribution. To run the project, place a CSV file with the columns above at `data/artery.csv`.

## Project Tasks

### Task 1: Data Loading

- **Task 1.1:** Load the CSV file.
- **Task 1.2:** Combine `ra` and `ita` into the four groups `RA0_ITA0`, `RA0_ITA1`, `RA1_ITA0` and `RA1_ITA1`.

### Task 2: Exploration

- **Task 2.1:** Count the patients in the four groups and test whether `ra` and `ita` are associated with each other. The odds ratio is 1.08 (Fisher's exact test, p = 1).
- **Task 2.2:** Summarise the explanatory variables in each group. The largest group, `RA0_ITA1`, has 67 of the 110 patients, and the smallest, `RA1_ITA0`, has 4.

![Groups and age](figures/groups.png)

### Task 3: Association with Each Outcome

- **Task 3.1:** Fit a logistic regression for each outcome on the six variables, and test every variable with a likelihood ratio test.
- **Task 3.2:** Report the odds ratios with profile likelihood intervals, with age in 10 years.

![Odds ratios](figures/odds_ratios.png)

### Task 4: Prediction Methods

- **Task 4.1:** Define the evaluation measures: accuracy, log loss, and the AUC of each outcome.
- **Task 4.2:** Evaluate five methods with stratified 5-fold cross validation, repeated 20 times: the baseline, two logistic models, two logistic models with backward selection, a multinomial model and a multinomial model with backward selection. Selection is repeated inside every training set.

### Task 5: Comparison of the Methods

- **Task 5.1:** Examine which groups the methods predict.
- **Task 5.2:** Compare the AUC on the fitted patients with the cross validated AUC.

![Cross validation results](figures/cv_comparison.png)

## Results

Age and diabetes are associated with RA calcification, and no variable is significant for ITA abnormality:

| Outcome | Variable | Odds ratio (95% CI) | p-value |
|---------|----------|:-------------------:|:-------:|
| RA calcification | Age (10 years) | 2.72 (1.19 to 8.17) | 0.016 |
| RA calcification | Diabetes | 3.94 (1.02 to 15.99) | 0.046 |
| ITA abnormality | Age (10 years) | 1.60 (0.99 to 2.64) | 0.055 |
| ITA abnormality | Gender | 3.34 (0.91 to 12.95) | 0.068 |

Average over the 20 repetitions of cross validation:

| Method                          | Accuracy | Log loss | AUC (RA) | AUC (ITA) |
|---------------------------------|:--------:|:--------:|:--------:|:---------:|
| Baseline                        |  0.609   |  0.994   |    -     |     -     |
| Two logistic models             |  0.573   |  1.085   |  0.557   |   0.603   |
| Two logistic models + selection |  0.559   |  1.065   |  0.598   |   0.544   |
| Multinomial model               |  0.551   |  1.168   |  0.539   |   0.608   |
| Multinomial model + selection   |  0.561   |  1.153   |  0.528   |   0.555   |

- **None of the methods beats the baseline.** Always predicting the largest group is right for 60.9% of the patients, and every model has a lower accuracy and a higher log loss.
- The RA and ITA outcomes are not associated with each other, so two logistic models are a reasonable choice. They are better than the multinomial models in log loss, because the multinomial model has 21 coefficients for 110 patients and one group of only 4.
- **An association is not a prediction.** For RA, the AUC is 0.741 on the fitted patients but 0.557 under cross validation, and for ITA it is 0.704 against 0.603.
- With only 14 events for RA, the odds ratios are imprecise, and their intervals are wide. The highest fitted probability of RA calcification is 0.409, so no patient is ever predicted to be in an RA1 group.
- The baseline has no AUC, since it gives the same score to every patient. Its AUC under cross validation is slightly below 0.5, which is an artefact of the changing training proportions.
- The data is observational, so the associations do not show causes.

## Files Structure

- **`artery_disease_prediction.Rmd`**: Implementation, evaluation and analysis.
- **`data/`**
  - **`artery.csv`**: The patient data (not included, see Data).
- **`figures/`**: The figures shown in this README.

## Pipeline


1. Clone the repository.

```bash
git clone https://github.com/fan5211v/Unimelb_MAST90027_Artery_Disease_Prediction.git
cd Unimelb_MAST90027_Artery_Disease_Prediction
```

2. Install the required R packages.

```bash
Rscript -e 'install.packages(c("nnet", "rmarkdown"), repos = "https://cloud.r-project.org")'
```

3. Place the data at `data/artery.csv`.

4. Knit the R Markdown file in RStudio or using the command line.

```bash
Rscript -e 'rmarkdown::render("artery_disease_prediction.Rmd")'
```
