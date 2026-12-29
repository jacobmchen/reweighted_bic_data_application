# Data Application for Reweighted BIC

Date of folder creation: Dec. 15, 2026

In this folder, we have a data application for the reweighted BIC where we attempt to select summary features of the oxygen delivery (DO2) curve that are predictive of AKI.

We condition on the variables highlighted in the red in the data dictionary:
1. age (age)
2. gender (gender)
3. BMI (bmi)
4. hypertension (hypertn)
5. diabetes (dm)
6. chronic lung disease (copd)
7. congestive heart failure (chf)
8. history of myocardial infarction (prior_mi)
9. history of stroke (cva)
10. peripheral vascular disease (pvd)
11. type of surgery (redo, emergent)
12. baseline creatinine (creatlst)
13. preop hematocrit (hct)
14. preop left ventricular ejection fraction (hdef)
15. statin (statin)
16. ace/arb (acearb)
17. preop intraaortic balloon pump (iabpbinary)

The outcome is 
1. AKI, defined by >= 0.3 creatinine from baseline within 48 hours (aki_by_48h). 

The files in this folder and their descriptions are
- ```global_variables.R```: stores some global variables that are used across multiple files. For instance, we store the list of exposures 
- ``process_flatfile.R``: reads the flatfile for the covariate and outcome data. Keep only rows with fully observed data, binarize variables, and save the processed flatfile to an RDS file.
- ``process_xclamp_time.R``: reads the ANES_TIMES txt file and processes the data to figure out the X-clamp on and off times for each patient. Keeps only patients that have exactly one X-clamp on and off event.
- ``process_perfusion.R``: reads the perfusion data and computes DO2 for every minute (with observed data) from xclamp on to xclamp off. It then computes the following summary metrics of the oxygen delivery curve:
  1. Nadir DO2
  2. Area under the curve of the threshold DO2=270
  3. Area under the curve of the threshold DO2=300
  4. Area under the curve of the threshold DO2=290
  5. Area under the curve of the threshold DO2=250
  6. Area under the curve of the threshold DO2=230
  7. Area under the curve of the threshold DO2=210
  8. Area under the curve of the threshold DO2=190
  9. Area under the curve of the threshold DO2=170
  10. The number of times DO2 goes below DO2=50
  11. The number of times DO2 goes below DO2=270
  12. The number of times DO2 goes below DO2=220
  13. The number of times DO2 goes below DO2=170
  14. Area above the curve of the threshold DO2=400
  15. Area above the curve of the threshold DO2=450
  16. Area above the curve of the threshold DO2=500
  17. X-clamp duration

  The idea for the area under the curve is that this metric will be a combination of the magnitude of poor oxygen delivery and the amount of time spent in this low oxygen state. Thus, larger values means worse oxygen delivery. The inverse of this logic applies to area above the curve. The number of times DO2 goes below a threshold is a coarser summary of area under the DO2 curve. These metrics were suggested by clinicians to be potentially clinically relevant based on their knowledge and experience.

  Then it saves the DO2 metrics as an RDS file.
- ``combine_data.R``: reads the output from ``process_flatfile.R``, the DO2 metrics from ``process_perfusion.R``, combines them into a single RDS file, and standardizes the data. We also discretize the exposures of interest here because the function for learning densities of continuous variables is taking too long. So we are going to try discretizing and only use BART to learn densities. This should also hopefully give us more stable weights. As we discretize, we remove the exposures area below 170 and area above 500 because there is not enough variability in these variables to meaningfully discretize them. This brings us down to 15 potential exposures.
- ``learn_density_functions.R``: contains code for learning conditional PMFs and PDFs for the DO2 metrics conditional on confounders and for standardizing data. It also contains code for discretizing data.
- ``test_density_functions.R``: contains code for testing the functions implemented in ``learn_density_functions.R`` using synthetic data.
- ``learn_densities.R``: reads the output from ``combine_data.R`` and learns the densities to be used for reweighting. This file will learn both marginal and conditional densities to create stabilized weights. We discretize the continuous variables to reduce the run-time and compute-load for learning densities of continuous variables. The potential exposures area below 170 and area above 500 are removed from consideration because they do not have enough quantiles. We store the RDS files of the learned densities and probabilities in the folder ```density_rds_files/```. When learning conditional densities, we adjust on the following covariates:
  1. age
  2. gender
  3. body mass index (bmi)
  4. binary indicator for hypertension
  5. binary indicator for diabetes
  6. binary indicator for chronic lung disease
  7. binary indicator for congestive heart failure
  8. binary indicator for history of myocardial infarction
  9. binary indicator for history of stroke
  10. binary indicator for peripheral vascular disease
  11. binary indicator for whether surgery is a redo sternotomy
  12. binary indicator for whether surgery is an emergency case
  13. baseline creatinine
  14. preoperative hematocrit
  15. preoperative left ventricular ejection fraction
  16. whether patient is taking statin
  17. whether patient is taking ace/arb
  18. whether patient is taking betablocker
- ```compute_weights.R```: takes the predicted probabilities from ```learn_densities.R``` and computes the appropriate weights for reweighting. We standardize the weights to sum to the sample size here. We save the standardized weights in an RDS file ```weights_stand.RDS```.
- ```select_exposures_functions.R```: contains code that implements fitting linear logistic regressions for the exposures to predict AKI, computing reweighted BIC scores, and our algorithm for selecting true causes.
- ```test_select_exposure_functions.R```: contains code for testing the functions implemented in ```select_exposure_functions.R``` using synthetic data.
- ```select_exposures.R```: utilizes the reweighted BIC with and without weights to select significant exposures for AKI using the penalties $n^{1/2}$ and $\log n$. The outcome of interest we use here is whether the patient experiences AKI 48 hours after surgery, defined as an increase of at least 0.3 mg/dL in creatinine from baseline. The results are as follows: 
  - Our final sample size is 1405.
  - Without weights, the $n^{1/2}$ penalty selects no predictors. Without weights, the $\log n$ penalty selects x-clamp duration as the only significant predictor.
  - With weights, the $n^{1/2}$ penalty selects no predictors. With weights, the $\log n$ penalty selects x-clamp duration and times below 50 as the significant predictors.
  - The final learned coefficients for the logistic regression using the selected exposures from the $\log n$ penalty with weights is -0.7949 for times below 50 and 0.1897 for x-clamp duration. This means more times below 50 reduces the probability of AKI while longer x-clamp duration increases the probability of AKI.
