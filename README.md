# Key model-development code for GC ML NAC study

This repository contains de-identified key R code for the manuscript:

**Machine learning-based survival prediction and identification of adjuvant chemotherapy benefit in gastric cancer after first-line neoadjuvant chemotherapy: A multicenter, retrospective, cohort study with external validation**

The script provides the core model-development workflow used in the study:

- wrapper-based feature selection for 11 survival learners;
- construction of 121 candidate models from 11 feature subsets and 11 learners;
- cross-validation and external validation using Harrell's C-index;
- training of the final GAMB-AORSF model.

## Files

- `key_model_development_code.R`: de-identified and annotated R script for the key modeling workflow.

## Data availability

Patient-level clinical datasets are not included in this repository because they contain patient-level clinical information and are subject to institutional ethics approvals, patient privacy protections, and hospital data-governance restrictions.

To run the script, users must provide de-identified CSV files with the same variable names used in the manuscript and configure the file paths in the `config` object.

## Software requirements

The script was written in R and uses the following main packages:

- `data.table`
- `mlr3`
- `mlr3verse`
- `mlr3proba`
- `mlr3fselect`
- `mlr3extralearners`
- `survival`
- `future`

## Notes

The public code removes patient-level data, local file paths, and environment-specific settings while retaining the essential modeling workflow for editorial and reviewer assessment.

## License

MIT License (see `LICENSE`).

## Citation

This repository is archived on Zenodo; please cite the archived version using its DOI.
