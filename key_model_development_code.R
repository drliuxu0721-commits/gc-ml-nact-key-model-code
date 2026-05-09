# Key model-development code
#
# This de-identified and annotated script reproduces the key modeling workflow:
# 1. wrapper-based feature selection for 11 survival learners;
# 2. construction of 121 candidate models from 11 feature subsets and 11 learners;
# 3. cross-validation and external validation using Harrell's C-index;
# 4. training of the final GAMB-AORSF model.
#
# Patient-level clinical datasets are not included because of privacy and ethics
# restrictions. To run the script, provide de-identified CSV files with the same
# variable names used in the manuscript.

rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(mlr3)
  library(mlr3verse)
  library(mlr3proba)
  library(mlr3fselect)
  library(mlr3extralearners)
  library(survival)
  library(future)
})

set.seed(1234)

config <- list(
  training_csv = "data/training_cohort.csv",
  validation1_csv = "data/validation_cohort_1.csv",
  validation2_csv = "data/validation_cohort_2.csv",
  output_dir = "outputs",
  time_col = "PFS.time",
  event_col = "PFS",
  feature_selection_folds = 10,
  model_cv_folds = 3,
  workers = 1,
  id_cols = c("ID", "Patient.ID", "Center", "Hospital"),
  factor_cols = c(
    "Sex", "Weight.loss.of.no.less.than.5.", "NACT.regimen",
    "Tumor.site", "Surgical.procedure", "Surgical.approach",
    "Lauren.classification", "Bormann.classification", "ypT", "ypN",
    "Mandard.TRG", "pCR", "MPR", "Grade",
    "Presence.of.signet.ring.cell.component", "Nerve.invasion",
    "Lymphovascular.tumor.thrombus", "ACT", "ACT.regimen"
  ),
  numeric_cols = c(
    "Age", "Height", "Weight", "BMI", "Weight.loss", "NACT.cycles",
    "CA19.9", "CA72.4", "CEA", "Tumor.size.of.pathology",
    "Positive.lymph.nodes.count", "Total.lymph.nodes.count",
    "Lymph.node.ratio"
  )
)

learner_ids <- c(
  kaplan = "surv.kaplan",
  nelson = "surv.nelson",
  coxph = "surv.coxph",
  rpart = "surv.rpart",
  ranger = "surv.ranger",
  ctree = "surv.ctree",
  cforest = "surv.cforest",
  aorsf = "surv.aorsf",
  gbm = "surv.blackboost",
  gamboost = "surv.mboost",
  glmboost = "surv.glmboost"
)

prepare_data <- function(path, cfg) {
  dat <- fread(path, data.table = FALSE, check.names = TRUE)

  drop_cols <- intersect(cfg$id_cols, names(dat))
  if (length(drop_cols) > 0) {
    dat <- dat[, setdiff(names(dat), drop_cols), drop = FALSE]
  }

  factor_cols <- intersect(cfg$factor_cols, names(dat))
  numeric_cols <- intersect(cfg$numeric_cols, names(dat))

  dat[factor_cols] <- lapply(dat[factor_cols], factor)
  dat[numeric_cols] <- lapply(dat[numeric_cols], as.numeric)

  dat
}

make_surv_task <- function(dat, cfg, task_id = "gc_survival") {
  as_task_surv(dat, time = cfg$time_col, event = cfg$event_col, id = task_id)
}

run_wrapper_feature_selection <- function(task, learner_id, folds, measure_id = "surv.cindex") {
  learner <- lrn(learner_id)
  result <- fselect(
    fselector = fs("sequential"),
    task = task,
    learner = learner,
    resampling = rsmp("cv", folds = folds),
    measure = msrs(measure_id)
  )

  list(
    feature_set = result$result_feature_set[[1]],
    cindex_trace = as.data.table(result$result)[, .(features, surv.cindex)]
  )
}

pad_feature_sets <- function(feature_sets) {
  max_len <- max(vapply(feature_sets, length, integer(1)))
  out <- lapply(feature_sets, function(x) c(x, rep(NA_character_, max_len - length(x))))
  as.data.frame(out, check.names = FALSE)
}

model_label <- function(feature_subset_name, learner_name) {
  paste0(
    tools::toTitleCase(feature_subset_name),
    "+",
    tools::toTitleCase(learner_name)
  )
}

score_cindex <- function(prediction) {
  prediction$score(msr("surv.cindex"))
}

evaluate_cross_validation <- function(train_task, feature_sets, learner_ids, folds) {
  rows <- list()

  for (learner_name in names(learner_ids)) {
    for (feature_name in names(feature_sets)) {
      task_i <- train_task$clone(deep = TRUE)
      task_i$select(feature_sets[[feature_name]])

      learner_i <- lrn(learner_ids[[learner_name]])
      rr <- resample(task_i, learner_i, rsmp("cv", folds = folds), store_models = FALSE)

      rows[[length(rows) + 1]] <- data.frame(
        model = model_label(feature_name, learner_name),
        feature_subset = feature_name,
        learner = learner_name,
        cindex_cv = rr$aggregate(msr("surv.cindex", average = "micro")),
        stringsAsFactors = FALSE
      )
    }
  }

  rbindlist(rows)
}

evaluate_external_validation <- function(train_task, validation_tasks, feature_sets, learner_ids) {
  rows <- list()

  for (learner_name in names(learner_ids)) {
    for (feature_name in names(feature_sets)) {
      selected_features <- feature_sets[[feature_name]]

      task_train_i <- train_task$clone(deep = TRUE)
      task_train_i$select(selected_features)

      learner_i <- lrn(learner_ids[[learner_name]])
      learner_i$train(task_train_i)

      train_pred <- learner_i$predict(task_train_i)
      row <- data.frame(
        model = model_label(feature_name, learner_name),
        feature_subset = feature_name,
        learner = learner_name,
        cindex_training = score_cindex(train_pred),
        stringsAsFactors = FALSE
      )

      for (validation_name in names(validation_tasks)) {
        task_val_i <- validation_tasks[[validation_name]]$clone(deep = TRUE)
        task_val_i$select(selected_features)
        val_pred <- learner_i$predict(task_val_i)
        row[[paste0("cindex_", validation_name)]] <- score_cindex(val_pred)
      }

      rows[[length(rows) + 1]] <- row
    }
  }

  rbindlist(rows, fill = TRUE)
}

train_final_gamb_aorsf_model <- function(train_task, feature_sets) {
  final_task <- train_task$clone(deep = TRUE)
  final_task$select(feature_sets[["gamboost"]])

  final_learner <- lrn("surv.aorsf")
  final_learner$train(final_task)
  final_learner
}

main <- function(cfg = config) {
  dir.create(cfg$output_dir, showWarnings = FALSE, recursive = TRUE)

  if (cfg$workers > 1) {
    plan(multisession, workers = cfg$workers)
  } else {
    plan(sequential)
  }

  train <- prepare_data(cfg$training_csv, cfg)
  validation1 <- prepare_data(cfg$validation1_csv, cfg)
  validation2 <- prepare_data(cfg$validation2_csv, cfg)

  train_task <- make_surv_task(train, cfg, task_id = "training")
  validation_tasks <- list(
    validation1 = make_surv_task(validation1, cfg, task_id = "validation1"),
    validation2 = make_surv_task(validation2, cfg, task_id = "validation2")
  )

  feature_selection_results <- lapply(
    learner_ids,
    function(learner_id) {
      run_wrapper_feature_selection(
        task = train_task,
        learner_id = learner_id,
        folds = cfg$feature_selection_folds
      )
    }
  )

  feature_sets <- lapply(feature_selection_results, `[[`, "feature_set")
  feature_table <- pad_feature_sets(feature_sets)
  fwrite(feature_table, file.path(cfg$output_dir, "selected_feature_sets.csv"))

  feature_selection_cindex <- rbindlist(
    lapply(names(feature_selection_results), function(name) {
      out <- copy(feature_selection_results[[name]]$cindex_trace)
      out[, learner := name]
      out
    }),
    fill = TRUE
  )
  fwrite(feature_selection_cindex, file.path(cfg$output_dir, "feature_selection_cindex.csv"))

  cv_cindex <- evaluate_cross_validation(
    train_task = train_task,
    feature_sets = feature_sets,
    learner_ids = learner_ids,
    folds = cfg$model_cv_folds
  )
  fwrite(cv_cindex, file.path(cfg$output_dir, "candidate_model_cv_cindex.csv"))

  external_cindex <- evaluate_external_validation(
    train_task = train_task,
    validation_tasks = validation_tasks,
    feature_sets = feature_sets,
    learner_ids = learner_ids
  )
  fwrite(external_cindex, file.path(cfg$output_dir, "candidate_model_external_cindex.csv"))

  final_model <- train_final_gamb_aorsf_model(train_task, feature_sets)
  saveRDS(final_model, file.path(cfg$output_dir, "final_GAMB_AORSF_model.rds"))

  invisible(list(
    feature_sets = feature_sets,
    feature_selection_cindex = feature_selection_cindex,
    cv_cindex = cv_cindex,
    external_cindex = external_cindex,
    final_model = final_model
  ))
}

if (identical(environment(), globalenv())) {
  main(config)
}
