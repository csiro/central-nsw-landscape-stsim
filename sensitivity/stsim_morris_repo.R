# ============================================================================
# ST-Sim Morris global sensitivity analysis
#
# Purpose
# -------
# Apply the Morris method to the three transition probabilities retained after
# initial screening and targeted replication:
#
# - T2: Agriculture: Crops or pasture to Agriculture: Fallow
# - T12: Eucalypt woodland: Exemplar to Agriculture: Crops or pasture
# - T29: Eucalypt woodland: TSRs and road reserves to
#        Eucalypt woodland: Exemplar
#
# Each Morris design point modifies all three transition probabilities within
# a logit-scale interval around their baseline values. The response,
# GlobalShift, is the L1 distance between mean final state-class areas across
# Monte Carlo iterations in the evaluated run and a validated baseline
# checkpoint.
#
# Configuration used for the reported analysis
# --------------------------------------------
# - 100 timesteps
# - 25 Monte Carlo iterations
# - three transition parameters
# - six Morris levels
# - 15 Morris trajectories
# - 60 model evaluations
# - eight SyncroSim multiprocessing jobs
#
# Workflow controls
# -----------------
# - validates the fixed Morris design and existing evaluation cache
# - writes each completed evaluation immediately
# - resumes without repeating completed evaluations
# - uses deterministic child-scenario names
# - verifies injected probabilities before each model run
# - deletes temporary child scenarios after saving validated results
# - writes Morris indices, the publication figure, logs, and a manifest
# ============================================================================

suppressPackageStartupMessages({
  library(rsyncrosim)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(glue)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(sensitivity)
  library(stringr)
  library(scales)
})

# ----------------------------------------------------------------------------
# 0) Analysis settings
# ----------------------------------------------------------------------------

lib_path <- file.path(getwd(), "model", "NSW_Nonspatial_release.ssim")
baseline_name <- "Sensitivity_Non_spatial"
transitions_csv <- file.path(getwd(), "Transitions_baseline.csv")

min_timestep <- 1L
max_timestep <- 100L
min_iteration <- 1L
max_iteration <- 25L

syncrosim_maximum_jobs <- 8L

morris_transition_ids <- c(
  2L,
  12L,
  29L
)

number_of_parameters <- length(morris_transition_ids)

number_of_levels <- 6L
number_of_trajectories <- 15L
grid_jump <- 1L
logit_half_range <- log(2)

expected_morris_evaluations <-
  number_of_trajectories *
  (
    number_of_parameters + 1L
  )

# Repository copies default to validation without model execution.
static_audit_only <- TRUE
delete_children <- TRUE

# Set to a positive whole number to limit the number of new evaluations in
# one session. Use NULL to complete all remaining evaluations.
maximum_new_evaluations <- NULL

# This value occurred in the completed workflow signature but was not saved in
# the ST-Sim RunControl RandomSeed field. It is retained only for compatibility
# with the validated checkpoint and completed evaluation cache.
legacy_signature_seed_token <- 12345L

metric_version <- "mean_final_area_across_iterations_v1"
r_version_short <- paste(R.version$major, R.version$minor, sep = ".")
rsyncrosim_version <- as.character(packageVersion("rsyncrosim"))
sensitivity_version <- as.character(packageVersion("sensitivity"))

# ----------------------------------------------------------------------------
# Output paths
# ----------------------------------------------------------------------------

out_dir <- file.path(getwd(), "test_outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

morris_id <- paste0(
  "morris_T",
  max_timestep,
  "_I",
  max_iteration,
  "_vm_jobs",
  syncrosim_maximum_jobs,
  "_K",
  number_of_parameters,
  "_r",
  number_of_trajectories
)

plots_dir <- file.path(out_dir, paste0("plots_", morris_id))
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

indices_csv <- file.path(out_dir, paste0(morris_id, "_indices.csv"))
design_csv <- file.path(out_dir, paste0(morris_id, "_design.csv"))
evaluation_cache_csv <- file.path(out_dir, paste0(morris_id, "_eval_cache.csv"))
manifest_path <- file.path(out_dir, paste0(morris_id, "_manifest.txt"))
progress_log_path <- file.path(out_dir, paste0(morris_id, "_progress.log"))

baseline_checkpoint_path <- file.path(
  out_dir,
  paste0(
    "baseline_checkpoint_T",
    max_timestep,
    "_I",
    max_iteration,
    "_vm_jobs",
    syncrosim_maximum_jobs,
    ".rds"
  )
)

figure_path <- file.path(
  plots_dir,
  paste0(
    morris_id,
    "_mu_star_sigma.png"
  )
)

# ----------------------------------------------------------------------------
# Configuration validation
# ----------------------------------------------------------------------------

expected_transition_ids <- c(
  2L,
  12L,
  29L
)

if (!identical(morris_transition_ids, expected_transition_ids)) {
  stop(
    "The reported Morris analysis uses TransitionIDs 2, 12, and 29.",
    call. = FALSE
  )
}

if (
  length(number_of_levels) != 1L ||
  is.na(number_of_levels) ||
  number_of_levels < 2L ||
  number_of_levels != as.integer(number_of_levels)
) {
  stop(
    "number_of_levels must be one whole number greater than or equal to two.",
    call. = FALSE
  )
}

if (
  length(number_of_trajectories) != 1L ||
  is.na(number_of_trajectories) ||
  number_of_trajectories < 1L ||
  number_of_trajectories != as.integer(number_of_trajectories)
) {
  stop(
    "number_of_trajectories must be one positive whole number.",
    call. = FALSE
  )
}

if (
  length(grid_jump) != 1L ||
  is.na(grid_jump) ||
  grid_jump < 1L ||
  grid_jump != as.integer(grid_jump)
) {
  stop(
    "grid_jump must be one positive whole number.",
    call. = FALSE
  )
}

if (
  length(logit_half_range) != 1L ||
  is.na(logit_half_range) ||
  !is.finite(logit_half_range) ||
  logit_half_range <= 0
) {
  stop(
    "logit_half_range must be one finite positive number.",
    call. = FALSE
  )
}

if (
  length(syncrosim_maximum_jobs) != 1L ||
  is.na(syncrosim_maximum_jobs) ||
  syncrosim_maximum_jobs < 1L ||
  syncrosim_maximum_jobs != as.integer(syncrosim_maximum_jobs)
) {
  stop(
    "syncrosim_maximum_jobs must be one positive whole number.",
    call. = FALSE
  )
}

if (
  !is.null(maximum_new_evaluations) &&
  (
    length(maximum_new_evaluations) != 1L ||
    is.na(maximum_new_evaluations) ||
    maximum_new_evaluations < 1L ||
    maximum_new_evaluations !=
    as.integer(maximum_new_evaluations)
  )
) {
  stop(
    paste(
      "maximum_new_evaluations must be NULL or",
      "one positive whole number."
    ),
    call. = FALSE
  )
}

if (expected_morris_evaluations != 60L) {
  stop(
    paste(
      "Expected 60 Morris evaluations, but the current design requires",
      expected_morris_evaluations
    ),
    call. = FALSE
  )
}

required_files <- c(
  lib_path,
  transitions_csv
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    paste(
      "Required input files were not found:",
      paste(missing_files, collapse = ", ")
    ),
    call. = FALSE
  )
}

# ----------------------------------------------------------------------------
# 1) Pre-execution audit
# ----------------------------------------------------------------------------

if (isTRUE(static_audit_only)) {
  cat(
    paste0(
      "\n=== Morris pre-execution audit ===\n",
      "Library: ", lib_path,
      "\nBaseline scenario: ", baseline_name,
      "\nTransition reference: ", transitions_csv,
      "\nTransition IDs: ",
      paste(morris_transition_ids, collapse = ", "),
      "\nParameter count: ", number_of_parameters,
      "\nTimesteps: ", min_timestep, "-", max_timestep,
      "\nIterations: ", min_iteration, "-", max_iteration,
      "\nLevels: ", number_of_levels,
      "\nTrajectories: ", number_of_trajectories,
      "\nGrid jump: ", grid_jump,
      "\nLogit half-range: ", logit_half_range,
      "\nExpected evaluations: ", expected_morris_evaluations,
      "\nMaximum new evaluations: ",
      if (is.null(maximum_new_evaluations)) {
        "all remaining"
      } else {
        maximum_new_evaluations
      },
      "\nSyncroSim jobs: ", syncrosim_maximum_jobs,
      "\nBaseline checkpoint: ", baseline_checkpoint_path,
      "\nDesign: ", design_csv,
      "\nEvaluation cache: ", evaluation_cache_csv,
      "\nIndices: ", indices_csv,
      "\nFigure: ", figure_path,
      "\n"
    )
  )
  
  stop(
    paste(
      "static_audit_only is TRUE.",
      "No SyncroSim library settings or model runs were modified."
    ),
    call. = FALSE
  )
}

# ----------------------------------------------------------------------------
# 2) SyncroSim library and baseline scenario
# ----------------------------------------------------------------------------

syncrosim_session <- rsyncrosim::session()
syncrosim_library <- rsyncrosim::ssimLibrary(name = lib_path, session = syncrosim_session)

baseline_scenario <- tryCatch(
  rsyncrosim::scenario(ssimObject = syncrosim_library, scenario = baseline_name),
  error = function(error_condition) {
    stop(
      paste(
        "The baseline scenario was not found:",
        baseline_name,
        "Library:",
        lib_path
      ),
      call. = FALSE
    )
  }
)

# Configure library-level multiprocessing.
multiprocessing_config <- rsyncrosim::datasheet(
  syncrosim_library,
  "core_Multiprocessing"
)

if (nrow(multiprocessing_config) != 1L) {
  stop(
    paste(
      "Expected one core_Multiprocessing row, but found",
      nrow(multiprocessing_config)
    ),
    call. = FALSE
  )
}

required_multiprocessing_columns <- c(
  "EnableMultiprocessing",
  "EnableMultiScenario",
  "MaximumJobs"
)

missing_multiprocessing_columns <- setdiff(
  required_multiprocessing_columns,
  names(multiprocessing_config)
)

if (length(missing_multiprocessing_columns) > 0L) {
  stop(
    paste(
      "The multiprocessing configuration is missing:",
      paste(missing_multiprocessing_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

multiprocessing_config$EnableMultiprocessing <- TRUE
multiprocessing_config$EnableMultiScenario <- FALSE
multiprocessing_config$MaximumJobs <- syncrosim_maximum_jobs

rsyncrosim::saveDatasheet(
  syncrosim_library,
  multiprocessing_config,
  name = "core_Multiprocessing"
)

multiprocessing_check <- rsyncrosim::datasheet(
  syncrosim_library,
  "core_Multiprocessing"
)

if (
  nrow(multiprocessing_check) != 1L ||
  !isTRUE(as.logical(multiprocessing_check$EnableMultiprocessing[[1]])) ||
  as.integer(multiprocessing_check$MaximumJobs[[1]]) != syncrosim_maximum_jobs
) {
  stop(
    "SyncroSim multiprocessing was not saved with the requested job count.",
    call. = FALSE
  )
}

message(
  paste(
    ">> Verified SyncroSim multiprocessing:",
    as.integer(multiprocessing_check$MaximumJobs[[1]]),
    "jobs"
  )
)

# ----------------------------------------------------------------------------
# 3) RunControl and output options
# ----------------------------------------------------------------------------

set_column_if_present <- function(data, column, value) {
  if (column %in% names(data)) {
    data[[column]] <- value
  }
  
  data
}

run_control_schema <- rsyncrosim::datasheet(
  baseline_scenario,
  "stsim_RunControl",
  empty = TRUE
)

run_control <- run_control_schema[1, , drop = FALSE] %>%
  set_column_if_present("MinimumTimestep", min_timestep) %>%
  set_column_if_present("MaximumTimestep", max_timestep) %>%
  set_column_if_present("MinimumIteration", min_iteration) %>%
  set_column_if_present("MaximumIteration", max_iteration) %>%
  set_column_if_present("IsSpatial", FALSE)

rsyncrosim::saveDatasheet(
  baseline_scenario,
  run_control,
  name = "stsim_RunControl"
)

output_options <- rsyncrosim::datasheet(
  baseline_scenario,
  "stsim_OutputOptions",
  empty = TRUE
)

output_options <- output_options[1, , drop = FALSE]
output_options$SummaryOutputSC <- TRUE
output_options$SummaryOutputSCTimesteps <- max_timestep
output_options$SummaryOutputTRSC <- TRUE
output_options$SummaryOutputTRSCTimesteps <- max_timestep
output_options$SummaryOutputTR <- FALSE

rsyncrosim::saveDatasheet(
  baseline_scenario,
  output_options,
  name = "stsim_OutputOptions"
)

run_control_check <- rsyncrosim::datasheet(
  baseline_scenario,
  "stsim_RunControl"
)

if (nrow(run_control_check) != 1L) {
  stop(
    paste(
      "Expected one saved RunControl row, but found",
      nrow(run_control_check)
    ),
    call. = FALSE
  )
}

saved_run_control <- c(
  MinimumTimestep = as.integer(run_control_check$MinimumTimestep[[1]]),
  MaximumTimestep = as.integer(run_control_check$MaximumTimestep[[1]]),
  MinimumIteration = as.integer(run_control_check$MinimumIteration[[1]]),
  MaximumIteration = as.integer(run_control_check$MaximumIteration[[1]])
)

expected_run_control <- c(
  MinimumTimestep = min_timestep,
  MaximumTimestep = max_timestep,
  MinimumIteration = min_iteration,
  MaximumIteration = max_iteration
)

run_control_matches <- vapply(
  names(expected_run_control),
  function(field_name) {
    actual_value <- unname(saved_run_control[field_name])
    expected_value <- unname(expected_run_control[field_name])
    
    length(actual_value) == 1L &&
      !is.na(actual_value) &&
      identical(as.integer(actual_value), as.integer(expected_value))
  },
  logical(1)
)

if (!all(run_control_matches)) {
  mismatch_fields <- names(run_control_matches)[!run_control_matches]
  
  mismatch_details <- paste(
    paste0(
      mismatch_fields,
      ": saved=", saved_run_control[mismatch_fields],
      ", expected=", expected_run_control[mismatch_fields]
    ),
    collapse = "; "
  )
  
  stop(
    paste(
      "The saved RunControl does not match the Morris configuration.",
      mismatch_details
    ),
    call. = FALSE
  )
}

final_timestep <- as.integer(run_control_check$MaximumTimestep[[1]])

# ----------------------------------------------------------------------------
# 4) Final-composition extraction and response calculation
# ----------------------------------------------------------------------------

summarise_final_rows <- function(
    final_rows,
    state_column,
    amount_column,
    output_name
) {
  required_columns <- c("Iteration", state_column, amount_column)
  missing_columns <- setdiff(required_columns, names(final_rows))
  
  if (length(missing_columns) > 0L) {
    stop(
      paste(
        output_name,
        "is missing required columns:",
        paste(missing_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  
  per_iteration <- final_rows %>%
    transmute(
      Iteration = .data[["Iteration"]],
      StateClassId = as.character(.data[[state_column]]),
      Area = as.numeric(.data[[amount_column]])
    ) %>%
    group_by(Iteration, StateClassId) %>%
    summarise(
      IterationArea = sum(Area, na.rm = TRUE),
      .groups = "drop"
    )
  
  if (
    nrow(per_iteration) == 0L ||
    anyNA(per_iteration$Iteration) ||
    anyNA(per_iteration$StateClassId) ||
    anyNA(per_iteration$IterationArea) ||
    any(!is.finite(per_iteration$IterationArea)) ||
    any(per_iteration$IterationArea < 0)
  ) {
    stop(
      paste(output_name, "contains invalid final-timestep values."),
      call. = FALSE
    )
  }
  
  iteration_ids <- sort(unique(per_iteration$Iteration))
  state_class_ids <- sort(unique(per_iteration$StateClassId))
  
  complete_grid <- tidyr::expand_grid(
    Iteration = iteration_ids,
    StateClassId = state_class_ids
  )
  
  per_iteration <- complete_grid %>%
    left_join(
      per_iteration,
      by = c("Iteration", "StateClassId")
    ) %>%
    mutate(
      IterationArea = replace_na(IterationArea, 0)
    )
  
  iteration_totals <- per_iteration %>%
    group_by(Iteration) %>%
    summarise(
      TotalArea = sum(IterationArea),
      .groups = "drop"
    )
  
  if (
    anyNA(iteration_totals$TotalArea) ||
    any(!is.finite(iteration_totals$TotalArea)) ||
    any(iteration_totals$TotalArea <= 0)
  ) {
    stop(
      paste(
        output_name,
        "contains an invalid total area for one or more iterations."
      ),
      call. = FALSE
    )
  }
  
  total_area_range <- diff(range(iteration_totals$TotalArea))
  mean_total_area <- mean(iteration_totals$TotalArea)
  
  if (
    is.finite(mean_total_area) &&
    mean_total_area > 0 &&
    total_area_range / mean_total_area > 1e-8
  ) {
    warning(
      paste(output_name, "has inconsistent total area across iterations."),
      call. = FALSE
    )
  }
  
  per_iteration %>%
    group_by(StateClassId) %>%
    summarise(
      MeanFinalArea = mean(IterationArea),
      .groups = "drop"
    )
}

extract_final_composition <- function(
    result_scenario,
    final_timestep
) {
  output_candidates <- list(
    list(
      datasheet = "stsim_OutputStratumState",
      state_columns = "StateClassId",
      amount_columns = c("Amount", "Area"),
      label = "OutputStratumState"
    ),
    list(
      datasheet = "stsim_OutputStratumTransitionState",
      state_columns = c("StateClassIdDest", "StateClassId"),
      amount_columns = c("Amount", "Area"),
      label = "OutputStratumTransitionState"
    ),
    list(
      datasheet = "stsim_OutputStateClass",
      state_columns = "StateClassId",
      amount_columns = c("Amount", "Area"),
      label = "OutputStateClass"
    )
  )
  
  for (candidate in output_candidates) {
    output_data <- try(
      rsyncrosim::datasheet(
        result_scenario,
        candidate$datasheet
      ),
      silent = TRUE
    )
    
    if (
      inherits(output_data, "try-error") ||
      !is.data.frame(output_data) ||
      nrow(output_data) == 0L
    ) {
      next
    }
    
    time_column <- if ("Timestep" %in% names(output_data)) {
      "Timestep"
    } else if ("ResolutionId" %in% names(output_data)) {
      "ResolutionId"
    } else {
      NA_character_
    }
    
    state_column <- candidate$state_columns[
      candidate$state_columns %in% names(output_data)
    ][1]
    
    amount_column <- candidate$amount_columns[
      candidate$amount_columns %in% names(output_data)
    ][1]
    
    if (
      is.na(time_column) ||
      is.na(state_column) ||
      is.na(amount_column)
    ) {
      next
    }
    
    output_data[[time_column]] <- suppressWarnings(
      as.integer(as.character(output_data[[time_column]]))
    )
    
    final_rows <- output_data[
      output_data[[time_column]] == final_timestep,
      ,
      drop = FALSE
    ]
    
    if (nrow(final_rows) == 0L) {
      next
    }
    
    return(
      summarise_final_rows(
        final_rows = final_rows,
        state_column = state_column,
        amount_column = amount_column,
        output_name = candidate$label
      )
    )
  }
  
  stop(
    paste(
      "No suitable state-class output was found at final timestep",
      final_timestep
    ),
    call. = FALSE
  )
}

make_final_area_vector <- function(
    result_scenario,
    final_timestep
) {
  final_composition <- extract_final_composition(
    result_scenario = result_scenario,
    final_timestep = final_timestep
  )
  
  final_area_vector <- setNames(
    final_composition$MeanFinalArea,
    final_composition$StateClassId
  )
  
  if (
    length(final_area_vector) == 0L ||
    anyNA(final_area_vector) ||
    any(!is.finite(final_area_vector)) ||
    any(final_area_vector < 0) ||
    is.null(names(final_area_vector)) ||
    anyDuplicated(names(final_area_vector))
  ) {
    stop(
      "The extracted final-area vector is invalid.",
      call. = FALSE
    )
  }
  
  final_area_vector
}

calculate_global_shift <- function(
    result_scenario,
    baseline_vector,
    final_timestep
) {
  evaluated_vector <- make_final_area_vector(
    result_scenario = result_scenario,
    final_timestep = final_timestep
  )
  
  all_state_classes <- union(
    names(baseline_vector),
    names(evaluated_vector)
  )
  
  aligned_baseline <- baseline_vector[all_state_classes]
  aligned_evaluated <- evaluated_vector[all_state_classes]
  
  aligned_baseline[is.na(aligned_baseline)] <- 0
  aligned_evaluated[is.na(aligned_evaluated)] <- 0
  
  global_shift <- sum(
    abs(
      aligned_evaluated -
        aligned_baseline
    )
  )
  
  if (
    length(global_shift) != 1L ||
    is.na(global_shift) ||
    !is.finite(global_shift) ||
    global_shift < 0
  ) {
    stop(
      "The calculated GlobalShift is invalid.",
      call. = FALSE
    )
  }
  
  as.numeric(global_shift)
}

# ----------------------------------------------------------------------------
# 5) Validated baseline checkpoint
# ----------------------------------------------------------------------------

if (!file.exists(baseline_checkpoint_path)) {
  stop(
    paste(
      "Validated baseline checkpoint not found:",
      baseline_checkpoint_path
    ),
    call. = FALSE
  )
}

baseline_checkpoint <- readRDS(
  baseline_checkpoint_path
)

required_checkpoint_names <- c(
  "RunSignature",
  "Summary",
  "Vector",
  "Created",
  "JobCount",
  "RunStarted",
  "RunCompleted",
  "RuntimeMinutes"
)

missing_checkpoint_names <- setdiff(
  required_checkpoint_names,
  names(baseline_checkpoint)
)

if (length(missing_checkpoint_names) > 0L) {
  stop(
    paste(
      "The baseline checkpoint is missing required fields:",
      paste(missing_checkpoint_names, collapse = ", ")
    ),
    call. = FALSE
  )
}

if (
  length(baseline_checkpoint$JobCount) != 1L ||
  is.na(baseline_checkpoint$JobCount) ||
  as.integer(baseline_checkpoint$JobCount) !=
  syncrosim_maximum_jobs
) {
  stop(
    paste(
      "The baseline checkpoint job count does not match",
      "the Morris configuration."
    ),
    call. = FALSE
  )
}

# Preserve the exact signature used by the completed eight-job checkpoint.
# The seed token is retained for compatibility only. It does not indicate that
# the ST-Sim RandomSeed field was set.
expected_checkpoint_signature <- paste(
  paste0(
    "timesteps=",
    min_timestep,
    "-",
    max_timestep
  ),
  paste0(
    "iterations=",
    min_iteration,
    "-",
    max_iteration
  ),
  paste0(
    "seed=",
    legacy_signature_seed_token
  ),
  "perturb_frac=0.1",
  "use_proportion=FALSE",
  paste0(
    "metric=",
    metric_version
  ),
  paste0(
    "R=",
    r_version_short
  ),
  paste0(
    "rsyncrosim=",
    rsyncrosim_version
  ),
  paste0(
    "syncrosim_jobs=",
    syncrosim_maximum_jobs
  ),
  sep = ";"
)

if (
  !identical(
    baseline_checkpoint$RunSignature,
    expected_checkpoint_signature
  )
) {
  stop(
    paste(
      "The baseline checkpoint signature does not match",
      "the Morris configuration.",
      "Preserve the checkpoint and use a different output namespace",
      "for a different configuration."
    ),
    call. = FALSE
  )
}

baseline_summary <- baseline_checkpoint$Summary
baseline_vector <- baseline_checkpoint$Vector

if (
  !is.numeric(baseline_vector) ||
  length(baseline_vector) == 0L ||
  anyNA(baseline_vector) ||
  any(!is.finite(baseline_vector)) ||
  any(baseline_vector < 0) ||
  is.null(names(baseline_vector)) ||
  anyDuplicated(names(baseline_vector))
) {
  stop(
    "The baseline checkpoint contains an invalid response vector.",
    call. = FALSE
  )
}

if (
  !is.data.frame(baseline_summary) ||
  nrow(baseline_summary) == 0L
) {
  stop(
    "The baseline checkpoint contains an invalid summary table.",
    call. = FALSE
  )
}

if (
  length(baseline_checkpoint$RuntimeMinutes) != 1L ||
  is.na(baseline_checkpoint$RuntimeMinutes) ||
  !is.finite(baseline_checkpoint$RuntimeMinutes) ||
  baseline_checkpoint$RuntimeMinutes <= 0
) {
  stop(
    "The baseline checkpoint contains an invalid runtime.",
    call. = FALSE
  )
}

message(
  paste(
    ">> Loaded validated Morris baseline checkpoint:",
    baseline_checkpoint_path
  )
)

message(
  paste(
    ">> Baseline checkpoint created:",
    baseline_checkpoint$Created
  )
)

message(
  paste(
    ">> Baseline checkpoint job count:",
    as.integer(baseline_checkpoint$JobCount)
  )
)

# ----------------------------------------------------------------------------
# 6) Morris parameter table
# ----------------------------------------------------------------------------

transition_reference <- readr::read_csv(
  transitions_csv,
  show_col_types = FALSE
)

required_transition_columns <- c(
  "StateClassIdSource",
  "StateClassIdDest",
  "TransitionTypeId",
  "Probability"
)

missing_transition_columns <- setdiff(
  required_transition_columns,
  names(transition_reference)
)

if (length(missing_transition_columns) > 0L) {
  stop(
    paste(
      "The transition reference is missing required columns:",
      paste(missing_transition_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

if (nrow(transition_reference) != 68L) {
  stop(
    paste(
      "Expected 68 rows in the transition reference, but found",
      nrow(transition_reference)
    ),
    call. = FALSE
  )
}

if (
  anyNA(morris_transition_ids) ||
  anyDuplicated(morris_transition_ids) ||
  any(morris_transition_ids < 1L) ||
  any(morris_transition_ids > nrow(transition_reference))
) {
  stop(
    "morris_transition_ids contains invalid transition IDs.",
    call. = FALSE
  )
}

make_slug <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- "NA"
  value <- gsub("[^A-Za-z0-9]+", "_", value)
  gsub("^_+|_+$", "", value)
}

parameter_table <- tibble::tibble(
  TransitionID = morris_transition_ids
) %>%
  mutate(
    StateClassIdSource = as.character(
      transition_reference$StateClassIdSource[TransitionID]
    ),
    StateClassIdDest = as.character(
      transition_reference$StateClassIdDest[TransitionID]
    ),
    TransitionTypeId = as.character(
      transition_reference$TransitionTypeId[TransitionID]
    ),
    ProbabilityBaseline = as.numeric(
      transition_reference$Probability[TransitionID]
    ),
    ScenarioName = paste0(
      "Screen_T",
      TransitionID,
      "_",
      make_slug(StateClassIdSource),
      "_to_",
      make_slug(StateClassIdDest),
      "_plus"
    )
  ) %>%
  select(
    ScenarioName,
    TransitionID,
    StateClassIdSource,
    StateClassIdDest,
    TransitionTypeId,
    ProbabilityBaseline
  )

if (nrow(parameter_table) != number_of_parameters) {
  stop(
    paste(
      "Expected",
      number_of_parameters,
      "Morris parameters, but constructed",
      nrow(parameter_table)
    ),
    call. = FALSE
  )
}

if (
  anyNA(parameter_table$ScenarioName) ||
  anyNA(parameter_table$StateClassIdSource) ||
  anyNA(parameter_table$StateClassIdDest) ||
  anyNA(parameter_table$TransitionTypeId) ||
  anyNA(parameter_table$ProbabilityBaseline)
) {
  stop(
    "The Morris parameter table contains missing values.",
    call. = FALSE
  )
}

if (
  anyDuplicated(parameter_table$ScenarioName) ||
  anyDuplicated(parameter_table$TransitionID)
) {
  stop(
    "The Morris parameter table contains duplicated parameters.",
    call. = FALSE
  )
}

if (
  any(!is.finite(parameter_table$ProbabilityBaseline)) ||
  any(parameter_table$ProbabilityBaseline <= 0) ||
  any(parameter_table$ProbabilityBaseline >= 1)
) {
  stop(
    paste(
      "All Morris parameters must have baseline probabilities",
      "strictly between zero and one."
    ),
    call. = FALSE
  )
}

expected_parameter_probabilities <- c(
  `2` = 0.10,
  `12` = 0.03,
  `29` = 0.02
)

observed_parameter_probabilities <- setNames(
  parameter_table$ProbabilityBaseline,
  parameter_table$TransitionID
)

if (
  !isTRUE(
    all.equal(
      observed_parameter_probabilities[
        names(expected_parameter_probabilities)
      ],
      expected_parameter_probabilities,
      tolerance = 1e-12,
      check.attributes = FALSE
    )
  )
) {
  stop(
    paste(
      "The baseline probabilities for T2, T12, and T29",
      "do not match the reported Morris analysis."
    ),
    call. = FALSE
  )
}

print(
  parameter_table,
  n = nrow(parameter_table),
  width = Inf
)

# ----------------------------------------------------------------------------
# 7) Live transition-table validation
# ----------------------------------------------------------------------------

live_transition_table <- rsyncrosim::datasheet(
  baseline_scenario,
  "stsim_Transition"
)

required_live_columns <- c(
  "StateClassIdSource",
  "StateClassIdDest",
  "TransitionTypeId",
  "Probability"
)

missing_live_columns <- setdiff(
  required_live_columns,
  names(live_transition_table)
)

if (
  nrow(live_transition_table) == 0L ||
  length(missing_live_columns) > 0L
) {
  stop(
    paste(
      "The live transition table is empty or missing required columns:",
      paste(missing_live_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

normalise_transition_text <- function(value) {
  value <- as.character(value)
  value <- tolower(value)
  gsub("[^a-z0-9]", "", value)
}

find_live_transition_row <- function(
    transition_table,
    source_state,
    destination_state,
    transition_type
) {
  which(
    normalise_transition_text(
      transition_table$StateClassIdSource
    ) ==
      normalise_transition_text(source_state) &
      normalise_transition_text(
        transition_table$StateClassIdDest
      ) ==
      normalise_transition_text(destination_state) &
      normalise_transition_text(
        transition_table$TransitionTypeId
      ) ==
      normalise_transition_text(transition_type)
  )
}

live_transition_rows <- integer(
  number_of_parameters
)

for (parameter_index in seq_len(number_of_parameters)) {
  matched_rows <- find_live_transition_row(
    transition_table = live_transition_table,
    source_state = parameter_table$StateClassIdSource[[parameter_index]],
    destination_state = parameter_table$StateClassIdDest[[parameter_index]],
    transition_type = parameter_table$TransitionTypeId[[parameter_index]]
  )
  
  if (length(matched_rows) != 1L) {
    stop(
      paste(
        "Expected one live transition-table match for TransitionID",
        parameter_table$TransitionID[[parameter_index]],
        "but found",
        length(matched_rows)
      ),
      call. = FALSE
    )
  }
  
  live_probability <- as.numeric(
    live_transition_table$Probability[matched_rows]
  )
  
  if (
    length(live_probability) != 1L ||
    is.na(live_probability) ||
    !is.finite(live_probability) ||
    !isTRUE(
      all.equal(
        live_probability,
        parameter_table$ProbabilityBaseline[[parameter_index]],
        tolerance = 1e-12
      )
    )
  ) {
    stop(
      paste(
        "The live baseline probability does not match",
        "the transition reference for TransitionID",
        parameter_table$TransitionID[[parameter_index]]
      ),
      call. = FALSE
    )
  }
  
  live_transition_rows[[parameter_index]] <- matched_rows
}

if (anyDuplicated(live_transition_rows)) {
  stop(
    "Multiple Morris parameters matched the same live transition row.",
    call. = FALSE
  )
}

parameter_table <- parameter_table %>%
  mutate(
    LiveTransitionRow = live_transition_rows
  )

message(
  paste(
    ">> Validated Morris transition IDs:",
    paste(parameter_table$TransitionID, collapse = ", ")
  )
)

# ----------------------------------------------------------------------------
# 8) Unit-scale probability mapping
# ----------------------------------------------------------------------------

logit_clip <- 1e-6

logit_probability <- function(probability) {
  if (
    anyNA(probability) ||
    any(!is.finite(probability)) ||
    any(probability < 0) ||
    any(probability > 1)
  ) {
    stop(
      "Probability values must be finite and between zero and one.",
      call. = FALSE
    )
  }
  
  clipped_probability <- pmin(
    pmax(probability, logit_clip),
    1 - logit_clip
  )
  
  log(
    clipped_probability /
      (
        1 - clipped_probability
      )
  )
}

inverse_logit <- function(value) {
  1 /
    (
      1 + exp(-value)
    )
}

map_unit_to_probability <- function(
    unit_value,
    baseline_probability,
    half_range = logit_half_range
) {
  if (
    length(unit_value) != 1L ||
    is.na(unit_value) ||
    !is.finite(unit_value) ||
    unit_value < 0 ||
    unit_value > 1
  ) {
    stop(
      "unit_value must be one finite number between zero and one.",
      call. = FALSE
    )
  }
  
  if (
    length(baseline_probability) != 1L ||
    is.na(baseline_probability) ||
    !is.finite(baseline_probability) ||
    baseline_probability <= 0 ||
    baseline_probability >= 1
  ) {
    stop(
      paste(
        "baseline_probability must be one finite number",
        "strictly between zero and one."
      ),
      call. = FALSE
    )
  }
  
  if (
    length(half_range) != 1L ||
    is.na(half_range) ||
    !is.finite(half_range) ||
    half_range <= 0
  ) {
    stop(
      "half_range must be one finite positive number.",
      call. = FALSE
    )
  }
  
  logit_offset <-
    (
      unit_value - 0.5
    ) *
    2 *
    half_range
  
  mapped_probability <- inverse_logit(
    logit_probability(
      baseline_probability
    ) +
      logit_offset
  )
  
  if (
    length(mapped_probability) != 1L ||
    is.na(mapped_probability) ||
    !is.finite(mapped_probability) ||
    mapped_probability <= 0 ||
    mapped_probability >= 1
  ) {
    stop(
      "The mapped Morris probability is invalid.",
      call. = FALSE
    )
  }
  
  as.numeric(mapped_probability)
}

# Confirm that the mapping spans one-half to twice the baseline odds.
mapping_audit <- parameter_table %>%
  transmute(
    TransitionID,
    ProbabilityBaseline,
    ProbabilityLower = purrr::map_dbl(
      ProbabilityBaseline,
      function(probability) {
        map_unit_to_probability(
          unit_value = 0,
          baseline_probability = probability
        )
      }
    ),
    ProbabilityMidpoint = purrr::map_dbl(
      ProbabilityBaseline,
      function(probability) {
        map_unit_to_probability(
          unit_value = 0.5,
          baseline_probability = probability
        )
      }
    ),
    ProbabilityUpper = purrr::map_dbl(
      ProbabilityBaseline,
      function(probability) {
        map_unit_to_probability(
          unit_value = 1,
          baseline_probability = probability
        )
      }
    )
  )

if (
  any(
    abs(
      mapping_audit$ProbabilityMidpoint -
      mapping_audit$ProbabilityBaseline
    ) > 1e-12
  )
) {
  stop(
    paste(
      "The midpoint of the Morris probability mapping",
      "does not reproduce the baseline probabilities."
    ),
    call. = FALSE
  )
}

print(
  mapping_audit,
  n = nrow(mapping_audit),
  width = Inf
)

# ----------------------------------------------------------------------------
# 9) Morris configuration signature
# ----------------------------------------------------------------------------

morris_run_signature <- paste(
  baseline_checkpoint$RunSignature,
  paste0(
    "morris_ids=",
    paste(
      morris_transition_ids,
      collapse = ","
    )
  ),
  paste0(
    "levels=",
    number_of_levels
  ),
  paste0(
    "trajectories=",
    number_of_trajectories
  ),
  paste0(
    "grid_jump=",
    grid_jump
  ),
  paste0(
    "logit_half_range=",
    format(
      logit_half_range,
      digits = 16
    )
  ),
  sep = ";"
)

message(
  paste(
    ">> Morris configuration signature:",
    morris_run_signature
  )
)

# ----------------------------------------------------------------------------
# 10) Evaluation cache and session logging
# ----------------------------------------------------------------------------

required_cache_columns <- c(
  "row",
  "y",
  "RunSignature",
  "RuntimeMinutes",
  "ChildScenarioName"
)

if (!file.exists(evaluation_cache_csv)) {
  empty_cache <- tibble::tibble(
    row = integer(),
    y = numeric(),
    RunSignature = character(),
    RuntimeMinutes = numeric(),
    ChildScenarioName = character()
  )
  
  readr::write_csv(
    empty_cache,
    evaluation_cache_csv
  )
  
  message(
    paste(
      ">> Created empty Morris evaluation cache:",
      evaluation_cache_csv
    )
  )
}

evaluation_cache <- readr::read_csv(
  evaluation_cache_csv,
  show_col_types = FALSE
)

if (!identical(names(evaluation_cache), required_cache_columns)) {
  stop(
    paste(
      "The Morris evaluation cache has unexpected columns.",
      "Expected:",
      paste(required_cache_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

if (
  anyNA(evaluation_cache$row) ||
  any(evaluation_cache$row < 1L) ||
  any(
    evaluation_cache$row >
    expected_morris_evaluations
  ) ||
  anyDuplicated(evaluation_cache$row)
) {
  stop(
    "The Morris evaluation cache contains invalid or duplicated row IDs.",
    call. = FALSE
  )
}

if (nrow(evaluation_cache) > 0L) {
  if (
    anyNA(evaluation_cache$y) ||
    any(!is.finite(evaluation_cache$y)) ||
    any(evaluation_cache$y < 0)
  ) {
    stop(
      "The Morris evaluation cache contains invalid response values.",
      call. = FALSE
    )
  }
  
  if (
    anyNA(evaluation_cache$RuntimeMinutes) ||
    any(!is.finite(evaluation_cache$RuntimeMinutes)) ||
    any(evaluation_cache$RuntimeMinutes <= 0)
  ) {
    stop(
      "The Morris evaluation cache contains invalid runtime values.",
      call. = FALSE
    )
  }
  
  if (
    anyNA(evaluation_cache$RunSignature) ||
    anyNA(evaluation_cache$ChildScenarioName) ||
    any(evaluation_cache$ChildScenarioName == "") ||
    anyDuplicated(evaluation_cache$ChildScenarioName)
  ) {
    stop(
      paste(
        "The Morris evaluation cache contains invalid",
        "signatures or child-scenario names."
      ),
      call. = FALSE
    )
  }
  
  stored_signatures <- unique(
    evaluation_cache$RunSignature
  )
  
  if (
    length(stored_signatures) != 1L ||
    !identical(
      stored_signatures,
      morris_run_signature
    )
  ) {
    stop(
      paste(
        "The existing Morris evaluation cache was generated",
        "with a different configuration."
      ),
      call. = FALSE
    )
  }
  
  expected_cached_child_names <- paste0(
    "Morris_",
    morris_id,
    "_row",
    sprintf(
      "%03d",
      evaluation_cache$row
    )
  )
  
  if (
    !identical(
      evaluation_cache$ChildScenarioName,
      expected_cached_child_names
    )
  ) {
    stop(
      paste(
        "The child-scenario names in the Morris cache",
        "do not match their design-row IDs."
      ),
      call. = FALSE
    )
  }
}

message(
  paste(
    ">> Validated cached Morris evaluations:",
    nrow(evaluation_cache),
    "of",
    expected_morris_evaluations
  )
)

run_session_id <- paste0(
  format(
    Sys.time(),
    "%Y%m%d_%H%M%S"
  ),
  "_pid",
  Sys.getpid()
)

write_progress <- function(message_text) {
  progress_line <- paste(
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    ),
    message_text
  )
  
  cat(
    progress_line,
    "\n"
  )
  
  cat(
    progress_line,
    "\n",
    file = progress_log_path,
    append = TRUE
  )
  
  invisible(progress_line)
}

write_progress(
  glue::glue(
    "Morris session started | ",
    "session ID: {run_session_id} | ",
    "Morris ID: {morris_id} | ",
    "cached evaluations: {nrow(evaluation_cache)} | ",
    "expected evaluations: {expected_morris_evaluations}"
  )
)

delete_morris_child <- function(
    child_name,
    warn_on_failure = TRUE
) {
  deletion_result <- try(
    rsyncrosim::delete(
      syncrosim_library,
      scenario = child_name,
      force = TRUE
    ),
    silent = TRUE
  )
  
  deletion_succeeded <- !inherits(
    deletion_result,
    "try-error"
  )
  
  if (
    !deletion_succeeded &&
    isTRUE(warn_on_failure)
  ) {
    warning(
      paste(
        "Deletion was not confirmed for Morris child:",
        child_name
      ),
      call. = FALSE
    )
  }
  
  deletion_succeeded
}

# ----------------------------------------------------------------------------
# 11) Single Morris evaluation
# ----------------------------------------------------------------------------

evaluate_morris_row <- function(
    unit_values,
    row_index
) {
  if (
    length(unit_values) != number_of_parameters ||
    anyNA(unit_values) ||
    any(!is.finite(unit_values)) ||
    any(unit_values < 0) ||
    any(unit_values > 1)
  ) {
    stop(
      paste(
        "Morris design row",
        row_index,
        "contains invalid unit-scale values."
      ),
      call. = FALSE
    )
  }
  
  if (
    length(row_index) != 1L ||
    is.na(row_index) ||
    row_index < 1L ||
    row_index > expected_morris_evaluations ||
    row_index != as.integer(row_index)
  ) {
    stop(
      "row_index must identify one valid Morris design row.",
      call. = FALSE
    )
  }
  
  child_name <- paste0(
    "Morris_",
    morris_id,
    "_row",
    sprintf("%03d", row_index)
  )
  
  delete_morris_child(
    child_name = child_name,
    warn_on_failure = FALSE
  )
  
  child_created <- FALSE
  evaluation_completed <- FALSE
  
  on.exit(
    {
      if (
        child_created &&
        !evaluation_completed &&
        isTRUE(delete_children)
      ) {
        delete_morris_child(
          child_name = child_name,
          warn_on_failure = TRUE
        )
      }
    },
    add = TRUE
  )
  
  child_scenario <- rsyncrosim::scenario(
    ssimObject = syncrosim_library,
    scenario = child_name,
    sourceScenario = baseline_scenario
  )
  
  child_created <- TRUE
  
  child_transition_table <- rsyncrosim::datasheet(
    child_scenario,
    "stsim_Transition"
  )
  
  if (
    nrow(child_transition_table) !=
    nrow(live_transition_table)
  ) {
    stop(
      paste(
        "The transition-table row count in child scenario",
        child_name,
        "does not match the baseline scenario."
      ),
      call. = FALSE
    )
  }
  
  applied_probabilities <- numeric(
    number_of_parameters
  )
  
  for (parameter_index in seq_len(number_of_parameters)) {
    transition_row <- parameter_table$LiveTransitionRow[[parameter_index]]
    
    if (
      length(transition_row) != 1L ||
      is.na(transition_row) ||
      transition_row < 1L ||
      transition_row > nrow(child_transition_table)
    ) {
      stop(
        paste(
          "The stored live transition row is invalid for TransitionID",
          parameter_table$TransitionID[[parameter_index]]
        ),
        call. = FALSE
      )
    }
    
    source_matches <-
      normalise_transition_text(
        child_transition_table$StateClassIdSource[[transition_row]]
      ) ==
      normalise_transition_text(
        parameter_table$StateClassIdSource[[parameter_index]]
      )
    
    destination_matches <-
      normalise_transition_text(
        child_transition_table$StateClassIdDest[[transition_row]]
      ) ==
      normalise_transition_text(
        parameter_table$StateClassIdDest[[parameter_index]]
      )
    
    type_matches <-
      normalise_transition_text(
        child_transition_table$TransitionTypeId[[transition_row]]
      ) ==
      normalise_transition_text(
        parameter_table$TransitionTypeId[[parameter_index]]
      )
    
    if (
      !source_matches ||
      !destination_matches ||
      !type_matches
    ) {
      stop(
        paste(
          "The stored transition row no longer identifies TransitionID",
          parameter_table$TransitionID[[parameter_index]],
          "in child scenario",
          child_name
        ),
        call. = FALSE
      )
    }
    
    child_baseline_probability <- as.numeric(
      child_transition_table$Probability[[transition_row]]
    )
    
    expected_baseline_probability <-
      parameter_table$ProbabilityBaseline[[parameter_index]]
    
    if (
      length(child_baseline_probability) != 1L ||
      is.na(child_baseline_probability) ||
      !is.finite(child_baseline_probability) ||
      !isTRUE(
        all.equal(
          child_baseline_probability,
          expected_baseline_probability,
          tolerance = 1e-12
        )
      )
    ) {
      stop(
        paste(
          "The child-scenario baseline probability does not match",
          "the parameter table for TransitionID",
          parameter_table$TransitionID[[parameter_index]]
        ),
        call. = FALSE
      )
    }
    
    mapped_probability <- map_unit_to_probability(
      unit_value = unit_values[[parameter_index]],
      baseline_probability = expected_baseline_probability,
      half_range = logit_half_range
    )
    
    child_transition_table$Probability[[transition_row]] <-
      mapped_probability
    
    applied_probabilities[[parameter_index]] <-
      mapped_probability
  }
  
  rsyncrosim::saveDatasheet(
    child_scenario,
    child_transition_table,
    name = "stsim_Transition"
  )
  
  saved_transition_table <- rsyncrosim::datasheet(
    child_scenario,
    "stsim_Transition"
  )
  
  if (
    nrow(saved_transition_table) !=
    nrow(child_transition_table)
  ) {
    stop(
      paste(
        "The saved transition-table row count changed in child scenario",
        child_name
      ),
      call. = FALSE
    )
  }
  
  for (parameter_index in seq_len(number_of_parameters)) {
    transition_row <- parameter_table$LiveTransitionRow[[parameter_index]]
    
    saved_probability <- as.numeric(
      saved_transition_table$Probability[[transition_row]]
    )
    
    if (
      length(saved_probability) != 1L ||
      is.na(saved_probability) ||
      !is.finite(saved_probability) ||
      !isTRUE(
        all.equal(
          saved_probability,
          applied_probabilities[[parameter_index]],
          tolerance = 1e-12
        )
      )
    ) {
      stop(
        paste(
          "The Morris probability was not saved correctly for TransitionID",
          parameter_table$TransitionID[[parameter_index]],
          "in design row",
          row_index
        ),
        call. = FALSE
      )
    }
  }
  
  probability_log <- paste(
    paste0(
      "T",
      parameter_table$TransitionID,
      "=",
      format(
        applied_probabilities,
        digits = 12
      )
    ),
    collapse = "; "
  )
  
  write_progress(
    glue::glue(
      "Starting Morris evaluation {row_index} of ",
      "{expected_morris_evaluations} | ",
      "session ID: {run_session_id} | ",
      "scenario: {child_name} | ",
      "probabilities: {probability_log}"
    )
  )
  
  evaluation_start_time <- Sys.time()
  
  child_result <- try(
    rsyncrosim::run(
      child_scenario
    ),
    silent = TRUE
  )
  
  evaluation_end_time <- Sys.time()
  
  if (inherits(child_result, "try-error")) {
    stop(
      paste(
        "SyncroSim failed while running Morris design row",
        row_index,
        "in child scenario",
        child_name
      ),
      call. = FALSE
    )
  }
  
  runtime_minutes <- as.numeric(
    difftime(
      evaluation_end_time,
      evaluation_start_time,
      units = "mins"
    )
  )
  
  if (
    length(runtime_minutes) != 1L ||
    is.na(runtime_minutes) ||
    !is.finite(runtime_minutes) ||
    runtime_minutes <= 0
  ) {
    stop(
      paste(
        "Morris design row",
        row_index,
        "returned an invalid runtime."
      ),
      call. = FALSE
    )
  }
  
  global_shift <- calculate_global_shift(
    result_scenario = child_result,
    baseline_vector = baseline_vector,
    final_timestep = final_timestep
  )
  
  write_progress(
    glue::glue(
      "Completed Morris evaluation {row_index} of ",
      "{expected_morris_evaluations} | ",
      "session ID: {run_session_id} | ",
      "runtime minutes: {round(runtime_minutes, 2)} | ",
      "GlobalShift: {round(global_shift, 8)}"
    )
  )
  
  evaluation_completed <- TRUE
  
  list(
    y = global_shift,
    RuntimeMinutes = runtime_minutes,
    ChildScenarioName = child_name
  )
}

# ----------------------------------------------------------------------------
# 12) Design validation, cached execution, and resume control
# ----------------------------------------------------------------------------

run_morris_design <- function(design_matrix) {
  design_matrix <- as.data.frame(
    design_matrix
  )
  
  if (
    nrow(design_matrix) != expected_morris_evaluations ||
    ncol(design_matrix) != number_of_parameters
  ) {
    stop(
      paste(
        "The Morris design contains",
        nrow(design_matrix),
        "rows and",
        ncol(design_matrix),
        "columns; expected",
        expected_morris_evaluations,
        "rows and",
        number_of_parameters,
        "columns."
      ),
      call. = FALSE
    )
  }
  
  design_values <- as.matrix(
    design_matrix
  )
  
  if (
    anyNA(design_values) ||
    any(!is.finite(design_values)) ||
    any(design_values < 0) ||
    any(design_values > 1)
  ) {
    stop(
      "The Morris design contains invalid unit-scale values.",
      call. = FALSE
    )
  }
  
  names(design_matrix) <- paste0(
    "X",
    seq_len(number_of_parameters)
  )
  
  if (file.exists(design_csv)) {
    saved_design <- readr::read_csv(
      design_csv,
      show_col_types = FALSE
    )
    
    if (
      nrow(saved_design) != expected_morris_evaluations ||
      ncol(saved_design) != number_of_parameters
    ) {
      stop(
        paste(
          "The saved Morris design does not have the expected",
          "60-row, three-parameter structure."
        ),
        call. = FALSE
      )
    }
    
    names(saved_design) <- names(design_matrix)
    
    design_matches <- isTRUE(
      all.equal(
        design_matrix,
        as.data.frame(saved_design),
        check.attributes = FALSE,
        tolerance = 1e-12
      )
    )
    
    if (!design_matches) {
      stop(
        paste(
          "The existing Morris design does not match",
          "the design generated by the current configuration.",
          "Use a separate output namespace rather than",
          "resuming the existing evaluation cache."
        ),
        call. = FALSE
      )
    }
    
    message(
      paste(
        ">> Validated existing Morris design:",
        design_csv
      )
    )
  } else {
    readr::write_csv(
      design_matrix,
      design_csv
    )
    
    message(
      paste(
        ">> Saved Morris design:",
        design_csv
      )
    )
  }
  
  completed_evaluations <- readr::read_csv(
    evaluation_cache_csv,
    show_col_types = FALSE
  )
  
  if (
    !identical(
      names(completed_evaluations),
      required_cache_columns
    )
  ) {
    stop(
      "The Morris evaluation cache has unexpected columns.",
      call. = FALSE
    )
  }
  
  if (
    anyNA(completed_evaluations$row) ||
    any(completed_evaluations$row < 1L) ||
    any(
      completed_evaluations$row >
      expected_morris_evaluations
    ) ||
    anyDuplicated(completed_evaluations$row)
  ) {
    stop(
      "The Morris evaluation cache contains invalid or duplicated row IDs.",
      call. = FALSE
    )
  }
  
  if (nrow(completed_evaluations) > 0L) {
    if (
      anyNA(completed_evaluations$y) ||
      any(!is.finite(completed_evaluations$y)) ||
      any(completed_evaluations$y < 0) ||
      anyNA(completed_evaluations$RuntimeMinutes) ||
      any(!is.finite(completed_evaluations$RuntimeMinutes)) ||
      any(completed_evaluations$RuntimeMinutes <= 0) ||
      anyNA(completed_evaluations$ChildScenarioName) ||
      any(completed_evaluations$ChildScenarioName == "")
    ) {
      stop(
        "The Morris evaluation cache contains invalid completed results.",
        call. = FALSE
      )
    }
    
    stored_signatures <- unique(
      completed_evaluations$RunSignature
    )
    
    if (
      length(stored_signatures) != 1L ||
      !identical(
        stored_signatures,
        morris_run_signature
      )
    ) {
      stop(
        paste(
          "The existing Morris cache was generated",
          "with a different configuration."
        ),
        call. = FALSE
      )
    }
    
    expected_child_names <- paste0(
      "Morris_",
      morris_id,
      "_row",
      sprintf(
        "%03d",
        completed_evaluations$row
      )
    )
    
    if (
      !identical(
        completed_evaluations$ChildScenarioName,
        expected_child_names
      )
    ) {
      stop(
        paste(
          "The child-scenario names in the Morris cache",
          "do not correspond to their design-row IDs."
        ),
        call. = FALSE
      )
    }
  }
  
  response_vector <- rep(
    NA_real_,
    expected_morris_evaluations
  )
  
  if (nrow(completed_evaluations) > 0L) {
    response_vector[
      completed_evaluations$row
    ] <- completed_evaluations$y
  }
  
  remaining_row_ids <- setdiff(
    seq_len(expected_morris_evaluations),
    completed_evaluations$row
  )
  
  message(
    paste(
      ">> Cached Morris evaluations:",
      nrow(completed_evaluations),
      "| Remaining:",
      length(remaining_row_ids)
    )
  )
  
  if (
    !is.null(maximum_new_evaluations) &&
    length(remaining_row_ids) > maximum_new_evaluations
  ) {
    rows_to_evaluate <- head(
      remaining_row_ids,
      maximum_new_evaluations
    )
  } else {
    rows_to_evaluate <- remaining_row_ids
  }
  
  if (length(rows_to_evaluate) > 0L) {
    for (row_index in rows_to_evaluate) {
      evaluation <- evaluate_morris_row(
        unit_values = as.numeric(
          design_matrix[
            row_index,
            ,
            drop = TRUE
          ]
        ),
        row_index = row_index
      )
      
      cache_row <- tibble::tibble(
        row = as.integer(row_index),
        y = as.numeric(evaluation$y),
        RunSignature = morris_run_signature,
        RuntimeMinutes = as.numeric(
          evaluation$RuntimeMinutes
        ),
        ChildScenarioName = as.character(
          evaluation$ChildScenarioName
        )
      )
      
      if (
        nrow(cache_row) != 1L ||
        !identical(
          names(cache_row),
          required_cache_columns
        ) ||
        anyNA(cache_row) ||
        !is.finite(cache_row$y) ||
        cache_row$y < 0 ||
        !is.finite(cache_row$RuntimeMinutes) ||
        cache_row$RuntimeMinutes <= 0
      ) {
        stop(
          paste(
            "Morris design row",
            row_index,
            "produced an invalid cache row."
          ),
          call. = FALSE
        )
      }
      
      readr::write_csv(
        cache_row,
        evaluation_cache_csv,
        append = TRUE,
        col_names = FALSE
      )
      
      if (isTRUE(delete_children)) {
        deletion_succeeded <- delete_morris_child(
          child_name = cache_row$ChildScenarioName[[1]],
          warn_on_failure = TRUE
        )
        
        if (deletion_succeeded) {
          write_progress(
            glue::glue(
              "Deleted Morris child after saving cache row: ",
              "{cache_row$ChildScenarioName[[1]]} | ",
              "session ID: {run_session_id}"
            )
          )
        }
      }
      
      response_vector[[row_index]] <- cache_row$y
    }
  }
  
  completed_after_session <- readr::read_csv(
    evaluation_cache_csv,
    show_col_types = FALSE
  )
  
  if (
    anyDuplicated(completed_after_session$row) ||
    !setequal(
      completed_after_session$row,
      which(!is.na(response_vector))
    )
  ) {
    stop(
      paste(
        "The Morris cache does not reconcile with",
        "the response vector after evaluation."
      ),
      call. = FALSE
    )
  }
  
  remaining_after_session <- sum(
    is.na(response_vector)
  )
  
  if (
    !is.null(maximum_new_evaluations) &&
    remaining_after_session > 0L
  ) {
    stop(
      paste(
        "Morris evaluation limit reached after",
        length(rows_to_evaluate),
        "new evaluation(s).",
        "Completed results were saved to the cache.",
        remaining_after_session,
        "evaluations remain."
      ),
      call. = FALSE
    )
  }
  
  if (remaining_after_session > 0L) {
    stop(
      paste(
        "The Morris analysis remains incomplete:",
        remaining_after_session,
        "design rows have no cached response."
      ),
      call. = FALSE
    )
  }
  
  if (
    anyNA(response_vector) ||
    any(!is.finite(response_vector)) ||
    any(response_vector < 0)
  ) {
    stop(
      "The completed Morris response vector is invalid.",
      call. = FALSE
    )
  }
  
  response_vector
}

# ----------------------------------------------------------------------------
# 13) Morris design and sensitivity indices
# ----------------------------------------------------------------------------

# This seed reproduces the Morris design used for the reported analysis.
# It controls design generation in R. It does not set ST-Sim's RandomSeed.
morris_design_seed <- 20251116L

set.seed(
  morris_design_seed
)

morris_design_settings <- list(
  type = "oat",
  levels = number_of_levels,
  grid.jump = grid_jump
)

morris_result <- sensitivity::morris(
  model = run_morris_design,
  factors = number_of_parameters,
  r = number_of_trajectories,
  design = morris_design_settings,
  scale = TRUE,
  binf = rep(
    0,
    number_of_parameters
  ),
  bsup = rep(
    1,
    number_of_parameters
  )
)

if (
  is.null(morris_result$X) ||
  !is.matrix(morris_result$X) ||
  nrow(morris_result$X) != expected_morris_evaluations ||
  ncol(morris_result$X) != number_of_parameters
) {
  stop(
    "The completed Morris object contains an invalid design matrix.",
    call. = FALSE
  )
}

if (
  is.null(morris_result$y) ||
  length(morris_result$y) != nrow(morris_result$X) ||
  anyNA(morris_result$y) ||
  any(!is.finite(morris_result$y)) ||
  any(morris_result$y < 0)
) {
  stop(
    "The completed Morris object contains an invalid response vector.",
    call. = FALSE
  )
}

elementary_effects <- morris_result$ee

if (is.null(elementary_effects)) {
  stop(
    "Elementary effects were not found on the completed Morris object.",
    call. = FALSE
  )
}

if (!is.matrix(elementary_effects)) {
  elementary_effects <- as.matrix(
    elementary_effects
  )
}

if (
  ncol(elementary_effects) != number_of_parameters ||
  anyNA(elementary_effects) ||
  any(!is.finite(elementary_effects))
) {
  stop(
    "The completed Morris object contains invalid elementary effects.",
    call. = FALSE
  )
}

expected_effects_per_parameter <- number_of_trajectories

if (
  nrow(elementary_effects) != expected_effects_per_parameter
) {
  stop(
    paste(
      "Expected",
      expected_effects_per_parameter,
      "elementary effects per parameter, but found",
      nrow(elementary_effects)
    ),
    call. = FALSE
  )
}

mean_effect <- apply(
  elementary_effects,
  2,
  mean
)

mean_absolute_effect <- apply(
  abs(elementary_effects),
  2,
  mean
)

effect_standard_deviation <- apply(
  elementary_effects,
  2,
  stats::sd
)

morris_indices <- tibble::tibble(
  param_index = seq_len(
    number_of_parameters
  ),
  ScenarioName = parameter_table$ScenarioName,
  mu = as.numeric(
    mean_effect
  ),
  mu_star = as.numeric(
    mean_absolute_effect
  ),
  sigma = as.numeric(
    effect_standard_deviation
  )
) %>%
  arrange(
    desc(mu_star)
  )

index_values <- morris_indices %>%
  select(
    mu,
    mu_star,
    sigma
  ) %>%
  as.matrix()

if (
  nrow(morris_indices) != number_of_parameters ||
  anyNA(index_values) ||
  any(!is.finite(index_values)) ||
  any(morris_indices$mu_star < 0) ||
  any(morris_indices$sigma < 0)
) {
  stop(
    "The calculated Morris indices are invalid.",
    call. = FALSE
  )
}

observed_transition_ids <- as.integer(
  stringr::str_match(
    morris_indices$ScenarioName,
    "^Screen_T([0-9]+)_"
  )[, 2]
)

if (
  anyNA(observed_transition_ids) ||
  !setequal(
    observed_transition_ids,
    morris_transition_ids
  )
) {
  stop(
    paste(
      "The calculated Morris indices do not correspond",
      "to TransitionIDs 2, 12, and 29."
    ),
    call. = FALSE
  )
}

readr::write_csv(
  morris_indices,
  indices_csv
)

message(
  paste(
    ">> Wrote Morris indices:",
    indices_csv
  )
)

print(
  morris_indices,
  n = nrow(morris_indices),
  width = Inf
)

# ----------------------------------------------------------------------------
# 14) Morris sensitivity figure
# ----------------------------------------------------------------------------

plot_data <- morris_indices %>%
  left_join(
    parameter_table %>%
      select(
        ScenarioName,
        TransitionID
      ),
    by = "ScenarioName"
  ) %>%
  mutate(
    TransitionLabel = case_when(
      TransitionID == 2L ~
        "Crops or pasture to Fallow",
      TransitionID == 12L ~
        "Exemplar to Crops or pasture",
      TransitionID == 29L ~
        "TSRs and road reserves to Exemplar",
      TRUE ~ paste0(
        "T",
        TransitionID
      )
    )
  )

if (
  nrow(plot_data) != number_of_parameters ||
  anyNA(plot_data$TransitionID) ||
  anyNA(plot_data$TransitionLabel) ||
  !setequal(
    plot_data$TransitionID,
    morris_transition_ids
  )
) {
  stop(
    "The Morris plot data do not contain the expected transitions.",
    call. = FALSE
  )
}

plot_values <- plot_data %>%
  select(
    mu_star,
    sigma
  ) %>%
  as.matrix()

if (
  anyNA(plot_values) ||
  any(!is.finite(plot_values)) ||
  any(plot_values < 0)
) {
  stop(
    "The Morris plot data contain invalid sensitivity indices.",
    call. = FALSE
  )
}

morris_plot <- ggplot(
  plot_data,
  aes(
    x = mu_star,
    y = sigma,
    label = TransitionLabel
  )
) +
  geom_point(
    size = 3,
    colour = "#2C6E9B"
  ) +
  ggrepel::geom_text_repel(
    data = plot_data %>%
      filter(
        TransitionID == 2L
      ),
    size = 3.8,
    box.padding = 0.5,
    point.padding = 0.4,
    min.segment.length = 0,
    seed = 12345
  ) +
  ggrepel::geom_text_repel(
    data = plot_data %>%
      filter(
        TransitionID == 12L
      ),
    nudge_x = 150000,
    nudge_y = -15000,
    size = 3.8,
    box.padding = 0.5,
    point.padding = 0.4,
    min.segment.length = 0,
    seed = 12345
  ) +
  ggrepel::geom_text_repel(
    data = plot_data %>%
      filter(
        TransitionID == 29L
      ),
    nudge_x = 135000,
    nudge_y = 75000,
    size = 3.8,
    box.padding = 0.5,
    point.padding = 0.4,
    min.segment.length = 0,
    seed = 12345
  ) +
  scale_x_continuous(
    labels = scales::label_number(
      scale_cut = scales::cut_short_scale()
    ),
    expand = expansion(
      mult = c(
        0.03,
        0.35
      )
    )
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      scale_cut = scales::cut_short_scale()
    ),
    expand = expansion(
      mult = c(
        0.03,
        0.15
      )
    )
  ) +
  labs(
    x = expression(
      "Mean absolute elementary effect (" * mu * "*)"
    ),
    y = expression(
      "Standard deviation of elementary effects (" * sigma * ")"
    )
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    axis.title = element_text(
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    plot.margin = margin(
      8,
      20,
      8,
      8
    )
  )

ggsave(
  filename = figure_path,
  plot = morris_plot,
  width = 170,
  height = 125,
  units = "mm",
  dpi = 300,
  bg = "white"
)

message(
  paste(
    ">> Wrote Morris sensitivity figure:",
    figure_path
  )
)

# ----------------------------------------------------------------------------
# 15) Reproducibility manifest
# ----------------------------------------------------------------------------

completed_cache <- readr::read_csv(
  evaluation_cache_csv,
  show_col_types = FALSE
)

if (
  nrow(completed_cache) != expected_morris_evaluations ||
  !identical(
    sort(as.integer(completed_cache$row)),
    seq_len(expected_morris_evaluations)
  ) ||
  anyNA(completed_cache$y) ||
  any(!is.finite(completed_cache$y)) ||
  any(completed_cache$y < 0)
) {
  stop(
    "The final Morris evaluation cache is incomplete or invalid.",
    call. = FALSE
  )
}

manifest_lines <- c(
  "Analysis type: Morris global sensitivity analysis",
  paste0(
    "Morris ID: ",
    morris_id
  ),
  paste0(
    "Library: ",
    lib_path
  ),
  paste0(
    "Baseline scenario: ",
    baseline_name
  ),
  paste0(
    "Transition reference: ",
    transitions_csv
  ),
  paste0(
    "Baseline checkpoint: ",
    baseline_checkpoint_path
  ),
  paste0(
    "RunControl: timesteps=",
    min_timestep,
    "-",
    max_timestep,
    ", iterations=",
    min_iteration,
    "-",
    max_iteration
  ),
  "ST-Sim RandomSeed field set by this script: FALSE",
  paste0(
    "Legacy signature seed token: ",
    legacy_signature_seed_token,
    " (retained for checkpoint and cache compatibility only)"
  ),
  paste0(
    "Morris design seed in R: ",
    morris_design_seed
  ),
  paste0(
    "Transition IDs: ",
    paste(
      morris_transition_ids,
      collapse = ", "
    )
  ),
  paste0(
    "Parameter count: ",
    number_of_parameters
  ),
  paste0(
    "Morris levels: ",
    number_of_levels
  ),
  paste0(
    "Morris trajectories: ",
    number_of_trajectories
  ),
  paste0(
    "Morris grid jump: ",
    grid_jump
  ),
  paste0(
    "Logit half-range: ",
    format(
      logit_half_range,
      digits = 16
    )
  ),
  paste0(
    "Equivalent odds range: 0.5 to 2 times baseline odds"
  ),
  paste0(
    "Expected evaluations: ",
    expected_morris_evaluations
  ),
  paste0(
    "Completed evaluations: ",
    nrow(completed_cache)
  ),
  paste0(
    "SyncroSim maximum multiprocessing jobs: ",
    syncrosim_maximum_jobs
  ),
  "Response metric: L1 distance in mean final state-class area",
  paste0(
    "Metric version: ",
    metric_version
  ),
  paste0(
    "Final timestep: ",
    final_timestep
  ),
  paste0(
    "Logit boundary clipping: ",
    logit_clip
  ),
  paste0(
    "Configuration signature: ",
    morris_run_signature
  ),
  paste0(
    "Design CSV: ",
    design_csv
  ),
  paste0(
    "Evaluation cache: ",
    evaluation_cache_csv
  ),
  paste0(
    "Indices CSV: ",
    indices_csv
  ),
  paste0(
    "Sensitivity figure: ",
    figure_path
  ),
  paste0(
    "Progress log: ",
    progress_log_path
  ),
  paste0(
    "Plots directory: ",
    plots_dir
  ),
  paste0(
    "Completion session ID: ",
    run_session_id
  ),
  paste0(
    "Child scenarios deleted after validated result writes: ",
    delete_children
  ),
  paste0(
    "R version: ",
    R.version.string
  ),
  paste0(
    "rsyncrosim version: ",
    rsyncrosim_version
  ),
  paste0(
    "sensitivity version: ",
    sensitivity_version
  ),
  paste0(
    "Packages: ",
    paste(
      c(
        "rsyncrosim",
        "dplyr",
        "tidyr",
        "purrr",
        "glue",
        "tibble",
        "readr",
        "ggplot2",
        "ggrepel",
        "sensitivity",
        "stringr",
        "scales"
      ),
      collapse = ", "
    )
  )
)

writeLines(
  manifest_lines,
  con = manifest_path
)

message(
  paste(
    ">> Wrote Morris manifest:",
    manifest_path
  )
)

# ----------------------------------------------------------------------------
# 16) Console summary
# ----------------------------------------------------------------------------

write_progress(
  glue::glue(
    "Morris session completed | ",
    "session ID: {run_session_id} | ",
    "Morris ID: {morris_id} | ",
    "evaluations available: {nrow(completed_cache)} of ",
    "{expected_morris_evaluations}"
  )
)

cat(
  paste0(
    "\n=== Morris global sensitivity analysis complete ===\n",
    "Morris ID: ", morris_id, "\n",
    "Transition IDs: ",
    paste(
      morris_transition_ids,
      collapse = ", "
    ),
    "\n",
    "Evaluations: ",
    nrow(completed_cache),
    " of ",
    expected_morris_evaluations,
    "\n",
    "Indices: ", indices_csv, "\n",
    "Design: ", design_csv, "\n",
    "Evaluation cache: ", evaluation_cache_csv, "\n",
    "Figure: ", figure_path, "\n",
    "Progress log: ", progress_log_path, "\n",
    "Manifest: ", manifest_path, "\n"
  )
)

# End of script
