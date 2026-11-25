# ============================================================================
# ST-Sim transition-probability screening
#
# Purpose
# -------
# Screen all transition-table rows in the non-spatial BAU model by increasing
# each interior transition probability by 10% on the odds scale.
#
# Each evaluated scenario is compared with a validated baseline checkpoint.
# The response, GlobalShift, is the L1 distance between mean final state-class
# areas across Monte Carlo iterations in the evaluated run and baseline.
#
# Boundary probabilities of zero or one remain unchanged. Their model runs
# provide observations of stochastic variation under an unchanged parameter
# configuration.
#
# Configuration used for the reported analysis
# --------------------------------------------
# - 100 timesteps
# - 25 Monte Carlo iterations
# - 68 transition-table rows
# - one screening evaluation per transition-table row
# - two SyncroSim multiprocessing jobs
#
# Workflow controls
# -----------------
# - validates configuration-specific baseline checkpoints and existing results
# - writes each completed evaluation immediately
# - resumes without repeating completed work
# - records baseline and perturbed probabilities
# - calculates global and SES-type response components
# - deletes temporary child scenarios after saving validated results
# - writes provisional screening summaries, figures, logs, and a manifest
#
# The screening ranks are provisional. Parameter selection for Morris analysis
# requires comparison with replicated unchanged controls.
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
  library(stringr)
  library(forcats)
})

# ----------------------------------------------------------------------------
# 0) Analysis settings
# ----------------------------------------------------------------------------

lib_path <- file.path(getwd(), "model", "NSW_Nonspatial_release.ssim")
baseline_name <- "Sensitivity_Non_spatial"

min_timestep <- 1L
max_timestep <- 100L
min_iteration <- 1L
max_iteration <- 25L

perturbation_fraction <- 0.10
number_of_replicates <- 1L
syncrosim_maximum_jobs <- 2L

# Optional development controls.
# Leave both as NULL to screen all transition-table rows.
debug_transition_id <- NULL
debug_first_n <- NULL

# Repository copies default to validation without model execution.
static_audit_only <- TRUE
delete_children <- TRUE

# This value occurred in the completed workflow signature but was not saved in
# the ST-Sim RunControl RandomSeed field. It is retained only for compatibility
# with the validated checkpoint and completed result files.
legacy_signature_seed_token <- 12345L

experiment_id <- paste0(
  "T", max_timestep,
  "_I", max_iteration,
  "_vm_jobs", syncrosim_maximum_jobs
)

screening_id <- paste0("full_screening_", experiment_id)

# Output paths
out_dir <- file.path(getwd(), "test_outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

results_csv <- file.path(out_dir, paste0("screening_", screening_id, ".csv"))
summary_csv <- file.path(out_dir, paste0("screening_", screening_id, "_summary.csv"))
manifest_path <- file.path(out_dir, paste0("screening_", screening_id, "_manifest.txt"))
progress_log_path <- file.path(out_dir, paste0("screening_", screening_id, "_progress.log"))
plots_dir <- file.path(out_dir, paste0("plots_screening_", screening_id))

dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# SES-type patterns used to partition GlobalShift during screening.
ses_type_patterns <- c(
  Wetlands = "^Wetlands",
  Rivers = "^Rivers|^Riparian",
  Agriculture = "^Agriculture|^Crops|^Pasture",
  Eucalypt = "^Eucalypt woodland"
)

metric_version <- "mean_final_area_across_iterations_v1"
r_version_short <- paste(R.version$major, R.version$minor, sep = ".")
rsyncrosim_version <- as.character(packageVersion("rsyncrosim"))

# Preserve the exact configuration signature used by the completed analysis.
# The `seed` token is retained for compatibility with its checkpoint and result
# files. It does not indicate that ST-Sim's RandomSeed field was set.
run_signature <- paste(
  paste0("timesteps=", min_timestep, "-", max_timestep),
  paste0("iterations=", min_iteration, "-", max_iteration),
  paste0("seed=", legacy_signature_seed_token),
  paste0("perturb_frac=", format(perturbation_fraction, scientific = FALSE)),
  "use_proportion=FALSE",
  paste0("metric=", metric_version),
  paste0("R=", r_version_short),
  paste0("rsyncrosim=", rsyncrosim_version),
  paste0("syncrosim_jobs=", syncrosim_maximum_jobs),
  sep = ";"
)

cat(run_signature, "\n")

baseline_checkpoint_path <- file.path(
  out_dir,
  paste0("baseline_checkpoint_", experiment_id, ".rds")
)

if (
  length(number_of_replicates) != 1L ||
  is.na(number_of_replicates) ||
  number_of_replicates < 1L ||
  number_of_replicates != as.integer(number_of_replicates)
) {
  stop("number_of_replicates must be one positive whole number.", call. = FALSE)
}

if (
  length(syncrosim_maximum_jobs) != 1L ||
  is.na(syncrosim_maximum_jobs) ||
  syncrosim_maximum_jobs < 1L ||
  syncrosim_maximum_jobs != as.integer(syncrosim_maximum_jobs)
) {
  stop("syncrosim_maximum_jobs must be one positive whole number.", call. = FALSE)
}

if (
  length(perturbation_fraction) != 1L ||
  is.na(perturbation_fraction) ||
  !is.finite(perturbation_fraction) ||
  perturbation_fraction <= 0
) {
  stop("perturbation_fraction must be one finite positive number.", call. = FALSE)
}

if (
  !is.null(debug_transition_id) &&
  (
    length(debug_transition_id) != 1L ||
    is.na(debug_transition_id) ||
    debug_transition_id < 1L ||
    debug_transition_id != as.integer(debug_transition_id)
  )
) {
  stop("debug_transition_id must be NULL or one positive whole number.", call. = FALSE)
}

if (
  !is.null(debug_first_n) &&
  (
    length(debug_first_n) != 1L ||
    is.na(debug_first_n) ||
    debug_first_n < 1L ||
    debug_first_n != as.integer(debug_first_n)
  )
) {
  stop("debug_first_n must be NULL or one positive whole number.", call. = FALSE)
}

# ----------------------------------------------------------------------------
# 1) Pre-execution audit
# ----------------------------------------------------------------------------

required_files <- lib_path

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    paste(
      "Required input files were not found:",
      paste(missing_files, collapse = ", ")
    ),
    call. = FALSE
  )
}

if (isTRUE(static_audit_only)) {
  cat(
    paste0(
      "\n=== Screening pre-execution audit ===\n",
      "Library: ", lib_path,
      "\nBaseline scenario: ", baseline_name,
      "\nTimesteps: ", min_timestep, "-", max_timestep,
      "\nIterations: ", min_iteration, "-", max_iteration,
      "\nSyncroSim jobs: ", syncrosim_maximum_jobs,
      "\nReplicates per transition: ", number_of_replicates,
      "\nPerturbation fraction: ", perturbation_fraction,
      "\nResults: ", results_csv,
      "\nBaseline checkpoint: ", baseline_checkpoint_path,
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
      "The saved RunControl does not match the screening configuration.",
      mismatch_details
    ),
    call. = FALSE
  )
}

final_timestep <- as.integer(run_control_check$MaximumTimestep[[1]])

# ----------------------------------------------------------------------------
# 4) Transition and child-scenario helpers
# ----------------------------------------------------------------------------

make_slug <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- "NA"
  value <- gsub("[^A-Za-z0-9]+", "_", value)
  gsub("^_+|_+$", "", value)
}

perturb_probability <- function(
    probability,
    fraction = perturbation_fraction
) {
  if (
    length(probability) != 1L ||
    is.na(probability) ||
    !is.finite(probability) ||
    probability < 0 ||
    probability > 1
  ) {
    stop(
      "Probability must be one finite value between zero and one.",
      call. = FALSE
    )
  }
  
  # Multiplying the odds by a finite factor leaves exact boundary values
  # unchanged. These evaluations are retained as stochastic controls.
  if (probability %in% c(0, 1)) {
    return(as.numeric(probability))
  }
  
  baseline_odds <- probability / (1 - probability)
  perturbed_odds <- baseline_odds * (1 + fraction)
  
  perturbed_odds / (1 + perturbed_odds)
}

delete_child_scenario <- function(
    library,
    child_name,
    warn_on_failure = FALSE
) {
  deletion_result <- try(
    rsyncrosim::delete(
      library,
      scenario = child_name,
      force = TRUE
    ),
    silent = TRUE
  )
  
  deletion_succeeded <- !inherits(deletion_result, "try-error")
  
  if (!deletion_succeeded && isTRUE(warn_on_failure)) {
    warning(
      paste(
        "Deletion was not confirmed for child scenario:",
        child_name
      ),
      call. = FALSE
    )
  }
  
  deletion_succeeded
}

create_fresh_child <- function(
    library,
    child_name,
    source_scenario
) {
  delete_child_scenario(
    library = library,
    child_name = child_name,
    warn_on_failure = FALSE
  )
  
  rsyncrosim::scenario(
    ssimObject = library,
    scenario = child_name,
    sourceScenario = source_scenario
  )
}

normalise_transition_text <- function(value) {
  value <- as.character(value)
  value <- tolower(value)
  gsub("[^a-z0-9]", "", value)
}

match_transition_row <- function(
    transition_table,
    key_row,
    destination_available
) {
  source_matches <-
    normalise_transition_text(
      transition_table$StateClassIdSource
    ) ==
    normalise_transition_text(
      key_row$FROM[[1]]
    )
  
  type_matches <-
    normalise_transition_text(
      transition_table$TransitionTypeId
    ) ==
    normalise_transition_text(
      key_row$TTYPE[[1]]
    )
  
  target_destination <- key_row$TO[[1]]
  
  if (
    isTRUE(destination_available) &&
    !is.na(target_destination) &&
    nzchar(as.character(target_destination))
  ) {
    destination_matches <-
      normalise_transition_text(
        transition_table$StateClassIdDest
      ) ==
      normalise_transition_text(
        target_destination
      )
  } else {
    destination_matches <- rep(
      TRUE,
      nrow(transition_table)
    )
  }
  
  which(
    source_matches &
      type_matches &
      destination_matches
  )
}

# ----------------------------------------------------------------------------
# 5) Final-composition extraction and response calculation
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
      paste(output_name, "contains an invalid total area for one or more iterations."),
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
      state_columns = c("StateClassId"),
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
      state_columns = c("StateClassId"),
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

align_area_vectors <- function(
    evaluated_vector,
    baseline_vector
) {
  all_state_classes <- union(
    names(baseline_vector),
    names(evaluated_vector)
  )
  
  aligned_baseline <- baseline_vector[all_state_classes]
  aligned_evaluated <- evaluated_vector[all_state_classes]
  
  aligned_baseline[is.na(aligned_baseline)] <- 0
  aligned_evaluated[is.na(aligned_evaluated)] <- 0
  
  list(
    state_classes = all_state_classes,
    baseline = aligned_baseline,
    evaluated = aligned_evaluated
  )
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
  
  aligned <- align_area_vectors(
    evaluated_vector = evaluated_vector,
    baseline_vector = baseline_vector
  )
  
  global_shift <- sum(
    abs(aligned$evaluated - aligned$baseline)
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

calculate_ses_type_shift <- function(
    result_scenario,
    baseline_vector,
    final_timestep,
    state_class_pattern
) {
  evaluated_vector <- make_final_area_vector(
    result_scenario = result_scenario,
    final_timestep = final_timestep
  )
  
  aligned <- align_area_vectors(
    evaluated_vector = evaluated_vector,
    baseline_vector = baseline_vector
  )
  
  matching_state_classes <- grep(
    state_class_pattern,
    aligned$state_classes,
    value = TRUE
  )
  
  if (length(matching_state_classes) == 0L) {
    return(0)
  }
  
  ses_type_shift <- sum(
    abs(
      aligned$evaluated[matching_state_classes] -
        aligned$baseline[matching_state_classes]
    )
  )
  
  if (
    length(ses_type_shift) != 1L ||
    is.na(ses_type_shift) ||
    !is.finite(ses_type_shift) ||
    ses_type_shift < 0
  ) {
    stop(
      paste(
        "The calculated SES-type shift is invalid for pattern:",
        state_class_pattern
      ),
      call. = FALSE
    )
  }
  
  as.numeric(ses_type_shift)
}

# ----------------------------------------------------------------------------
# 6) Baseline checkpoint
# ----------------------------------------------------------------------------

baseline_checkpoint_valid <- FALSE

if (file.exists(baseline_checkpoint_path)) {
  baseline_checkpoint <- readRDS(baseline_checkpoint_path)
  
  required_checkpoint_names <- c(
    "RunSignature",
    "Summary",
    "Vector",
    "Created"
  )
  
  missing_checkpoint_names <- setdiff(
    required_checkpoint_names,
    names(baseline_checkpoint)
  )
  
  checkpoint_structure_valid <- length(missing_checkpoint_names) == 0L
  
  checkpoint_signature_valid <-
    checkpoint_structure_valid &&
    identical(
      baseline_checkpoint$RunSignature,
      run_signature
    )
  
  checkpoint_vector_valid <-
    checkpoint_structure_valid &&
    is.numeric(baseline_checkpoint$Vector) &&
    length(baseline_checkpoint$Vector) > 0L &&
    !anyNA(baseline_checkpoint$Vector) &&
    all(is.finite(baseline_checkpoint$Vector)) &&
    all(baseline_checkpoint$Vector >= 0) &&
    !is.null(names(baseline_checkpoint$Vector)) &&
    !anyDuplicated(names(baseline_checkpoint$Vector))
  
  baseline_checkpoint_valid <-
    checkpoint_structure_valid &&
    checkpoint_signature_valid &&
    checkpoint_vector_valid
  
  if (!baseline_checkpoint_valid) {
    checkpoint_problems <- character()
    
    if (!checkpoint_structure_valid) {
      checkpoint_problems <- c(
        checkpoint_problems,
        paste(
          "missing fields:",
          paste(missing_checkpoint_names, collapse = ", ")
        )
      )
    }
    
    if (
      checkpoint_structure_valid &&
      !checkpoint_signature_valid
    ) {
      checkpoint_problems <- c(
        checkpoint_problems,
        "configuration signature does not match"
      )
    }
    
    if (
      checkpoint_structure_valid &&
      !checkpoint_vector_valid
    ) {
      checkpoint_problems <- c(
        checkpoint_problems,
        "baseline response vector is invalid"
      )
    }
    
    stop(
      paste(
        "The existing baseline checkpoint is not valid for this screening configuration.",
        paste(checkpoint_problems, collapse = "; "),
        "Preserve or rename the checkpoint before creating a replacement."
      ),
      call. = FALSE
    )
  }
}

if (baseline_checkpoint_valid) {
  baseline_summary <- baseline_checkpoint$Summary
  baseline_vector <- baseline_checkpoint$Vector
  
  message(
    paste(
      ">> Loaded validated screening baseline checkpoint:",
      baseline_checkpoint_path
    )
  )
  
  message(
    paste(
      ">> Baseline checkpoint created:",
      baseline_checkpoint$Created
    )
  )
} else {
  message(">> Running screening baseline...")
  
  baseline_result <- rsyncrosim::run(
    baseline_scenario
  )
  
  baseline_summary <- extract_final_composition(
    result_scenario = baseline_result,
    final_timestep = final_timestep
  )
  
  baseline_vector <- setNames(
    baseline_summary$MeanFinalArea,
    baseline_summary$StateClassId
  )
  
  if (
    nrow(baseline_summary) == 0L ||
    !is.numeric(baseline_vector) ||
    length(baseline_vector) == 0L ||
    anyNA(baseline_vector) ||
    any(!is.finite(baseline_vector)) ||
    any(baseline_vector < 0) ||
    is.null(names(baseline_vector)) ||
    anyDuplicated(names(baseline_vector))
  ) {
    stop(
      "The newly generated baseline response is invalid.",
      call. = FALSE
    )
  }
  
  baseline_checkpoint <- list(
    RunSignature = run_signature,
    Summary = baseline_summary,
    Vector = baseline_vector,
    Created = format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S %Z"
    )
  )
  
  saveRDS(
    baseline_checkpoint,
    baseline_checkpoint_path
  )
  
  message(
    paste(
      ">> Saved validated screening baseline checkpoint:",
      baseline_checkpoint_path
    )
  )
}

# ----------------------------------------------------------------------------
# 7) Session logging
# ----------------------------------------------------------------------------

run_session_id <- paste0(
  format(Sys.time(), "%Y%m%d_%H%M%S"),
  "_pid",
  Sys.getpid()
)

write_progress <- function(message_text) {
  progress_line <- paste(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    message_text
  )
  
  cat(progress_line, "\n")
  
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
    "Screening session started | ",
    "session ID: {run_session_id} | ",
    "screening ID: {screening_id} | ",
    "job count: {syncrosim_maximum_jobs}"
  )
)

# ----------------------------------------------------------------------------
# 8) Transition table and requested work
# ----------------------------------------------------------------------------

live_transition_table <- rsyncrosim::datasheet(
  baseline_scenario,
  "stsim_Transition"
)

required_transition_columns <- c(
  "StateClassIdSource",
  "TransitionTypeId",
  "Probability"
)

missing_transition_columns <- setdiff(
  required_transition_columns,
  names(live_transition_table)
)

if (
  nrow(live_transition_table) == 0L ||
  length(missing_transition_columns) > 0L
) {
  stop(
    paste(
      "The live transition table is empty or missing required columns:",
      paste(missing_transition_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

destination_available <- "StateClassIdDest" %in% names(live_transition_table)

transition_keys <- live_transition_table %>%
  mutate(
    TransitionID = row_number()
  ) %>%
  transmute(
    TransitionID = as.integer(TransitionID),
    FROM = as.character(StateClassIdSource),
    TO = if (destination_available) {
      as.character(StateClassIdDest)
    } else {
      NA_character_
    },
    TTYPE = as.character(TransitionTypeId),
    ProbBaseline = as.numeric(Probability),
    PerturbationStatus = case_when(
      ProbBaseline == 0 ~ "Boundary probability retained at 0",
      ProbBaseline == 1 ~ "Boundary probability retained at 1",
      TRUE ~ "Odds increased by configured fraction"
    )
  )

if (
  nrow(transition_keys) != 68L ||
  !identical(
    transition_keys$TransitionID,
    seq_len(68L)
  )
) {
  stop(
    paste(
      "Expected 68 ordered transition-table rows with TransitionID values",
      "from 1 to 68, but found",
      nrow(transition_keys),
      "rows."
    ),
    call. = FALSE
  )
}

if (
  anyNA(transition_keys$FROM) ||
  anyNA(transition_keys$TTYPE) ||
  anyNA(transition_keys$ProbBaseline) ||
  any(!is.finite(transition_keys$ProbBaseline)) ||
  any(transition_keys$ProbBaseline < 0) ||
  any(transition_keys$ProbBaseline > 1)
) {
  stop(
    "The transition table contains invalid identifiers or probability values.",
    call. = FALSE
  )
}

boundary_transition_ids <- transition_keys %>%
  filter(
    ProbBaseline %in% c(0, 1)
  ) %>%
  pull(TransitionID)

expected_boundary_transition_ids <- c(
  4L, 5L, 11L, 23L, 31L, 57L,
  60L, 62L, 63L, 64L, 66L, 67L
)

if (
  !identical(
    boundary_transition_ids,
    expected_boundary_transition_ids
  )
) {
  stop(
    paste(
      "The boundary-probability rows do not match the transition table",
      "used for the reported screening analysis."
    ),
    call. = FALSE
  )
}

message(
  paste(
    ">> Boundary-probability transitions:",
    length(boundary_transition_ids)
  )
)

message(
  paste(
    ">> Boundary transition IDs:",
    paste(boundary_transition_ids, collapse = ", ")
  )
)

screening_transition_table <- transition_keys %>%
  mutate(
    ScenarioName = purrr::pmap_chr(
      list(TransitionID, FROM, TO, TTYPE),
      function(transition_id, source, destination, transition_type) {
        source_label <- make_slug(source)
        
        if (
          !is.na(destination) &&
          nzchar(destination)
        ) {
          destination_label <- make_slug(destination)
          
          paste0(
            "Screen_T",
            transition_id,
            "_",
            source_label,
            "_to_",
            destination_label,
            "_plus"
          )
        } else {
          transition_type_label <- make_slug(transition_type)
          
          paste0(
            "Screen_T",
            transition_id,
            "_",
            source_label,
            "_",
            transition_type_label,
            "_plus"
          )
        }
      }
    )
  )

if (
  anyNA(screening_transition_table$ScenarioName) ||
  anyDuplicated(screening_transition_table$ScenarioName)
) {
  stop(
    "The generated screening scenario names are missing or duplicated.",
    call. = FALSE
  )
}

# Select transitions for the current run.
if (
  !is.null(debug_transition_id) &&
  debug_transition_id > nrow(screening_transition_table)
) {
  stop(
    "debug_transition_id is outside the transition table.",
    call. = FALSE
  )
}

if (!is.null(debug_transition_id)) {
  selected_transitions <- screening_transition_table %>%
    filter(
      TransitionID == debug_transition_id
    )
} else if (!is.null(debug_first_n)) {
  selected_transitions <- screening_transition_table %>%
    slice_head(
      n = min(
        as.integer(debug_first_n),
        nrow(screening_transition_table)
      )
    )
} else {
  selected_transitions <- screening_transition_table
}

if (
  nrow(selected_transitions) == 0L ||
  anyNA(selected_transitions$TransitionID) ||
  anyDuplicated(selected_transitions$TransitionID)
) {
  stop(
    "No valid transitions were selected for screening.",
    call. = FALSE
  )
}

requested_work <- tidyr::crossing(
  TransitionID = selected_transitions$TransitionID,
  Replicate = seq_len(number_of_replicates)
) %>%
  left_join(
    selected_transitions %>%
      select(
        TransitionID,
        ScenarioName,
        ProbBaseline,
        PerturbationStatus
      ),
    by = "TransitionID"
  ) %>%
  transmute(
    BaseScenarioName = ScenarioName,
    ChildScenarioName = paste0(
      ScenarioName,
      "_",
      experiment_id,
      "_rep",
      sprintf("%02d", Replicate)
    ),
    TransitionID = as.integer(TransitionID),
    Replicate = as.integer(Replicate),
    ProbabilityBaselineExpected = as.numeric(ProbBaseline),
    PerturbationStatus = as.character(PerturbationStatus)
  ) %>%
  arrange(
    TransitionID,
    Replicate
  )

expected_work_rows <- nrow(selected_transitions) * number_of_replicates

if (nrow(requested_work) != expected_work_rows) {
  stop(
    paste(
      "The screening work table contains",
      nrow(requested_work),
      "rows, but",
      expected_work_rows,
      "were expected."
    ),
    call. = FALSE
  )
}

if (
  anyNA(requested_work$BaseScenarioName) ||
  anyNA(requested_work$ChildScenarioName) ||
  anyNA(requested_work$TransitionID) ||
  anyNA(requested_work$Replicate) ||
  anyNA(requested_work$ProbabilityBaselineExpected) ||
  anyNA(requested_work$PerturbationStatus)
) {
  stop(
    "The screening work table contains missing values.",
    call. = FALSE
  )
}

if (
  anyDuplicated(requested_work$ChildScenarioName) ||
  anyDuplicated(
    requested_work[
      c("TransitionID", "Replicate")
    ]
  )
) {
  stop(
    "The screening work table contains duplicated work-item identities.",
    call. = FALSE
  )
}

if (
  any(requested_work$ProbabilityBaselineExpected < 0) ||
  any(requested_work$ProbabilityBaselineExpected > 1) ||
  any(!is.finite(requested_work$ProbabilityBaselineExpected))
) {
  stop(
    "The screening work table contains invalid baseline probabilities.",
    call. = FALSE
  )
}

if (
  is.null(debug_transition_id) &&
  is.null(debug_first_n) &&
  number_of_replicates == 1L &&
  !identical(
    requested_work$TransitionID,
    seq_len(68L)
  )
) {
  stop(
    paste(
      "The full-screen audit failed.",
      "Expected one ordered work item for each TransitionID from 1 to 68."
    ),
    call. = FALSE
  )
}

message(
  paste(
    ">> Selected transitions:",
    nrow(selected_transitions)
  )
)

message(
  paste(
    ">> Requested screening runs:",
    nrow(requested_work)
  )
)

message(
  paste(
    ">> Transition ID range:",
    min(requested_work$TransitionID),
    "to",
    max(requested_work$TransitionID)
  )
)

print(
  requested_work,
  n = nrow(requested_work),
  width = Inf
)

# ----------------------------------------------------------------------------
# 9) Existing-result validation and resume logic
# ----------------------------------------------------------------------------

ses_shift_columns <- paste0(
  "Shift_",
  names(ses_type_patterns)
)

required_result_columns <- c(
  "BaseScenarioName",
  "ChildScenarioName",
  "TransitionID",
  "Replicate",
  "ProbabilityBaseline",
  "ProbabilityPerturbed",
  "PerturbationStatus",
  "RunSignature",
  "GlobalShift",
  ses_shift_columns
)

completed_results <- tibble::tibble()

if (file.exists(results_csv)) {
  completed_results <- readr::read_csv(
    results_csv,
    show_col_types = FALSE
  )
  
  missing_result_columns <- setdiff(
    required_result_columns,
    names(completed_results)
  )
  
  if (length(missing_result_columns) > 0L) {
    stop(
      paste(
        "The existing screening output is missing required columns:",
        paste(missing_result_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  
  completed_results <- completed_results %>%
    select(
      all_of(required_result_columns)
    )
  
  if (
    anyNA(completed_results$BaseScenarioName) ||
    anyNA(completed_results$ChildScenarioName) ||
    anyNA(completed_results$TransitionID) ||
    anyNA(completed_results$Replicate) ||
    anyNA(completed_results$PerturbationStatus)
  ) {
    stop(
      "The existing screening output contains missing work-item identifiers.",
      call. = FALSE
    )
  }
  
  if (
    anyDuplicated(completed_results$ChildScenarioName) ||
    anyDuplicated(
      completed_results[
        c("TransitionID", "Replicate")
      ]
    )
  ) {
    stop(
      "The existing screening output contains duplicated work-item identities.",
      call. = FALSE
    )
  }
  
  stored_signatures <- unique(
    completed_results$RunSignature
  )
  
  if (
    length(stored_signatures) != 1L ||
    !identical(stored_signatures, run_signature)
  ) {
    stop(
      paste(
        "The existing screening output was generated with a different",
        "configuration signature. Use a separate output namespace."
      ),
      call. = FALSE
    )
  }
  
  completed_probability_values <- as.matrix(
    completed_results[
      c(
        "ProbabilityBaseline",
        "ProbabilityPerturbed"
      )
    ]
  )
  
  if (
    anyNA(completed_probability_values) ||
    any(!is.finite(completed_probability_values)) ||
    any(completed_probability_values < 0) ||
    any(completed_probability_values > 1)
  ) {
    stop(
      "The existing screening output contains invalid probability values.",
      call. = FALSE
    )
  }
  
  completed_metric_values <- completed_results %>%
    select(
      GlobalShift,
      all_of(ses_shift_columns)
    ) %>%
    as.matrix()
  
  if (
    anyNA(completed_metric_values) ||
    any(!is.finite(completed_metric_values)) ||
    any(completed_metric_values < 0)
  ) {
    stop(
      "The existing screening output contains invalid response values.",
      call. = FALSE
    )
  }
  
  ses_type_total <- rowSums(
    completed_results[
      ses_shift_columns
    ]
  )
  
  reconciliation_tolerance <- pmax(
    1e-8,
    abs(completed_results$GlobalShift) * 1e-10
  )
  
  if (
    any(
      abs(
        ses_type_total -
        completed_results$GlobalShift
      ) > reconciliation_tolerance
    )
  ) {
    stop(
      paste(
        "The SES-type response components do not reconcile with GlobalShift",
        "in the existing screening output."
      ),
      call. = FALSE
    )
  }
  
  completed_requested <- completed_results %>%
    filter(
      ChildScenarioName %in%
        requested_work$ChildScenarioName
    )
  
  requested_identity <- requested_work %>%
    select(
      BaseScenarioName,
      ChildScenarioName,
      TransitionID,
      Replicate,
      PerturbationStatus
    )
  
  completed_identity <- completed_requested %>%
    select(
      BaseScenarioName,
      ChildScenarioName,
      TransitionID,
      Replicate,
      PerturbationStatus
    )
  
  unmatched_completed_rows <- dplyr::anti_join(
    completed_identity,
    requested_identity,
    by = c(
      "BaseScenarioName",
      "ChildScenarioName",
      "TransitionID",
      "Replicate",
      "PerturbationStatus"
    )
  )
  
  if (nrow(unmatched_completed_rows) > 0L) {
    stop(
      paste(
        "At least one completed screening result does not match",
        "the requested work table."
      ),
      call. = FALSE
    )
  }
  
  completed_probability_audit <- completed_requested %>%
    select(
      ChildScenarioName,
      ProbabilityBaseline
    ) %>%
    left_join(
      requested_work %>%
        select(
          ChildScenarioName,
          ProbabilityBaselineExpected
        ),
      by = "ChildScenarioName"
    )
  
  if (
    anyNA(
      completed_probability_audit$
      ProbabilityBaselineExpected
    ) ||
    any(
      abs(
        completed_probability_audit$ProbabilityBaseline -
        completed_probability_audit$ProbabilityBaselineExpected
      ) > 1e-12
    )
  ) {
    stop(
      paste(
        "At least one completed result contains a baseline probability",
        "that does not match the requested transition-table row."
      ),
      call. = FALSE
    )
  }
  
  interior_completed <- completed_requested %>%
    filter(
      ProbabilityBaseline > 0,
      ProbabilityBaseline < 1
    )
  
  if (
    nrow(interior_completed) > 0L &&
    any(
      interior_completed$ProbabilityPerturbed <=
      interior_completed$ProbabilityBaseline
    )
  ) {
    stop(
      paste(
        "The existing screening output contains an interior probability",
        "that was not increased."
      ),
      call. = FALSE
    )
  }
  
  boundary_completed <- completed_requested %>%
    filter(
      ProbabilityBaseline %in% c(0, 1)
    )
  
  if (
    nrow(boundary_completed) > 0L &&
    any(
      boundary_completed$ProbabilityPerturbed !=
      boundary_completed$ProbabilityBaseline
    )
  ) {
    stop(
      paste(
        "The existing screening output contains a changed",
        "boundary probability."
      ),
      call. = FALSE
    )
  }
  
  remaining_work <- requested_work %>%
    filter(
      !ChildScenarioName %in%
        completed_requested$ChildScenarioName
    )
  
  message(
    paste(
      ">> Previously completed requested runs:",
      nrow(completed_requested),
      "| Remaining:",
      nrow(remaining_work)
    )
  )
} else {
  completed_requested <- tibble::tibble()
  remaining_work <- requested_work
  
  message(
    paste(
      ">> No existing screening output found.",
      "Remaining:",
      nrow(remaining_work)
    )
  )
}

if (
  anyDuplicated(remaining_work$ChildScenarioName) ||
  anyDuplicated(
    remaining_work[
      c("TransitionID", "Replicate")
    ]
  )
) {
  stop(
    "The remaining work table contains duplicated work-item identities.",
    call. = FALSE
  )
}

if (
  nrow(completed_requested) +
  nrow(remaining_work) !=
  nrow(requested_work)
) {
  stop(
    paste(
      "Completed and remaining work do not reconcile with",
      "the requested screening work table."
    ),
    call. = FALSE
  )
}

# ----------------------------------------------------------------------------
# 10) Enabled-run audit
# ----------------------------------------------------------------------------

active_output_paths <- c(
  ResultsCSV = results_csv,
  SummaryCSV = summary_csv,
  ProgressLog = progress_log_path,
  Manifest = manifest_path,
  PlotsDirectory = plots_dir,
  BaselineCheckpoint = baseline_checkpoint_path
)

message(">> Active output paths:")
print(active_output_paths)

message(
  paste(
    ">> Baseline checkpoint exists:",
    file.exists(baseline_checkpoint_path)
  )
)

message(
  paste(
    ">> Requested work items:",
    nrow(requested_work)
  )
)

message(
  paste(
    ">> Previously completed requested items:",
    nrow(completed_requested)
  )
)

message(
  paste(
    ">> Remaining work items:",
    nrow(remaining_work)
  )
)

if (!file.exists(baseline_checkpoint_path)) {
  stop(
    "The validated baseline checkpoint is unavailable before screening execution.",
    call. = FALSE
  )
}

if (
  nrow(completed_requested) > nrow(requested_work) ||
  nrow(remaining_work) > nrow(requested_work)
) {
  stop(
    "The enabled-run work counts are internally inconsistent.",
    call. = FALSE
  )
}

if (
  nrow(completed_requested) +
  nrow(remaining_work) !=
  nrow(requested_work)
) {
  stop(
    paste(
      "Completed and remaining work do not sum to",
      "the requested screening work."
    ),
    call. = FALSE
  )
}

requested_child_names <- requested_work$ChildScenarioName

if (
  anyDuplicated(requested_child_names) ||
  anyDuplicated(remaining_work$ChildScenarioName)
) {
  stop(
    "The enabled-run audit found duplicated child-scenario names.",
    call. = FALSE
  )
}

if (
  nrow(completed_requested) > 0L &&
  length(
    intersect(
      completed_requested$ChildScenarioName,
      remaining_work$ChildScenarioName
    )
  ) > 0L
) {
  stop(
    paste(
      "At least one screening work item appears in both",
      "the completed and remaining sets."
    ),
    call. = FALSE
  )
}

message(">> Enabled-run audit passed.")


# ----------------------------------------------------------------------------
# 11) Transition execution
# ----------------------------------------------------------------------------

evaluate_screening_work_item <- function(
    work_item,
    work_index,
    total_remaining,
    completed_at_start,
    session_start_time
) {
  transition_id <- as.integer(work_item$TransitionID[[1]])
  replicate_id <- as.integer(work_item$Replicate[[1]])
  child_name <- as.character(work_item$ChildScenarioName[[1]])
  expected_probability <- as.numeric(work_item$ProbabilityBaselineExpected[[1]])
  perturbation_status <- as.character(work_item$PerturbationStatus[[1]])
  
  key_row <- screening_transition_table %>%
    filter(
      TransitionID == transition_id
    )
  
  if (nrow(key_row) != 1L) {
    stop(
      paste(
        "Expected one transition-table row for TransitionID",
        transition_id,
        "but found",
        nrow(key_row)
      ),
      call. = FALSE
    )
  }
  
  if (
    !isTRUE(
      all.equal(
        as.numeric(key_row$ProbBaseline[[1]]),
        expected_probability,
        tolerance = 1e-12
      )
    )
  ) {
    stop(
      paste(
        "The work-item baseline probability does not match",
        "TransitionID",
        transition_id,
        "in the screening transition table."
      ),
      call. = FALSE
    )
  }
  
  if (
    !identical(
      as.character(key_row$PerturbationStatus[[1]]),
      perturbation_status
    )
  ) {
    stop(
      paste(
        "The work-item perturbation status does not match",
        "TransitionID",
        transition_id,
        "in the screening transition table."
      ),
      call. = FALSE
    )
  }
  
  elapsed_minutes <- round(
    as.numeric(
      difftime(
        Sys.time(),
        session_start_time,
        units = "mins"
      )
    ),
    1
  )
  
  completed_before_run <- completed_at_start + work_index - 1L
  
  write_progress(
    glue::glue(
      "Starting screening evaluation {work_index} of {total_remaining} | ",
      "session ID: {run_session_id} | ",
      "completed overall: {completed_before_run} of {nrow(requested_work)} | ",
      "transition ID: {transition_id} | ",
      "replicate: {replicate_id} | ",
      "scenario: {child_name} | ",
      "elapsed minutes: {elapsed_minutes}"
    )
  )
  
  child_scenario <- create_fresh_child(
    library = syncrosim_library,
    child_name = child_name,
    source_scenario = baseline_scenario
  )
  
  child_exists <- TRUE
  
  on.exit(
    {
      if (
        child_exists &&
        isTRUE(delete_children)
      ) {
        deletion_succeeded <- delete_child_scenario(
          library = syncrosim_library,
          child_name = child_name,
          warn_on_failure = TRUE
        )
        
        if (deletion_succeeded) {
          write_progress(
            glue::glue(
              "Deleted child scenario: {child_name} | ",
              "session ID: {run_session_id}"
            )
          )
        }
      }
    },
    add = TRUE
  )
  
  child_transition_table <- rsyncrosim::datasheet(
    child_scenario,
    "stsim_Transition"
  )
  
  matched_rows <- match_transition_row(
    transition_table = child_transition_table,
    key_row = key_row,
    destination_available = destination_available
  )
  
  if (length(matched_rows) != 1L) {
    stop(
      paste(
        "Expected one matching transition row in child scenario",
        child_name,
        "but found",
        length(matched_rows)
      ),
      call. = FALSE
    )
  }
  
  probability_before <- as.numeric(
    child_transition_table$Probability[matched_rows]
  )
  
  if (
    length(probability_before) != 1L ||
    is.na(probability_before) ||
    !is.finite(probability_before) ||
    probability_before < 0 ||
    probability_before > 1
  ) {
    stop(
      paste(
        "TransitionID",
        transition_id,
        "has an invalid baseline probability in child scenario",
        child_name
      ),
      call. = FALSE
    )
  }
  
  if (
    !isTRUE(
      all.equal(
        probability_before,
        expected_probability,
        tolerance = 1e-12
      )
    )
  ) {
    stop(
      paste(
        "The child-scenario baseline probability does not match",
        "the requested probability for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  probability_after <- perturb_probability(
    probability = probability_before,
    fraction = perturbation_fraction
  )
  
  if (
    length(probability_after) != 1L ||
    is.na(probability_after) ||
    !is.finite(probability_after) ||
    probability_after < 0 ||
    probability_after > 1
  ) {
    stop(
      paste(
        "The perturbed probability is invalid for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  if (
    probability_before > 0 &&
    probability_before < 1 &&
    probability_after <= probability_before
  ) {
    stop(
      paste(
        "The interior probability was not increased for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  if (
    probability_before %in% c(0, 1) &&
    probability_after != probability_before
  ) {
    stop(
      paste(
        "A boundary probability changed for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  child_transition_table$Probability[matched_rows] <- probability_after
  
  rsyncrosim::saveDatasheet(
    child_scenario,
    child_transition_table,
    name = "stsim_Transition"
  )
  
  saved_transition_table <- rsyncrosim::datasheet(
    child_scenario,
    "stsim_Transition"
  )
  
  saved_rows <- match_transition_row(
    transition_table = saved_transition_table,
    key_row = key_row,
    destination_available = destination_available
  )
  
  if (
    length(saved_rows) != 1L ||
    !isTRUE(
      all.equal(
        as.numeric(saved_transition_table$Probability[saved_rows]),
        probability_after,
        tolerance = 1e-12
      )
    )
  ) {
    stop(
      paste(
        "The perturbed probability was not saved correctly for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  write_progress(
    glue::glue(
      "Prepared transition {transition_id} | ",
      "session ID: {run_session_id} | ",
      "replicate: {replicate_id} | ",
      "probability: {format(probability_before, digits = 12)} ",
      "to {format(probability_after, digits = 12)} | ",
      "status: {perturbation_status} | ",
      "scenario: {child_name}"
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
        "SyncroSim failed while running child scenario:",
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
  
  global_shift <- calculate_global_shift(
    result_scenario = child_result,
    baseline_vector = baseline_vector,
    final_timestep = final_timestep
  )
  
  ses_type_shifts <- purrr::map_dbl(
    ses_type_patterns,
    function(state_class_pattern) {
      calculate_ses_type_shift(
        result_scenario = child_result,
        baseline_vector = baseline_vector,
        final_timestep = final_timestep,
        state_class_pattern = state_class_pattern
      )
    }
  )
  
  names(ses_type_shifts) <- ses_shift_columns
  
  reconciliation_tolerance <- max(
    1e-8,
    abs(global_shift) * 1e-10
  )
  
  if (
    abs(
      sum(ses_type_shifts) -
      global_shift
    ) > reconciliation_tolerance
  ) {
    stop(
      paste(
        "The SES-type shifts do not reconcile with GlobalShift",
        "for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  result_row <- tibble::tibble(
    BaseScenarioName = as.character(work_item$BaseScenarioName[[1]]),
    ChildScenarioName = child_name,
    TransitionID = transition_id,
    Replicate = replicate_id,
    ProbabilityBaseline = probability_before,
    ProbabilityPerturbed = probability_after,
    PerturbationStatus = perturbation_status,
    RunSignature = run_signature,
    GlobalShift = global_shift
  ) %>%
    bind_cols(
      tibble::as_tibble_row(
        ses_type_shifts
      )
    )
  
  if (
    nrow(result_row) != 1L ||
    !identical(
      names(result_row),
      required_result_columns
    )
  ) {
    stop(
      paste(
        "The completed result row has an unexpected structure",
        "for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  result_metrics <- result_row %>%
    select(
      GlobalShift,
      all_of(ses_shift_columns)
    ) %>%
    as.matrix()
  
  if (
    anyNA(result_metrics) ||
    any(!is.finite(result_metrics)) ||
    any(result_metrics < 0)
  ) {
    stop(
      paste(
        "The completed result row contains invalid response values",
        "for TransitionID",
        transition_id
      ),
      call. = FALSE
    )
  }
  
  results_file_exists <- file.exists(results_csv)
  
  readr::write_csv(
    result_row,
    results_csv,
    append = results_file_exists,
    col_names = !results_file_exists
  )
  
  completed_total <- completed_at_start + work_index
  
  write_progress(
    glue::glue(
      "Completed screening evaluation {completed_total} of {nrow(requested_work)} | ",
      "session ID: {run_session_id} | ",
      "transition ID: {transition_id} | ",
      "replicate: {replicate_id} | ",
      "scenario: {child_name} | ",
      "runtime minutes: {round(runtime_minutes, 2)} | ",
      "GlobalShift: {round(global_shift, 8)}"
    )
  )
  
  result_row
}

session_start_time <- Sys.time()
completed_count_at_start <- nrow(completed_requested)
new_result_rows <- vector("list", nrow(remaining_work))

if (nrow(remaining_work) > 0L) {
  for (work_index in seq_len(nrow(remaining_work))) {
    work_item <- remaining_work[
      work_index,
      ,
      drop = FALSE
    ]
    
    new_result_rows[[work_index]] <- evaluate_screening_work_item(
      work_item = work_item,
      work_index = work_index,
      total_remaining = nrow(remaining_work),
      completed_at_start = completed_count_at_start,
      session_start_time = session_start_time
    )
  }
}

new_results <- if (length(new_result_rows) > 0L) {
  bind_rows(new_result_rows)
} else {
  tibble::tibble()
}

results <- bind_rows(
  completed_requested,
  new_results
) %>%
  arrange(
    TransitionID,
    Replicate
  )

# ----------------------------------------------------------------------------
# 12) Completed-result validation
# ----------------------------------------------------------------------------

message(
  glue::glue(
    ">> Screening results available: ",
    "{nrow(results)} of {nrow(requested_work)}"
  )
)

if (nrow(results) != nrow(requested_work)) {
  stop(
    paste(
      "The transition loop ended without all requested",
      "screening results being available.",
      "Summary generation has been stopped."
    ),
    call. = FALSE
  )
}

if (
  !identical(
    names(results),
    required_result_columns
  )
) {
  stop(
    "The completed screening result set has unexpected columns.",
    call. = FALSE
  )
}

if (
  anyNA(results$BaseScenarioName) ||
  anyNA(results$ChildScenarioName) ||
  anyNA(results$TransitionID) ||
  anyNA(results$Replicate) ||
  anyNA(results$PerturbationStatus) ||
  anyNA(results$RunSignature)
) {
  stop(
    "The completed screening result set contains missing identifiers.",
    call. = FALSE
  )
}

if (
  anyDuplicated(results$ChildScenarioName) ||
  anyDuplicated(
    results[
      c("TransitionID", "Replicate")
    ]
  )
) {
  stop(
    paste(
      "The completed screening result set contains",
      "duplicated work-item identities."
    ),
    call. = FALSE
  )
}

if (
  !setequal(
    results$ChildScenarioName,
    requested_work$ChildScenarioName
  )
) {
  stop(
    paste(
      "The completed result set does not match",
      "the requested screening work table."
    ),
    call. = FALSE
  )
}

result_identity <- results %>%
  select(
    BaseScenarioName,
    ChildScenarioName,
    TransitionID,
    Replicate,
    PerturbationStatus
  )

requested_identity <- requested_work %>%
  select(
    BaseScenarioName,
    ChildScenarioName,
    TransitionID,
    Replicate,
    PerturbationStatus
  )

if (
  nrow(
    anti_join(
      result_identity,
      requested_identity,
      by = names(result_identity)
    )
  ) > 0L ||
  nrow(
    anti_join(
      requested_identity,
      result_identity,
      by = names(requested_identity)
    )
  ) > 0L
) {
  stop(
    paste(
      "The completed result identities do not match",
      "the requested screening identities."
    ),
    call. = FALSE
  )
}

stored_signatures <- unique(results$RunSignature)

if (
  length(stored_signatures) != 1L ||
  !identical(
    stored_signatures,
    run_signature
  )
) {
  stop(
    paste(
      "The completed screening results contain",
      "an inconsistent configuration signature."
    ),
    call. = FALSE
  )
}

result_probability_values <- as.matrix(
  results[
    c(
      "ProbabilityBaseline",
      "ProbabilityPerturbed"
    )
  ]
)

if (
  anyNA(result_probability_values) ||
  any(!is.finite(result_probability_values)) ||
  any(result_probability_values < 0) ||
  any(result_probability_values > 1)
) {
  stop(
    paste(
      "The completed screening result set contains",
      "invalid probability values."
    ),
    call. = FALSE
  )
}

probability_audit <- results %>%
  select(
    ChildScenarioName,
    ProbabilityBaseline
  ) %>%
  left_join(
    requested_work %>%
      select(
        ChildScenarioName,
        ProbabilityBaselineExpected
      ),
    by = "ChildScenarioName"
  )

if (
  anyNA(
    probability_audit$
    ProbabilityBaselineExpected
  ) ||
  any(
    abs(
      probability_audit$ProbabilityBaseline -
      probability_audit$ProbabilityBaselineExpected
    ) > 1e-12
  )
) {
  stop(
    paste(
      "At least one completed result contains a baseline",
      "probability inconsistent with the requested work table."
    ),
    call. = FALSE
  )
}

interior_results <- results %>%
  filter(
    ProbabilityBaseline > 0,
    ProbabilityBaseline < 1
  )

if (
  nrow(interior_results) > 0L &&
  any(
    interior_results$ProbabilityPerturbed <=
    interior_results$ProbabilityBaseline
  )
) {
  stop(
    paste(
      "The completed result set contains an interior",
      "probability that was not increased."
    ),
    call. = FALSE
  )
}

boundary_results <- results %>%
  filter(
    ProbabilityBaseline %in% c(0, 1)
  )

if (
  nrow(boundary_results) > 0L &&
  any(
    boundary_results$ProbabilityPerturbed !=
    boundary_results$ProbabilityBaseline
  )
) {
  stop(
    paste(
      "The completed result set contains a changed",
      "boundary probability."
    ),
    call. = FALSE
  )
}

result_metric_values <- results %>%
  select(
    GlobalShift,
    all_of(ses_shift_columns)
  ) %>%
  as.matrix()

if (
  anyNA(result_metric_values) ||
  any(!is.finite(result_metric_values)) ||
  any(result_metric_values < 0)
) {
  stop(
    paste(
      "The completed screening result set contains",
      "invalid response values."
    ),
    call. = FALSE
  )
}

ses_type_total <- rowSums(
  results[
    ses_shift_columns
  ]
)

reconciliation_tolerance <- pmax(
  1e-8,
  abs(results$GlobalShift) * 1e-10
)

if (
  any(
    abs(
      ses_type_total -
      results$GlobalShift
    ) > reconciliation_tolerance
  )
) {
  stop(
    paste(
      "The completed SES-type response components",
      "do not reconcile with GlobalShift."
    ),
    call. = FALSE
  )
}

results <- results %>%
  arrange(
    TransitionID,
    Replicate
  )

print(
  results,
  n = nrow(results),
  width = Inf
)

# ----------------------------------------------------------------------------
# 13) Provisional screening summary and plots
# ----------------------------------------------------------------------------

screening_results <- readr::read_csv(
  results_csv,
  show_col_types = FALSE
) %>%
  filter(
    ChildScenarioName %in%
      requested_work$ChildScenarioName
  ) %>%
  arrange(
    TransitionID,
    Replicate
  )

if (nrow(screening_results) != nrow(requested_work)) {
  stop(
    paste(
      "The screening results file contains",
      nrow(screening_results),
      "requested rows, but",
      nrow(requested_work),
      "were expected."
    ),
    call. = FALSE
  )
}

if (
  anyDuplicated(screening_results$ChildScenarioName) ||
  anyDuplicated(
    screening_results[
      c("TransitionID", "Replicate")
    ]
  )
) {
  stop(
    "The screening results contain duplicated work-item identities.",
    call. = FALSE
  )
}

summary_lookup <- screening_transition_table %>%
  transmute(
    TransitionID,
    FROM,
    TO,
    TTYPE,
    ProbabilityBaselineExpected = ProbBaseline,
    PerturbationStatusExpected = PerturbationStatus
  )

screening_summary <- screening_results %>%
  left_join(
    summary_lookup,
    by = "TransitionID"
  )

if (
  anyNA(screening_summary$ProbabilityBaselineExpected) ||
  anyNA(screening_summary$PerturbationStatusExpected)
) {
  stop(
    paste(
      "At least one screening result could not be matched",
      "to the live transition table."
    ),
    call. = FALSE
  )
}

if (
  any(
    abs(
      screening_summary$ProbabilityBaseline -
      screening_summary$ProbabilityBaselineExpected
    ) > 1e-12
  )
) {
  stop(
    paste(
      "At least one screening result has a baseline probability",
      "that is inconsistent with the live transition table."
    ),
    call. = FALSE
  )
}

if (
  any(
    screening_summary$PerturbationStatus !=
    screening_summary$PerturbationStatusExpected
  )
) {
  stop(
    paste(
      "At least one screening result has a perturbation status",
      "that is inconsistent with the live transition table."
    ),
    call. = FALSE
  )
}

screening_summary <- screening_summary %>%
  transmute(
    TransitionID,
    FROM,
    TO,
    TTYPE,
    Replicate,
    ProbabilityBaseline,
    ProbabilityPerturbed,
    PerturbationStatus,
    IsBoundaryProbability = ProbabilityBaseline %in% c(0, 1),
    GlobalShift,
    across(
      all_of(ses_shift_columns)
    )
  )

# Rank only transitions whose probabilities were actually perturbed.
# Boundary-probability runs are unchanged controls and are not sensitivity
# estimates.
perturbed_ranks <- screening_summary %>%
  filter(
    !IsBoundaryProbability
  ) %>%
  mutate(
    ProvisionalGlobalRank = min_rank(
      desc(GlobalShift)
    )
  ) %>%
  select(
    TransitionID,
    Replicate,
    ProvisionalGlobalRank
  )

screening_summary <- screening_summary %>%
  left_join(
    perturbed_ranks,
    by = c(
      "TransitionID",
      "Replicate"
    )
  ) %>%
  select(
    TransitionID,
    FROM,
    TO,
    TTYPE,
    Replicate,
    ProbabilityBaseline,
    ProbabilityPerturbed,
    PerturbationStatus,
    IsBoundaryProbability,
    GlobalShift,
    all_of(ses_shift_columns),
    ProvisionalGlobalRank
  ) %>%
  arrange(
    IsBoundaryProbability,
    ProvisionalGlobalRank,
    TransitionID,
    Replicate
  )

readr::write_csv(
  screening_summary,
  summary_csv
)

message(
  paste(
    ">> Wrote provisional screening summary:",
    summary_csv
  )
)

print(
  screening_summary,
  n = nrow(screening_summary),
  width = Inf
)

plot_data <- screening_summary %>%
  mutate(
    TransitionLabel = paste0(
      "T",
      TransitionID,
      ": ",
      FROM,
      " to ",
      TO
    ),
    RunType = if_else(
      IsBoundaryProbability,
      "Unchanged boundary control",
      "Perturbed transition"
    )
  )

# Distribution of screening responses, distinguishing perturbed transitions
# from unchanged boundary controls.
distribution_plot <- ggplot(
  plot_data,
  aes(
    x = GlobalShift,
    fill = RunType
  )
) +
  geom_histogram(
    bins = 30,
    position = "identity",
    alpha = 0.65
  ) +
  scale_fill_manual(
    values = c(
      "Perturbed transition" = "#2C6E9B",
      "Unchanged boundary control" = "#999999"
    )
  ) +
  labs(
    title = "Distribution of provisional screening responses",
    x = "GlobalShift",
    y = "Transition count",
    fill = NULL
  ) +
  theme_minimal(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom"
  )

ggsave(
  filename = file.path(
    plots_dir,
    paste0(
      "global_shift_distribution_",
      screening_id,
      ".png"
    )
  ),
  plot = distribution_plot,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)

number_to_plot <- min(
  25L,
  sum(!plot_data$IsBoundaryProbability)
)

top_transition_plot <- plot_data %>%
  filter(
    !IsBoundaryProbability
  ) %>%
  slice_min(
    order_by = ProvisionalGlobalRank,
    n = number_to_plot,
    with_ties = FALSE
  ) %>%
  ggplot(
    aes(
      x = forcats::fct_reorder(
        TransitionLabel,
        GlobalShift
      ),
      y = GlobalShift
    )
  ) +
  geom_col(
    fill = "#D97706"
  ) +
  coord_flip() +
  labs(
    title = "Top provisional transition responses",
    subtitle = "Unchanged boundary controls excluded",
    x = "Transition",
    y = "GlobalShift"
  ) +
  theme_minimal(
    base_size = 12
  )

ggsave(
  filename = file.path(
    plots_dir,
    paste0(
      "top_transitions_",
      screening_id,
      ".png"
    )
  ),
  plot = top_transition_plot,
  width = 11,
  height = 9,
  dpi = 300,
  bg = "white"
)

ses_type_long <- screening_summary %>%
  filter(
    !IsBoundaryProbability
  ) %>%
  select(
    TransitionID,
    all_of(ses_shift_columns)
  ) %>%
  pivot_longer(
    cols = all_of(ses_shift_columns),
    names_to = "SESType",
    values_to = "Shift"
  ) %>%
  mutate(
    SESType = stringr::str_remove(
      SESType,
      "^Shift_"
    )
  )

ses_type_plot <- ggplot(
  ses_type_long,
  aes(
    x = factor(TransitionID),
    y = Shift,
    fill = SESType
  )
) +
  geom_col() +
  labs(
    title = "SES-type contributions to provisional screening responses",
    subtitle = "Unchanged boundary controls excluded",
    x = "Transition ID",
    y = "SES-type contribution to GlobalShift",
    fill = "SES type"
  ) +
  theme_minimal(
    base_size = 12
  ) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

ggsave(
  filename = file.path(
    plots_dir,
    paste0(
      "ses_type_shifts_",
      screening_id,
      ".png"
    )
  ),
  plot = ses_type_plot,
  width = 15,
  height = 8,
  dpi = 300,
  bg = "white"
)

# ----------------------------------------------------------------------------
# 14) Reproducibility manifest
# ----------------------------------------------------------------------------

manifest_lines <- c(
  "Analysis type: full transition-probability screening",
  "Screening stage: initial one-at-a-time screen",
  paste0("Screening ID: ", screening_id),
  paste0("Experiment ID: ", experiment_id),
  paste0("Library: ", lib_path),
  paste0("Baseline scenario: ", baseline_name),
  paste0("Baseline checkpoint: ", baseline_checkpoint_path),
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
  paste0(
    "ST-Sim RandomSeed field set by this script: FALSE",
  ),
  paste0(
    "Legacy signature seed token: ",
    legacy_signature_seed_token,
    " (retained for checkpoint and result compatibility only)"
  ),
  paste0(
    "Transition-table rows selected: ",
    nrow(selected_transitions)
  ),
  paste0(
    "Planned replicates per transition: ",
    number_of_replicates
  ),
  paste0(
    "Requested screening evaluations: ",
    nrow(requested_work)
  ),
  paste0(
    "Completed screening evaluations: ",
    nrow(screening_results)
  ),
  paste0(
    "Interior-probability perturbation: +",
    perturbation_fraction * 100,
    "% on the odds scale"
  ),
  "Boundary probabilities retained unchanged: TRUE",
  paste0(
    "Boundary transition IDs: ",
    paste(boundary_transition_ids, collapse = ", ")
  ),
  paste0(
    "Boundary transition count: ",
    length(boundary_transition_ids)
  ),
  "Response metric: L1 distance in mean final state-class area",
  paste0(
    "Metric version: ",
    metric_version
  ),
  paste0(
    "Results CSV: ",
    results_csv
  ),
  paste0(
    "Provisional summary CSV: ",
    summary_csv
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
    "SES-type response components: ",
    paste(names(ses_type_patterns), collapse = ", ")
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
    "SyncroSim maximum multiprocessing jobs: ",
    syncrosim_maximum_jobs
  ),
  paste0(
    "Configuration signature: ",
    run_signature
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
    "Static audit only: ",
    static_audit_only
  ),
  paste0(
    "Morris shortlist generated: FALSE"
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
        "stringr",
        "forcats"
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
    ">> Wrote screening manifest:",
    manifest_path
  )
)

# ----------------------------------------------------------------------------
# 15) Console summary
# ----------------------------------------------------------------------------

write_progress(
  glue::glue(
    "Screening session completed | ",
    "session ID: {run_session_id} | ",
    "screening ID: {screening_id} | ",
    "results available: {nrow(screening_results)} of {nrow(requested_work)}"
  )
)

cat(
  paste0(
    "\n=== Transition screening complete ===\n",
    "Screening ID: ", screening_id, "\n",
    "Transitions completed: ",
    length(unique(screening_results$TransitionID)),
    " of ",
    nrow(selected_transitions),
    "\n",
    "Result rows available: ",
    nrow(screening_results),
    " of ",
    nrow(requested_work),
    "\n",
    "Boundary-probability transitions: ",
    length(boundary_transition_ids),
    "\n",
    "Results CSV: ", results_csv, "\n",
    "Provisional summary CSV: ", summary_csv, "\n",
    "Progress log: ", progress_log_path, "\n",
    "Plots: ", plots_dir, "\n",
    "Manifest: ", manifest_path, "\n",
    "Morris shortlist generated: FALSE\n"
  )
)

# End of script
