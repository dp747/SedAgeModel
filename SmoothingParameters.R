#==================== SMOOTHING PARAMETER SWEEP (L-CURVE) =====================
library(parallel)
library(splines2)
library(nnls)

# Usage: Rscript sweep.R <input_dir> <output_dir> <datatype_params> <hiatus_depths>
#                        <sweep_grid> <n_iter> <seed>
# datatype_params: required csv file (full or relative path), the same file used
#   by the age/depth model script (columns: datatype, age_err, ...)
# hiatus_depths: optional csv file (enter "none" to skip)
# sweep_grid: required csv file with columns parameter, min, max, by and one row
#   each for lambda_penalty, knots_per_ma and pts_per_knot
# n_iter: bootstrap iterations per parameter combination (blank for default)
# seed: integer; if blank, a random seed is used
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(i, prompt) {
  if (length(args) >= i) args[i] else readline(prompt)
}

resolve_file <- function(x, required = TRUE, label = "File") {
  x <- trimws(x)
  if (!nzchar(x) || tolower(x) == "none") {
    if (required) stop(label, " must be specified.")
    return(NULL)
  }
  if (!file.exists(x)) stop(label, " does not exist: ", x)
  normalizePath(x)
}

if (length(args) >= 1) {
  input_dir <- args[1]
} else {
  input_dir <- readline("Input directory (containing data files): ")
}
if (length(args) >= 2) {
  output_dir <- args[2]
} else {
  output_dir <- readline("Output directory: ")
}

if (!nzchar(input_dir) || !dir.exists(input_dir))
  stop("Input directory does not exist: ", input_dir)
if (!nzchar(output_dir))
  stop("No output directory specified.")

# Input files 
datatype_file <- resolve_file(get_arg(3, "Datatype parameters csv (datatype, age_err, ...): "),
                              TRUE, "Datatype parameters file")
hiatus_file   <- resolve_file(get_arg(4, "Hiatus depths csv (blank/'none' to skip): "),
                              FALSE, "Hiatus depths file")
grid_file     <- resolve_file(get_arg(5, "Sweep grid csv (parameter, min, max, by): "),
                              TRUE, "Sweep grid file")

default_n_iter <- 200
n_iter <- suppressWarnings(as.integer(get_arg(6, paste0("Iterations per combination [",
                                                        default_n_iter, "]: "))))
if (length(n_iter) == 0 || is.na(n_iter)) n_iter <- default_n_iter

# Random seed. L'Ecuyer-CMRG is required for reproducible parallel streams
RNGkind("L'Ecuyer-CMRG")
seed <- suppressWarnings(as.integer(get_arg(7, "Random seed (blank for random): ")))
if (length(seed) == 0 || is.na(seed)) seed <- sample.int(.Machine$integer.max, 1)
set.seed(seed)
cat("Random seed:", seed, "\n")

input_dir <- normalizePath(input_dir)
output_dir <- normalizePath(output_dir, mustWork = FALSE)
setwd(input_dir)
if (!dir.exists(output_dir))
  dir.create(output_dir, recursive = TRUE)

n_cores <- max(1, detectCores() - 1)

# This script will sweep smoothing parameters using all data available in the
# working directory. Data in the working directory must follow this naming scheme:

# SITENAME_DATATYPE.csv            (Age/Depth or age_ma/ccsfa_m columns)
# SITENAME_DATATYPE_depthlimit.csv (Depth_lower, Depth_upper; same row order)
# SITENAME_DATATYPE_agebound.csv   (Age_lower, Age_upper; same row order)

# SITENAME is the text before the first underscore. DATATYPE can be anything
# listed in the datatype parameters csv; files whose DATATYPE is not listed
# there are ignored. The datatype parameters csv has one row per datatype with
# columns: datatype, age_err (leave blank if the datatype has an agebound file or
# is not to be perturbed). Any other columns (e.g. plotting styles) are ignored.

#------------------------------ DATA LOADING ----------------------------------

# Split file names into site, datatype and role (data / depthlimit / agebound)

parse_data_files <- function(files) {
  base <- sub("\\.csv$", "", files)
  keep <- grepl("_", base)
  files <- files[keep]
  base <- base[keep]
  site <- sub("_.*", "", base)
  rest <- sub("^[^_]*_", "", base)
  role <- ifelse(grepl("_depthlimit$", rest), "depthlimit",
                 ifelse(grepl("_agebound$", rest), "agebound", "data"))
  datatype <- sub("_(depthlimit|agebound)$", "", rest)
  data.frame(file = files, site = site, datatype = datatype, role = role,
             stringsAsFactors = FALSE)
}

# Get site names (text before first underscore) for files for which the datatype is
# listed in the datatype parameters

get_site_names <- function(path, dtype_params) {
  files <- list.files(path, pattern = "\\.csv$", full.names = FALSE)
  parsed <- parse_data_files(files)
  parsed <- parsed[parsed$datatype %in% dtype_params$Datatype, , drop = FALSE]
  unique(parsed$site)
}

safe_read_csv <- function(f) {
  if (!file.exists(f)) return(NULL)
  d <- try(read.csv(f), silent = TRUE)
  if (inherits(d, "try-error")) NULL else d
}

# Load datatype parameters (age_err for each datatype)

load_datatype_parameters <- function(file) {
  
  df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- tolower(trimws(names(df)))
  
  if (!all(c("datatype", "age_err") %in% names(df)))
    stop(basename(file), " must contain datatype and age_err columns.")
  
  data.frame(
    Datatype = trimws(as.character(df$datatype)),
    age_err = suppressWarnings(as.numeric(df$age_err)),
    stringsAsFactors = FALSE
  )
}

# Load the sweep grid (min, max, by for each swept parameter)

load_sweep_grid <- function(file) {
  
  df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- tolower(trimws(names(df)))
  
  if (!all(c("parameter", "min", "max", "by") %in% names(df)))
    stop(basename(file), " must contain parameter, min, max, by columns.")
  
  df$parameter <- trimws(df$parameter)
  needed <- c("lambda_penalty", "knots_per_ma", "pts_per_knot")
  
  if (!all(needed %in% df$parameter))
    stop(basename(file), " must contain a row for each of: ",
         paste(needed, collapse = ", "))
  
  make_seq <- function(p) {
    r <- df[df$parameter == p, , drop = FALSE][1, ]
    seq(r$min, r$max, by = r$by)
  }
  
  list(lambda_grid = make_seq("lambda_penalty"),
       kpm_grid    = make_seq("knots_per_ma"),
       ppk_grid    = make_seq("pts_per_knot"))
}

load_hiatus_depths <- function(file = NULL) {
  
  if (is.null(file)) return(NULL)
  
  if (!file.exists(file)) return(NULL)
  
  df <- read.csv(file, stringsAsFactors = FALSE)
  
  names(df) <- c("Site", "Hiatus_Depth")
  
  df$Site <- as.character(df$Site)
  
  return(df)
}

# Standardize column names 

standardize_columns <- function(df) {
  names(df) <- tolower(names(df))
  
  # Create standardized columns if alternative names exist
  if ("ccsfa_m" %in% names(df))
    df$depth <- df$ccsfa_m
  
  if ("age_ma" %in% names(df))
    df$age <- df$age_ma
  
  # Ensure required columns exist
  if (!all(c("age", "depth") %in% names(df))) {
    stop("Data must contain Age/Depth or age_ma/ccsfa_m columns")
  }
  
  # Return consistently capitalised
  df_out <- df[, c("age", "depth")]
  names(df_out) <- c("Age", "Depth")
  
  return(df_out)
}

# Build dataframes from available csvs

build_data_list <- function(site, path = ".", dtype_params) {
  
  # Detect files for this site from the naming scheme
  files <- list.files(path, pattern = "\\.csv$", full.names = FALSE)
  parsed <- parse_data_files(files)
  parsed <- parsed[parsed$site == site &
                     parsed$datatype %in% dtype_params$Datatype, , drop = FALSE]
  
  data_list <- list()
  
  for (dt in unique(parsed$datatype)) {
    
    sub_p <- parsed[parsed$datatype == dt, , drop = FALSE]
    
    data_file <- sub_p$file[sub_p$role == "data"]
    dl_file   <- sub_p$file[sub_p$role == "depthlimit"]
    ab_file   <- sub_p$file[sub_p$role == "agebound"]
    
    if (length(data_file) == 0) next
    
    df <- safe_read_csv(file.path(path, data_file[1]))
    if (is.null(df)) next
    df <- standardize_columns(df)
    
    dl <- if (length(dl_file) > 0) safe_read_csv(file.path(path, dl_file[1])) else NULL
    ab <- if (length(ab_file) > 0) safe_read_csv(file.path(path, ab_file[1])) else NULL
    
    if (!is.null(ab)) {
      stopifnot(nrow(ab) == nrow(df),
                all(c("Age_lower", "Age_upper") %in% names(ab)))
    }
    
    sd_val <- dtype_params$age_err[match(dt, dtype_params$Datatype)]
    
    data_list[[dt]] <- list(
      data         = df,
      age_err      = if (!is.null(ab) || is.na(sd_val)) NULL else sd_val,  # bounds override err
      age_bounds   = ab,
      depth_bounds = dl
    )
  }
  data_list
}

get_hiatus_depth <- function(site, hiatus_table) {
  if (is.null(hiatus_table)) return(NULL)
  v <- hiatus_table$Hiatus_Depth[hiatus_table$Site == site]
  if (length(v) == 0 || is.na(v[1])) NULL else v[1]
}

#------------------------------ BOOTSTRAP DATA --------------------------------
# perturb_ages keeps datums in stratigraphic order
perturb_ages <- function(age, depth, age_err = NULL, age_bounds = NULL,
                         method = c("reject", "sort"), max_tries = 200) {
  method <- match.arg(method)
  n <- length(age)
  if (is.null(age_err) && is.null(age_bounds)) return(age)
  
  draw <- function() {
    if (!is.null(age_bounds))
      return(runif(n, age_bounds$Age_lower, age_bounds$Age_upper))
    sd_vec <- rep_len(age_err, n)
    age + runif(n, -sd_vec, sd_vec)
  }
  
  ord <- order(depth)                       
  is_ok <- function(a) !is.unsorted(a[ord]) 
  
  if (method == "reject") {
    for (t in seq_len(max_tries)) {
      a <- draw()
      if (is_ok(a)) return(a)
    }
  } else {
    a <- draw()
  }
  
  out <- numeric(n)
  out[ord] <- sort(a)
  out
}

jitter_dataset <- function(d, idx = NULL) {
  df  <- d$data
  db  <- d$depth_bounds
  ab  <- d$age_bounds
  asd <- d$age_err
  if (!is.null(idx)) {
    df <- df[idx, , drop = FALSE]
    if (!is.null(db)) db <- db[idx, , drop = FALSE]
    if (!is.null(ab)) ab <- ab[idx, , drop = FALSE]
    if (length(asd) > 1) asd <- asd[idx]
  }
  if (nrow(df) == 0) return(NULL)
  
  # depth first, so the age ordering uses the perturbed depths
  if (!is.null(db) && nrow(db) == nrow(df)) {
    df$Depth <- runif(nrow(df), db$Depth_lower, db$Depth_upper)
  }
  df$Age <- perturb_ages(df$Age, df$Depth, asd, ab)
  df[, c("Age", "Depth")]
}

# Returns list of segments (one for no hiatus, two for hiatus)
make_clone <- function(data_list, hiatus_depth = NULL) {
  if (is.null(hiatus_depth)) {
    dfs <- lapply(data_list, jitter_dataset)
    df  <- rbind(data.frame(Age = 0, Depth = 0), do.call(rbind, dfs))
    df  <- df[is.finite(df$Age) & is.finite(df$Depth), ]
    return(list(list(df = df, is_lower = FALSE)))
  }
  up <- do.call(rbind, Filter(Negate(is.null), lapply(data_list, function(d)
    jitter_dataset(d, d$data$Depth <= hiatus_depth))))
  lo <- do.call(rbind, Filter(Negate(is.null), lapply(data_list, function(d)
    jitter_dataset(d, d$data$Depth >  hiatus_depth))))
  if (is.null(up) || is.null(lo) || nrow(up) < 2 || nrow(lo) < 2) return(NULL)
  
  # Soft anchors (stochastic, as in main script)
  a_up <- runif(1, max(up$Age), max(up$Age, min(lo$Age)) + 1e-6)
  a_lo <- runif(1, a_up, max(a_up, min(lo$Age)) + 1e-6)
  up <- rbind(up, data.frame(Age = a_up, Depth = hiatus_depth))
  lo <- rbind(lo, data.frame(Age = a_lo, Depth = hiatus_depth))
  list(list(df = up, is_lower = FALSE), list(df = lo, is_lower = TRUE))
}

#------------------------------- SPLINE FIT -----------------------------------
build_penalty_matrix <- function(n_coef) {
  D <- matrix(0, n_coef - 2, n_coef)
  for (i in seq_len(n_coef - 2)) D[i, i:(i + 2)] <- c(1, -2, 1)
  D
}

# Returns c(sum sq residual, sum sq roughness, n_obs) or NULL
fit_norms <- function(df, lambda_pen, kpm, ppk, max_age_global, is_lower = FALSE) {
  min_age  <- floor(min(df$Age))
  max_age  <- ceiling(max(df$Age))
  n_points <- nrow(df)
  
  knot_number <- min(ceiling((max_age - min_age) * kpm), ceiling(n_points / ppk))
  knots_use <- quantile(df$Age, probs = seq(0, 1, length.out = knot_number + 2))[-c(1, knot_number + 2)]
  if (is_lower && length(knots_use) > 0 && min(knots_use) > min_age)
    knots_use <- c(min_age, knots_use)
  knots_use <- sort(unique(as.numeric(knots_use)))
  
  bk <- c(0, max_age_global + 0.5)
  knots_use <- knots_use[knots_use > bk[1] & knots_use < bk[2]]
  
  basis <- try(splines2::iSpline(df$Age, knots = knots_use, degree = 3,
                                 Boundary.knots = bk), silent = TRUE)
  if (inherits(basis, "try-error") || ncol(basis) < 3) return(NULL)
  
  D     <- build_penalty_matrix(ncol(basis))
  B_aug <- rbind(basis, sqrt(lambda_pen) * D)
  y_aug <- c(df$Depth, rep(0, nrow(D)))
  fit   <- try(nnls::nnls(B_aug, y_aug), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  
  cf    <- coef(fit)
  resid <- df$Depth - as.vector(basis %*% cf)
  
  # Function-space roughness: integral of (d2 depth / d age2)^2 on a fixed grid
  dx   <- 0.01
  grid <- seq(min(df$Age), max(df$Age), by = dx)
  if (length(grid) < 5) return(NULL)
  Bg   <- splines2::iSpline(grid, knots = knots_use, degree = 3, Boundary.knots = bk)
  zhat <- as.vector(Bg %*% cf)
  d2   <- diff(zhat, differences = 2) / dx^2
  rough_sq <- sum(d2^2) * dx
  
  c(sum(resid^2), rough_sq, n_points)
}

#------------------------- BOOTSTRAP EVALUATION --------------------------------
eval_combo <- function(lambda_pen, kpm, ppk, data_list, hiatus_depth,
                       max_age_global, n_iter) {
  res <- matrix(NA_real_, n_iter, 2)
  for (i in seq_len(n_iter)) {
    segs <- make_clone(data_list, hiatus_depth)
    if (is.null(segs)) next
    out <- lapply(segs, function(s)
      fit_norms(s$df, lambda_pen, kpm, ppk, max_age_global, s$is_lower))
    if (any(sapply(out, is.null))) next
    ss_res <- sum(sapply(out, `[`, 1))
    ss_sol <- sum(sapply(out, `[`, 2))
    res[i, ] <- c(log10(sqrt(ss_res) + 1e-12), log10(sqrt(ss_sol) + 1e-12))
  }
  ok <- complete.cases(res)
  data.frame(lambda_penalty = lambda_pen, knots_per_ma = kpm, pts_per_knot = ppk,
             log_res_norm = if (any(ok)) mean(res[ok, 1]) else NA,
             log_sol_norm = if (any(ok)) mean(res[ok, 2]) else NA,
             n_valid = sum(ok))
}

#---------------------------- DISTANCE TO BEST ---------------------------------
find_utopia <- function(res) {
  res <- res[is.finite(res$log_res_norm) & is.finite(res$log_sol_norm), ]
  rng <- function(v) if (diff(range(v)) == 0) rep(0, length(v)) else (v - min(v)) / diff(range(v))
  res$x <- rng(res$log_res_norm)
  res$y <- rng(res$log_sol_norm)
  res$utopia_dist <- sqrt(res$x^2 + res$y^2)
  res
}

#------------------------------- MAIN ------------------------------------------
dtype_params <- load_datatype_parameters(datatype_file)
hiatus_table <- load_hiatus_depths(hiatus_file)
grid <- load_sweep_grid(grid_file)

sites <- get_site_names(".", dtype_params)
combos <- expand.grid(lambda_penalty = grid$lambda_grid, knots_per_ma = grid$kpm_grid,
                      pts_per_knot = grid$ppk_grid)

summary_lines <- character()
utopia_rows <- list()

for (site in sites) {
  cat("\n=== Site:", site, "===\n")
  data_list <- build_data_list(site, ".", dtype_params)
  if (length(data_list) == 0) next
  hiatus_depth   <- get_hiatus_depth(site, hiatus_table)
  all_ages       <- unlist(lapply(data_list, function(d) d$data$Age))
  max_age_global <- ceiling(max(all_ages) * 10) / 10
  
  out <- mclapply(seq_len(nrow(combos)), function(j)
    eval_combo(combos$lambda_penalty[j], combos$knots_per_ma[j], combos$pts_per_knot[j],
               data_list, hiatus_depth, max_age_global, n_iter),
    mc.cores = n_cores, mc.set.seed = TRUE, mc.preschedule = FALSE)
  res <- find_utopia(do.call(rbind, out))
  
  # Long table
  write.csv(res, file.path(output_dir, paste0(site, "_sweep_results.csv")), row.names = FALSE)
  
  # Matrix: rows = lambda_penalty, cols = knots_per_ma x pts_per_knot; values = utopia distance (lower = better)
  res$col <- paste0("k", res$knots_per_ma, "_p", res$pts_per_knot)
  score_mat <- with(res, tapply(utopia_dist, list(lambda_penalty, col), mean))
  write.csv(score_mat, file.path(output_dir, paste0(site, "_score_matrix.csv")))
  
  util <- res[which.min(res$utopia_dist), ]
  utopia_rows[[site]] <- data.frame(
    Site           = site,
    lambda_penalty = util$lambda_penalty,
    `knots/Ma`     = util$knots_per_ma,
    `pts/knot`     = util$pts_per_knot,
    check.names    = FALSE
  )
  line <- sprintf("%s: utopia-nearest lambda_penalty=%.1f, knots/Ma=%d, pts/knot=%d",
                  site, util$lambda_penalty, util$knots_per_ma, util$pts_per_knot)
  cat(line, "\n")
  summary_lines <- c(summary_lines, line)
}

writeLines(summary_lines, file.path(output_dir, "best_parameters_summary.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n")
utopia_df <- do.call(rbind, utopia_rows)
write.csv(utopia_df, file.path(output_dir, "smoothing_parameters.csv"),
          row.names = FALSE)