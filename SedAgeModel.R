#======================== RUN BOOTSTRAP AGE/DEPTH MODELS =======================
library(parallel)
library(splines2)
library(nnls)

# Usage: Rscript script.R <input_dir> <output_dir> <rate_method> <datatype_params>
#                         <smoothing_params> <site_params> <hiatus_depths>
#                         <hiatus_projections> <seed>
# rate_method is "solid" or "linear". Anything not supplied is asked for
# interactively.
# datatype_params, smoothing_params: required csv files (full or relative paths)
# site_params: required if rate_method is "solid" (enter "none" for "linear")
# hiatus_depths, hiatus_projections: optional csv files (enter "none" to skip)
# seed: integer; if blank, a random seed is drawn and printed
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
if (length(args) >= 3) {
  rate_method <- tolower(args[3])
} else {
  rate_method <- tolower(readline("Rate method ('solid' or 'linear') [solid]: "))
  if (rate_method == "") rate_method <- "solid"
}

if (!nzchar(input_dir) || !dir.exists(input_dir))
  stop("Input directory does not exist: ", input_dir)
if (!nzchar(output_dir))
  stop("No output directory specified.")
if (!rate_method %in% c("solid", "linear"))
  stop("rate_method must be 'solid' or 'linear'.")

# Input files supplied by the user. Resolved to absolute paths before setwd()
datatype_file  <- resolve_file(get_arg(4, "Datatype parameters csv (datatype, age_err, ...): "),
                               TRUE, "Datatype parameters file")
smoothing_file <- resolve_file(get_arg(5, "Smoothing parameters csv: "),
                               TRUE, "Smoothing parameters file")
site_params_file <- NULL
if (rate_method == "solid") {
  site_params_file <- resolve_file(get_arg(6, "Compaction parameters csv (SITENAME, phi0, lambda; blank/'none' for defaults): "),
                                   FALSE, "Site parameters file")
}
hiatus_file <- resolve_file(get_arg(7, "Hiatus depths csv (blank/'none' to skip): "),
                            FALSE, "Hiatus depths file")
hiatus_proj_file <- resolve_file(get_arg(8, "Hiatus projections csv (blank/'none' to skip): "),
                                 FALSE, "Hiatus projections file")

# Random seed. L'Ecuyer-CMRG is required for reproducible parallel streams
RNGkind("L'Ecuyer-CMRG")
seed <- suppressWarnings(as.integer(get_arg(9, "Random seed (blank for random): ")))
if (length(seed) == 0 || is.na(seed)) seed <- sample.int(.Machine$integer.max, 1)
set.seed(seed)
cat("Random seed:", seed, "\n")

input_dir <- normalizePath(input_dir)
output_dir <- normalizePath(output_dir, mustWork = FALSE)
setwd(input_dir)
if (!dir.exists(output_dir))
  dir.create(output_dir, recursive = TRUE)

# This script will generate age models using all data available in the working
# directory. Data in the working directory must follow this naming scheme:

# SITENAME_DATATYPE.csv            (Age/Depth or age_ma/ccsfa_m columns)
# SITENAME_DATATYPE_depthlimit.csv (Depth_lower, Depth_upper; same row order)
# SITENAME_DATATYPE_agebound.csv   (Age_lower, Age_upper; same row order)

# SITENAME is the text before the first underscore. DATATYPE can be anything
# listed in the datatype parameters csv; files whose DATATYPE is not listed
# there are ignored. The datatype parameters csv has one row per datatype with
# columns: datatype, age_err (leave blank if the datatype has an agebound file or
# is not to be perturbed), and optionally pch, col, cex for plotting.

default_phi0 <- 0.663 # Defaults following Svadlenak et al 2026
default_lambda <- 1399

#========================== PART I: DATA STRUCTURING ===========================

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

# Get site names (text before first underscore) for files whose datatype is
# listed in the datatype parameters

get_site_names <- function(path = ".", dtype_params) {
  files <- list.files(path, pattern = "\\.csv$", full.names = FALSE)
  parsed <- parse_data_files(files)
  parsed <- parsed[parsed$datatype %in% dtype_params$Datatype, , drop = FALSE]
  sites <- unique(parsed$site)
  return(sites)
}


# Safely read csvs without crashing when an absence is encountered

safe_read_csv <- function(filename) {
  if (file.exists(filename)) {
    df <- try(read.csv(filename), silent = TRUE)
    if (!inherits(df, "try-error")) return(df)
  }
  return(NULL)
}

# Load datatype parameters (age_err and plotting style for each datatype)

load_datatype_parameters <- function(file) {
  
  df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- tolower(trimws(names(df)))
  
  if (!all(c("datatype", "age_err") %in% names(df)))
    stop(basename(file), " must contain datatype and age_err columns.")
  
  n <- nrow(df)
  
  pch <- if ("pch" %in% names(df)) suppressWarnings(as.numeric(df$pch)) else rep(NA_real_, n)
  pch[is.na(pch)] <- 16
  
  col <- if ("col" %in% names(df)) as.character(df$col) else rep(NA_character_, n)
  col[is.na(col) | !nzchar(trimws(col))] <- "black"
  
  cex <- if ("cex" %in% names(df)) suppressWarnings(as.numeric(df$cex)) else rep(NA_real_, n)
  cex[is.na(cex)] <- 1
  
  data.frame(
    Datatype = trimws(as.character(df$datatype)),
    age_err = suppressWarnings(as.numeric(df$age_err)),
    pch = pch,
    col = trimws(col),
    cex = cex,
    stringsAsFactors = FALSE
  )
}

# Load site parameters (phi0, lambda) - add knot_method and n_knots?

load_site_parameters <- function(file = NULL) {
  
  if (is.null(file)) return(NULL)
  
  if (!file.exists(file))
    stop("Site parameters file not found: ", file)
  
  params <- read.csv(file, stringsAsFactors = FALSE)
  
  if (!all(c("SITENAME", "phi0", "lambda") %in% colnames(params)))
    stop(basename(file), " must contain SITENAME, phi0, lambda columns.")
  
  return(params)
}

load_smoothing_parameters <- function(file) {
  if (!file.exists(file)) stop("Smoothing parameters file not found: ", file)
  
  df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) < 4) stop(basename(file), " needs 4 columns: Site, lambda_penalty, knots/Ma, pts/knot")
  
  df <- df[, 1:4]
  names(df) <- c("Site", "lambda_penalty", "knots_per_ma", "pts_per_knot")
  df$Site <- as.character(df$Site)   # sites like 983 may be read as numbers
  df
}

get_smoothing <- function(site, params,
                          defaults = list(lambda_penalty = 0.1,
                                          knots_per_ma   = 3,
                                          pts_per_knot   = 5)) {
  row <- params[params$Site == site, , drop = FALSE]
  if (nrow(row) == 0) {
    warning("No smoothing parameters for site ", site, "; using defaults.")
    return(defaults)
  }
  list(lambda_penalty = row$lambda_penalty[1],
       knots_per_ma   = row$knots_per_ma[1],
       pts_per_knot   = row$pts_per_knot[1])
}

smooth_params <- load_smoothing_parameters(smoothing_file)

dtype_params <- load_datatype_parameters(datatype_file)

load_hiatus_depths <- function(file = NULL){
  
  if(is.null(file)) return(NULL)
  
  if(!file.exists(file)) return(NULL)
  
  df <- read.csv(file,stringsAsFactors=FALSE)
  
  names(df) <- c("Site","Hiatus_Depth")
  
  return(df)
}

load_hiatus_projections <- function(file = NULL) {
  
  if (is.null(file)) return(NULL)
  
  if (!file.exists(file)) return(NULL)
  
  df <- read.csv(file, stringsAsFactors = FALSE)
  
  if (!all(c("Site", "Upper", "Lower") %in% names(df))) {
    stop("Hiatus projection file must contain columns: Site, Upper, Lower")
  }
  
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
  
  # Build only non-null datasets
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
    
    sd_val <- dtype_params$age_err[match(dt, dtype_params$Datatype)]
    age_err <- if (!is.null(ab) || is.na(sd_val)) NULL else sd_val
    
    data_list[[dt]] <- list(data = df, age_err = age_err,
                            age_bounds = ab, depth_bounds = dl)
  }
  
  if (length(data_list) == 0)
    stop(paste("No valid data found for site:", site))
  
  return(data_list)
}

#======================== PART II: SPLINE PARAMETERS ===========================

build_penalty_matrix <- function(n_coef) {
  
  # second-difference penalty
  D <- matrix(0, nrow = n_coef - 2, ncol = n_coef)
  
  for (i in 1:(n_coef - 2)) {
    D[i, i]     <- 1
    D[i, i + 1] <- -2
    D[i, i + 2] <- 1
  }
  
  return(D)
}

#========================= PART III: BOOTSTRAP ENGINE ==========================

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
# Function to calculate solid accumulation rate
solidrate <- function(top, base, phi0, lambda, abase, atop){
  denom <- abase - atop
  if (denom == 0) {
    return(NA)
  }
  ((base - top) - phi0 * lambda * (exp(-top/lambda) - exp(-base/lambda))) / denom
}

linearrate <- function(top, base, phi0, lambda, abase, atop){
  denom <- abase - atop
  if (denom == 0) {
    return(NA)
  }
  (base - top) / denom
}

# Function to fit monotone cubic splines
fit_segment_spline <- function(df, x_axis, spline_degree, is_lower = FALSE,
                               smooth = list(lambda_penalty = 0.1,
                                             knots_per_ma = 3,
                                             pts_per_knot = 5)) {
  
  max_age <- ceiling(max(df$Age))
  min_age <- floor(min(df$Age))
  max_depth <- max(df$Depth)
  
  n_points <- nrow(df)
  age_span <- max_age - min_age
  
  knot_number <- min(ceiling(age_span * smooth$knots_per_ma),
                     ceiling(n_points / smooth$pts_per_knot))
  
  knots_use <- quantile(
    df$Age,
    probs = seq(0, 1, length.out = knot_number + 2)
  )[-c(1, knot_number + 2)]
  
  # Add first knot at min_age for lower_df
  if (is_lower && length(knots_use) > 0 && min(knots_use) > min_age) {
    knots_use <- sort(unique(c(floor(min_age), knots_use)))
  }
  
  knots_use <- sort(unique(knots_use))  # remove duplicates
  fit_end <- max(x_axis) # need to add option to control this manually
  boundary_knots_use <- c(0, fit_end + 0.5)
  
  basis <- tryCatch(
    splines2::iSpline(
      df$Age,
      knots = knots_use,
      degree = spline_degree,
      Boundary.knots = boundary_knots_use
    ),
    error = function(e) {
      return(NULL)
    }
  )
  
  if (is.null(basis) || inherits(basis, "try-error")) return(NULL)
  
  lambda_penalty <- smooth$lambda_penalty
  
  D <- build_penalty_matrix(ncol(basis))
  
  B_aug <- rbind(basis,
                 sqrt(lambda_penalty) * D)
  # Adds the second difference penalty rows to the bottom of the basis matrix
  # nnls calculates error as sum(real data error)^2 + lambda_penalty(second difference)^2
  # A second difference of 0 means a linear change in spline gradient
  
  y_aug <- c(df$Depth,
             rep(0, nrow(D)))
  
  # Adds extra zeroes to the y vector to match the penalty rows added to B_aug. The nnls
  # algorithm will find the non-negative coefficients that minimise the squared difference between
  # corresponding rows of y_aug and B_aug. 
  
  fit <- try(nnls::nnls(B_aug, y_aug), silent = TRUE)
  # Non-negative I-spline coefficients guarantee modelled depth never decreases as age increases
  
  if (inherits(fit, "try-error")) return(NULL)
  
  coefs <- coef(fit)
  
  basis_pred <- try(
    splines2::iSpline(
      x_axis,
      knots = if(length(knots_use) > 0) knots_use else NULL,
      degree = spline_degree,
      Boundary.knots = boundary_knots_use
    ),
    silent = TRUE
  )
  
  if (inherits(basis_pred, "try-error")) return(NULL)
  
  depth_pred <- as.vector(basis_pred %*% coefs)
  
  return(depth_pred)
}

run_bootstrap <- function(data_list,
                          x_axis,
                          phi0,
                          lambda,
                          hiatus_depth = NULL,
                          hiatus_proj = NULL,
                          n_boot = 2000,
                          spline_degree = 3,
                          site_name = "",
                          max_age_global = NULL,
                          smooth = NULL,
                          rate_method = "solid") {
  
  rate_fun <- if (rate_method == "linear") linearrate else solidrate
  
  results <- lapply(
    1:n_boot,
    function(i){
      
      # ---------------------------------------
      # Hiatus case: split BEFORE jittering
      # ---------------------------------------
      
      if (!is.null(hiatus_depth)) {
        
        upper_list <- lapply(data_list, function(d) {
          jitter_dataset(d, d$data$Depth <= hiatus_depth)
        })
        
        lower_list <- lapply(data_list, function(d) {
          jitter_dataset(d, d$data$Depth > hiatus_depth)
        })
        
        upper_df <- do.call(rbind, Filter(Negate(is.null), upper_list))
        lower_df <- do.call(rbind, Filter(Negate(is.null), lower_list))
        random_mid_upper <- runif(1, max(upper_df$Age), min(lower_df$Age)) # stochastic soft anchors
        random_mid_lower <- runif(1, random_mid_upper, min(lower_df$Age))
        if (nrow(upper_df) < 3 || nrow(lower_df) < 3)
          return(NULL)
        
        clone_df <- rbind(upper_df, lower_df)
        
        clone_df <- clone_df[is.finite(clone_df$Age) & is.finite(clone_df$Depth), ]
        
        max_age <- max(clone_df$Age)
        max_depth <- max(clone_df$Depth)
        min_age <- min(clone_df$Age)
        min_depth <- min(clone_df$Depth)
      } else {
        # ---------------------------------------
        # No hiatus case: clone and jitter normally
        # ---------------------------------------
        cloned_data <- lapply(data_list, jitter_dataset)
        clone_df <- do.call(
          rbind,
          c(list(data.frame(Age = 0, Depth = 0)), cloned_data)
        )
        max_age <- max(clone_df$Age)
        max_depth <- max(clone_df$Depth)
        min_age <- min(clone_df$Age)
        min_depth <- min(clone_df$Depth)
        
        upper_df <- NULL
        lower_df <- NULL
      }
      
      # ---------------------------------------
      # No hiatus spline case
      # ---------------------------------------
      
      if (is.null(hiatus_depth)){
        
        depth_pred <- fit_segment_spline(
          clone_df,
          x_axis,
          spline_degree,
          smooth = smooth
        )
        
        if (is.null(depth_pred)) return(NULL)
        
        rates <- mapply(
          rate_fun,
          head(depth_pred,-1),
          tail(depth_pred,-1),
          phi0,
          lambda,
          tail(x_axis,-1),
          head(x_axis,-1)
        )
        
        if (any(is.na(rates)) || any(rates < 0)) return(NULL)
        
        return(list(
          age = x_axis,
          depth = depth_pred,
          rate = rates
        ))
      }
      
      # ---------------------------------------
      # Hiatus spline case
      # ---------------------------------------
      
      x_upper <- seq(0, ceiling(min(lower_df$Age)), by = 0.01)
      x_lower <- seq(floor(min(lower_df$Age)),  max_age_global, by = 0.01)
      
      if (!is.null(hiatus_proj)) {
        
        # Original projected values
        proj_upper <- hiatus_proj$Upper[1]
        proj_lower <- hiatus_proj$Lower[1]
        
        # Midpoint and duration
        mid <- (proj_upper + proj_lower) / 2
        duration <- proj_lower - proj_upper
        
        if (duration <= 0)
          stop("Hiatus projection invalid: Lower must be older than Upper")
        
        # ---- Uncertainty scaling ----
        
        sd_mid <- duration * 0.25      # midpoint uncertainty = 25% of hiatus width
        sd_dur <- duration * 0.25      # duration uncertainty = 25% of hiatus width
        
        # ---- Bootstrap jitter ----
        
        mid_jit <- rnorm(1, mean = mid, sd = sd_mid)
        
        # Duration must remain positive → use lognormal
        dur_jit <- rlnorm(
          1,
          meanlog = log(duration),
          sdlog = 0.25
        )
        
        # Reconstruct ordered bounds
        t_hiatus_upper <- mid_jit - dur_jit / 2
        t_hiatus_lower <- mid_jit + dur_jit / 2
        
      } else {
        
        # fallback (stochastic anchors)
        t_hiatus_upper <- random_mid_upper
        t_hiatus_lower <- random_mid_lower
      }
      
      # soft anchor for upper
      upper_df <- rbind(
        upper_df,
        data.frame(Age = t_hiatus_upper,
                   Depth = hiatus_depth)
      )
      # soft anchor for lower
      lower_df <- rbind(
        lower_df,
        data.frame(Age = t_hiatus_lower, Depth = hiatus_depth)
      )
      
      upper_df <- upper_df[is.finite(upper_df$Age) & is.finite(upper_df$Depth), ]
      lower_df <- lower_df[is.finite(lower_df$Age) & is.finite(lower_df$Depth), ]
      
      if (nrow(upper_df) < 3 || nrow(lower_df) < 3)
        return(NULL)
      
      depth_upper <- fit_segment_spline(
        upper_df,
        x_upper,
        spline_degree,
        smooth = smooth
      )
      
      depth_lower <- fit_segment_spline(
        lower_df,
        x_lower,
        spline_degree,
        is_lower = TRUE,
        smooth = smooth
      )
      
      if (is.null(depth_upper) || is.null(depth_lower))
        return(NULL)
      
      find_crossing_index <- function(vec, threshold) {
        for (i in 2:length(vec)) {
          if (vec[i - 1] < threshold && vec[i] >= threshold) {
            return(i)
          }
        }
        return(NA)
      }
      
      cross_upper <- find_crossing_index(depth_upper, hiatus_depth)
      cross_lower <- find_crossing_index(depth_lower, hiatus_depth)
      if (is.na(cross_upper) || is.na(cross_lower)) return(NULL)
      # Interpolate age at hiatus crossing
      age_upper_cross <- approx(
        x = depth_upper[(cross_upper - 1):cross_upper],
        y = x_upper[(cross_upper - 1):cross_upper],
        xout = hiatus_depth
      )$y
      
      age_lower_cross <- approx(
        x = depth_lower[(cross_lower - 1):cross_lower],
        y = x_lower[(cross_lower - 1):cross_lower],
        xout = hiatus_depth
      )$y
      # Reject invalid stratigraphy
      if (age_upper_cross >= age_lower_cross)
        return(NULL)
      
      upper_rates <- mapply(
        rate_fun,
        head(depth_upper,-1),
        tail(depth_upper,-1),
        phi0,
        lambda,
        tail(x_upper,-1),
        head(x_upper,-1)
      )
      
      lower_rates <- mapply(
        rate_fun,
        head(depth_lower,-1),
        tail(depth_lower,-1),
        phi0,
        lambda,
        tail(x_lower,-1),
        head(x_lower,-1)
      )
      
      list(
        upper = list(
          age = x_upper,
          depth = depth_upper,
          rate = upper_rates
        ),
        lower = list(
          age = x_lower,
          depth = depth_lower,
          rate = lower_rates
        )
      )
      
    }
  )
  
  Filter(Negate(is.null), results)
}

#================= FUNCTIONS TO TRUNCATE HIATUS-CASE RESULTS ===================

truncate_at_hiatus_ci <- function(age_vec, depth_stats, hiatus_depth, side = c("above", "below")) {
  side <- match.arg(side)
  
  # Helper to find first crossing index
  find_crossing_index <- function(vec, threshold) {
    valid <- which(!is.na(vec))
    for (i in valid[-1]) {
      if (vec[i - 1] < threshold && vec[i] >= threshold) return(i)
    }
    return(NA)
  }
  
  result <- list()
  
  for (stat in c("mean", "lower", "upper")) {
    
    vec <- depth_stats[[stat]]
    
    cross_idx <- find_crossing_index(vec, hiatus_depth)
    
    if (is.na(cross_idx)) {
      stop(paste("No", stat, "crossing found for hiatus depth"))
    }
    
    interp_age <- approx(
      x = vec[(cross_idx - 1):cross_idx],
      y = age_vec[(cross_idx - 1):cross_idx],
      xout = hiatus_depth
    )$y
    
    if (side == "above") {
      truncated_depth <- c(vec[1:(cross_idx - 1)], hiatus_depth)
      truncated_age   <- c(age_vec[1:(cross_idx - 1)], interp_age)
    } else {
      truncated_depth <- c(hiatus_depth, vec[cross_idx:length(vec)])
      truncated_age   <- c(interp_age, age_vec[cross_idx:length(age_vec)])
    }
    
    result[[stat]] <- list(age = truncated_age, depth = truncated_depth)
  }
  
  return(result)
}
truncate_at_hiatus_rate_ci <- function(age_vec, rate_stats, depth_stats, hiatus_depth, side = c("above", "below")) {
  side <- match.arg(side)
  
  find_crossing_index <- function(vec, threshold) {
    valid <- which(!is.na(vec))
    for (i in valid[-1]) {
      if (vec[i - 1] < threshold && vec[i] >= threshold) return(i)
    }
    return(NA)
  }
  
  result <- list()
  
  for (stat in c("mean", "lower", "upper")) {
    
    depth_vec <- depth_stats[[stat]]
    rate_vec  <- rate_stats[[stat]]
    
    cross_idx <- find_crossing_index(depth_vec, hiatus_depth)
    
    if (is.na(cross_idx)) {
      stop(paste("No", stat, "crossing found for hiatus depth"))
    }
    
    # Interpolate age at hiatus using THIS stat's depth
    interp_age <- approx(
      x = depth_vec[(cross_idx - 1):cross_idx],
      y = age_vec[(cross_idx - 1):cross_idx],
      xout = hiatus_depth
    )$y
    
    # Interpolate rate at that age using THIS stat's rate
    interp_rate <- approx(
      x = age_vec[(cross_idx - 1):cross_idx],
      y = rate_vec[(cross_idx - 1):cross_idx],
      xout = interp_age
    )$y
    
    if (side == "above") {
      truncated_age  <- c(age_vec[1:(cross_idx - 1)], interp_age)
      truncated_rate <- c(rate_vec[1:(cross_idx - 1)], interp_rate)
    } else {
      truncated_age  <- c(interp_age, age_vec[cross_idx:length(age_vec)])
      truncated_rate <- c(interp_rate, rate_vec[cross_idx:length(rate_vec)])
    }
    
    result[[stat]] <- list(age = truncated_age, rate = truncated_rate)
  }
  
  return(result)
}

build_ci_df_with_mask <- function(trunc_obj, value = c("depth", "rate")) {
  
  value <- match.arg(value)
  
  # Step 1: build common age grid
  common_age <- sort(unique(c(
    trunc_obj$mean$age,
    trunc_obj$lower$age,
    trunc_obj$upper$age
  )))
  
  # Step 2: interpolation helper (no extrapolation)
  interp <- function(x, y) {
    approx(x, y, xout = common_age, rule = 1)$y
  }
  
  # Step 3: interpolate
  mean_vals  <- interp(trunc_obj$mean$age,  trunc_obj$mean[[value]])
  lower_vals <- interp(trunc_obj$lower$age, trunc_obj$lower[[value]])
  upper_vals <- interp(trunc_obj$upper$age, trunc_obj$upper[[value]])
  
  # Step 4: enforce truncation explicitly (CRITICAL STEP)
  mean_vals[common_age > max(trunc_obj$mean$age)]   <- NA
  lower_vals[common_age > max(trunc_obj$lower$age)] <- NA
  upper_vals[common_age > max(trunc_obj$upper$age)] <- NA
  
  data.frame(
    Age = common_age,
    Mean  = mean_vals,
    Lower = lower_vals,
    Upper = upper_vals
  )
}

#======================= PART IV: WRAPPING FUNCTION ============================

run_age_depth_model <- function(data_list, phi0, lambda, site_name = "",
                                knot_method = "quantile", manual_knots = NULL,
                                n_knots, hiatus_depth = NULL, hiatus_proj = NULL,
                                n_boot = 2000,
                                ci_depth = c(0.025, 0.975), ci_rate = c(0.025, 0.975),
                                smooth = NULL, rate_method = "solid") {
  
  if (is.null(smooth))
    smooth <- list(lambda_penalty = 0.1, knots_per_ma = 3, pts_per_knot = 5)                                
  # Combine all ages
  all_ages <- unlist(lapply(data_list, function(d) d$data$Age))
  
  x_axis <- seq(0, max(all_ages), by = 0.005)
  max_age_global <- (ceiling(max(all_ages) * 10))/10
  
  # Run bootstrap
  boot_results <- run_bootstrap(
    data_list = data_list,
    x_axis = x_axis,
    phi0 = phi0,
    lambda = lambda,
    hiatus_depth = hiatus_depth,
    hiatus_proj = hiatus_proj,
    n_boot = n_boot,
    spline_degree = 3,
    site_name = site_name,
    max_age_global = max_age_global,
    smooth = smooth,
    rate_method = rate_method
  )
  
  if (!is.null(hiatus_depth)) {
    
    boot_results <- lapply(boot_results, function(res) {
      
      upper_ok <- try(truncate_at_hiatus_ci(
        age_vec = res$upper$age,
        depth_stats = list(
          mean = res$upper$depth,
          lower = res$upper$depth,
          upper = res$upper$depth
        ),
        hiatus_depth = hiatus_depth,
        side = "above"
      ), silent = TRUE)
      
      lower_ok <- try(truncate_at_hiatus_ci(
        age_vec = res$lower$age,
        depth_stats = list(
          mean = res$lower$depth,
          lower = res$lower$depth,
          upper = res$lower$depth
        ),
        hiatus_depth = hiatus_depth,
        side = "below"
      ), silent = TRUE)
      
      if (inherits(upper_ok, "try-error") ||
          inherits(lower_ok, "try-error")) {
        return(NULL)
      } else {
        return(res)
      }
    })
    
    boot_results <- Filter(Negate(is.null), boot_results)
  }
  
  
  #=====================================================
  # NORMAL (NO HIATUS)
  #=====================================================
  
  if (is.null(hiatus_depth)) {
    
    depth_mat <- do.call(rbind, lapply(boot_results, `[[`, "depth"))
    rate_mat  <- do.call(rbind, lapply(boot_results, `[[`, "rate"))
    
    depth_mean  <- colMeans(depth_mat)
    depth_lower <- apply(depth_mat, 2, quantile, probs = ci_depth[1])
    depth_upper <- apply(depth_mat, 2, quantile, probs = ci_depth[2])
    
    rate_mean  <- colMeans(rate_mat)
    rate_lower <- apply(rate_mat, 2, quantile, probs = ci_rate[1])
    rate_upper <- apply(rate_mat, 2, quantile, probs = ci_rate[2])
    
    return(list(
      mean_depth = depth_mean,
      depth_ci_lower = depth_lower,
      depth_ci_upper = depth_upper,
      rate_mean = rate_mean,
      rate_lower = rate_lower,
      rate_upper = rate_upper,
      x_axis = x_axis
    ))
    
  }
  
  
  #=====================================================
  # HIATUS WORKFLOW
  #=====================================================
  
  # Depth matrices
  depth_mat_upper <- t(sapply(boot_results, function(x) x$upper$depth))
  depth_mat_lower <- t(sapply(boot_results, function(x) x$lower$depth))
  
  # Rate matrices
  rate_mat_upper <- t(sapply(boot_results, function(x) x$upper$rate))
  rate_mat_lower <- t(sapply(boot_results, function(x) x$lower$rate))
  
  # Separate x_axes
  age_upper <- boot_results[[1]]$upper$age
  age_lower <- boot_results[[1]]$lower$age
  
  # Midpoints for rates
  rate_age_upper <- (head(age_upper,-1) + tail(age_upper,-1))/2
  rate_age_lower <- (head(age_lower,-1) + tail(age_lower,-1))/2
  
  # Compute mean & CI
  calc_mean_ci <- function(mat){
    list(
      mean  = apply(mat, 2, mean, na.rm=TRUE),
      lower = apply(mat, 2, quantile, probs=0.025, na.rm=TRUE),
      upper = apply(mat, 2, quantile, probs=0.975, na.rm=TRUE)
    )
  }
  
  upper_depth_stats <- calc_mean_ci(depth_mat_upper)
  lower_depth_stats <- calc_mean_ci(depth_mat_lower)
  upper_rate_stats  <- calc_mean_ci(rate_mat_upper)
  lower_rate_stats  <- calc_mean_ci(rate_mat_lower)
  
  # Truncate at hiatus
  upper_trunc <- truncate_at_hiatus_ci(
    age_vec = age_upper,
    depth_stats = upper_depth_stats,
    hiatus_depth = hiatus_depth,
    side = "above"
  )
  
  lower_trunc <- truncate_at_hiatus_ci(
    age_vec = age_lower,
    depth_stats = lower_depth_stats,
    hiatus_depth = hiatus_depth,
    side = "below"
  )
  upper_rate_trunc <- truncate_at_hiatus_rate_ci(
    age_vec = rate_age_upper,
    rate_stats = upper_rate_stats,
    depth_stats = upper_depth_stats,
    hiatus_depth = hiatus_depth,
    side="above"
  )
  lower_rate_trunc <- truncate_at_hiatus_rate_ci(
    age_vec = rate_age_lower,
    rate_stats = lower_rate_stats,
    depth_stats = lower_depth_stats,
    hiatus_depth = hiatus_depth,
    side="below"
  )
  
  #=====================================================
  # RETURN FINAL MODEL OBJECT
  #=====================================================
  
  return(list(
    upper_trunc = upper_trunc,
    lower_trunc = lower_trunc,
    upper_rate_trunc = upper_rate_trunc,
    lower_rate_trunc = lower_rate_trunc,
    hiatus_depth = hiatus_depth
  ))
  
}

#======================== PART V: VISUALISE RESULTS ============================

# Generate colour scheme for each site
assign_site_colours <- function(sites) {
  cols <- grDevices::rainbow(length(sites))
  names(cols) <- sites
  return(cols)
}

add_wavy_line <- function(y, x_start, x_end,
                          amplitude = 0.5,
                          wavelength = 0.2,
                          n = 100,
                          col = "black",
                          lwd = 1.5) {
  
  x_seq <- seq(x_start, x_end, length.out = n)
  y_seq <- y + sin((x_seq - x_start) * 2 * pi / wavelength) * amplitude
  
  lines(x_seq, y_seq, col = col, lwd = lwd)
}

plot_site_results <- function(site,
                              data_list,
                              model_output,
                              output_dir,
                              sed_colour,
                              dtype_params,
                              ylim_rate = c(0, 150),
                              rate_method = "solid") {
  
  rate_label <- if (rate_method == "linear") {
    "Linear sed. rate (m/Ma)"
  } else {
    "Solid acc. rate (m/Ma)"
  }
  
  file_name <- file.path(output_dir,
                         paste0(site, "_AgeDepthPlot.png"))
  
  png(file_name, width = 1800, height = 2200, res = 300)
  
  par(mfrow = c(2, 1), mar = c(2, 4, 4, 2))
  if (!is.null(model_output$x_axis)){
    age_max <- max(model_output$x_axis)
  } else {
    age_max <- max(c(
      model_output$upper_trunc$mean$age,
      model_output$lower_trunc$mean$age
    ))
  }
  hiatus_depth <- model_output$hiatus_depth
  depth_max <- max(
    sapply(data_list, function(d) max(d$data$Depth)),
    model_output$depth_ci_upper,
    na.rm = TRUE
  )
  
  # =======================
  # PANEL 1 — AGE DEPTH
  # =======================
  
  plot(NULL, NULL,
       xlim = c(0, age_max),
       ylim = c(depth_max, 0),
       xlab = "",
       ylab = "Depth (m)",
       main = paste(site, "Age/Depth Model"))
  
  if (is.null(hiatus_depth)) {
    
    # Standard model plotting
    polygon(c(model_output$x_axis,
              rev(model_output$x_axis)),
            c(model_output$depth_ci_lower,
              rev(model_output$depth_ci_upper)),
            col = "orange", border = NA)
    
    lines(model_output$x_axis,
          model_output$mean_depth,
          col = "orange",
          lwd = 2)
    
  } else {
    
    upper <- model_output$upper_trunc   # depth truncation
    lower <- model_output$lower_trunc   # depth truncation
    # Upper polygon
    polygon(
      x = c(upper$lower$age, rev(upper$upper$age)),
      y = c(upper$lower$depth, rev(upper$upper$depth)),
      col = "orange", border = NA
    )
    
    lines(upper$mean$age, upper$mean$depth, col = "orange", lwd = 2)
    
    # Lower polygon
    polygon(
      x = c(lower$lower$age, rev(lower$upper$age)),
      y = c(lower$lower$depth, rev(lower$upper$depth)),
      col = "orange", border = NA
    )
    
    lines(lower$mean$age, lower$mean$depth, col = "orange", lwd = 2)
    
    # Draw hiatus indicator
    add_wavy_line(
      y = hiatus_depth,
      x_start = max(upper$upper$age),
      x_end = min(lower$lower$age),
      amplitude = 2,
      wavelength = 0.1,
      col = "black",
      lwd = 1
    )
  }
  
  # Plot available datasets safely, styled per datatype from the datatype parameters
  for (dt in names(data_list)) {
    sty <- dtype_params[dtype_params$Datatype == dt, , drop = FALSE]
    points(data_list[[dt]]$data$Age,
           data_list[[dt]]$data$Depth,
           pch = sty$pch[1], col = sty$col[1], cex = sty$cex[1])
  }
  
  # =======================
  # PANEL 2 — SED RATES
  # =======================
  
  par(mar = c(4, 4, 1, 2))
  
  if (is.null(model_output$hiatus_depth)) {
    
    max_rate <- max(model_output$rate_upper, na.rm = TRUE)
    
  } else {
    
    max_rate <- max(
      model_output$upper_rate_trunc$upper$rate,
      model_output$lower_rate_trunc$upper$rate,
      na.rm = TRUE
    )
    
  }
  ylim_rate <- c(0, max_rate * 1.1)
  
  plot(NULL, NULL,
       xlim = c(0, age_max),
       ylim = ylim_rate,
       xlab = "Age (Ma)",
       ylab = rate_label)
  
  if (is.null(hiatus_depth)) {
    
    polygon(c(model_output$x_axis[-length(model_output$x_axis)],
              rev(model_output$x_axis[-length(model_output$x_axis)])),
            c(model_output$rate_lower,
              rev(model_output$rate_upper)),
            col = adjustcolor(sed_colour, alpha.f = 0.35),
            border = NA)
    
    lines(model_output$x_axis[-length(model_output$x_axis)],
          model_output$rate_mean,
          col = sed_colour,
          lwd = 2)
    
  } else {
    
    upper <- model_output$upper_rate_trunc
    lower <- model_output$lower_rate_trunc
    
    polygon(
      x = c(upper$lower$age, rev(upper$upper$age)),
      y = c(upper$lower$rate, rev(upper$upper$rate)),
      col = adjustcolor(sed_colour, alpha.f = 0.35),
      border = NA
    )
    
    lines(upper$mean$age, upper$mean$rate,
          col = sed_colour, lwd = 2)
    
    polygon(
      x = c(lower$lower$age, rev(lower$upper$age)),
      y = c(lower$lower$rate, rev(lower$upper$rate)),
      col = adjustcolor(sed_colour, alpha.f = 0.35),
      border = NA
    )
    
    lines(lower$mean$age, lower$mean$rate,
          col = sed_colour, lwd = 2)
    
  }
  dev.off()
}

#========================= PART VI: RUN FOR ALL SITES ==========================

run_all_sites <- function(path = ".",
                          output_dir,
                          knot_method = "quantile",
                          n_knots,
                          n_boot = 2000,
                          rate_method = "solid",
                          dtype_params,
                          site_params_file = NULL,
                          hiatus_file = NULL,
                          hiatus_proj_file = NULL) {
  
  sites <- get_site_names(path, dtype_params)
  site_colours <- assign_site_colours(sites)
  
  params <- if (rate_method == "solid") load_site_parameters(site_params_file) else NULL
  hiatus_table <- load_hiatus_depths(hiatus_file)
  hiatus_proj_table <- load_hiatus_projections(hiatus_proj_file)
  cat("Detected sites:\n")
  print(sites)
  
  results_list <- list()
  
  for (site in sites) {
    
    cat("\nRunning site:", site, "\n")
    
    # -----------------------------
    # Load porosity parameters
    # -----------------------------
    if (rate_method == "solid") {
      site_row <- if (is.null(params)) NULL else params[params$SITENAME == site, ]
      
      if (is.null(site_row) || nrow(site_row) == 0) {
        cat("No porosity parameters found for site:", site, 
            " — using defaults.\n")
        phi0   <- default_phi0
        lambda <- default_lambda
      } else {
        phi0   <- site_row$phi0
        lambda <- site_row$lambda
      }
    } else {
      phi0   <- default_phi0
      lambda <- default_lambda
    }
    hiatus_depth <- NULL
    
    if(!is.null(hiatus_table)){
      
      row <- hiatus_table[hiatus_table$Site==site,]
      
      if(nrow(row)>0)
        hiatus_depth <- row$Hiatus_Depth
    }
    
    hiatus_proj <- NULL
    
    if (!is.null(hiatus_proj_table)) {
      
      proj_row <- hiatus_proj_table[hiatus_proj_table$Site == site, , drop = FALSE]
      
      if (nrow(proj_row) > 0)
        hiatus_proj <- proj_row
    }
    # -----------------------------
    # Build dataset
    # -----------------------------
    data_list <- try(build_data_list(site, path, dtype_params), silent = TRUE)
    
    if (inherits(data_list, "try-error")) {
      cat("Skipping site (no valid data):", site, "\n")
      next
    }
    
    # -----------------------------
    # Count total datapoints
    # -----------------------------
    point_counts <- sapply(data_list, function(d) nrow(d$data))
    total_points <- sum(point_counts)
    
    cat("Datapoints per dataset:\n")
    print(point_counts)
    cat("Total datapoints for site", site, ":", total_points, "\n")
    
    
    # -----------------------------
    # Run model
    # -----------------------------
    model_output <- try(
      run_age_depth_model(
        data_list = data_list,
        phi0 = phi0,
        lambda = lambda,
        site_name = site,
        knot_method = knot_method,
        n_boot = n_boot,
        hiatus_depth = hiatus_depth,
        hiatus_proj = hiatus_proj,
        smooth = get_smoothing(site, smooth_params),
        rate_method = rate_method
      ),
      silent = FALSE
    )
    
    if (inherits(model_output, "try-error")) {
      cat("Model failed for site:", site, "\n")
      next
    }
    
    results_list[[site]] <- model_output
    
    # -----------------------------
    # Save Age–Depth Model
    # -----------------------------
    if (is.null(model_output$hiatus_depth)) {
      
      age_depth_df <- data.frame(
        Age = model_output$x_axis,
        MeanDepth = model_output$mean_depth,
        LowerCI = model_output$depth_ci_lower,
        UpperCI = model_output$depth_ci_upper
      )
      
    } else {
      
      upper <- build_ci_df_with_mask(model_output$upper_trunc, "depth")
      lower <- build_ci_df_with_mask(model_output$lower_trunc, "depth")
      
      age_depth_df <- rbind(
        data.frame(
          Age = upper$Age,
          MeanDepth = upper$Mean,
          LowerCI = upper$Lower,
          UpperCI = upper$Upper
        ),
        data.frame(
          Age = lower$Age,
          MeanDepth = lower$Mean,
          LowerCI = lower$Lower,
          UpperCI = lower$Upper
        )
      )
    }
    
    write.csv(
      age_depth_df,
      file.path(output_dir, paste0(site, "_agemodel.csv")),
      row.names = FALSE
    )
    
    # -----------------------------
    # Save Sedimentation Rates
    # -----------------------------
    if (is.null(model_output$hiatus_depth)){
      
      sedrate_df <- data.frame(
        Age = model_output$x_axis[-length(model_output$x_axis)],
        MeanRate = model_output$rate_mean,
        LowerCI = model_output$rate_lower,
        UpperCI = model_output$rate_upper
      )
    } else {
      
      upper <- build_ci_df_with_mask(model_output$upper_rate_trunc, "rate")
      lower <- build_ci_df_with_mask(model_output$lower_rate_trunc, "rate")
      
      sedrate_df <- rbind(
        data.frame(
          Age = upper$Age,
          MeanRate = upper$Mean,
          LowerCI = upper$Lower,
          UpperCI = upper$Upper
        ),
        data.frame(
          Age = lower$Age,
          MeanRate = lower$Mean,
          LowerCI = lower$Lower,
          UpperCI = lower$Upper
        )
      )
    }
    
    write.csv(
      sedrate_df,
      file.path(output_dir, paste0(site, "_sedrates.csv")),
      row.names = FALSE
    )
    
    plot_site_results(site,
                      data_list,
                      model_output,
                      output_dir,
                      sed_colour = site_colours[site],
                      dtype_params = dtype_params,
                      rate_method = rate_method)
    
    cat("Finished site:", site, "\n")
  }
  
  return(results_list)
}

# CALL FUNCTIONS
results <- run_all_sites(output_dir = output_dir,
                         rate_method = rate_method,
                         dtype_params = dtype_params,
                         site_params_file = site_params_file,
                         hiatus_file = hiatus_file,
                         hiatus_proj_file = hiatus_proj_file)