# Latent network model creator
dlvm1 <- function(
  data, # Dataset
  vars, # Design matrix (wide) or character vector of variable names (long)

  # Data format:
  datatype = c("auto", "wide", "long"), # Data format: auto-detects from vars

  # Long-format support:
  idvar, # Subject ID variable (required for long format)
  beepvar, # Time point / measurement occasion variable (optional for long format)

  # Standardization:
  standardize = c("none", "z", "quantile", "z_per_wave"),

  # Factor loadings:
  lambda, # May not be missing
  # lambda_within, # May not be missing
  # lambda_between, # May not be missing
  
  # Type:
  within_latent = c("cov","chol","prec","ggm","cor"),
  within_residual = c("cov","chol","prec","ggm","cor"),
  between_latent = c("cov","chol","prec","ggm","cor"),
  between_residual = c("cov","chol","prec","ggm","cor"),
  
    # Temporal effects:
    beta = "full",
    
    # Contemporaneous latent effects within:
    omega_zeta_within = "full",
    delta_zeta_within = "diag", # If missing, just full for both groups or equal
    kappa_zeta_within = "full",
    sigma_zeta_within = "full",
    lowertri_zeta_within = "full",
    
    # Residual latent effects within:
    omega_epsilon_within = "zero", 
    delta_epsilon_within = "diag", # If missing, just full for both groups or equal
    kappa_epsilon_within = "diag",
    sigma_epsilon_within = "diag",
    lowertri_epsilon_within = "diag",
    
    # Contemporaneous latent effects between:
    omega_zeta_between = "full",
    delta_zeta_between = "diag", # If missing, just full for both groups or equal
    kappa_zeta_between = "full",
    sigma_zeta_between = "full",
    lowertri_zeta_between = "full",
    
    # Residual latent effects between:
    omega_epsilon_between = "zero", 
    delta_epsilon_between = "diag", # If missing, just full for both groups or equal
    kappa_epsilon_between = "diag",
    sigma_epsilon_between = "diag",
    lowertri_epsilon_between = "diag",
  
  # Mean structure:
  nu,
  mu_eta,
  
  # Identification:
  identify = TRUE,
  identification = c("loadings","variance"),
  
  # Latents:
  # latents,
  # latents,
  latents,
  
  # The rest:
  groups, # grouping variable (character column name or vector of group names)
  covs, # alternative covs (array nvar * nvar * ngroup)
  cors, # alternative cors (treated as covs with warning in dlvm1)
  means, # alternative means (matrix nvar * ngroup)
  nobs, # Alternative if data is missing (length ngroup)
  corinput, # not supported in dlvm1 (errors if TRUE)
  start = "version2", # <- start values,  "version 2" (defualt), "version 1", "simple" or a psychonetrics model
  covtype = c("choose","ML","UB"),
  missing = "auto",
  equal = "none", # Can also be any of the matrices
  baseline_saturated = TRUE, # Leave to TRUE! Only used to stop recursive calls
  # fitfunctions, # Leave empty
  estimator = "ML",
  optimizer,
  storedata = FALSE,
  verbose = FALSE,
  sampleStats,
  
  baseline = c("stationary_random_intercept","stationary","independence","none"),
  
  bootstrap = FALSE,
  boot_sub,
  boot_resample,

  # Aliases for within_latent and between_latent:
  within,
  between,
  # Penalized ML arguments:
  penalty_lambda = NA,  # Penalty strength (NA = auto-select via EBIC grid search)
  penalty_alpha = 1,   # Elastic net mixing: 1 = LASSO, 0 = ridge
  penalize_matrices,  # Character vector of matrix names to penalize. Default: defaultPenalizeMatrices()
  # Correlation parameterization ("cor" types) matrices
  # (placed at the end of the signature for backward compatibility):
  rho_zeta_within = "full",
  SD_zeta_within = "diag",
  rho_epsilon_within = "zero",
  SD_epsilon_within = "diag",
  rho_zeta_between = "full",
  SD_zeta_between = "diag",
  rho_epsilon_between = "zero",
  SD_epsilon_between = "diag",
  # Residual temporal effects (within-person AR structure on the residuals;
  # zero by default, "diag" gives each indicator its own autoregression):
  beta_epsilon = "zero",
  # Temporal parameterizations: "raw" models beta / beta_epsilon directly;
  # "PDC" models the partial directed correlations (from = row, to = column)
  # directly:
  temporal_latent = c("raw","PDC"),
  temporal_residual = c("raw","PDC"),
  PDC = "full",        # Only used when temporal_latent = "PDC"
  PDC_epsilon = "zero", # Only used when temporal_residual = "PDC"
  # Mean structure: TRUE (default) has item intercepts (nu) that are invariant
  # across waves; FALSE gives wave-specific item intercepts (trend-stationary;
  # saturated mean structure). The latent means (mu_eta) are fixed to zero for
  # identification in both cases:
  stationary_means = TRUE,
  ... # Only used to catch the deprecated 'groupvar' argument, see resolve_groups()
){


  covtype <- match.arg(covtype)
  datatype <- match.arg(datatype)
  standardize <- match.arg(standardize)

  # Mean structure. Stored in the types slot as a string ("stationary" or
  # "free"), which is what the implied structures and derivatives (R and C++)
  # branch on:
  if (!is.logical(stationary_means) || length(stationary_means) != 1 || is.na(stationary_means)){
    stop("'stationary_means' must be TRUE or FALSE")
  }
  mean_structure <- if (stationary_means) "stationary" else "free"

  # 'means' holds the sample means; a character value is never valid there. Give
  # an informative error rather than silently ignoring it (a pre-release of
  # 0.17.1 used means = "free" to request a wave-specific mean structure):
  if (!missing(means) && is.character(means)){
    stop("'means' must be numeric (a vector/matrix of sample means). Use stationary_means = FALSE to model wave-specific means.")
  }

  # Standardize input arguments:
  .data_missing <- missing(data)
  .groups_missing <- missing(groups)
  si <- standardize_input(
    data = if(.data_missing) NULL else data,
    covs = if(missing(covs)) NULL else covs,
    cors = if(missing(cors)) NULL else cors,
    nobs = if(missing(nobs)) NULL else nobs,
    corinput = if(missing(corinput)) NULL else corinput,
    groups = resolve_groups(if(.groups_missing) NULL else groups, ..., caller = "dlvm1()"),
    family = "dlvm1", caller = "dlvm1()", estimator = estimator
  )
  # Only overwrite when standardize_input actually resolved a value,
  # so that the original missing() state is preserved for downstream code:
  if (!is.null(si$data)) data <- si$data
  if (!is.null(si$covs)) covs <- si$covs
  if (!is.null(si$nobs)) nobs <- si$nobs
  if (!is.null(si$groups)) groups <- si$groups

  # CRAN Check workarounds for long-format conversion:
  variable <- NULL
  value <- NULL


  # Check start:
  if (is.character(start)){
    start <- start[1]
    if (!start %in% c("version2","version1","simple")){
      stop("'start' can only be 'version1', 'version2' (default), 'simple', or a psychonetrics object")
    }
  } else if (is(start,"psychonetrics")){
    start_mod <- start
    start <- "psychonetrics"
  } else {
    stop("'start' can only be 'version1', 'version2' (default), 'simple', or a psychonetrics object")
  }


  # Handle 'within' and 'between' aliases for within_latent and between_latent:
  if (!missing(within)){
    if (!missing(within_latent) && !identical(within_latent, eval(formals(dlvm1)$within_latent))){
      warning("Both 'within' and 'within_latent' were specified; using 'within_latent'.")
    } else {
      within_latent <- within
    }
  }
  if (!missing(between)){
    if (!missing(between_latent) && !identical(between_latent, eval(formals(dlvm1)$between_latent))){
      warning("Both 'between' and 'between_latent' were specified; using 'between_latent'.")
    } else {
      between_latent <- between
    }
  }

  # Match args:
  within_latent <- match.arg(within_latent)
  between_latent <- match.arg(between_latent)
  within_residual <- match.arg(within_residual)
  between_residual <- match.arg(between_residual)
  identification <- match.arg(identification)
  temporal_latent <- match.arg(temporal_latent)
  temporal_residual <- match.arg(temporal_residual)

  # Warn for variance identification:
  if (identification == "variance"){
    warning("Using identification = 'variance' might lead to unexpected results for the dlvm1 family and is currenty not recommended.")
  }

  # --- Auto-detect data format ---
  if (missing(vars)){
    # If vars is missing but idvar is provided, assume long format:
    if (!missing(idvar)){
      datatype <- "long"
      # Extract vars from data columns:
      if (is.matrix(data)) data <- as.data.frame(data)
      if (!is.data.frame(data)) stop("'data' must be a data frame")
      vars <- names(data)
      vars <- vars[vars != idvar]
      if (!missing(beepvar)) vars <- vars[vars != beepvar]
      if (!.groups_missing || !is.null(si$groups)) vars <- vars[vars != groups]
    } else {
      stop("'vars' argument may not be missing")
    }
  }

  if (datatype == "auto"){
    if (is.matrix(vars)){
      datatype <- "wide"
    } else if (is.character(vars) && !is.matrix(vars)){
      datatype <- "long"
    } else {
      stop("Could not auto-detect data type from 'vars'. Please specify datatype = 'wide' or 'long'.")
    }
  }

  # --- Long-to-wide conversion ---
  if (datatype == "long"){

    # Validate idvar:
    if (missing(idvar)){
      stop("'idvar' is required when datatype = 'long' or when 'vars' is a character vector.")
    }
    if (is.matrix(data)) data <- as.data.frame(data)
    if (!is.data.frame(data)) stop("'data' must be a data frame")
    if (!is.character(vars) || is.matrix(vars)){
      stop("When datatype = 'long', 'vars' must be a character vector of variable names.")
    }
    if (!idvar %in% names(data)){
      stop("'idvar' argument does not correspond to column name of 'data'")
    }

    # Remove rows with NA cluster:
    if (any(is.na(data[[idvar]]))){
      warning("Rows with NA in idvar removed.")
      data <- data[!is.na(data[[idvar]]),]
    }

    # Handle beepvar:
    if (missing(beepvar)){
      data <- data[order(data[[idvar]]),]
      beepvar <- "BEEPVAR"
      data[[beepvar]] <- unlist(tapply(data[[idvar]], data[[idvar]], seq_along))
    }

    # Validate beepvar:
    if (any(data[[beepvar]][!is.na(data[[beepvar]])] %% 1 != 0)){
      stop("'beepvar' does not encode integer values.")
    }
    if (any(tapply(data[[beepvar]], data[[idvar]], function(x) any(duplicated(x)), simplify = TRUE))){
      stop("'beepvar' contains duplicate values for one or more cases.")
    }

    # Handle groups for long data:
    if (.groups_missing && is.null(si$groups)){
      groups <- "GROUPID"
      data[[groups]] <- "fullsample"
    }

    maxInCluster <- max(data[[beepvar]])

    # Standardize in long format (before reshape):
    if (standardize == "z"){
      for (v in seq_along(vars)){
        data[[vars[v]]] <- (data[[vars[v]]] - mean(data[[vars[v]]], na.rm = TRUE)) / sd(data[[vars[v]]], na.rm = TRUE)
      }
    } else if (standardize == "quantile"){
      for (v in seq_along(vars)){
        data[[vars[v]]] <- quantiletransform(data[[vars[v]]])
      }
    }
    # Note: "z_per_wave" and "none" do nothing here; z_per_wave handled after reshape via samplestats

    # Reshape long to wide:
    datalong <- tidyr::gather(data, variable, value, vars)
    datawide <- tidyr::pivot_wider(datalong, id_cols = c(idvar, groups),
                                    values_from = "value", names_from = c("variable", beepvar))

    # Construct design matrix:
    rowVars <- vars
    colVars <- as.character(seq(maxInCluster))
    design <- matrix(NA, length(rowVars), length(colVars))
    for (i in seq_along(rowVars)){
      for (j in seq_along(colVars)){
        # Exact matching (variable names may contain regex metacharacters):
        varName <- paste0(rowVars[i], "_", colVars[j])
        whichVar <- which(names(datawide) == varName)
        if (length(whichVar) == 1){
          design[i, j] <- varName
        }
      }
    }

    # Overwrite data and vars for downstream processing:
    data <- datawide
    vars <- design

    # Prevent double-standardization (already applied in long format):
    if (standardize %in% c("z", "quantile")){
      standardize <- "none"
    }
  }

  # --- Validate vars is now a design matrix ---
  if (!is.matrix(vars)){
    stop("'vars' must be a design matrix (with rows indicating variables and columns indicating measurements) or a character vector of variable names when using long-format data.")
  }

  # List all variables to use, in order:
  allVars <- na.omit(as.vector(vars))

  # --- Wide-format standardization (global per variable across waves) ---
  if (standardize %in% c("z", "quantile") && !.data_missing && !is.null(data)){
    if (is.matrix(data)) data <- as.data.frame(data)
    for (v in seq_len(nrow(vars))){
      varCols <- na.omit(vars[v, ])
      if (length(varCols) == 0) next

      if (standardize == "z"){
        allValues <- unlist(data[, varCols, drop = FALSE])
        globalMean <- mean(allValues, na.rm = TRUE)
        globalSD <- sd(allValues, na.rm = TRUE)
        for (col in varCols){
          data[, col] <- (data[, col] - globalMean) / globalSD
        }
      } else if (standardize == "quantile"){
        # Pool all values for this variable across waves, transform, distribute back:
        allValues <- unlist(data[, varCols, drop = FALSE])
        allTransformed <- quantiletransform(allValues)
        n <- nrow(data)
        for (ci in seq_along(varCols)){
          data[, varCols[ci]] <- allTransformed[((ci - 1) * n + 1):(ci * n)]
        }
      }
    }
    # Mark as done so samplestats doesn't re-standardize:
    standardize <- "none"
  }
  
  # Auto-detect missing data handling:
  if (missing == "auto") {
    if (!.data_missing && !is.null(data)){
      has_missing <- any(is.na(data[, allVars, drop = FALSE]))
      if (has_missing) {
        if (estimator == "ML") {
          estimator <- "FIML"
        } else if (estimator == "PML") {
          estimator <- "PFIML"
        } else {
          # LS variants: default to listwise
          missing <- "listwise"
        }
      } else {
        missing <- "listwise"
      }
    } else {
      missing <- "listwise"
    }
  }

  # Obtain sample stats:
  if (missing(sampleStats)){
    if (.data_missing || is.null(data)){
      sampleStats <- samplestats(vars = allVars,
                                 groups = groups,
                                 covs = covs,
                                 means = means,
                                 nobs = nobs,
                                 missing  = ifelse(estimator %in% c("FIML", "PFIML"),"pairwise",missing),
                                 fimldata = estimator %in% c("FIML", "PFIML"),
                                 storedata = storedata,
                                 covtype=covtype,
                                 standardize = if (standardize == "z_per_wave") "z" else "none",
                                 verbose=verbose,
                                 weightsmatrix = ifelse(!estimator %in% c("WLS","ULS","DWLS"), "none",
                                                        switch(estimator,
                                                               "WLS" = "full",
                                                               "ULS" = "identity",
                                                               "DWLS" = "diag"
                                                        )),
                                 bootstrap=bootstrap,
                                 boot_sub = boot_sub,
                                 boot_resample = boot_resample)
    } else {
      sampleStats <- samplestats(data = data,
                                 vars = allVars,
                                 groups = groups,
                                 covs = covs,
                                 means = means,
                                 nobs = nobs,
                                 missing  = ifelse(estimator %in% c("FIML", "PFIML"),"pairwise",missing),
                                 fimldata = estimator %in% c("FIML", "PFIML"),
                                 storedata = storedata,
                                 covtype=covtype,
                                 standardize = if (standardize == "z_per_wave") "z" else "none",
                                 verbose=verbose,
                                 weightsmatrix = ifelse(!estimator %in% c("WLS","ULS","DWLS"), "none",
                                                        switch(estimator,
                                                               "WLS" = "full",
                                                               "ULS" = "identity",
                                                               "DWLS" = "diag"
                                                        )),
                                 bootstrap=bootstrap,
                                 boot_sub = boot_sub,
                                 boot_resample = boot_resample)
    }
  }
  
  
  # Design matrix:
  # design <- as(1*(!is.na(vars)),"dMatrix")
  design <- as.matrix(1*(!is.na(vars)))
  
  # time per var:
  timePerVar <- as.vector(design * row(design))
  timePerVar <- timePerVar[timePerVar!=0]
  
  # Number of variables:
  nVar <- nrow(vars)
  
  # Check lambda:
  if (missing(lambda)){
    if (verbose){
      message("'lambda' is missing, creating observed data only model.")
    }
    
    lambda <- diag(nVar)
    O <- matrix(0, nVar, nVar)
    omega_epsilon_within <- O
    delta_epsilon_within <- O
    kappa_epsilon_within <- O
    sigma_epsilon_within <- O
    lowertri_epsilon_within <- O
    rho_epsilon_within <- O
    SD_epsilon_within <- O

    omega_epsilon_between <- O
    delta_epsilon_between <- O
    kappa_epsilon_between <- O
    sigma_epsilon_between <- O
    lowertri_epsilon_between <- O
    rho_epsilon_between <- O
    SD_epsilon_between <- O

    # No residuals, so no residual temporal effects either:
    beta_epsilon <- O
    PDC_epsilon <- O
  }
  
  # Number of measurements:
  nTime <- ncol(vars)

  # The dlvm1 model requires at least two measurements per person (the
  # derivatives and implied structures use lag-1 blocks, which degenerate
  # at a single wave):
  if (nTime < 2){
    stop("At least two waves/measurements per person are required: the 'vars' design matrix has only one column.")
  }

  # Residual temporal effects: translate the "diag" shorthand (each
  # indicator its own residual autoregression) into a pattern matrix:
  if (is.character(beta_epsilon) && length(beta_epsilon) == 1 && beta_epsilon == "diag"){
    beta_epsilon <- diag(nVar)
  }

  # A non-zero beta_epsilon needs at least three waves to be identified:
  # with two waves, the residual autoregression adds one unknown per element
  # without adding identifying moment equations (the lag-2 covariance block
  # is needed to separate the residual decay from the stable between-person
  # residual variance and the latent dynamics):
  .res_temporal_arg <- if (temporal_residual == "PDC") PDC_epsilon else beta_epsilon
  .beta_eps_nonzero <- !((is.character(.res_temporal_arg) && length(.res_temporal_arg) == 1 && .res_temporal_arg %in% c("zero","empty")) ||
                           (is.numeric(.res_temporal_arg) && all(.res_temporal_arg == 0)))
  if (.beta_eps_nonzero && nTime < 3){
    warning("A non-zero 'beta_epsilon' (residual temporal effects) is not identified with only two waves; at least three waves are required.")
  }

  # Number of latents:
  nLat <- ncol(lambda)
  
  # Number of latents at within level:
  # nLat <- ncol(lambda_within)
  
  # Number of latents at between level:
  # nLat <- ncol(lambda_between)
  
  # row names:
  if (is.null(rownames(vars))){
    rownames(vars) <- paste0("V",seq_len(nrow(vars)))
  }
  varnames <- rownames(vars)
  
  # col names:
  if (is.null(colnames(vars))){
    colnames(vars) <- paste0("T",seq_len(ncol(vars)))
  }
  timenames <- colnames(vars)
  
  # Latents:
  # if (missing(latents)){
  #   latents <- paste0("Eta_within_",seq_len(nLat))
  # }
  # if (length(latents) != nLat){
  #   stop("Length of 'latents' is not equal to number of latent variables in model.")
  # }
  # if (missing(latents)){
  #   latents <- paste0("Eta_between_",seq_len(nLat))
  # }
  # if (length(latents) != nLat){
  #   stop("Length of 'latents' is not equal to number of latent variables in model.")
  # }
  if (missing(latents)){
    if (identical(lambda,diag(nVar))){
      latents <- varnames
    } else {
      latents <- paste0("Eta_",seq_len(nLat))  
    }
    
  }
  if (length(latents) != nLat){
    stop("Length of 'latents' is not equal to number of latent variables in model.")
  }
  
  # Generate model object:
  model <- generate_psychonetrics(model = "dlvm1", 
                                  types = list(
                                    within_latent = within_latent, between_latent = between_latent,
                                    within_residual = within_residual, between_residual = between_residual,
                                    temporal_latent = temporal_latent, temporal_residual = temporal_residual,
                                    mean_structure = mean_structure
                                  ),
                                  sample = sampleStats,computed = FALSE, 
                                  equal = equal,
                                  optimizer = defaultoptimizer(), estimator = estimator, distribution = "Gaussian",
                                  identification=identification, verbose = verbose)
  
  # Number of groups:
  nGroup <- nrow(model@sample@groups)
  
  nAllVar <- length(allVars)
  
  # Add number of observations:
  model@sample@nobs <-  
    nAllVar * (nAllVar+1) / 2 * nGroup + # Covariances per group
    nAllVar * nGroup # Means per group
  
  # Model matrices:
  modMatrices <- list()
  
  ### STARTING VALUES ###
  
  # Means the same for each variant:
  
  # Expected means:
  expMeans <- lapply(model@sample@means, function(x)tapply(x,timePerVar,mean,na.rm=TRUE))

  if (mean_structure == "free"){
    # Wave-specific means: the item intercepts (nu) become wave-specific, one
    # per variable--wave combination in the design, which saturates the mean
    # structure. The latent means (mu_eta) stay fixed to zero for
    # identification (as with a stationary mean structure): wave-specific
    # intercepts and wave-specific latent means are not jointly identified, and
    # the intercepts keep the mean structure saturated so that the baseline
    # model (which has saturated wave-specific means) stays nested.

    # Observed means per variable--wave combination (variable--wave
    # combinations not in the design are filled with the variable's average
    # across waves, for start values only):
    expMeansPerWave <- lapply(seq_along(model@sample@means),function(g){
      out <- matrix(NA_real_, nVar, nTime)
      out[as.vector(design) == 1] <- model@sample@means[[g]]
      for (v in seq_len(nVar)){
        out[v,!is.finite(out[v,])] <- expMeans[[g]][v]
      }
      out
    })

    # Fix the wave-specific intercepts:
    modMatrices$nu <- matrixsetup_mu(nu,nNode = nVar, nGroup = nGroup, labels = varnames,equal = "nu" %in% equal,
                                     expmeans = expMeansPerWave, sampletable = sampleStats, name = "nu",
                                     nTime = nTime, design = design, timelabels = timenames)

    # Fix between-subject means (fixed to zero by identify()):
    modMatrices$mu_eta <- matrixsetup_mu(mu_eta,nNode = nLat, nGroup = nGroup, labels = latents, equal = "mu_eta" %in% equal,
                                         expmeans = lapply(1:nGroup,function(x)rep(0, nLat)), sampletable = sampleStats, name = "mu_eta")

  } else {
    # Fix nu
    modMatrices$nu <- matrixsetup_mu(nu,nNode = nVar, nGroup = nGroup, labels = varnames,equal = "nu" %in% equal,
                                     expmeans = expMeans, sampletable = sampleStats, name = "nu")

    # Fix between-subject means:
    modMatrices$mu_eta <- matrixsetup_mu(mu_eta,nNode = nLat, nGroup = nGroup, labels = latents, equal = "mu_eta" %in% equal,
                                         expmeans = lapply(1:nGroup,function(x)rep(0, nLat)), sampletable = sampleStats, name = "mu_eta")
  }

  
  # 23/08/2023: Attempt at better starting values
  if (start == "psychonetrics"){
    
    # Makelist:
    makelist <- function(x){
      if (!is.list(x)) {
        x <- list(x)
      }
      x
    }
    
    # Setup lambda:
    modMatrices$lambda <-  matrixsetup_lambda(lambda,
                                       nGroup = nGroup,
                                       # expcov = lapply(1:nGroup,function(x)diag(1,nVar)),
                                       observednames = varnames,
                                       latentnames = latents,
                                       sampletable = sampleStats,
                                       equal = "lambda" %in% equal,
                                       name = "lambda",
                                       start = makelist(getmatrix(start_mod, "lambda")))
    
    # Setup latent varcov:
    sigma_zeta_within_start <- 
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma = sigma_zeta_within,
                                         lowertri = lowertri_zeta_within,
                                         omega = omega_zeta_within,
                                         delta = delta_zeta_within,
                                         kappa = kappa_zeta_within, rho = rho_zeta_within, SD = SD_zeta_within,
                                         type = within_latent,
                                         name= "zeta_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = makelist(getmatrix(start_mod, "sigma_zeta_within")),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup Beta (raw or PDC parameterization):
    if (temporal_latent == "raw"){
      modMatrices$beta <- matrixsetup_beta(beta, 
                                           name = "beta",
                                           nNode = nLat, 
                                           nGroup = nGroup, 
                                           labels = latents,
                                           start = makelist(getmatrix(start_mod, "beta")),
                                           equal = "beta" %in% equal, sampletable = sampleStats)
    } else {
      modMatrices$PDC <- matrixsetup_PDC(PDC,
                                         name = "PDC",
                                         nNode = nLat,
                                         nGroup = nGroup,
                                         labels = latents,
                                         equal = "PDC" %in% equal, sampletable = sampleStats,
                                         betastart = makelist(getmatrix(start_mod, "beta")),
                                         expcov = makelist(getmatrix(start_mod, "sigma_zeta_within")))
    }
    
    
    # Setup residuals:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_within,lowertri_epsilon_within,omega_epsilon_within,delta_epsilon_within,kappa_epsilon_within, rho = rho_epsilon_within, SD = SD_epsilon_within,
                                         type = within_residual,
                                         name= "epsilon_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = makelist(getmatrix(start_mod, "sigma_epsilon_within")),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))

    # Setup beta_epsilon (residual temporal effects; warm-start from the
    # supplied model when it contains the matrix; raw or PDC
    # parameterization):
    if (temporal_residual == "PDC"){
      modMatrices$PDC_epsilon <- matrixsetup_PDC(PDC_epsilon,
                                           name = "PDC_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "PDC_epsilon" %in% equal,
                                           sampletable = sampleStats)
    } else if ("beta_epsilon" %in% start_mod@matrices$name){
      modMatrices$beta_epsilon <- matrixsetup_beta(beta_epsilon,
                                           name = "beta_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           start = makelist(getmatrix(start_mod, "beta_epsilon")),
                                           equal = "beta_epsilon" %in% equal,
                                           sampletable = sampleStats)
    } else {
      modMatrices$beta_epsilon <- matrixsetup_beta(beta_epsilon,
                                           name = "beta_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "beta_epsilon" %in% equal,
                                           sampletable = sampleStats)
    }

    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_zeta_between,lowertri_zeta_between,omega_zeta_between,delta_zeta_between,kappa_zeta_between, rho = rho_zeta_between, SD = SD_zeta_between,
                                         type = between_latent,
                                         name= "zeta_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = makelist(getmatrix(start_mod, "sigma_zeta_between")),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup latent residual:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_between,lowertri_epsilon_between,omega_epsilon_between,delta_epsilon_between,kappa_epsilon_between, rho = rho_epsilon_between, SD = SD_epsilon_between,
                                         type = between_residual,
                                         name= "epsilon_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = makelist(getmatrix(start_mod, "sigma_epsilon_between")),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))
    
  } else if (start == "version2"){
    
    # The variables of the first wave are:
    firstVars <- apply(vars,1,function(x)na.omit(x)[1])
    
    # The variables of the second wave are:
    secondVars <- apply(vars,1,function(x)na.omit(x)[2])
    
    # The variables of the second to last wave are:
    almostlastVars <- apply(vars,1,function(x)na.omit(x)[length(na.omit(x))-1])
    
    # The variables of the last wave are:
    lastVars <- apply(vars,1,function(x)na.omit(x)[length(na.omit(x))])
    
    # Get some estimates per group:
    prior_estimates <- list()
    
    # loop per group:
    for (g in seq_len(nGroup)){
      prior_estimates[[g]] <- list()
      
      # First estimate the stationary distribution by averaging waves:
      prior_estimates[[g]]$stationary_estimate <- matrix(0,nrow(vars),nrow(vars))
      
      # And the lag-1 covariance structure:
      prior_estimates[[g]]$lag1_estimate <- matrix(0,nrow(vars),nrow(vars))
      
      # Loop over all pairs of variables:
      for (v in seq_len(nrow(vars))){
        for (v2 in seq_len(nrow(vars))){
          
          ### stationary estimate ###
          
          # Reset the count of pairs to zero:
          count <- 0
          
          # Loop over all time points:
          for (t in seq_len(ncol(vars))){
            
            # If both variables are included, include in the estimate:
            if (!is.na(vars[v,t]) && !is.na(vars[v2,t])){
              count <- count + 1
              prior_estimates[[g]]$stationary_estimate[v,v2] <- prior_estimates[[g]]$stationary_estimate[v,v2] + sampleStats@covs[[g]][vars[v,t],vars[v2,t]]
            } 
          }
          
          # Average the estimates:
          prior_estimates[[g]]$stationary_estimate[v,v2] <-  prior_estimates[[g]]$stationary_estimate[v,v2] / count
          
          
          ### lag-1 estimate ###
          
          # Reset the count of pairs to zero:
          count <- 0
          
          # Loop over all time points:
          for (t in seq_len(ncol(vars)-1)){
            
            # If both variables are included, include in the estimate:
            if (!is.na(vars[v,t+1]) && !is.na(vars[v2,t])){
              count <- count + 1
              prior_estimates[[g]]$lag1_estimate[v,v2] <- prior_estimates[[g]]$lag1_estimate[v,v2] + sampleStats@covs[[g]][vars[v,t+1],vars[v2,t]]
            } 
          }
          
          # Average the estimates:
          prior_estimates[[g]]$lag1_estimate[v,v2] <-  prior_estimates[[g]]$lag1_estimate[v,v2] / count
        }
      }
      
      # Spectral shift the stationary estimate:
      prior_estimates[[g]]$stationary_estimate <- spectralshift(prior_estimates[[g]]$stationary_estimate)
      
      # Finally, we also estimate the largest lag difference covariance structure, which will be the closest to the between person covariance structure:
      prior_estimates[[g]]$largest_lag_estimate <- sampleStats@covs[[g]][lastVars, firstVars]
      # prior_estimates[[g]]$between_cov_estimate <- spectralshift(0.5 * (prior_estimates[[g]]$largest_lag_estimate + t(prior_estimates[[g]]$largest_lag_estimate)))
      
      prior_estimates[[g]]$between_cov_estimate <- spectralshift(pmin(prior_estimates[[g]]$largest_lag_estimate ,t(prior_estimates[[g]]$largest_lag_estimate )))
      
      # Now we take the difference as estimate for the within person lag0 covaraince matrix:
      prior_estimates[[g]]$within_cov_estimate <- spectralshift(prior_estimates[[g]]$stationary_estimate -  prior_estimates[[g]]$between_cov_estimate)
      
      # And the lag1 estimate for within person model:
      prior_estimates[[g]]$within_lag1_estimate <- prior_estimates[[g]]$lag1_estimate -  prior_estimates[[g]]$between_cov_estimate
    }
    
    ### Run the lambda start values on the stationary distribution, within cov estimate and between cov estimate:
    lambda_stationary <-  matrixsetup_lambda(lambda, 
                                             expcov=lapply(prior_estimates,"[[","stationary_estimate"), 
                                             nGroup = nGroup, 
                                             observednames = varnames, 
                                             latentnames = latents,
                                             sampletable = sampleStats, 
                                             equal = "lambda" %in% equal,
                                             name = "lambda")
    
    lambda_within <-  matrixsetup_lambda(lambda, 
                                         expcov=lapply(prior_estimates,"[[","within_cov_estimate"), 
                                         nGroup = nGroup, 
                                         observednames = varnames, 
                                         latentnames = latents,
                                         sampletable = sampleStats, 
                                         equal = "lambda" %in% equal,
                                         name = "lambda")
    
    lambda_between <-  matrixsetup_lambda(lambda, 
                                          expcov=lapply(prior_estimates,"[[","between_cov_estimate"), 
                                          nGroup = nGroup, 
                                          observednames = varnames, 
                                          latentnames = latents,
                                          sampletable = sampleStats, 
                                          equal = "lambda" %in% equal,
                                          name = "lambda")
    
    # Lambda start values: average the stationary, within and between person start value estimates:
    modMatrices$lambda <- lambda_stationary
    modMatrices$lambda$start <- (1/3) * (lambda_stationary$start + lambda_within$start + lambda_between$start)
    
    # Now loop again per group to estimate beta and sigma_zeta_within:
    for (g in seq_len(nGroup)){
      
      # Fill in the sigma_zeta estimates:
      prior_estimates[[g]]$within_latent_cov_estimate <- lambda_within$sigma_zeta_start[,,g]
      prior_estimates[[g]]$between_latent_cov_estimate <- lambda_between$sigma_zeta_start[,,g] 
      
      # and sigma_epsilon estimates:
      prior_estimates[[g]]$within_resid_cov_estimate <- lambda_within$sigma_epsilon_start[,,g]
      prior_estimates[[g]]$between_resid_cov_estimate <- lambda_between$sigma_epsilon_start[,,g] 
      
      # Current within-person lambda estimate:
      curLam <- matrix(as.vector(lambda_within$start[,,g,drop=FALSE]),nVar,nLat)
      
      # If lambda is I then it is easy:
      if (ncol(curLam) == nrow(curLam) && identical(curLam,diag(nrow(curLam)))){
        
        # prior_estimates[[g]]$within_latent_cov_estimate <- prior_estimates[[g]]$within_cov_estimate 
        # 
        # prior_estimates[[g]]$between_latent_cov_estimate <- prior_estimates[[g]]$between_cov_estimate 
        
        # Lag-1 estimate:
        prior_estimates[[g]]$within_latent_lag1_estimate <-  prior_estimates[[g]]$within_lag1_estimate
        
        
        # Otherwise estimate:
      } else {
        
        
        # Pseudo inverse:
        inv <- corpcor::pseudoinverse(as.matrix(kronecker(curLam,curLam)))
        # # And obtain psi estimate (FIXME: this assumes no residual error...):
        # prior_estimates[[g]]$within_latent_cov_estimate <-  spectralshift(matrix(inv %*% as.vector(prior_estimates[[g]]$within_cov_estimate),nLat,nLat))
        # 
        # prior_estimates[[g]]$between_latent_cov_estimate <-  spectralshift(matrix(inv %*% as.vector(prior_estimates[[g]]$between_cov_estimate),nLat,nLat))
        # 
        # Lag-1 estimate:
        prior_estimates[[g]]$within_latent_lag1_estimate <-  matrix(inv %*% as.vector(prior_estimates[[g]]$within_lag1_estimate),nLat,nLat)
        
        # lag1 = beta * lag0
        # beta = lag1 * lag0^-1:
      }
      
      # Fix NA / NaN in lag-1 estimate:
      prior_estimates[[g]]$within_latent_lag1_estimate <- ifelse(is.finite(prior_estimates[[g]]$within_latent_lag1_estimate ), prior_estimates[[g]]$within_latent_lag1_estimate , 0)
      
      # Estimate for beta:
      prior_estimates[[g]]$beta_estimate <- prior_estimates[[g]]$within_latent_lag1_estimate  %*% solve_symmetric(prior_estimates[[g]]$within_latent_cov_estimate)
      
      # Scale by eigenvalue:
      EVs <- eigen(prior_estimates[[g]]$beta_estimate)$values
      ev_beta <- max(sqrt(Re(EVs)^2 + Im(EVs)^2))
      if (ev_beta > 0.9){
        scalar <- 0.9 / ev_beta
        prior_estimates[[g]]$beta_estimate <- scalar * prior_estimates[[g]]$beta_estimate 
      }
      # 
      # 
      # # Truncate beta estimate:
      # 
      # scalar <- min(1,(1/(nLat+1)) / mean(abs(c(prior_estimates[[g]]$beta_estimate))))
      # prior_estimates[[g]]$beta_estimate <- scalar * prior_estimates[[g]]$beta_estimate 
      # 
      # Hard truncate any above 0.5:
      prior_estimates[[g]]$beta_estimate[prior_estimates[[g]]$beta_estimate > 0.5] <- 0.5
      prior_estimates[[g]]$beta_estimate[prior_estimates[[g]]$beta_estimate < -0.5] <- -0.5
      
      ### TO AID ESTIMATION, TRUNCATE SOME MATRICES TO NOT CONTAIN TOO LARGE EFFECTS:
      
      # # Bound temporal between -0.1 and 0.1:
      # prior_estimates[[g]]$beta_estimate[diag(nrow(prior_estimates[[g]]$beta_estimate))!=1] <- pmin(0.1,pmax(-0.1, prior_estimates[[g]]$beta_estimate[diag(nrow(prior_estimates[[g]]$beta_estimate))!=1]))
      # # And the diagonal between 0 and 0.5:
      # prior_estimates[[g]]$beta_estimate[diag(prior_estimates[[g]]$beta_estimate)] <- pmin(0.5,pmax(0,prior_estimates[[g]]$beta_estimate[diag(prior_estimates[[g]]$beta_estimate)]))
      # 
      # # Bind all covariance matrices to not have absolute covariances > 0.5:
      # prior_estimates[[g]]$within_latent_cov_estimate <- maxcor(prior_estimates[[g]]$within_latent_cov_estimate,0.1)
      # prior_estimates[[g]]$within_resid_cov_estimate <- maxcor(prior_estimates[[g]]$within_resid_cov_estimate,0.1)
      # prior_estimates[[g]]$between_latent_cov_estimate <- maxcor(prior_estimates[[g]]$between_latent_cov_estimate,0.1)
      # prior_estimates[[g]]$within_resid_cov_estimate <- maxcor(prior_estimates[[g]]$within_resid_cov_estimate,0.1)
    }
  
    
    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma = sigma_zeta_within,
                                         lowertri = lowertri_zeta_within,
                                         omega = omega_zeta_within,
                                         delta = delta_zeta_within,
                                         kappa = kappa_zeta_within, rho = rho_zeta_within, SD = SD_zeta_within,
                                         type = within_latent,
                                         name= "zeta_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = lapply(prior_estimates,"[[","within_latent_cov_estimate"),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    
    # Setup Beta (raw or PDC parameterization):
    if (temporal_latent == "raw"){
      modMatrices$beta <- matrixsetup_beta(beta, 
                                           name = "beta",
                                           nNode = nLat, 
                                           nGroup = nGroup, 
                                           labels = latents,
                                           equal = "beta" %in% equal, 
                                           start = lapply(prior_estimates,"[[","beta_estimate"),
                                           sampletable = sampleStats)
    } else {
      modMatrices$PDC <- matrixsetup_PDC(PDC,
                                         name = "PDC",
                                         nNode = nLat,
                                         nGroup = nGroup,
                                         labels = latents,
                                         equal = "PDC" %in% equal, sampletable = sampleStats,
                                         betastart = lapply(prior_estimates,"[[","beta_estimate"),
                                         expcov = lapply(prior_estimates,"[[","within_latent_cov_estimate"))
    }
    
    
    # Setup residuals:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_within,lowertri_epsilon_within,omega_epsilon_within,delta_epsilon_within,kappa_epsilon_within, rho = rho_epsilon_within, SD = SD_epsilon_within,
                                         type = within_residual,
                                         name= "epsilon_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(prior_estimates,"[[","within_resid_cov_estimate"),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))

    # Setup beta_epsilon (residual temporal effects; zero by default; raw
    # or PDC parameterization):
    if (temporal_residual == "raw"){
      modMatrices$beta_epsilon <- matrixsetup_beta(beta_epsilon,
                                           name = "beta_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "beta_epsilon" %in% equal,
                                           sampletable = sampleStats)
    } else {
      modMatrices$PDC_epsilon <- matrixsetup_PDC(PDC_epsilon,
                                           name = "PDC_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "PDC_epsilon" %in% equal,
                                           sampletable = sampleStats)
    }

    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_zeta_between,lowertri_zeta_between,omega_zeta_between,delta_zeta_between,kappa_zeta_between, rho = rho_zeta_between, SD = SD_zeta_between,
                                         type = between_latent,
                                         name= "zeta_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = lapply(prior_estimates,"[[","between_latent_cov_estimate"),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup latent residual:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_between,lowertri_epsilon_between,omega_epsilon_between,delta_epsilon_between,kappa_epsilon_between, rho = rho_epsilon_between, SD = SD_epsilon_between,
                                         type = between_residual,
                                         name= "epsilon_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(prior_estimates,"[[","between_resid_cov_estimate"),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))

  } else if (start == "version1"){
    # Starting values as implemented up to version 0.11
    
    
    # FIXME: simple start values for now...
    
    # T=1 cov structure:
    firstVars <- apply(vars,1,function(x)na.omit(x)[1])
    secondVars <- apply(vars,1,function(x)na.omit(x)[2])
    firstSigma0 <- lapply(sampleStats@covs,function(x)spectralshift(x[firstVars,firstVars]))
    firstSigma1 <- lapply(sampleStats@covs,function(x)spectralshift(x[secondVars,firstVars]))
    
    # Setup lambda:
    modMatrices$lambda <- matrixsetup_lambda(lambda, expcov=firstSigma0, nGroup = nGroup, observednames = varnames, latentnames = latents,
                                             sampletable = sampleStats, name = "lambda")
    
    # If beta = 0, these sort of estimate the within and between subject covs:
    prior_bet_cov <- lapply(firstSigma1,function(x)spectralshift(0.5*(x+t(x))))
    prior_wit_cov <- lapply(seq_along(firstSigma1),function(i)spectralshift(firstSigma0[[i]] - prior_bet_cov[[i]]))
    
    
    # # Setup lambda_within:
    # modMatrices$lambda_within <- matrixsetup_lambda(lambda_within, expcov=prior_wit_cov, nGroup = nGroup, observednames = sampleStats@variables$label, latentnames = latents,
    #                                          sampletable = sampleStats, name = "lambda_within")
    
    
    # Quick and dirty sigma_zeta_within estimate:
    prior_sig_zeta_within <- lapply(seq_along(firstSigma1),function(i){
      
      # Let's take a pseudoinverse:
      curLam <- matrix(as.vector(modMatrices$lambda$start[,,i,drop=FALSE]),nVar,nLat)
      
      # If lambda is I then it is easy:
      if (ncol(curLam) == nrow(curLam) && identical(curLam,diag(nrow(curLam)))){
        # FIXME: This used to be /2, but direct estimate seems better?
        return(prior_wit_cov[[i]]) 
        
        # Otherwise estimate:
      } else {
        
        inv <- corpcor::pseudoinverse(as.matrix(kronecker(curLam,curLam)))
        # And obtain psi estimate:
        matrix(inv %*% as.vector(prior_wit_cov[[i]])/2,nLat,nLat)    
      }
      
    })
    
    
    
    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma = sigma_zeta_within,lowertri = lowertri_zeta_within,omega = omega_zeta_within,delta = delta_zeta_within,kappa = kappa_zeta_within, rho = rho_zeta_within, SD = SD_zeta_within,
                                         type = within_latent,
                                         name= "zeta_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = prior_sig_zeta_within,
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup Beta (raw or PDC parameterization):
    if (temporal_latent == "raw"){
      modMatrices$beta <- matrixsetup_beta(beta, 
                                           name = "beta",
                                           nNode = nLat, 
                                           nGroup = nGroup, 
                                           labels = latents,
                                           equal = "beta" %in% equal, sampletable = sampleStats)
    } else {
      modMatrices$PDC <- matrixsetup_PDC(PDC,
                                         name = "PDC",
                                         nNode = nLat,
                                         nGroup = nGroup,
                                         labels = latents,
                                         equal = "PDC" %in% equal, sampletable = sampleStats)
    }
    
    
    # Setup residuals:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_within,lowertri_epsilon_within,omega_epsilon_within,delta_epsilon_within,kappa_epsilon_within, rho = rho_epsilon_within, SD = SD_epsilon_within,
                                         type = within_residual,
                                         name= "epsilon_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nVar)),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))

    # Setup beta_epsilon (residual temporal effects; zero by default; raw
    # or PDC parameterization):
    if (temporal_residual == "raw"){
      modMatrices$beta_epsilon <- matrixsetup_beta(beta_epsilon,
                                           name = "beta_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "beta_epsilon" %in% equal,
                                           sampletable = sampleStats)
    } else {
      modMatrices$PDC_epsilon <- matrixsetup_PDC(PDC_epsilon,
                                           name = "PDC_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "PDC_epsilon" %in% equal,
                                           sampletable = sampleStats)
    }

    # Between-case effects:
    # Setup lambda_between:
    # modMatrices$lambda_between <- matrixsetup_lambda(lambda_between, expcov=prior_bet_cov, nGroup = nGroup, observednames = sampleStats@variables$label, latentnames = latents,
    #                                                 sampletable = sampleStats, name = "lambda_between")
    # 
    
    
    # Quick and dirty sigma_zeta_between estimate:
    prior_sig_zeta_between <- lapply(seq_along(firstSigma1),function(i){
      # Let's take a pseudoinverse:
      curLam <- matrix(as.vector(modMatrices$lambda$start[,,i,drop=FALSE]),nVar,nLat)
      
      inv <- corpcor::pseudoinverse(as.matrix(kronecker(curLam,curLam)))
      
      # And obtain psi estimate:
      matrix(inv %*% as.vector(prior_bet_cov[[i]])/2,nLat,nLat)
    })
    
    
    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_zeta_between,lowertri_zeta_between,omega_zeta_between,delta_zeta_between,kappa_zeta_between, rho = rho_zeta_between, SD = SD_zeta_between,
                                         type = between_latent,
                                         name= "zeta_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = prior_sig_zeta_between,
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup latent residual:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_between,lowertri_epsilon_between,omega_epsilon_between,delta_epsilon_between,kappa_epsilon_between, rho = rho_epsilon_between, SD = SD_epsilon_between,
                                         type = between_residual,
                                         name= "epsilon_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nVar)),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))
    
  } else if (start == "simple"){
    
    # Simple starting values
    
    # Setup lambda:
    modMatrices$lambda <- matrixsetup_lambda(lambda,
                                             nGroup = nGroup,
                                             expcov = lapply(1:nGroup,function(x)diag(1,nVar)),
                                             observednames = varnames,
                                             latentnames = latents,
                                             sampletable = sampleStats,
                                             equal = "lambda" %in% equal,
                                             name = "lambda",
                                             simple = TRUE)
    
    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma = sigma_zeta_within,
                                         lowertri = lowertri_zeta_within,
                                         omega = omega_zeta_within,
                                         delta = delta_zeta_within,
                                         kappa = kappa_zeta_within, rho = rho_zeta_within, SD = SD_zeta_within,
                                         type = within_latent,
                                         name= "zeta_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nLat)),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup Beta (raw or PDC parameterization):
    if (temporal_latent == "raw"){
      modMatrices$beta <- matrixsetup_beta(beta, 
                                           name = "beta",
                                           nNode = nLat, 
                                           nGroup = nGroup, 
                                           labels = latents,
                                           start = lapply(1:nGroup,function(x)diag(0.1,nLat)),
                                           equal = "beta" %in% equal, sampletable = sampleStats)
    } else {
      modMatrices$PDC <- matrixsetup_PDC(PDC,
                                         name = "PDC",
                                         nNode = nLat,
                                         nGroup = nGroup,
                                         labels = latents,
                                         equal = "PDC" %in% equal, sampletable = sampleStats,
                                         betastart = lapply(1:nGroup,function(x)diag(0.1,nLat)),
                                         expcov = lapply(1:nGroup,function(x)diag(0.5,nLat)))
    }
    
    
    # Setup residuals:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_within,lowertri_epsilon_within,omega_epsilon_within,delta_epsilon_within,kappa_epsilon_within, rho = rho_epsilon_within, SD = SD_epsilon_within,
                                         type = within_residual,
                                         name= "epsilon_within",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nVar)),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))

    # Setup beta_epsilon (residual temporal effects; zero by default; raw
    # or PDC parameterization):
    if (temporal_residual == "raw"){
      modMatrices$beta_epsilon <- matrixsetup_beta(beta_epsilon,
                                           name = "beta_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "beta_epsilon" %in% equal,
                                           sampletable = sampleStats)
    } else {
      modMatrices$PDC_epsilon <- matrixsetup_PDC(PDC_epsilon,
                                           name = "PDC_epsilon",
                                           nNode = nVar,
                                           nGroup = nGroup,
                                           labels = varnames,
                                           equal = "PDC_epsilon" %in% equal,
                                           sampletable = sampleStats)
    }

    # Setup latent varcov:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_zeta_between,lowertri_zeta_between,omega_zeta_between,delta_zeta_between,kappa_zeta_between, rho = rho_zeta_between, SD = SD_zeta_between,
                                         type = between_latent,
                                         name= "zeta_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nLat,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nLat)),
                                         nGroup = nGroup,
                                         labels = latents
                     ))
    
    # Setup latent residual:
    modMatrices <- c(modMatrices,
                     matrixsetup_flexcov(sigma_epsilon_between,lowertri_epsilon_between,omega_epsilon_between,delta_epsilon_between,kappa_epsilon_between, rho = rho_epsilon_between, SD = SD_epsilon_between,
                                         type = between_residual,
                                         name= "epsilon_between",
                                         sampleStats= sampleStats,
                                         equal = equal,
                                         nNode = nVar,
                                         expCov = lapply(1:nGroup,function(x)diag(0.5,nVar)),
                                         nGroup = nGroup,
                                         labels = varnames
                     ))
    
  }
  
  ### OLD STARTING VALUES BELOW ###
  
  
  # 
  # Generate the full parameter table:
  pars <- do.call(generateAllParameterTables, modMatrices)
  
  # Store in model:
  model@parameters <- pars$partable
  model@matrices <- pars$mattable
  
  model@extramatrices <- list(
    # Entire duplication matrix needed for likelihood:
    D = psychonetrics::duplicationMatrix(nAllVar),
    
    # Duplication matrices:
    D_y = psychonetrics::duplicationMatrix(nVar),
    D_eta = psychonetrics::duplicationMatrix(nLat),
    # D_within = psychonetrics::duplicationMatrix(nLat),
    # D_between = psychonetrics::duplicationMatrix(nLat),
    
    # Strict duplication matrices:
    Dstar_y = psychonetrics::duplicationMatrix(nVar,diag = FALSE),
    Dstar_eta = psychonetrics::duplicationMatrix(nLat,diag = FALSE),
    # Dstar_within = psychonetrics::duplicationMatrix(nLat,diag = FALSE),
    # Dstar_between = psychonetrics::duplicationMatrix(nLat,diag = FALSE),  
    
    # Identity matrices:
    I_y = as(diag(nVar),"dMatrix"),
    I_eta = as(diag(nLat),"dMatrix"),
    # I_within = Diagonal(nLat),
    # I_between = Diagonal(nLat),
    
    # Diagonalization matrices:
    A_y = psychonetrics::diagonalizationMatrix(nVar),
    A_eta = psychonetrics::diagonalizationMatrix(nLat),
    # A_within = psychonetrics::diagonalizationMatrix(nLat),
    # A_between = psychonetrics::diagonalizationMatrix(nLat),
    
    # Commutation matrices:
    C_y_y = commutationMatrix(nVar, nVar),
    C_y_eta = commutationMatrix(nVar, nLat),
    C_eta_eta = commutationMatrix(nLat, nLat),
    
    # 
    # C_y_within = as(lavaan::lav_matrix_commutation(nVar, nLat),"sparseMatrix"),
    # C_within_within = as(lavaan::lav_matrix_commutation(nLat, nLat),"sparseMatrix"),
    # C_y_between = as(lavaan::lav_matrix_commutation(nVar, nLat),"sparseMatrix"),
    # C_between_between = as(lavaan::lav_matrix_commutation(nLat, nLat),"sparseMatrix"),
    # 
    # Elimination matrices:
    L_y = psychonetrics::eliminationMatrix(nVar),
    L_eta = psychonetrics::eliminationMatrix(nLat),
    
    # L_within = psychonetrics::eliminationMatrix(nLat),
    # L_between = psychonetrics::eliminationMatrix(nLat),
    
    design = design
  )
  
  
  # Come up with P...
  # Dummy matrix to contain indices:
  # Dummy matrices with indices. With a stationary mean structure the same nVar
  # mean elements are repeated at every wave; with wave-specific means every
  # variable--wave combination is its own element:
  if (mean_structure == "free"){
    muDummy <- matrix(seq_len(nVar*nTime))
  } else {
    muDummy <- matrix(rep(1:nVar,nTime))
  }
  sigDummy <- matrix(0,nVar,nVar)
  sigDummy[lower.tri(sigDummy,diag=TRUE)] <- max(muDummy) + seq_len(nVar*(nVar+1)/2)
  sigDummy[upper.tri(sigDummy)] <- t(sigDummy)[upper.tri(sigDummy)]
  
  U <- list(sigDummy)
  # Now make all lag-k blocks...
  # Form blocks:
  for (i in 1:(nTime-1)){
    U[[length(U) + 1]] <- matrix(max(unlist(U)) + seq_len(nVar^2), nVar, nVar)
  }
  
  allSigmas <- blockToeplitz(U)
  
  # Total number:
  totElements <- max(allSigmas)
  
  # Now subset with only observed:
  subMu <- muDummy[as.vector(design==1),,drop=FALSE]
  subSigmas <- allSigmas[as.vector(design==1),as.vector(design==1)]
  
  inds <- c(as.vector(subMu),subSigmas[lower.tri(subSigmas,diag=TRUE)])
  
  # P matrix:
  # P <- bdiag(Diagonal(nVar*2),sparseMatrix(j=seq_along(inds),i=inds))
  distVec <-  c(as.vector(subMu),subSigmas[lower.tri(subSigmas,diag=TRUE)])
  nTotal <- length(distVec)
  distVecrawts <- seq_along(distVec)[distVec!=0]
  distVec <- distVec[distVec!=0]
  # Now I can make the matrix:
  
  model@extramatrices$P <- sparseMatrix(
    i = distVecrawts, j = distVec, dims = c(nTotal, totElements)
  )
  
  model@extramatrices$P <- as( model@extramatrices$P, "dMatrix")
  # model@extramatrices$P <- sparseMatrix(j=seq_along(inds),i=order(inds))
  
  
  # Form the model matrices
  model@modelmatrices <- formModelMatrices(model)
  
  # Baseline model:
  baseline <- match.arg(baseline)
  
  ### Baseline model ###
  if (is.list(baseline_saturated)){
    model@baseline_saturated <- baseline_saturated
  } else if (isTRUE(baseline_saturated)){
    
    # Form baseline model:
    if (baseline ==  "stationary_random_intercept"){
      
      # Form the baseline model:
      model@baseline_saturated$baseline <- panelvar(data,
                                                 vars = vars,
                                                 groups = groups,
                                                 covs = covs,
                                                 means = means,
                                                 nobs = nobs,
                                                 missing = missing,
                                                 equal = equal,
                                                 estimator = estimator,
                                                 baseline_saturated = FALSE,
                                                 sampleStats = sampleStats,

                                                 # The baseline must be nested in
                                                 # the fitted model, so its mean
                                                 # structure matches:
                                                 stationary_means = stationary_means,

                                                 # Empty networks:
                                                 sigma_zeta_within = "diag",
                                                 sigma_zeta_between = "diag",
                                                 beta = "zero"
                                                 )

    } else if (baseline == "stationary"){
      
      # Form the baseline model:
      model@baseline_saturated$baseline <- panelvar(data,
                                                    vars = vars,
                                                    groups = groups,
                                                    covs = covs,
                                                    means = means,
                                                    nobs = nobs,
                                                    missing = missing,
                                                    equal = equal,
                                                    estimator = estimator,
                                                    baseline_saturated = FALSE,
                                                    sampleStats = sampleStats,

                                                    # The baseline must be nested
                                                    # in the fitted model, so its
                                                    # mean structure matches:
                                                    stationary_means = stationary_means,

                                                    # Empty networks:
                                                    sigma_zeta_within = "diag",
                                                    sigma_zeta_between = "zero",
                                                    beta = "zero"
      )
      
    } else if (baseline == "independence"){
      
      model@baseline_saturated$baseline <- varcov(data,
                                                  type = "chol",
                                                  lowertri = "empty",
                                                  vars = allVars,
                                                  groups = groups,
                                                  covs = covs,
                                                  means = means,
                                                  nobs = nobs,
                                                  missing = missing,
                                                  equal = equal,
                                                  estimator = estimator,
                                                  baseline_saturated = FALSE,
                                                  sampleStats = sampleStats)
      
    }
    
    
    # Add model:
    # model@baseline_saturated$baseline@fitfunctions$extramatrices$M <- Mmatrix(model@baseline_saturated$baseline@parameters)
    
    
    ### Saturated model ###
    # No `equal = equal`: the saturated reference is unconstrained per
    # group; cross-group equality belongs to the target/baseline only.
    model@baseline_saturated$saturated <- varcov(data,
                                                 type = "chol",
                                                 lowertri = "full",
                                                 vars = allVars,
                                                 groups = groups,
                                                 covs = covs,
                                                 means = means,
                                                 nobs = nobs,
                                                 missing = missing,
                                                 estimator = estimator,
                                                 baseline_saturated = FALSE,
                                                 sampleStats = sampleStats)
    
    # if not FIML/PFIML, Treat as computed:
    if (!estimator %in% c("FIML", "PFIML")){
      model@baseline_saturated$saturated@computed <- TRUE

      # FIXME: TODO
      model@baseline_saturated$saturated@objective <- psychonetrics_fitfunction(parVector(model@baseline_saturated$saturated),model@baseline_saturated$saturated)
    }
  }
  
  # Identify model:
  if (identify){
    model <- identify(model)
  }
  
  if (missing(optimizer)){
    model <- setoptimizer(model, "default")
  } else {
    model <- setoptimizer(model, optimizer)
  }

  # Setup PML/PFIML penalization:
  if (estimator %in% c("PML", "PFIML")) {
    model@penalty <- list(lambda = penalty_lambda, alpha = penalty_alpha)
    pen_mats <- if (missing(penalize_matrices)) defaultPenalizeMatrices(model) else penalize_matrices
    model <- penalize(model, matrix = pen_mats, lambda = penalty_lambda, log = FALSE)
    # Baseline/saturated models should use unpenalized estimator:
    base_est <- if (estimator == "PFIML") "FIML" else "ML"
    if (!is.null(model@baseline_saturated$baseline)) {
      model@baseline_saturated$baseline@estimator <- base_est
    }
    if (!is.null(model@baseline_saturated$saturated)) {
      model@baseline_saturated$saturated@estimator <- base_est
    }
  }

  # Return model:
  return(model)
}
