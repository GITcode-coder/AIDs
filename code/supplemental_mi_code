# Supplemental module for multiple-imputation model fitting and projections.
# Source this after the main Rhtml has defined its extraction and BCMC functions.
# run_full_pipeline rebuilds state/risk data, refits BCMC, and reruns Part 4
# projections for each completed imputation.

.mi_run_index <- 0L

run_full_pipeline <- function(completed_dataset, imp_id=NULL) {
  
  if (is.null(imp_id)) {
    .mi_run_index <<- .mi_run_index + 1L
    imp_id <- .mi_run_index
  } else {
    imp_id <- as.integer(imp_id)
    if (length(imp_id) != 1L || is.na(imp_id) || imp_id < 1L) {
      stop("imp_id must be one positive integer")
    }
    .mi_run_index <<- max(.mi_run_index, imp_id)
  }

  required <- c("flw", "mice_data", "imp_idx", "card_id", "X_1",
                "data_sur_extract_no_foreach", "beta_of_bcmc", "data_dir")
  missing <- required[!vapply(required, exists, logical(1), inherits=TRUE)]
  if (length(missing)) stop("MI pipeline missing objects: ", paste(missing, collapse=", "))
  if (!is.data.frame(completed_dataset) || !"log_cd4" %in% names(completed_dataset)) {
    stop("Each completed dataset must contain the completed log_cd4 column")
  }
  if (nrow(completed_dataset) != length(imp_idx)) {
    stop("Completed dataset row count does not match imp_idx")
  }
  imp_dir <- file.path(data_dir, sprintf("imputation_%02d", imp_id))
  dir.create(imp_dir, recursive=TRUE, showWarnings=FALSE)

  flw_i<-flw
  miss_local <- which(is.na(mice_data$log_cd4))
  miss_original <- imp_idx[miss_local]
  flw_i$cd4[miss_original] <- pmax(0,expm1(completed_dataset$log_cd4[miss_local]))
  #3). cd4 status classification
  flw_i$status <- NA_real_
  flw_i$status[flw_i$flw_sta == "死亡"] <- 3
  flw_i$status[is.na(flw_i$status) & flw_i$cd4 >= 200] <- 1
  flw_i$status[is.na(flw_i$status) & flw_i$cd4 < 200] <- 2
  
  K=max(flw_i$k)
  id=flw_i$id
  status=flw_i$status
  k=flw_i$k
  #同一患者同一月份有多条记录时，取按原始行顺序遇到的第一个非缺失状态。
  ids <- unique(flw_i$id)
  num <- length(ids)#6811
  # 确认 K 已定义；也可以按分析需要自行指定
  stopifnot(length(K) == 1L, !is.na(K), K >= 1L)
  
  id_idx <- match(flw_i$id, ids)
  month_idx <- flw_i$k
  
  bad_month <- !is.na(month_idx) &
    (month_idx < 1 | month_idx > K | month_idx != as.integer(month_idx))
  
  if (any(bad_month)) {
    stop("flw_i$k 中有超出 1:K 或非整数的月份值。")
  }
  
  keep <- !is.na(id_idx) &
    !is.na(month_idx) &
    !is.na(flw_i$status)
  
  cell_idx <- id_idx[keep] + (as.integer(month_idx[keep]) - 1L) * num
  
  first_record <- !duplicated(cell_idx)
  
  dat_mat <- matrix(NA_real_, nrow = num, ncol = K)
  dat_mat[cell_idx[first_record]] <- as.numeric(flw_i$status[keep][first_record])
  
  dat_i <- data.frame(
    id = ids,
    as.data.frame(dat_mat, check.names = FALSE),
    check.names = FALSE
  )
  names(dat_i) <- c("id", as.character(seq_len(K)))#6811
  #4）excluded in repeated measurements < Three times
  times <- aggregate(cd4_observed ~ id, data = flw_i, FUN = base::sum, na.rm = TRUE)
  names(times)[2] <- "times"
  eligible_id <- times$id[times$times >= 3]
  dat_1_i <- dat_i[dat_i$id %in% eligible_id, ]
  dat_1_i<-as.data.frame(dat_1_i)
  #dim(dat_1_i)[1]#5609
  #5). Entry age, excluding People aged<10； >65,and (6) those who died accidentally
  dat_2_i<-merge(dat_1_i,card_id,by="id")
  num=dim(dat_2_i)[1]#5014
  K=max(flw_i$k)
  
  n.cores <- detectCores()
  cl <- makeCluster(n.cores-1) 
  registerDoParallel(cl)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  dat_3_i<-foreach(i = 1:num,
                 .combine = rbind,
                 .errorhandling = "stop") %dopar% {
                   c <- dat_2_i[i, ]
                   c0 <- as.numeric(c[-1])
                   observed_idx <- which(!is.na(c0))
                   
                   if (length(observed_idx) > 0L) {
                     sit <- min(observed_idx)
                     end <- max(observed_idx)
                     if (sit < end) {
                       for (m in seq.int(sit + 1L, end)) {
                         if (is.na(c0[m])) {
                           c0[m] <- c0[m - 1L]
                         }}}
                   }
                   c(id = dat_2_i$id[i], c0)
                 }
  stopCluster(cl) 
  colnames(dat_3_i)<-c("id",1:K) 
  dat_3_i<-as.data.frame(dat_3_i)#5014
  #1.
  write.csv(dat_3_i,file.path(imp_dir, "dat_flw_1.csv"), row.names=FALSE)
  #————————————————
  #######2. Variable division of x
  flw_i$X<-flw_i$x
  flw_i$X[which(flw_i$x<=3)]<-1
  flw_i$X[which(flw_i$x>3)]<-0
  num=length(unique(flw_i$id))
  K=max(flw_i$k)
  #同一患者同一月份有多条记录时，取按原始行顺序遇到的第一个非缺失状态。
  X_2_i<-merge(X_1,dat_3_i,by="id")#5014
  X_2_i<-X_2_i[1:(K+1)]
  colnames(X_2_i)<-c("id",1:K) 
  X_2_i[,-1]<-apply(X_2_i[,-1],2,function(x){as.numeric(x)})
  X_2_i<-as.data.frame(X_2_i)
  num <- dim(X_2_i)[1]
  stopifnot(ncol(X_2_i) == K + 1L)
  stopifnot(ncol(X_2_i) == K + 1L)
  
  id_col <- X_2_i[[1]]
  X_mat <- as.matrix(X_2_i[, -1, drop = FALSE])
  storage.mode(X_mat) <- "numeric"
  
  # 首月缺失填 0
  X_mat[is.na(X_mat[, 1]), 1] <- 0
  
  # 后续月份缺失时沿用上月值
  if (ncol(X_mat) > 1L) {
    for (j in 2:ncol(X_mat)) {
      missing <- is.na(X_mat[, j])
      X_mat[missing, j] <- X_mat[missing, j - 1L]
    }
  }
  
  X_3_i <- data.frame(
    id = id_col,
    as.data.frame(X_mat, check.names = FALSE),
    check.names = FALSE
  )
  names(X_3_i) <- c("id", as.character(seq_len(K)))
  X_3_i<-as.data.frame(X_3_i)#5014
  #第一列为基线x
  #2.
  write.csv(X_3_i,file.path(imp_dir, "dat_x_1.csv"), row.names=FALSE)
  # Match the main analysis's covariate input while retaining the full calendar
  # ART matrix separately for the risk-row-by-sojourn-month BCMC construction.
  dat_flw_i<-dat_3_i[,-1]
  dat_x_i<-X_3_i[,-1]
  n_patients <-dim(dat_flw_i)[1] # The number of samples
  K0 <- dim(dat_flw_i)[2]
  q <- 1
  set.seed(123)
  x_list_i <- list()
  x_list_i[[1]] <- dat_x_i[,-1]#去掉基线
  names(x_list_i) <- c("Covariate1")
  C1_i<-data_sur_extract(dat_flw_i,x_list_i,q)
  #dim(C1_i)[1]#48863
  #3.
  write.csv(C1_i, file.path(imp_dir, "C_sample.csv"), row.names = FALSE)
  #######2).Estimation of BCMC across 4 transition
  data_sur_i<-C1_i
  M<-4
  K<-K0-1
  # dat_x retains all 156 calendar months; do not drop month 1.
  dat_x_var_i <- as.matrix(dat_x_i)
  storage.mode(dat_x_var_i) <- "numeric"
  stopifnot(ncol(dat_x_var_i) == K + 1L)
  bcmc_result_i<-beta_of_bcmc(data_sur_i,dat_x_var_i,M,K,s0=2.5,lamstar=0.05,
                            seed_base=20261010L + imp_id * 100000)
  bcmc_diag_detail_i <- do.call(rbind, lapply(seq_len(M), function(m) {
    cols <- ((m - 1L) * 2L + 1L):((m - 1L) * 2L + 2L)
    z <- bcmc_result_i$info_all[, cols, drop=FALSE]
    data.frame(transition=m, parameter=rownames(z), ESS=as.numeric(z[,1]),
               Rhat=as.numeric(z[,2]), row.names=NULL)
  }))
  bcmc_diag_summary_i <- do.call(rbind, lapply(seq_len(M), function(m) {
    z <- bcmc_diag_detail_i[bcmc_diag_detail_i$transition == m, , drop=FALSE]
    data.frame(transition=m, min_ESS=min(z$ESS, na.rm=TRUE),
               max_Rhat=max(z$Rhat, na.rm=TRUE),
               pass=all(is.finite(z$ESS)) && all(is.finite(z$Rhat)) &&
                 min(z$ESS, na.rm=TRUE) >= 400 && max(z$Rhat, na.rm=TRUE) <= 1.09)
  }))
  #4.
  write.csv(bcmc_diag_summary_i, file.path(imp_dir, "bcmc_diag_summary.csv"), row.names=FALSE)
  if (any(!bcmc_diag_summary_i$pass)) {
    warning("BCMC diagnostics failed the prespecified screen (ESS >= 400 and R-hat <= 1.09) for one or more transitions; downstream projections will continue and must be interpreted cautiously.")
  }
  bcmc_i<-bcmc_result_i$beta_post_all[1:K,]
  bcmc_posterior_i <- bcmc_result_i$bcmc_posterior
  lambda_posterior_i <- bcmc_result_i$lambda_posterior
  #5.
  saveRDS(lambda_posterior_i, file.path(imp_dir, "lambda_posterior.rds"))
  write.csv(bcmc_i, file.path(imp_dir, "bcmc.csv"), row.names=FALSE)
  saveRDS(bcmc_posterior_i, file.path(imp_dir, "bcmc_posterior.rds"))
  
  bcmc_fit_all_i<-bcmc_fitting(bcmc_i,bcmc_posterior_i,M,K)
  names(bcmc_fit_all_i) <- paste0("transition_", seq_len(4))
  saveRDS(bcmc_fit_all_i, file.path(imp_dir, "bcmc_fit_all.rds"))
  # Match Part 3: fit Weibull baseline-hazard parameters to each transition's
  # BCMC lambda posterior mean, rather than refitting sparse untreated events.
  transition <- data.frame(
    from = c("PFS", "PD", "PFS", "PD"),
    to   = c("PD", "PFS", "Death", "Death")
  )
  
  params_est_i <- vector("list", 4L)
  lambda_weibull_diagnostics_i <- vector("list", 4L) 
  a <- 0:K
  time_mid <- (a[-length(a)] + a[-1L]) / 2
  bin_width <- diff(a)
  
  for (m in 1:4) {
    lambda_draws <- as.matrix(lambda_posterior_i[[m]])
    if (ncol(lambda_draws) != K) {
      stop("转移 ", m, " 的 lambda_posterior 列数与 K 不一致")
    }
    
    storage.mode(lambda_draws) <- "numeric"
    
    # 用每个时间点的后验均值作为待拟合的分段风险曲线
    lambda_curve <- colMeans(lambda_draws, na.rm = TRUE)
    
    # 对数拟合要求风险率为正；排除非有限或非正的区间
    keep <- is.finite(lambda_curve) & lambda_curve > 0 &
      is.finite(time_mid) & time_mid > 0
    
    if (sum(keep) < 3L) {
      stop(
        "转移 ", m,
        " 可用于 Weibull 拟合的正风险区间少于 3 个；",
        "不宜生成 Weibull params_est。"
      )
    }
    
    # h0(t) = lambda_weibull * kappa * t^(kappa - 1)
    # 因此 log(h0(t)) 对 log(t) 为直线，区间宽度作为拟合权重
    fit <- lm(
      log(lambda_curve[keep]) ~ log(time_mid[keep]),
      weights = bin_width[keep]
    )
    
    intercept <- unname(coef(fit)[1])
    slope <- unname(coef(fit)[2])
    
    kappa <- 1 + slope
    if (!is.finite(kappa) || kappa <= 0) {
      stop(
        "转移 ", m, " 拟合得到 kappa <= 0，",
        "该后验风险曲线不能用有效 Weibull 风险函数表示。"
      )
    }
    
    # log(lambda_curve) 截距 = log(lambda_weibull * kappa)
    lambda_weibull <- exp(intercept) / kappa
    
    # 保持原 params_est 格式：
    # c(from, to, kappa, lambda, transition_id)
    params_est_i[[m]] <- c(
      transition$from[m],
      transition$to[m],
      kappa,
      lambda_weibull,
      m
    )
    
    fitted_hazard <- lambda_weibull * kappa * time_mid^(kappa - 1)
    
    lambda_weibull_diagnostics_i[[m]] <- data.frame(
      transition = m,
      n_intervals_used = sum(keep),
      kappa = kappa,
      lambda = lambda_weibull,
      weighted_log_R2 = summary(fit)$r.squared,
      weighted_log_RMSE = sqrt(
        weighted.mean(
          (log(lambda_curve[keep]) - log(fitted_hazard[keep]))^2,
          w = bin_width[keep]
        )
      )
    )
  }
  
  lambda_weibull_diagnostics_i <- do.call(rbind, lambda_weibull_diagnostics_i)
  #6. 
  write.csv(lambda_weibull_diagnostics_i, file.path(imp_dir, "lambda_weibull_diagnostics.csv"), row.names=FALSE)
  saveRDS(params_est_i, file.path(imp_dir, "params_est.rds"))
  
  dat_flw_i<-read.csv(file.path(imp_dir, "dat_flw_1.csv"))
  dat_flw_i<-dat_flw_i[,-1]
  params_est_i<- readRDS(file.path(imp_dir, "params_est.rds"))
  bcmc_fit_all_i<- readRDS(file.path(imp_dir, "bcmc_fit_all.rds"))
  n_patients <-dim(dat_flw_i)[1] 
  K0 <- dim(dat_flw_i)[2]
  M<-4
  K<-K0-1
  
  sit<-apply(dat_flw_i,1,function(x){min(which(is.na(x)==FALSE))})
  first<-c()
  for(i in 1:length(sit)){
    first[i]<-dat_flw_i[i,sit[i]]
  }
  p1_i<-(table(first)/length(sit))[1]
  
  beta_i <- log(do.call(rbind, lapply(bcmc_fit_all_i, function(x) as.numeric(x[,1]))))
  beta_list_i <- list(Covariate1=beta_i)
  
  n_sim_i <- 500L
  n_cycle_i <-100L
  part4_dir <- imp_dir
  part4_mi <- run_part4_mi(
    beta_list_i, params_est_i, K, p1_i,
    n_sim_mi = n_sim_i,
    n_cycle_mi = n_cycle_i,
    seed_mi = 20261010L + imp_id * 1000000L
  )
  
  # Figure 2: 与主分析一样，每个 list 中的转移矩阵按列合并后写 CSV。
  #write.csv(do.call(cbind, part4_mi$figure2_sur),file.path(imp_dir, "figure2_sur.csv"),row.names = FALSE)
  #write.csv(do.call(cbind, part4_mi$figure2_sur_med),file.path(imp_dir, "figure2_sur_med.csv"),row.names = FALSE)
  #write.csv(do.call(cbind, part4_mi$figure2_t_p),file.path(imp_dir, "figure2_t_p.csv"),row.names = FALSE)
  
  # Figure 4: 保留每个转移的 cycle × (K + 1) 矩阵；
  # Control 在最后一列。med_all 和原始 sim_data_by_kk 不输出。
  #saveRDS(part4_mi$figure4_med_all_cycle,file.path(imp_dir, "figure4_med_all_cycle.rds"))
  #saveRDS(part4_mi$figure4_turning_interval,file.path(imp_dir, "figure4_turning_interval.rds"))
  
  # Figure 3 和 Monte Carlo 汇总表。
  #write.csv(part4_mi$mc_summary_table,file.path(imp_dir, "mc_summary_table.csv"),row.names = FALSE)
  #write.csv(part4_mi$figure3_state_occupancy,file.path(imp_dir, "figure3_state_occupancy.csv"),row.names = FALSE)
  #saveRDS(part4_mi$figure3_bar_rows,file.path(imp_dir, "figure3_bar_rows.rds"))
  
  # run_full_pipeline() 和 Part 6 还会用这个表跨插补集汇总转折点。
  #write.csv(part4_mi$turning_points,file.path(imp_dir, "turning_points.csv"),row.names = FALSE)
  
  result <- list(
    imputation = imp_id,
    part4 = part4_mi,
    turning_points = transform(part4_mi$turning_points,imputation = imp_id)
  )
  saveRDS(result,file.path(imp_dir, sprintf("mi_imputation_%02d.rds", imp_id)))
  result
}


# Re-run the Part 4 projection calculations within each completed dataset.
# Outputs are conditional Monte Carlo summaries for that imputation.
run_part4_mi <- function(
    beta_list_mi, params_est_mi, K_mi, p1_mi,
    n_sim_mi = 500L, n_cycle_mi = 100L,
    seed_mi = 20261010L
) {
  required <- c(
    "sim_kk_tran",
    "data_sur_extract_no_foreach",
    "safe_t_summary",
    "safe_t_test",
    "analyze_med_all_cycle"
  )
  missing <- required[
    !vapply(required, exists, logical(1), inherits = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Part 4 MI module missing: ",
      paste(missing, collapse = ", ")
    )
  }
  
  K_mi <- as.integer(K_mi)
  n_sim_mi <- as.integer(n_sim_mi)
  n_cycle_mi <- as.integer(n_cycle_mi)
  
  if (length(K_mi) != 1L || is.na(K_mi) || K_mi < 1L ||
      length(n_sim_mi) != 1L || is.na(n_sim_mi) ||
      n_sim_mi < 2L ||
      length(n_cycle_mi) != 1L || is.na(n_cycle_mi) ||
      n_cycle_mi < 2L) {
    stop("K_mi, n_sim_mi, or n_cycle_mi is invalid.")
  }
  
  if (!requireNamespace("foreach", quietly = TRUE) ||
      !requireNamespace("doParallel", quietly = TRUE) ||
      !requireNamespace("doRNG", quietly = TRUE)) {
    stop("Parallel MI projection requires foreach, doParallel, and doRNG.")
  }
  library(foreach)
  set.seed(seed_mi)
  
  transitions <- 1:3
  K0 <- K_mi + 1L
  
  # Index 1:K = ART initiation months; index K0 = Control.
  curve_array <- array(
    NA_real_,
    dim = c(3L, K0, n_cycle_mi, K_mi)
  )
  median_array <- array(
    NA_real_,
    dim = c(3L, K0, n_cycle_mi)
  )
  occupancy_array <- array(
    NA_real_,
    dim = c(3L, K0, n_cycle_mi, K_mi + 1L)
  )
  
  average_finite <- function(x) {
    x <- as.numeric(x)
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }
  
  estimate_one_transition <- function(risk, tr) {
    z <- risk[risk$m == tr, , drop = FALSE]
    
    if (!nrow(z)) {
      return(list(
        curve = rep(NA_real_, K_mi),
        median = NA_real_
      ))
    }
    
    fit_km <- tryCatch(
      survival::survfit(
        survival::Surv(y, sigema) ~ 1,
        data = z
      ),
      error = function(e) NULL
    )
    
    median_value <- if (is.null(fit_km)) {
      NA_real_
    } else {
      unname(summary(fit_km)$table["median"])
    }
    
    fit_weibull <- tryCatch(
      survival::survreg(
        survival::Surv(y, sigema) ~ 1,
        data = z,
        dist = "weibull"
      ),
      error = function(e) NULL
    )
    
    survival_curve <- if (is.null(fit_weibull)) {
      rep(NA_real_, K_mi)
    } else {
      scale <- exp(unname(stats::coef(fit_weibull)[1]))
      shape <- 1 / fit_weibull$scale
      exp(-((seq_len(K_mi) / scale)^shape))
    }
    
    list(
      curve = survival_curve,
      median = median_value
    )
  }
  
  # Keep the worker helper's closure small: it only needs K_mi.
  estimate_env <- new.env(parent = baseenv())
  estimate_env$K_mi <- K_mi
  environment(estimate_one_transition) <- estimate_env
  
  available_cores <- parallel::detectCores(logical = FALSE)
  if (length(available_cores) != 1L ||
      !is.finite(available_cores) || available_cores < 1L) {
    available_cores <- 2L
  }
  default_workers <- min(8L, max(1L, available_cores - 1L))
  n_workers <- getOption("mi_n_workers", default_workers)
  if (length(n_workers) != 1L || !is.finite(n_workers) ||
      n_workers < 1L || n_workers != as.integer(n_workers)) {
    stop("Option mi_n_workers must be a positive integer.")
  }
  n_workers <- min(as.integer(n_workers), K0)
  
  cl <- parallel::makeCluster(n_workers)
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)
  doParallel::registerDoParallel(cl)
  doRNG::registerDoRNG(seed_mi)
  
  # sim_one_patient() reads q and K from its defining environment.
  # Set these on each worker to the MI values used by sim_kk_tran().
  q <- 1L
  K <- K_mi
  parallel::clusterExport(
    cl,
    c("sim_kk_tran", "sim_one_patient", "sample_tran_time",
      "sur_traj", "data_sur_extract_no_foreach", "q", "K"),
    envir = environment()
  )
  
  # One independent task per kk; each task retains the original cycle order.
  # kk=1:K means ART initiation month; kk=K0 is Control.
  kk_results <- foreach::foreach(
    kk = seq_len(K0),
    .packages = c("survival", "dplyr", "tidyr"),
    .noexport = c("sim_kk_tran", "data_sur_extract_no_foreach"),
    .errorhandling = "stop",
    .inorder = TRUE
  ) %dopar% {
    start_month <- if (kk == K0) NA_integer_ else kk
    
    x <- matrix(0, nrow = n_sim_mi, ncol = K_mi)
    if (!is.na(start_month)) {
      x[, start_month:K_mi] <- 1
    }
    x_list <- list(Covariate1 = x)
    
    curve_by_cycle <- array(
      NA_real_, dim = c(3L, n_cycle_mi, K_mi)
    )
    median_by_cycle <- matrix(
      NA_real_, nrow = 3L, ncol = n_cycle_mi
    )
    occupancy_by_cycle <- array(
      NA_real_, dim = c(3L, n_cycle_mi, K_mi + 1L)
    )
    
    for (cycle in seq_len(n_cycle_mi)) {
      cohort <- sim_kk_tran(
        beta_list_mi, x_list, K_mi, n_sim_mi,
        1L, p1_mi, params_est_mi
      )
      
      state_matrix <- as.matrix(cohort)
      if (ncol(state_matrix) != K_mi + 1L) {
        stop(
          "sim_kk_tran returned ", ncol(state_matrix),
          " time columns; expected ", K_mi + 1L, "."
        )
      }
      
      # The same cohort supplies occupancy and all three transitions.
      for (state_code in 1:3) {
        occupancy_by_cycle[state_code, cycle, ] <-
          colMeans(state_matrix == state_code, na.rm = TRUE)
      }
      
      risk <- data_sur_extract_no_foreach(cohort, x_list, 1L)
      risk <- risk[risk$m %in% c(1, 4, 5), , drop = FALSE]
      risk$m[risk$m == 5] <- 2L  # PHIV -> Death
      risk$m[risk$m == 4] <- 3L  # AHD -> Death
      
      for (tr in transitions) {
        est <- estimate_one_transition(risk, tr)
        curve_by_cycle[tr, cycle, ] <- est$curve
        median_by_cycle[tr, cycle] <- est$median
      }
    }
    
    list(
      curve = curve_by_cycle,
      median = median_by_cycle,
      occupancy = occupancy_by_cycle
    )
  }
  
  # Restore the original array dimensions and kk/cycle positions.
  for (kk in seq_len(K0)) {
    curve_array[, kk, , ] <- kk_results[[kk]]$curve
    median_array[, kk, ] <- kk_results[[kk]]$median
    occupancy_array[, kk, , ] <- kk_results[[kk]]$occupancy
  }
  rm(kk_results)
  
  # 启动情景的内部索引与主分析 kk 一致；Control 位于 K0。
  scenario_starts <- list(
    control = K0,
    ART_start_6 = 6L,
    ART_start_12 = 12L,
    ART_start_24 = 24L,
    ART_start_60 = 60L,
    ART_start_ge_72_months = c(72L, 96L, 120L, 144L)
  )
  scenario_starts <- lapply(scenario_starts, function(idx) {
    idx[idx >= 1L & idx <= K0]
  })
  scenario_starts <- scenario_starts[lengths(scenario_starts) > 0L]
  scenario_order <- names(scenario_starts)
  
  # 多个启动月份的情景先在 cycle 内平均，再汇总 cycle。
  scenario_curve_array <- array(
    NA_real_,
    dim = c(3L, length(scenario_order), n_cycle_mi, K_mi),
    dimnames = list(
      paste0("transition_", transitions),
      scenario_order,
      NULL,
      NULL
    )
  )
  scenario_median_array <- array(
    NA_real_,
    dim = c(3L, length(scenario_order), n_cycle_mi),
    dimnames = list(
      paste0("transition_", transitions),   # 第 1 维：transition_1/2/3
      scenario_order,                        # 第 2 维：control / ART_start_...
      NULL                                   # 第 3 维：cycle，保持默认
    )
  )
  
  for (tr in transitions) {
    for (j in seq_along(scenario_order)) {
      starts <- scenario_starts[[scenario_order[j]]]
      
      for (cycle in seq_len(n_cycle_mi)) {
        for (month in seq_len(K_mi)) {
          scenario_curve_array[tr, j, cycle, month] <-
            average_finite(curve_array[tr, starts, cycle, month])
        }
        
        scenario_median_array[tr, j, cycle] <-
          average_finite(median_array[tr, starts, cycle])
      }
    }
  }
  
  # 主分析风格的 Figure 2 对象：每条转移路径一个 list 元素。
  sur <- vector("list", 3L)
  sur_med <- vector("list", 3L)
  t_p <- vector("list", 3L)
  
  for (tr in transitions) {
    curve_summaries <- lapply(seq_along(scenario_order), function(j) {
      t(vapply(
        seq_len(K_mi),
        function(month) {
          safe_t_summary(scenario_curve_array[tr, j, , month])
        },
        numeric(3)
      ))
    })
    
    sur[[tr]] <- do.call(cbind, curve_summaries)
    
    sur_med[[tr]] <- t(vapply(
      seq_along(scenario_order),
      function(j) {
        safe_t_summary(scenario_median_array[tr, j, ])
      },
      numeric(3)
    ))
    rownames(sur_med[[tr]]) <- scenario_order
    colnames(sur_med[[tr]]) <- c("mean", "lwr", "upr")
    
    control_draws <- scenario_median_array[tr, "control", ]
    comparison_names <- setdiff(scenario_order, "control")
    
    test_rows <- lapply(comparison_names, function(scenario) {
      safe_t_test(
        scenario_median_array[tr, scenario, ],
        control_draws
      )
    })
    test_matrix <- do.call(rbind, test_rows)
    
    t_p[[tr]] <- cbind(
      test_matrix,
      holm_p_family = stats::p.adjust(
        test_matrix[, "p_value"],
        method = "holm"
      )
    )
    rownames(t_p[[tr]]) <- comparison_names
  }
  
  # 主分析顺序：每行一个 cycle；列为 ART start 1:K，最后一列 Control。
  figure4_med_all_cycle <- vector("list", 3L)
  
  for (tr in transitions) {
    cycle_matrix <- matrix(
      NA_real_,
      nrow = n_cycle_mi,
      ncol = K0
    )
    
    for (kk in seq_len(K0)) {
      cycle_matrix[, kk] <- median_array[tr, kk, ]
    }
    
    colnames(cycle_matrix) <- c(
      paste0("ART_start_", seq_len(K_mi)),
      "control"
    )
    figure4_med_all_cycle[[tr]] <- cycle_matrix
  }
  
  # 主分析使用的 Monte Carlo 汇总表列结构和计算方式。
  mc_rows <- list()
  
  add_mc_row <- function(metric, tr, scenario, month, draws) {
    draws <- as.numeric(draws)
    draws <- draws[is.finite(draws)]
    n <- length(draws)
    
    if (!n) return(invisible(NULL))
    
    mc_mean <- mean(draws)
    mc_sd <- if (n > 1L) stats::sd(draws) else NA_real_
    mc_se <- if (n > 1L) mc_sd / sqrt(n) else NA_real_
    
    mc_rows[[length(mc_rows) + 1L]] <<- data.frame(
      metric = metric,
      transition = tr,
      scenario = scenario,
      month = month,
      n_cycle = n,
      mean = mc_mean,
      mc_sd = mc_sd,
      mc_se = mc_se,
      conditional_mc_lwr = mc_mean - 1.96 * mc_se,
      conditional_mc_upr = mc_mean + 1.96 * mc_se
    )
  }
  
  for (tr in transitions) {
    for (j in seq_along(scenario_order)) {
      scenario <- scenario_order[j]
      
      for (month in seq_len(K_mi)) {
        add_mc_row(
          "survival",
          tr,
          scenario,
          month,
          scenario_curve_array[tr, j, , month]
        )
      }
      
      add_mc_row(
        "median_survival",
        tr,
        scenario,
        NA_integer_,
        scenario_median_array[tr, j, ]
      )
    }
    
    # 主分析还记录每个 kk 的中位生存时间；K0 是 Control。
    for (kk in seq_len(K0)) {
      add_mc_row(
        "median_survival",
        tr,
        paste0("ART_start_", kk),
        NA_integer_,
        figure4_med_all_cycle[[tr]][, kk]
      )
    }
  }
  
  mc_summary_table <- if (length(mc_rows)) {
    do.call(rbind, mc_rows)
  } else {
    data.frame(
      metric = character(),
      transition = integer(),
      scenario = character(),
      month = integer(),
      n_cycle = integer(),
      mean = numeric(),
      mc_sd = numeric(),
      mc_se = numeric(),
      conditional_mc_lwr = numeric(),
      conditional_mc_upr = numeric()
    )
  }
  rownames(mc_summary_table) <- NULL
  
  # 主分析风格的 occupancy_long，Control 的索引是 K0。
  occupancy_scenarios <- list(
    "Control" = K0,
    "0.5 year" = 6L,
    "2 years" = 24L,
    "5 years" = 60L,
    "5+ years" = c(72L, 96L, 120L, 144L)
  )
  occupancy_scenarios <- lapply(occupancy_scenarios, function(idx) {
    idx[idx >= 1L & idx <= K0]
  })
  occupancy_scenarios <- occupancy_scenarios[lengths(occupancy_scenarios) > 0L]
  
  occupancy_rows <- list()
  
  for (scenario in names(occupancy_scenarios)) {
    starts <- occupancy_scenarios[[scenario]]
    
    for (state_code in 1:3) {
      for (month0 in 0:K_mi) {
        per_cycle <- vapply(seq_len(n_cycle_mi), function(cycle) {
          average_finite(
            occupancy_array[
              state_code, starts, cycle, month0 + 1L
            ]
          )
        }, numeric(1))
        
        occupancy_rows[[length(occupancy_rows) + 1L]] <- data.frame(
          state_code = state_code,
          state = c("PHIV", "AHD", "Death")[state_code],
          scenario = scenario,
          month = month0,
          occupancy = mean(per_cycle, na.rm = TRUE)
        )
      }
    }
  }
  
  figure3_state_occupancy <- do.call(rbind, occupancy_rows)
  
  occupancy_check <- stats::aggregate(
    occupancy ~ scenario + month,
    data = figure3_state_occupancy,
    FUN  = function(v) sum(v)
  )
  if (any(!is.finite(occupancy_check$occupancy)) ||
      any(abs(occupancy_check$occupancy - 1) > 1e-8)) {
    stop(
      "State occupancy proportions do not sum to one ",
      "for one or more MI scenarios."
    )
  }
  
  # 主分析 Figure 3 堆叠柱图使用的 bar_rows 结构。
  scenario_order_bar <- c("Control", "2 years", "5 years", "5+ years")
  bar_scenarios <- list(
    "Control" = K0,
    "2 years" = 24L,
    "5 years" = 60L,
    "5+ years" = c(72L, 96L, 120L, 144L)
  )
  figure3_bar_rows <- list()
  
  for (scenario in scenario_order_bar) {
    starts <- bar_scenarios[[scenario]]
    starts <- starts[starts >= 1L & starts <= K0]
    if (!length(starts)) next
    
    for (month in c(36L, 72L, 108L)) {
      if (month > K_mi) next
      
      for (state_code in 1:3) {
        per_cycle <- vapply(seq_len(n_cycle_mi), function(cycle) {
          average_finite(
            occupancy_array[
              state_code, starts, cycle, month + 1L
            ]
          )
        }, numeric(1))
        
        figure3_bar_rows[[length(figure3_bar_rows) + 1L]] <- data.frame(
          Timepoint = factor(
            paste(month / 12, "years"),
            levels = paste(c(36L, 72L, 108L) / 12, "years")
          ),
          Scenario = factor(
            scenario,
            levels = scenario_order_bar
          ),
          State = factor(
            c("PHIV", "AHD", "Death")[state_code],
            levels = c("PHIV", "AHD", "Death")
          ),
          Percentage = 100 * mean(per_cycle, na.rm = TRUE)
        )
      }
    }
  }
  
  # Turning interval uses med_all_cycle's ART columns only.
  turning_interval <- lapply(transitions, function(tr) {
    art_cycle_data <- figure4_med_all_cycle[[tr]][
      , seq_len(K_mi), drop = FALSE
    ]
    
    # analyze_med_all_cycle requires finite curves; exclude incomplete cycles.
    valid_cycle <- apply(
      art_cycle_data,
      1L,
      function(x) all(is.finite(x))
    )
    art_cycle_data <- art_cycle_data[valid_cycle, , drop = FALSE]
    
    if (nrow(art_cycle_data) < 2L) {
      return(list(
        central_interval = c(
          start_month = NA_real_,
          end_month = NA_real_
        ),
        uncertainty = data.frame(
          boundary = c("Start", "End"),
          mean_curve_estimate = NA_real_,
          cycle_median = NA_real_,
          lower_95 = NA_real_,
          upper_95 = NA_real_
        ),
        n_cycle_used = nrow(art_cycle_data),
        n_cycle_total = n_cycle_mi
      ))
    }
    
    ans <- analyze_med_all_cycle(
      cycle_data = art_cycle_data,
      min_seg = 6L,
      max_transition = 24L,
      coarse_step = 4L
    )
    ans$n_cycle_used <- nrow(art_cycle_data)
    ans$n_cycle_total <- n_cycle_mi
    ans
  })
  names(turning_interval) <- paste0("transition_", transitions)
  
  turning_points <- do.call(rbind, lapply(transitions, function(tr) {
    ans <- turning_interval[[tr]]
    u <- ans$uncertainty
    
    data.frame(
      transition = tr,
      central_start_month =
        unname(ans$central_interval["start_month"]),
      central_end_month =
        unname(ans$central_interval["end_month"]),
      median_start_month =
        u$cycle_median[u$boundary == "Start"],
      start_lower_95 =
        u$lower_95[u$boundary == "Start"],
      start_upper_95 =
        u$upper_95[u$boundary == "Start"],
      median_end_month =
        u$cycle_median[u$boundary == "End"],
      end_lower_95 =
        u$lower_95[u$boundary == "End"],
      end_upper_95 =
        u$upper_95[u$boundary == "End"],
      n_cycle_used = ans$n_cycle_used,
      n_cycle_total = ans$n_cycle_total,
      method =
        "coarse-to-fine constrained three-segment piecewise-linear fit",
      min_segment_months = 6L,
      max_transition_months = 24L
    )
  }))
  
  list(
    figure2_sur = sur,
    figure2_sur_med = sur_med,
    figure2_t_p = t_p,
    figure4_med_all_cycle = figure4_med_all_cycle,
    figure4_turning_interval = turning_interval,
    mc_summary_table = mc_summary_table,
    figure3_state_occupancy = figure3_state_occupancy,
    figure3_bar_rows = figure3_bar_rows,
    
    # Required by run_full_pipeline() to build MI turning-point comparison.
    turning_points = turning_points
  )
}
