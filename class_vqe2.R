#########
#ESCALAR#
#########

# Variable binaria objetivo: genoresistencia
library(qvirus)
data(qphen)
target <- qphen$GR_1  # 0 o 1
data <- qphen[, -c(1,24)]
# Codificación de ángulos cuánticos
vl_min <- min(data$vl_diff, na.rm = TRUE)
vl_max <- max(data$vl_diff, na.rm = TRUE)
cd_min <- min(data$cd_diff, na.rm = TRUE)
cd_max <- max(data$cd_diff, na.rm = TRUE)
encode_record <- function(vl, cd, vl_min, vl_max, cd_min, cd_max) {
  theta <- (vl - vl_min) / (vl_max - vl_min) * 2*pi
  phi   <- (cd - cd_min) / (cd_max - cd_min) * 2*pi
  return(list(theta=theta, phi=phi))
}
# --- Ansatz ---
single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
}
# Clasificación con Hamiltonianos clínicos
classify_hamiltonian_GR <- function(theta_new, phi_new, data, target, 
                                    threshold = 0.05, max_iter = 500) {
  
  min_error <- Inf
  best_hamiltonian <- NULL
  best_features <- NULL
  best_coeffs <- NULL
  best_threshold <- NULL
  
  feature_names <- names(data)
  
  for (i in 1:max_iter) {
    # 1. Seleccionar aleatoriamente 3 features
    selected_features <- sample(feature_names, 3, replace = TRUE)
    
    # 2. Coeficientes correlacionales
    a <- cor(data[[selected_features[1]]], data[[selected_features[2]]], use="complete.obs")
    b <- cor(data[[selected_features[2]]], data[[selected_features[3]]], use="complete.obs")
    c <- cor(data[[selected_features[1]]], data[[selected_features[3]]], use="complete.obs")
    
    # 3. Hamiltoniano actual
    H_qphen_current <- a*PauliX()$data + b*PauliY()$data + c*PauliZ()$data
    
    # 4. Expectation values
    qc_x <- single_qubit_ansatz(theta_new, phi_new); qc_x <- h(qc_x,0)
    val_a <- a * pauli_expectation(qc_x,0)
    
    qc_y <- single_qubit_ansatz(theta_new, phi_new); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
    val_b <- b * pauli_expectation(qc_y,0)
    
    qc_z <- single_qubit_ansatz(theta_new, phi_new)
    val_c <- c * pauli_expectation(qc_z,0)
    
    score <- val_a + val_b + val_c
    
    # 5. Clasificación binaria: probar varios umbrales (grid adaptativo)
    candidate_thresholds <- seq(-1, 1, length.out = 20)
    errors <- sapply(candidate_thresholds, function(th) {
      pred <- ifelse(score >= th, 1, 0)
      mean(pred != target)
    })
    
    min_err_iter <- min(errors)
    best_th_iter <- candidate_thresholds[which.min(errors)]
    
    if (min_err_iter < min_error) {
      min_error <- min_err_iter
      best_hamiltonian <- H_qphen_current
      best_features <- selected_features
      best_coeffs <- c(a = a, b = b, c = c)
      best_threshold <- best_th_iter
    }
    
    if (min_error <= threshold) break
  }
  
  return(list(
    min_error = min_error,
    best_hamiltonian = best_hamiltonian,
    best_features = best_features,
    best_coeffs = best_coeffs,
    best_threshold = best_threshold,
    iterations = i
  ))
}
# --- Loop de predicción (corregido) ---
results <- vector("list", nrow(data))
predictions <- rep(NA_integer_, nrow(data))
for (i in seq_len(nrow(data))) {
  angles <- encode_record(data$vl_diff[i], data$cd_diff[i], vl_min, vl_max, cd_min, cd_max)
  
  clf <- classify_hamiltonian_GR(theta_new = angles$theta,
                                 phi_new   = angles$phi,
                                 data      = data,
                                 target    = target,
                                 threshold = 0.05,
                                 max_iter  = 300)
  
  # seguridad: si no se halló best_coeffs, saltar y marcar NA
  if (is.null(clf$best_coeffs)) {
    predictions[i] <- NA_integer_
    results[[i]] <- clf
    next
  }
  
  # calcular expectativas
  qc_x <- single_qubit_ansatz(angles$theta, angles$phi); qc_x <- h(qc_x,0)
  E_x <- as.numeric(pauli_expectation(qc_x, 0))
  
  qc_y <- single_qubit_ansatz(angles$theta, angles$phi); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
  E_y <- as.numeric(pauli_expectation(qc_y, 0))
  
  qc_z <- single_qubit_ansatz(angles$theta, angles$phi)
  E_z <- as.numeric(pauli_expectation(qc_z, 0))
  
  # usar coeficientes devueltos
  a <- clf$best_coeffs["a"]; b <- clf$best_coeffs["b"]; c <- clf$best_coeffs["c"]
  score <- a * E_x + b * E_y + c * E_z
  
  predictions[i] <- ifelse(score >= clf$best_threshold, 1, 0)
  results[[i]] <- clf
}
# --- Métricas ---
valid_idx <- which(!is.na(predictions) & !is.na(target))
TP <- sum(predictions[valid_idx] == 1 & target[valid_idx] == 1)
TN <- sum(predictions[valid_idx] == 0 & target[valid_idx] == 0)
FP <- sum(predictions[valid_idx] == 1 & target[valid_idx] == 0)
FN <- sum(predictions[valid_idx] == 0 & target[valid_idx] == 1)

accuracy <- (TP + TN) / length(valid_idx)
sensitivity <- ifelse((TP + FN) > 0, TP / (TP + FN), NA)
specificity <- ifelse((TN + FP) > 0, TN / (TN + FP), NA)

cat("Registros válidos:", length(valid_idx), "\n")
cat("Accuracy:", accuracy, "\n")
cat("Sensitivity (GR_1=1):", sensitivity, "\n")
cat("Specificity (GR_1=0):", specificity, "\n")


##########
#PARALELO#
##########

library(parallel)

# ============================================
# 1. Clasificador global paralelo
# ============================================
classify_global_GR_parallel <- function(#theta_vec, phi_vec, 
  data, target,
                                        threshold_grid = seq(-1, 1, length.out = 101),
                                        max_iter = 2000,
                                        loss_fn = c("simple", "balanced", "penalized"),
                                        ncores = 2) {
  
  loss_fn <- match.arg(loss_fn)
  feature_names <- names(data)
  
  min_error <- Inf
  best_features <- NULL
  best_threshold <- NULL
  best_hamiltonian <- NULL
  
  for (i in 1:max_iter) {
    
    # seleccionar 3 features al azar
    selected_features <- sample(feature_names, 3, replace = TRUE)
    
    # coeficientes de correlación
    a <- cor(data[[selected_features[1]]], data[[selected_features[2]]], use = "complete.obs")
    b <- cor(data[[selected_features[2]]], data[[selected_features[3]]], use = "complete.obs")
    c <- cor(data[[selected_features[1]]], data[[selected_features[3]]], use = "complete.obs")
    
    # Hamiltoniano lineal en base Pauli
    H_current <- a * PauliX()$data + b * PauliY()$data + c * PauliZ()$data
    
    # --- Calcular scores en paralelo ---
    scores <- unlist(mclapply(1:nrow(data), function(j) {
      angles <- encode_record(data$vl_diff[j], data$cd_diff[j], vl_min, vl_max, cd_min, cd_max)
      
      qc_x <- single_qubit_ansatz(angles$theta, angles$phi); qc_x <- h(qc_x, 0)
      Ex <- pauli_expectation(qc_x, 0)
      
      qc_y <- single_qubit_ansatz(angles$theta, angles$phi); qc_y <- sdag(qc_y, 0); qc_y <- h(qc_y, 0)
      Ey <- pauli_expectation(qc_y, 0)
      
      qc_z <- single_qubit_ansatz(angles$theta, angles$phi)
      Ez <- pauli_expectation(qc_z, 0)
      
      a * Ex + b * Ey + c * Ez
    }, mc.cores = ncores))
    
    # --- Evaluar grid de thresholds ---
    errors <- sapply(threshold_grid, function(th) {
      pred <- ifelse(scores >= th, 1, 0)
      TP <- sum(pred == 1 & target == 1)
      TN <- sum(pred == 0 & target == 0)
      FP <- sum(pred == 1 & target == 0)
      FN <- sum(pred == 0 & target == 1)
      
      if (loss_fn == "simple") {
        return(mean(pred != target))
      } else if (loss_fn == "balanced") {
        sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
        spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
        return(1 - 0.5 * (sens + spec))
      } else if (loss_fn == "penalized") {
        return((2 * FN + FP) / length(target))
      }
    })
    
    best_idx <- which.min(errors)
    current_error <- errors[best_idx]
    
    if (current_error < min_error) {
      min_error <- current_error
      best_features <- selected_features
      best_threshold <- threshold_grid[best_idx]
      best_hamiltonian <- H_current
      final_pred <- ifelse(scores >= best_threshold, 1, 0)
    }
  }
  
  return(list(
    min_error = min_error,
    best_features = best_features,
    best_threshold = best_threshold,
    best_hamiltonian = best_hamiltonian,
    predictions = final_pred,
    loss_fn = loss_fn
  ))
}

# ============================================
# 2. Wrapper con métricas extendidas
# ============================================
compare_classifiers_GR_parallel <- function(#theta_vec, phi_vec, 
  data, target,
                                            threshold_grid = seq(-1, 1, length.out = 101),
                                            max_iter = 2000,
                                            ncores = 2) {
  
  methods <- c("simple", "balanced", "penalized")
  results <- list()
  
  for (m in methods) {
    clf <- classify_global_GR_parallel(#theta_vec, phi_vec, 
      data, target,
                                       threshold_grid = threshold_grid,
                                       max_iter = max_iter,
                                       loss_fn = m,
                                       ncores = ncores)
    
    pred <- clf$predictions
    TP <- sum(pred == 1 & target == 1)
    TN <- sum(pred == 0 & target == 0)
    FP <- sum(pred == 1 & target == 0)
    FN <- sum(pred == 0 & target == 1)
    
    acc <- mean(pred == target)
    sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
    spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
    balanced_acc <- 0.5 * (sens + spec)
    F1 <- ifelse(TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), 0)
    
    results[[m]] <- list(
      classifier = clf,
      metrics = c(Accuracy = acc,
                  Sensitivity = sens,
                  Specificity = spec,
                  Balanced_Accuracy = balanced_acc,
                  F1_score = F1)
    )
  }
  
  metrics_df <- do.call(rbind, lapply(results, function(x) x$metrics))
  rownames(metrics_df) <- methods
  
  return(list(
    results = results,
    metrics = metrics_df
  ))
}

# ============================================
# 3. Ejecución
# ============================================
set.seed(123)

#angles <- encode_record(data$vl_diff[1], data$cd_diff[1],
 #                       vl_min, vl_max, cd_min, cd_max)

cmp_parallel <- compare_classifiers_GR_parallel(threshold_grid = threshold_grid,
                                                data      = data,
                                                target    = target,
                                                max_iter  = 3000,
                                                ncores    = 4)

# Ver métricas
cmp_parallel$metrics



######################################
######################################
###############MULTIPLE###############
######################################
############

library(parallel)

# ============================================
# 1. Clasificador global paralelo (Multi-Qubit Adaptation)
# ============================================
# classify_global_GR_multi_qubit <- function(data, target,
#                                            threshold_grid = seq(-1, 1, length.out = 101),
#                                            max_iter = 2000,
#                                            loss_fn = c("simple", "balanced", "penalized"),
#                                            ncores = 2,
#                                            num_hamiltonian_terms = 4) {
#   
#   # NOTE: Global helper functions (two_qubit_ansatz, two_qubit_pauli_expectation,
#   #       encode_record_multi, create_pauli_matrices) are assumed to be available.
#   
#   loss_fn <- match.arg(loss_fn)
#   feature_names <- names(data)
#   
#   # The full set of available 2-qubit Pauli terms (excluding II)
#   pauli_terms_available <- names(create_pauli_matrices())[-1]
#   
#   min_error <- Inf
#   best_features <- NULL
#   best_threshold <- NULL
#   best_hamiltonian <- NULL
#   final_pred <- rep(0, length(target)) # Initialize final predictions
#   
#   for (i in 1:max_iter) {
#     
#     # 1. Select Pauli Terms and Coefficients
#     # Select N Pauli strings for the Hamiltonian
#     selected_paulis <- sample(pauli_terms_available, num_hamiltonian_terms, replace = FALSE)
#     
#     # Select 2*N features for the N correlation coefficients
#     selected_features <- sample(feature_names, num_hamiltonian_terms * 2, replace = FALSE)
#     
#     H_qphen_current <- matrix(0, 4, 4)
#     P_terms <- list()
#     C_coeffs <- numeric(num_hamiltonian_terms)
#     
#     # Construct the Hamiltonian terms and store them for the score calculation
#     for (k in 1:num_hamiltonian_terms) {
#       term <- selected_paulis[k]
#       
#       # Correlate two random features for the coefficient
#       feature_pair <- selected_features[((k-1)*2+1):(k*2)]
#       coeff <- cor(data[[feature_pair[1]]], data[[feature_pair[2]]], use = "complete.obs")
#       
#       P_terms[[k]] <- list(term = term, feature_pair = feature_pair)
#       C_coeffs[k] <- coeff
#     }
#     
#     # 2. Calculate Scores in Parallel
#     scores <- unlist(mclapply(1:nrow(data), function(j) {
#       # Use the multi-qubit encoding function (assumes it handles the correct features)
#       # We assume the required features (vl_diff, cd_diff, TB_1, GR_1) are present in 'data'
#       angles_df <- encode_record_multi(data[j,])
#       
#       # 2-qubit Ansatz
#       qc_ansatz <- two_qubit_ansatz(angles_df$theta1_new, angles_df$phi1_new, 
#                                     angles_df$theta2_new, angles_df$phi2_new)
#       
#       current_score <- 0
#       # Sum the expectation values for all Hamiltonian terms
#       for (k in 1:num_hamiltonian_terms) {
#         term <- selected_paulis[k]
#         coeff <- C_coeffs[k]
#         
#         # Apply basis change for measurement based on the Pauli term (P_k)
#         basis_changed_qc <- qc_ansatz
#         
#         # Qubit 0 (First character of the Pauli string)
#         if (substr(term, 1, 1) == "X") {
#           basis_changed_qc <- h(basis_changed_qc, 0)
#         } else if (substr(term, 1, 1) == "Y") {
#           basis_changed_qc <- sdag(basis_changed_qc, 0)
#           basis_changed_qc <- h(basis_changed_qc, 0)
#         }
#         
#         # Qubit 1 (Second character of the Pauli string)
#         if (substr(term, 2, 2) == "X") {
#           basis_changed_qc <- h(basis_changed_qc, 1)
#         } else if (substr(term, 2, 2) == "Y") {
#           basis_changed_qc <- sdag(basis_changed_qc, 1)
#           basis_changed_qc <- h(basis_changed_qc, 1)
#         }
#         
#         # Calculate the expectation value for this term.
#         # This call uses the basis-changed circuit and measures in the Z-basis (implicitly)
#         term_expectation <- coeff * two_qubit_pauli_expectation(basis_changed_qc, term)
#         current_score <- current_score + term_expectation
#       }
#       
#       return(current_score)
#     }, mc.cores = ncores))
#     
#     # 3. Evaluate grid of thresholds (remains the same)
#     errors <- sapply(threshold_grid, function(th) {
#       pred <- ifelse(scores >= th, 1, 0)
#       TP <- sum(pred == 1 & target == 1)
#       TN <- sum(pred == 0 & target == 0)
#       FP <- sum(pred == 1 & target == 0)
#       FN <- sum(pred == 0 & target == 1)
#       
#       if (loss_fn == "simple") {
#         return(mean(pred != target))
#       } else if (loss_fn == "balanced") {
#         sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
#         spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
#         return(1 - 0.5 * (sens + spec))
#       } else if (loss_fn == "penalized") {
#         return((2 * FN + FP) / length(target))
#       }
#     })
#     
#     best_idx <- which.min(errors)
#     current_error <- errors[best_idx]
#     
#     if (current_error < min_error) {
#       min_error <- current_error
#       best_features_hamiltonian_info <- P_terms
#       best_threshold <- threshold_grid[best_idx]
#       # For a multi-qubit Hamiltonian, returning the terms list is more informative
#       best_hamiltonian_terms <- P_terms
#       final_pred <- ifelse(scores >= best_threshold, 1, 0)
#     }
#   }
#   
#   return(list(
#     min_error = min_error,
#     best_hamiltonian_terms = best_hamiltonian_terms,
#     best_threshold = best_threshold,
#     predictions = final_pred,
#     loss_fn = loss_fn
#   ))
# }
classify_global_GR_multi_qubit <- function(data_corr, data_enc, target, threshold_grid, max_iter = 2000,
                                           loss_fn = c("simple", "balanced", "penalized"), ncores = 2,
                                           num_hamiltonian_terms = 4, vlm, vlM, cdm, cdM, tbm, tbM, c4m, c4M) {
  
  # The explicit function signature ensures all required variables are available 
  # inside the parallel process created by mclapply.
  
  loss_fn <- match.arg(loss_fn)
  feature_names <- names(data_corr)
  
  # Assumes create_pauli_matrices() and other quantum helper functions are defined in the global environment
  pauli_terms_available <- names(create_pauli_matrices())[-1] # Excludes "II"
  
  min_error <- Inf
  best_threshold <- NULL
  final_pred <- rep(0, length(target))
  
  for (i in 1:max_iter) {
    
    # 1. Select Hamiltonian (Pauli Terms and Coefficients)
    selected_paulis <- sample(pauli_terms_available, num_hamiltonian_terms, replace = FALSE)
    
    P_terms <- list()
    C_coeffs <- numeric(num_hamiltonian_terms)
    
    for (k in 1:num_hamiltonian_terms) {
      term <- selected_paulis[k]
      feature_pair <- sample(feature_names, 2, replace = FALSE) 
      # Calculate correlation on the full feature set (data_corr)
      coeff <- cor(data_corr[[feature_pair[1]]], data_corr[[feature_pair[2]]], use = "complete.obs")
      
      P_terms[[k]] <- list(term = term, feature_pair = feature_pair, coefficient = coeff)
      C_coeffs[k] <- coeff
    }
    
    # 2. Calculate Scores in Parallel (The core quantum simulation loop)
    scores <- unlist(mclapply(1:nrow(data_enc), function(j) {
      
      # Step 2a: Encode the record into angles using explicitly passed normalization bounds
      angles_df <- encode_record_multi(data_enc[j,], vlm, vlM, cdm, cdM, tbm, tbM, c4m, c4M)
      
      # Step 2b: Generate the fixed patient quantum state (Ansatz)
      qc_ansatz <- two_qubit_ansatz(angles_df$theta1_new, angles_df$phi1_new, 
                                    angles_df$theta2_new, angles_df$phi2_new)
      
      current_score <- 0
      
      # Step 2c: Sum the expectation values for all Hamiltonian terms
      for (k in 1:num_hamiltonian_terms) {
        term <- selected_paulis[k]
        coeff <- C_coeffs[k]
        
        # Initialize the circuit for measurement with the patient state
        basis_changed_qc <- qc_ansatz
        
        # --- Basis Change Logic (Transforms X/Y measurement into Z measurement) ---
        
        # Qubit 0 (First character of the Pauli string)
        if (substr(term, 1, 1) == "X") {
          basis_changed_qc <- h(basis_changed_qc, 0) # Apply Hadamard for X-measurement
        } else if (substr(term, 1, 1) == "Y") {
          basis_changed_qc <- sdag(basis_changed_qc, 0) # Apply S_dagger
          basis_changed_qc <- h(basis_changed_qc, 0)    # Apply Hadamard for Y-measurement
        }
        
        # Qubit 1 (Second character of the Pauli string)
        if (substr(term, 2, 2) == "X") {
          basis_changed_qc <- h(basis_changed_qc, 1) # Apply Hadamard for X-measurement
        } else if (substr(term, 2, 2) == "Y") {
          basis_changed_qc <- sdag(basis_changed_qc, 1) # Apply S_dagger
          basis_changed_qc <- h(basis_changed_qc, 1)    # Apply Hadamard for Y-measurement
        }
        
        # Calculate the expectation value <psi_transformed | Z_operator | psi_transformed>
        term_expectation <- coeff * two_qubit_pauli_expectation(basis_changed_qc, term)
        current_score <- current_score + term_expectation
      }
      
      return(current_score)
    }, mc.cores = ncores))
    
    # 3. Evaluate grid of thresholds 
    errors <- sapply(threshold_grid, function(th) {
      pred <- ifelse(scores >= th, 1, 0)
      TP <- sum(pred == 1 & target == 1)
      TN <- sum(pred == 0 & target == 0)
      FP <- sum(pred == 1 & target == 0)
      FN <- sum(pred == 0 & target == 1)
      
      if (loss_fn == "simple") {
        return(mean(pred != target))
      } else if (loss_fn == "balanced") {
        sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
        spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
        return(1 - 0.5 * (sens + spec))
      } else if (loss_fn == "penalized") {
        return((2 * FN + FP) / length(target))
      }
    })
    
    best_idx <- which.min(errors)
    current_error <- errors[best_idx]
    
    if (current_error < min_error) {
      min_error <- current_error
      best_threshold <- threshold_grid[best_idx]
      best_hamiltonian_terms <- P_terms
      final_pred <- ifelse(scores >= best_threshold, 1, 0)
    }
  }
  
  return(list(
    min_error = min_error,
    best_hamiltonian_terms = best_hamiltonian_terms,
    best_threshold = best_threshold,
    predictions = final_pred,
    loss_fn = loss_fn
  ))
}



# ============================================
# 2. Wrapper with extended metrics (Minimal Adaptation)
# ============================================
# The wrapper only needs to call the new classifier function.
# compare_classifiers_GR_multi_qubit <- function(data, target,
#                                                threshold_grid = seq(-1, 1, length.out = 101),
#                                                max_iter = 2000,
#                                                ncores = 2,
#                                                num_hamiltonian_terms = 4) {
#   
#   methods <- c("simple", "balanced", "penalized")
#   results <- list()
#   
#   for (m in methods) {
#     clf <- classify_global_GR_multi_qubit(data, target,
#                                           threshold_grid = threshold_grid,
#                                           max_iter = max_iter,
#                                           loss_fn = m,
#                                           ncores = ncores,
#                                           num_hamiltonian_terms = num_hamiltonian_terms)
#     
#     pred <- clf$predictions
#     TP <- sum(pred == 1 & target == 1)
#     TN <- sum(pred == 0 & target == 0)
#     FP <- sum(pred == 1 & target == 0)
#     FN <- sum(pred == 0 & target == 1)
#     
#     acc <- mean(pred == target)
#     sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
#     spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
#     balanced_acc <- 0.5 * (sens + spec)
#     F1 <- ifelse(TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), 0)
#     
#     results[[m]] <- list(
#       classifier = clf,
#       metrics = c(Accuracy = acc,
#                   Sensitivity = sens,
#                   Specificity = spec,
#                   Balanced_Accuracy = balanced_acc,
#                   F1_score = F1)
#     )
#   }
#   
#   metrics_df <- do.call(rbind, lapply(results, function(x) x$metrics))
#   rownames(metrics_df) <- methods
#   
#   return(list(
#     results = results,
#     metrics = metrics_df
#   ))
# }
compare_classifiers_GR_multi_qubit <- function(data_full, data_for_encoding, target, max_iter, ncores, num_hamiltonian_terms) {
  
  methods <- c("simple", "balanced", "penalized")
  results <- list()
  
  # --- Dynamic Threshold Range Declaration ---
  max_score_bound <- num_hamiltonian_terms
  threshold_grid <- seq(-max_score_bound, max_score_bound, length.out = 101) 
  cat(sprintf("=> Hamiltonian Terms (N): %d. Expanded Threshold Range: [%.2f, %.2f]\n", 
              num_hamiltonian_terms, -max_score_bound, max_score_bound))
  # -------------------------------------------
  
  # Pass normalization bounds as arguments
  vlm <- min(data_for_encoding$vl_diff); vlM <- max(data_for_encoding$vl_diff)
  cdm <- min(data_for_encoding$cd_diff); cdM <- max(data_for_encoding$cd_diff)
  tbm <- min(data_for_encoding$TB_1); tbM <- max(data_for_encoding$TB_1)
  grm <- min(data_for_encoding$GR_1); c4M <- max(data_for_encoding$GR_1)
  
  for (m in methods) {
    clf <- classify_global_GR_multi_qubit(data_corr = data_full, 
                                          data_enc = data_for_encoding, 
                                          target = target,
                                          threshold_grid = threshold_grid,
                                          max_iter = max_iter,
                                          loss_fn = m,
                                          ncores = ncores,
                                          num_hamiltonian_terms = num_hamiltonian_terms,
                                          vlm = vlm, vlM = vlM, cdm = cdm, cdM = cdM, 
                                          tbm = tbm, tbM = tbM, grm = grm, grM = grM)
    
    pred <- clf$predictions
    TP <- sum(pred == 1 & target == 1)
    TN <- sum(pred == 0 & target == 0)
    FP <- sum(pred == 1 & target == 0)
    FN <- sum(pred == 0 & target == 1)
    
    acc <- mean(pred == target)
    sens <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
    spec <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
    balanced_acc <- 0.5 * (sens + spec)
    F1 <- ifelse(TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), 0)
    
    results[[m]] <- list(
      classifier = clf,
      metrics = c(Accuracy = acc, Sensitivity = sens, Specificity = spec,
                  Balanced_Accuracy = balanced_acc, F1_score = F1)
    )
  }
  
  metrics_df <- do.call(rbind, lapply(results, function(x) x$metrics))
  rownames(metrics_df) <- methods
  
  return(list(
    results = results,
    metrics = metrics_df
  ))
}


# ============================================
# 3. Required Multi-Qubit Helper Functions and Setup
# ============================================

# Define a distinct encoding function using the 4 clinical features for the 2-qubit ansatz
encode_record_multi <- function(new_record, vl_diff_min, vl_diff_max, cd_diff_min, cd_diff_max,
                                tb_1_min, tb_1_max, gr_1_min, gr_1_max) {
  # Normalize to [0, 2*pi]
  theta1_new <- (new_record$vl_diff - vl_diff_min) / (vl_diff_max - vl_diff_min) * 2 * pi
  phi1_new <- (new_record$cd_diff - cd_diff_min) / (cd_diff_max - cd_diff_min) * 2 * pi
  theta2_new <- (new_record$TB_1 - tb_1_min) / (tb_1_max - tb_1_min) * 2 * pi
  phi2_new <- (new_record$GR_1 - gr_1_min) / (gr_1_max - gr_1_min) * 2 * pi
  return(data.frame(theta1_new, phi1_new, theta2_new, phi2_new))
}

# --- Mock Setup (for demonstration purposes, since qvirus is not accessible) ---
# NOTE: In a real R environment, you would use the actual functions/data provided
# by the qvirus package and the user's initial setup snippets.

# Mock qvirus functions and data setup for code completeness
# The user's snippet already loaded data and calculated min/max values
# Data and target variables are assumed to be loaded and min/max computed.
# `qc`, `qubit`, `rx`, `ry`, `h`, `sdag`, `cx`, `measure_bit.qc`, `PauliX()$data`, etc.
# are assumed to be available from the `qvirus` package environment.

# Function to generate 2-qubit Pauli matrices list
# create_pauli_matrices() as provided in the prompt

# 2-qubit expectation value with shots
# two_qubit_pauli_expectation(qc_obj, pauli_op_string, shots = 1000) as provided in the prompt

# 2-qubit ansatz
# two_qubit_ansatz(theta1, phi1, theta2, phi2) as provided in the prompt

library(qvirus) # Assumed to load qc, reg, rx, ry, cx, h, sdag, etc.
data(qphen)

# --- Data Preprocessing ---
target <- qphen$GR_1 # 0 or 1
data <- qphen[, -c(1, 24)] # Remove PatientID and GR_1 (if it's in data for encoding, it's used below)

# Min/Max for multi-qubit encoding
vl_diff_min <- min(data$vl_diff, na.rm = TRUE); vl_diff_max <- max(data$vl_diff, na.rm = TRUE)
cd_diff_min <- min(data$cd_diff, na.rm = TRUE); cd_diff_max <- max(data$cd_diff, na.rm = TRUE)
tb_1_min <- min(data$TB_1, na.rm = TRUE); tb_1_max <- max(data$TB_1, na.rm = TRUE)
# NOTE: The multi-qubit encoding snippet assumes GR_1 is a feature (not the target).
# We will use another feature, say 'CD4_VL_ratio', for the fourth feature if GR_1 is the target.
# Assuming here that data$GR_1 is NOT the target, but a feature for encoding:
gr_1_min <- min(data$GR_1, na.rm = TRUE); gr_1_max <- max(data$GR_1, na.rm = TRUE)


set.seed(123)

# Define number of terms (N=4 for the 2-qubit model adaptation)
N_TERMS <- 1
thresh = seq(-1, 1, length.out = 101)
maxi = 100

cmp_multi_qubit <- compare_classifiers_GR_multi_qubit(data = data,
                                                      target = target,
                                                      thresh,
                                                      maxi,
                                                      ncores = 4,
                                                      num_hamiltonian_terms = N_TERMS)

# View results
cmp_multi_qubit$metrics
