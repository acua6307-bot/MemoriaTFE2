# La función single_qubit_ansatz se mantiene sin cambios
single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
}

# La función find_optimal_hamiltonian_pauli se actualiza para devolver también los coeficientes
find_optimal_hamiltonian_pauli <- function(theta_vals, phi_vals, data, candidate_features, max_iter = 10000) {
  min_delta <- Inf
  best_hamiltonian <- NULL
  best_coefficients <- NULL
  for (i in 1:max_iter) {
    selected_features <- sample(candidate_features, 3, replace = TRUE)
    a <- cor(data[[selected_features[1]]], data[[selected_features[2]]], use = "complete.obs")
    b <- cor(data[[selected_features[2]]], data[[selected_features[3]]], use = "complete.obs")
    c <- cor(data[[selected_features[1]]], data[[selected_features[3]]], use = "complete.obs")
    H_qphen_current <- a * PauliX()$data + b * PauliY()$data + c * PauliZ()$data
    min_eigval <- min(eigen(H_qphen_current, symmetric = TRUE)$values)
    deltas <- c()
    for (j in 1:length(theta_vals)) {
      qc_x <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      qc_x <- h(qc_x, 0)
      val_a <- pauli_expectation(qc_x, 0)
      qc_y <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      qc_y <- sdag(qc_y, 0)
      qc_y <- h(qc_y, 0)
      val_b <- pauli_expectation(qc_y, 0)
      qc_z <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      val_c <- pauli_expectation(qc_z, 0)
      # Cálculo correcto del valor de expectación
      estimated_expectation <- a * val_a + b * val_b + c * val_c
      deltas <- c(deltas, abs(estimated_expectation - min_eigval))
      }
    current_avg_delta <- mean(deltas)
    if (current_avg_delta < min_delta) {
      min_delta <- current_avg_delta
      best_hamiltonian <- H_qphen_current
      best_coefficients <- list(a = a, b = b, c = c) # Almacenar los coeficientes
    }
    }
  return(list(
    min_delta = min_delta,
    best_hamiltonian = best_hamiltonian,
    best_coefficients = best_coefficients # Devolver los coeficientes
  ))
  }
 
# Define las características candidatas para la ingeniería de características
candidate_features <- c('vl_diff', 'cd_diff', 'vlogs_diff_mean', 'cds_diff_mean', 'n', 'payoffs', 'payoffs_b', 'nearest_payoff')
       
# Entrena el modelo para encontrar el mejor hamiltoniano combinado
print("Entrenando modelo de clasificación unificado (Infectado vs. Estable)...")
#[1] "Entrenando modelo de clasificación unificado (Infectado vs. Estable)..."
combined_model <- find_optimal_hamiltonian_pauli(vl_diff_infected, cd_diff_infected, infected_data, candidate_features)
print("Entrenamiento completado.")
#[1] "Entrenamiento completado."
    
# Calcular los deltas para todos los pacientes en el dataset
calculate_deltas <- function(data, trained_model) {
  H <- trained_model$best_hamiltonian
  min_eigval <- min(eigen(H, symmetric = TRUE)$values)
  coeffs <- trained_model$best_coefficients
  deltas <- c()
  for (i in 1:nrow(data)) {
    vl_diff_min <- min(data$vl_diff, na.rm = TRUE)
    vl_diff_max <- max(data$vl_diff, na.rm = TRUE)
    cd_diff_min <- min(data$cd_diff, na.rm = TRUE)
    cd_diff_max <- max(data$cd_diff, na.rm = TRUE)
    theta <- (data[i,]$vl_diff - vl_diff_min) / (vl_diff_max - vl_diff_min) * 2 * pi
    phi <- (data[i,]$cd_diff - cd_diff_min) / (cd_diff_max - cd_diff_min) * 2 * pi
    qc_x <- single_qubit_ansatz(theta, phi)
    qc_x <- h(qc_x, 0)
    val_a <- pauli_expectation(qc_x, 0)
    qc_y <- single_qubit_ansatz(theta, phi)
    qc_y <- sdag(qc_y, 0)
    qc_y <- h(qc_y, 0)
    val_b <- pauli_expectation(qc_y, 0)
    qc_z <- single_qubit_ansatz(theta, phi)
    val_c <- pauli_expectation(qc_z, 0)
    estimated_expectation <- coeffs$a * val_a + coeffs$b * val_b + coeffs$c * val_c
    delta <- abs(estimated_expectation - min_eigval)
    deltas <- c(deltas, delta)
    }
  return(deltas)
  }
   
# Calcule deltas para todos los pacientes
all_deltas <- calculate_deltas(data, combined_model)
data$delta <- all_deltas
           
# Seleccione un umbral (epsilon_H)
# Una forma simple de elegir el umbral es un valor que separe bien los grupos.
# El valor mediano de los deltas de los pacientes infectados podría ser un buen punto de partida.
infected_deltas <- data %>% filter(TB_1 == 1 | GR_1 == 1) %>% pull(delta)
epsilon_H <- median(infected_deltas)
print(paste("Umbral de decisión (epsilon_H) seleccionado:", epsilon_H))
#[1] "Umbral de decisión (epsilon_H) seleccionado: 0.0148512876717556"

# Función de clasificación mejorada con el umbral
classify_with_threshold <- function(delta, epsilon_H) {
  if (delta < epsilon_H) {
    return("Infectado")
    } else {
      return("Estable")
    }
  }
               
# Aplicar la clasificación a todos los pacientes
data$predicted_status <- sapply(data$delta, function(x) classify_with_threshold(x, epsilon_H))

# Evaluar el rendimiento para los pacientes TB
tb_patients_evaluation <- data %>% filter(TB_1 == 1)
correctly_classified_tb <- sum(tb_patients_evaluation$predicted_status == "Infectado")
total_tb <- nrow(tb_patients_evaluation)
print("Resultados de la clasificación para los pacientes TB:")
#[1] "Resultados de la clasificación para los pacientes TB:"
print(paste("Total de pacientes TB:", total_tb))
#[1] "Total de pacientes TB: 6"
print(paste("Pacientes clasificados correctamente como 'Infectado':", correctly_classified_tb))
#[1] "Pacientes clasificados correctamente como 'Infectado': 2"
print(paste("Precisión para TB:", correctly_classified_tb / total_tb * 100, "%"))
#[1] "Precisión para TB: 33.3333333333333 %"

# Evaluar el rendimiento para los pacientes GR
gr_patients_evaluation <- data %>% filter(GR_1 == 1)
correctly_classified_gr <- sum(gr_patients_evaluation$predicted_status == "Infectado")
total_gr <- nrow(gr_patients_evaluation)
print("Resultados de la clasificación para los pacientes GR:")
#[1] "Resultados de la clasificación para los pacientes GR:"
print(paste("Total de pacientes GR:", total_gr))
#[1] "Total de pacientes GR: 8"
print(paste("Pacientes clasificados correctamente como 'Infectado':", correctly_classified_gr))
#[1] "Pacientes clasificados correctamente como 'Infectado': 5"
print(paste("Precisión para GR:", correctly_classified_gr / total_gr * 100, "%"))
#[1] "Precisión para GR: 62.5 %"
                    
                    



# --- Librerías ---
library(qvirus)
library(dplyr)
library(caret)

# --- Cargar datos ---
data("qphen", package = "qvirus")
qdata <- qphen

# --- Crear columna de status ---
qdata <- qdata %>%
  mutate(status = case_when(
    TB_1 == 1 ~ "TB",
    GR_1 == 1 ~ "GR",
    TRUE ~ "ESTABLE"
    ))
 
# --- Ansatz de un solo qubit ---
single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
  }

# --- Función para hallar Hamiltoniano óptimo usando Pauli ---
find_optimal_hamiltonian_pauli <- function(theta_vals, phi_vals, data, candidate_features, max_iter = 5000) {
  min_delta <- Inf
  best_hamiltonian <- NULL
  best_coefficients <- NULL
  for (i in 1:max_iter) {
    selected_features <- sample(candidate_features, 3, replace = TRUE)
    a <- cor(data[[selected_features[1]]], data[[selected_features[2]]], use = "complete.obs")
    b <- cor(data[[selected_features[2]]], data[[selected_features[3]]], use = "complete.obs")
    c <- cor(data[[selected_features[1]]], data[[selected_features[3]]], use = "complete.obs")
    H_current <- a * PauliX()$data + b * PauliY()$data + c * PauliZ()$data
    min_eigval <- min(eigen(H_current, symmetric = TRUE)$values)
    deltas <- sapply(1:length(theta_vals), function(j) {
      qc_x <- single_qubit_ansatz(theta_vals[j], phi_vals[j]); qc_x <- h(qc_x, 0)
      qc_y <- single_qubit_ansatz(theta_vals[j], phi_vals[j]); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
      qc_z <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      val_a <- pauli_expectation(qc_x, 0)
      val_b <- pauli_expectation(qc_y, 0)
      val_c <- pauli_expectation(qc_z, 0)
      estimated <- a*val_a + b*val_b + c*val_c
      abs(estimated - min_eigval)
      })
      
    current_avg_delta <- mean(deltas)
    if (current_avg_delta < min_delta) {
      min_delta <- current_avg_delta
      best_hamiltonian <- H_current
      best_coefficients <- list(a = a, b = b, c = c)
    }
    }
  return(list(min_delta = min_delta, best_hamiltonian = best_hamiltonian, best_coefficients = best_coefficients))
  }

# --- Oversampling manual multiclasificación ---
balance_multiclass <- function(data, target = "status", min_size = NULL) {
  classes <- unique(data[[target]])
  if(is.null(min_size)) min_size <- max(table(data[[target]]))
  data_bal <- lapply(classes, function(cl) {
    sub <- data[data[[target]] == cl, ]
    n_sub <- nrow(sub)
    if(n_sub < min_size) {
      sub <- sub[sample(1:n_sub, min_size, replace = TRUE), ]
      }
    return(sub)
    }) |> bind_rows()
  return(data_bal)
  }

# --- Función para entrenar clasificadores ---
train_classifiers <- function(data, oversample = TRUE) {
  candidate_features <- c('vl_diff', 'cd_diff', 'vlogs_diff_mean', 'cds_diff_mean', 
                          'n', 'payoffs', 'payoffs_b', 'nearest_payoff')
  if (oversample) data <- balance_multiclass(data, target = "status")
  
  # TB
  tb_data <- data %>% filter(status == "TB")
  theta_tb <- (tb_data$vl_diff - min(data$vl_diff)) / (max(data$vl_diff) - min(data$vl_diff)) * 2*pi
  phi_tb   <- (tb_data$cd_diff - min(data$cd_diff)) / (max(data$cd_diff) - min(data$cd_diff)) * 2*pi
  tb_model <- find_optimal_hamiltonian_pauli(theta_tb, phi_tb, tb_data, candidate_features)
  
  # GR
  gr_data <- data %>% filter(status == "GR")
  theta_gr <- (gr_data$vl_diff - min(data$vl_diff)) / (max(data$vl_diff) - min(data$vl_diff)) * 2*pi
  phi_gr   <- (gr_data$cd_diff - min(data$cd_diff)) / (max(data$cd_diff) - min(data$cd_diff)) * 2*pi
  gr_model <- find_optimal_hamiltonian_pauli(theta_gr, phi_gr, gr_data, candidate_features)
  return(list(
    hamiltonian_tb = tb_model$best_hamiltonian,
    coefficients_tb = tb_model$best_coefficients,
    hamiltonian_gr = gr_model$best_hamiltonian,
    coefficients_gr = gr_model$best_coefficients
  ))
  }

# --- Función para clasificar un nuevo paciente ---
classify_new_patient <- function(new_record, trained_classifiers, data, thresholds = list(tb=0.05, gr=0.05)) {
  # Normalización
  theta_new <- (new_record$vl_diff - min(data$vl_diff)) / (max(data$vl_diff)-min(data$vl_diff)) * 2*pi
  phi_new   <- (new_record$cd_diff - min(data$cd_diff)) / (max(data$cd_diff)-min(data$cd_diff)) * 2*pi
  compute_delta <- function(model) {
    qc_x <- single_qubit_ansatz(theta_new, phi_new); qc_x <- h(qc_x, 0)
    qc_y <- single_qubit_ansatz(theta_new, phi_new); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
    qc_z <- single_qubit_ansatz(theta_new, phi_new)
    val_a <- pauli_expectation(qc_x, 0)
    val_b <- pauli_expectation(qc_y, 0)
    val_c <- pauli_expectation(qc_z, 0)
    estimated <- model$coefficients$a * val_a + model$coefficients$b * val_b + model$coefficients$c * val_c
    min_eigval <- min(eigen(model$hamiltonian, symmetric = TRUE)$values)
    abs(estimated - min_eigval)
    }
  delta_tb <- compute_delta(list(hamiltonian = trained_classifiers$hamiltonian_tb,
                                 coefficients = trained_classifiers$coefficients_tb))
  delta_gr <- compute_delta(list(hamiltonian = trained_classifiers$hamiltonian_gr,
                                 coefficients = trained_classifiers$coefficients_gr))
  if(delta_tb < thresholds$tb) return("TB")
  if(delta_gr < thresholds$gr) return("GR")
  return("ESTABLE")
  }

# --- Función de evaluación ---
evaluate_models <- function(trained_classifiers, data, thresholds = list(tb=0.05, gr=0.05)) {
  predictions <- sapply(1:nrow(data), function(i) {
    classify_new_patient(data[i, ], trained_classifiers, data, thresholds)
    })
  data$pred <- predictions
  # Matriz de confusión
  cm <- table(Prediction = data$pred, Reference = data$status)
  # Métricas por clase
  stats <- caret::confusionMatrix(cm)
  return(list(confusion = cm, stats = stats$byClass, overall = stats$overall))
  }

# --- EJECUCIÓN ---
set.seed(123)
trained <- train_classifiers(qdata, oversample = TRUE)
eval_res <- evaluate_models(trained, qdata)

# --- Resultados ---
print("Matriz de confusión:")
#[1] "Matriz de confusión:"
print(eval_res$confusion)
#Reference
#Prediction ESTABLE GR TB
#ESTABLE      63  1  4
#GR           85  7  1
#TB           14  0  1
print("Estadísticas por clase (Precision, Recall, F1 aproximado):")
#[1] "Estadísticas por clase (Precision, Recall, F1 aproximado):"
print(eval_res$stats)
#Sensitivity Specificity Pos Pred Value Neg Pred Value  Precision
#Class: ESTABLE   0.3888889   0.6428571     0.92647059     0.08333333 0.92647059
#Class: GR        0.8750000   0.4880952     0.07526882     0.98795181 0.07526882
#Class: TB        0.1666667   0.9176471     0.06666667     0.96894410 0.06666667
#Recall        F1 Prevalence Detection Rate Detection Prevalence
#Class: ESTABLE 0.3888889 0.5478261 0.92045455    0.357954545           0.38636364
#Class: GR      0.8750000 0.1386139 0.04545455    0.039772727           0.52840909
#Class: TB      0.1666667 0.0952381 0.03409091    0.005681818           0.08522727
#Balanced Accuracy
#Class: ESTABLE         0.5158730
#Class: GR              0.6815476
#Class: TB              0.5421569
print("Overall:")
#[1] "Overall:"
print(eval_res$overall)
#Accuracy          Kappa  AccuracyLower  AccuracyUpper   AccuracyNull 
#4.034091e-01   3.377601e-02   3.302784e-01   4.798505e-01   9.204545e-01 
#AccuracyPValue  McnemarPValue 
#1.000000e+00   4.373094e-19 



                    

library(qvirus)
library(dplyr)
library(caret)
library(smotefamily)
# --- Cargar y preparar datos ---
data("qphen", package = "qvirus")
qdata <- qphen %>%
  mutate(status = case_when(
    TB_1 == 1 ~ "TB",
    GR_1 == 1 ~ "GR",
    TRUE ~ "ESTABLE"
    )) %>%
  mutate(status = factor(status, levels = c("ESTABLE", "GR", "TB")))
                     
# --- Partición estratificada train/test ---  
set.seed(123)
train_index <- createDataPartition(qdata$status, p = 0.7, list = FALSE)
train_data <- qdata[train_index, ]
test_data  <- qdata[-train_index, ]
X_train <- train_data %>% select(vl_diff, cd_diff, vlogs_diff_mean, cds_diff_mean,
                                 n, payoffs, payoffs_b, nearest_payoff)
y_train <- train_data$status
                       
# Ajustar dinámicamente K
class_counts <- table(y_train)
min_class_size <- min(class_counts)
K_val <- min(5, min_class_size - 1)
if (K_val < 1) K_val <- 1

smote_output <- SMOTE(X = X_train, target = y_train, K = K_val, dup_size = 0)

train_bal <- smote_output$data
names(train_bal)[ncol(train_bal)] <- "status"
# --- Funciones VQE/Hamiltoniano como antes ---

single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
  }
                       
find_optimal_hamiltonian_pauli <- function(theta_vals, phi_vals, data_sub, candidate_features, max_iter = 5000) {
  min_delta <- Inf
  best_hamiltonian <- NULL
  best_coefficients <- NULL
  for (i in 1:max_iter) {
    selected_features <- sample(candidate_features, 3, replace = TRUE)
    a <- cor(data_sub[[selected_features[1]]], data_sub[[selected_features[2]]], use = "complete.obs")
    b <- cor(data_sub[[selected_features[2]]], data_sub[[selected_features[3]]], use = "complete.obs")
    c <- cor(data_sub[[selected_features[1]]], data_sub[[selected_features[3]]], use = "complete.obs")
    H_current <- a * PauliX()$data + b * PauliY()$data + c * PauliZ()$data
    min_eigval <- min(eigen(H_current, symmetric = TRUE)$values)
    # calcular deltas para cada ejemplo en data_sub
    deltas <- sapply(seq_len(nrow(data_sub)), function(j) {
      theta_j <- theta_vals[j]
      phi_j   <- phi_vals[j]
      qc_x <- single_qubit_ansatz(theta_j, phi_j); qc_x <- h(qc_x, 0)
      qc_y <- single_qubit_ansatz(theta_j, phi_j); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
      qc_z <- single_qubit_ansatz(theta_j, phi_j)
      val_a <- pauli_expectation(qc_x, 0)
      val_b <- pauli_expectation(qc_y, 0)
      val_c <- pauli_expectation(qc_z, 0)
      estimated <- a * val_a + b * val_b + c * val_c
      abs(estimated - min_eigval)
      })
    
    avg_delta <- mean(deltas, na.rm = TRUE)
    if (avg_delta < min_delta) {
      min_delta <- avg_delta
      best_hamiltonian <- H_current
      best_coefficients <- list(a = a, b = b, c = c)
    }
    }
  
  return(list(min_delta = min_delta, best_hamiltonian = best_hamiltonian, best_coefficients = best_coefficients))
  }

# --- Entrenar clasificadores TB y GR usando los datos balanceados ---
train_classifiers_vqe <- function(train_bal, full_data, candidate_features, thresholds = list(tb = 0.05, gr = 0.05)) {
# full_data se usa para normalizar (min/max)

# Extraer subset por clase
tb_sub <- train_bal %>% filter(status == "TB")
gr_sub <- train_bal %>% filter(status == "GR")

# Normalización para ángulos
vl_min <- min(full_data$vl_diff, na.rm = TRUE)
vl_max <- max(full_data$vl_diff, na.rm = TRUE)
cd_min <- min(full_data$cd_diff, na.rm = TRUE)
cd_max <- max(full_data$cd_diff, na.rm = TRUE)

theta_tb <- (tb_sub$vl_diff - vl_min) / (vl_max - vl_min) * 2*pi
phi_tb   <- (tb_sub$cd_diff - cd_min) / (cd_max - cd_min) * 2*pi
tb_model <- find_optimal_hamiltonian_pauli(theta_tb, phi_tb, tb_sub, candidate_features)

theta_gr <- (gr_sub$vl_diff - vl_min) / (vl_max - vl_min) * 2*pi
phi_gr   <- (gr_sub$cd_diff - cd_min) / (cd_max - cd_min) * 2*pi
gr_model <- find_optimal_hamiltonian_pauli(theta_gr, phi_gr, gr_sub, candidate_features)
return(list(
  hamiltonian_tb = tb_model$best_hamiltonian,
  coefficients_tb = tb_model$best_coefficients,
  hamiltonian_gr = gr_model$best_hamiltonian,
  coefficients_gr = gr_model$best_coefficients,
  vl_min = vl_min,
  vl_max = vl_max,
  cd_min = cd_min,
  cd_max = cd_max,
  thresholds = thresholds
))
}

# --- Clasificar pacientes nuevos / de test ---
classify_with_vqe <- function(new_record, trained, candidate_features) {
  # normalizar
  theta_new <- (new_record$vl_diff - trained$vl_min) / (trained$vl_max - trained$vl_min) * 2*pi
  phi_new   <- (new_record$cd_diff - trained$cd_min) / (trained$cd_max - trained$cd_min) * 2*pi

  compute_delta <- function(model) {
    qc_x <- single_qubit_ansatz(theta_new, phi_new); qc_x <- h(qc_x, 0)
    qc_y <- single_qubit_ansatz(theta_new, phi_new); qc_y <- sdag(qc_y,0); qc_y <- h(qc_y,0)
    qc_z <- single_qubit_ansatz(theta_new, phi_new)
    val_a <- pauli_expectation(qc_x, 0)
    val_b <- pauli_expectation(qc_y, 0)
    val_c <- pauli_expectation(qc_z, 0)
    estimated <- model$coefficients$a * val_a + model$coefficients$b * val_b + model$coefficients$c * val_c
    min_eigval <- min(eigen(model$hamiltonian, symmetric = TRUE)$values)
    abs(estimated - min_eigval)
    }
  d_tb <- compute_delta(list(hamiltonian = trained$hamiltonian_tb, coefficients = trained$coefficients_tb))
  d_gr <- compute_delta(list(hamiltonian = trained$hamiltonian_gr, coefficients = trained$coefficients_gr))
  # decisión con thresholds
  if (d_tb < trained$thresholds$tb) return("TB")
  if (d_gr < trained$thresholds$gr) return("GR")
  return("ESTABLE")
  }
                       
# --- Evaluación en test set ---
evaluate_vqe <- function(trained, test_data, candidate_features) {
  preds <- sapply(seq_len(nrow(test_data)), function(i) {
  classify_with_vqe(test_data[i, ], trained, candidate_features)
    })
  test_data$pred <- preds
  cm <- confusionMatrix(factor(test_data$pred, levels = c("ESTABLE","GR","TB")),
                        factor(test_data$status, levels = c("ESTABLE","GR","TB")))
  list(confusion = cm$table, byClass = cm$byClass, overall = cm$overall)
  }
                       
# --- Ejecutar todo ---
candidate_features <- c('vl_diff', 'cd_diff', 'vlogs_diff_mean', 'cds_diff_mean',
                        'n', 'payoffs', 'payoffs_b', 'nearest_payoff')

trained_vqe <- train_classifiers_vqe(train_bal = train_bal, full_data = train_data, candidate_features = candidate_features, thresholds = list(tb = 0.05, gr = 0.05))
eval_vqe <- evaluate_vqe(trained_vqe, test_data, candidate_features)

# --- Mostrar resultados ---
print("Matriz de confusión VQE con SMOTE:")
#[1] "Matriz de confusión VQE con SMOTE:"
print(eval_vqe$confusion)
#Reference
#Prediction ESTABLE GR TB
#ESTABLE      43  1  1
#GR            4  1  0
#TB            1  0  0
print("Métricas por clase:")
#[1] "Métricas por clase:"
print(eval_vqe$byClass)
#Sensitivity Specificity Pos Pred Value Neg Pred Value Precision
#Class: ESTABLE   0.8958333   0.3333333      0.9555556      0.1666667 0.9555556
#Class: GR        0.5000000   0.9183673      0.2000000      0.9782609 0.2000000
#Class: TB        0.0000000   0.9800000      0.0000000      0.9800000 0.0000000
#Recall        F1 Prevalence Detection Rate Detection Prevalence
#Class: ESTABLE 0.8958333 0.9247312 0.94117647     0.84313725           0.88235294
#Class: GR      0.5000000 0.2857143 0.03921569     0.01960784           0.09803922
#Class: TB      0.0000000       NaN 0.01960784     0.00000000           0.01960784
#Balanced Accuracy
#Class: ESTABLE         0.6145833
#Class: GR              0.7091837
#Class: TB              0.4900000
print("Overall:")
#[1] "Overall:"
print(eval_vqe$overall)
#Accuracy          Kappa  AccuracyLower  AccuracyUpper   AccuracyNull 
#0.8627451      0.1697674      0.7374485      0.9429882      0.9411765 
#AccuracyPValue  McnemarPValue 
#0.9905736            NaN  





# La función single_qubit_ansatz se mantiene sin cambios
 
single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
  }

# La función find_optimal_hamiltonian_pauli se actualiza para devolver también los coeficientes
find_optimal_hamiltonian_pauli <- function(theta_vals, phi_vals, data, candidate_features, max_iter = 20000) {
  min_delta <- Inf
  best_hamiltonian <- NULL
  best_coefficients <- NULL
  for (i in 1:max_iter) {
    selected_features <- sample(candidate_features, 3, replace = TRUE)
    a <- cor(data[[selected_features[1]]], data[[selected_features[2]]], use = "complete.obs")
    b <- cor(data[[selected_features[2]]], data[[selected_features[3]]], use = "complete.obs")
    c <- cor(data[[selected_features[1]]], data[[selected_features[3]]], use = "complete.obs")
    H_qphen_current <- a * PauliX()$data + b * PauliY()$data + c * PauliZ()$data
    min_eigval <- min(eigen(H_qphen_current, symmetric = TRUE)$values)
    deltas <- c()
    for (j in 1:length(theta_vals)) {
      qc_x <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      qc_x <- h(qc_x, 0)
      val_a <- pauli_expectation(qc_x, 0)
      qc_y <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      qc_y <- sdag(qc_y, 0)
      qc_y <- h(qc_y, 0)
      val_b <- pauli_expectation(qc_y, 0)
      qc_z <- single_qubit_ansatz(theta_vals[j], phi_vals[j])
      val_c <- pauli_expectation(qc_z, 0)
      # Cálculo correcto del valor de expectación
      estimated_expectation <- a * val_a + b * val_b + c * val_c
      deltas <- c(deltas, abs(estimated_expectation - min_eigval))
      }
    current_avg_delta <- mean(deltas)
    if (current_avg_delta < min_delta) {
      min_delta <- current_avg_delta
      best_hamiltonian <- H_qphen_current
      best_coefficients <- list(a = a, b = b, c = c) # Almacenar los coeficientes
    }
    }
  return(list(
    min_delta = min_delta,
    best_hamiltonian = best_hamiltonian,
    best_coefficients = best_coefficients # Devolver los coeficientes
  ))
  }

# train_classifiers se mantiene, pero la lógica de clasificación se mueve a la función de clasificación.
train_classifiers <- function(data) {
  candidate_features <- c('vl_diff', 'cd_diff', 'vlogs_diff_mean', 'cds_diff_mean', 'n', 'payoffs', 'payoffs_b', 'nearest_payoff')
  tb_data <- data %>% filter(TB_1 == 1)
  vl_diff_tb <- (tb_data$vl_diff - min(data$vl_diff, na.rm = TRUE)) / (max(data$vl_diff, na.rm = TRUE) - min(data$vl_diff, na.rm = TRUE)) * 2 * pi
  cd_diff_tb <- (tb_data$cd_diff - min(data$cd_diff, na.rm = TRUE)) / (max(data$cd_diff, na.rm = TRUE) - min(data$cd_diff, na.rm = TRUE)) * 2 * pi
  tb_model <- find_optimal_hamiltonian_pauli(vl_diff_tb, cd_diff_tb, tb_data, candidate_features)
  gr_data <- data %>% filter(GR_1 == 1)
  vl_diff_gr <- (gr_data$vl_diff - min(data$vl_diff, na.rm = TRUE)) / (max(data$vl_diff, na.rm = TRUE) - min(data$vl_diff, na.rm = TRUE)) * 2 * pi
  cd_diff_gr <- (gr_data$cd_diff - min(data$cd_diff, na.rm = TRUE)) / (max(data$cd_diff, na.rm = TRUE) - min(data$cd_diff, na.rm = TRUE)) * 2 * pi
  gr_model <- find_optimal_hamiltonian_pauli(vl_diff_gr, cd_diff_gr, gr_data, candidate_features)
  return(list(
    hamiltonian_tb = tb_model$best_hamiltonian,
    coefficients_tb = tb_model$best_coefficients,
    hamiltonian_gr = gr_model$best_hamiltonian,
    coefficients_gr = gr_model$best_coefficients
  ))
  }

# La función de clasificación se actualiza con una nueva regla de decisión comparativa.

classify_new_patient <- function(new_record, trained_classifiers, data) {
  vl_diff_min <- min(data$vl_diff, na.rm = TRUE)
  vl_diff_max <- max(data$vl_diff, na.rm = TRUE)
  cd_diff_min <- min(data$cd_diff, na.rm = TRUE)
  cd_diff_max <- max(data$cd_diff, na.rm = TRUE)
  theta_new <- (new_record$vl_diff - vl_diff_min) / (vl_diff_max - vl_diff_min) * 2 * pi
  phi_new <- (new_record$cd_diff - cd_diff_min) / (cd_diff_max - cd_diff_min) * 2 * pi
  # Calcular el min_delta contra el hamiltoniano TB
  H_tb <- trained_classifiers$hamiltonian_tb
  min_eigval_tb <- min(eigen(H_tb, symmetric = TRUE)$values)
  coeffs_tb <- trained_classifiers$coefficients_tb
  qc_x <- single_qubit_ansatz(theta_new, phi_new)
  qc_x <- h(qc_x, 0)
  val_a_tb <- pauli_expectation(qc_x, 0)
  qc_y <- single_qubit_ansatz(theta_new, phi_new)
  qc_y <- sdag(qc_y, 0)
  qc_y <- h(qc_y, 0)
  val_b_tb <- pauli_expectation(qc_y, 0)
  qc_z <- single_qubit_ansatz(theta_new, phi_new)
  val_c_tb <- pauli_expectation(qc_z, 0)
  estimated_expectation_tb <- coeffs_tb$a * val_a_tb + coeffs_tb$b * val_b_tb + coeffs_tb$c * val_c_tb
  min_delta_tb <- abs(estimated_expectation_tb - min_eigval_tb)
  # Calcular el min_delta contra el hamiltoniano GR
  H_gr <- trained_classifiers$hamiltonian_gr
  min_eigval_gr <- min(eigen(H_gr, symmetric = TRUE)$values)
  coeffs_gr <- trained_classifiers$coefficients_gr
  qc_x <- single_qubit_ansatz(theta_new, phi_new)
  qc_x <- h(qc_x, 0)
  val_a_gr <- pauli_expectation(qc_x, 0)
  qc_y <- single_qubit_ansatz(theta_new, phi_new)
  qc_y <- sdag(qc_y, 0)
  qc_y <- h(qc_y, 0)
  val_b_gr <- pauli_expectation(qc_y, 0)
  qc_z <- single_qubit_ansatz(theta_new, phi_new)
  val_c_gr <- pauli_expectation(qc_z, 0)
  estimated_expectation_gr <- coeffs_gr$a * val_a_gr + coeffs_gr$b * val_b_gr + coeffs_gr$c * val_c_gr
  min_delta_gr <- abs(estimated_expectation_gr - min_eigval_gr)
  # Nueva regla de decisión: clasificar según el min_delta más bajo.
  if (min_delta_tb < min_delta_gr) {
    return("TB")
    } else if (min_delta_gr < min_delta_tb) {
      return("GR")
      } else {
        return("Estable") # En caso de empate, clasificar como estable.
      }
} 

# --- RUTINA PRINCIPAL DE EJECUCIÓN (No necesita cambios) ---
data("qphen", package = "qvirus")
data <- qphen

print("Entrenando modelos para TB y GR...")
#[1] "Entrenando modelos para TB y GR..."
clasificadores <- train_classifiers(data)
print("Entrenamiento completado.")
#[1] "Entrenamiento completado."
 
stable_patients <- qphen %>% filter(TB_1 == 0, GR_1 == 0)
 
predicted_statuses <- character(nrow(stable_patients))
 
for (i in 1:nrow(stable_patients)) {
  single_patient <- stable_patients[i, ]
  predicted_status <- classify_new_patient(
  new_record = single_patient,
  trained_classifiers = clasificadores,
  data = qphen
  )
  predicted_statuses[i] <- predicted_status
  }

results_df <- data.frame(
  id = stable_patients$id,
  predicted_status = predicted_statuses
  )

correctly_classified_count <- sum(results_df$predicted_status == "Estable")

print("Resultados de la clasificación para los pacientes estables:")
#[1] "Resultados de la clasificación para los pacientes estables:"
print(results_df)
#id predicted_status
#1     2               GR
#2     3               TB
#3     4               TB
#4     5               GR
#5     7               GR
#6     8               GR
#7    10               GR
#8    12               TB
#9    14               GR
#10   16               GR
#11   17               GR
#12   18               TB
#13   19               GR
#14   21               GR
#15   22               GR
#16   23               GR
#17   24               GR
#18   25               GR
#19   26               GR
#20   27               GR
#21   28               GR
#22   29               GR
#23   30               GR
#24   31               GR
#25   33               GR
#26   34               GR
#27   35               GR
#28   38               GR
#29   39               GR
#30   40               GR
#31   41               GR
#32   44               GR
#33   46               GR
#34   47               GR
#35   48               GR
#36   50               GR
#37   51               GR
#38   52               GR
#39   53               GR
#40   55               GR
#41   56               GR
#42   58               GR
#43   59               GR
#44   60               GR
#45   62               GR
#46   64               GR
#47   65               GR
#48   66               GR
#49   68               GR
#50   69               GR
#51   70               GR
#52   71               GR
#53   72               GR
#54   73               GR
#55   74               GR
#56   75               GR
#57   76               GR
#58   77               GR
#59   78               GR
#60   79               GR
#61   80               GR
#62   81               GR
#63   82               GR
#64   83               GR
#65   84               GR
#66   85               GR
#67   86               GR
#68   87               GR
#69   89               GR
#70   91               GR
#71   92               GR
#72   93               GR
#73   94               GR
#74   95               TB
#75   96               TB
#76   97               GR
#77   98               GR
#78   99               GR
#79  100               GR
#80  101               GR
#81  103               GR
#82  104               TB
#83  105               GR
#84  106               GR
#85  107               GR
#86  108               GR
#87  109               GR
#88  111               TB
#89  112               TB
#90  113               GR
#91  114               GR
#92  115               TB
#93  116               GR
#94  117               GR
#95  118               TB
#96  119               GR
#97  123               GR
#98  124               TB
#99  125               GR
#100 126               GR
#101 127               GR
#102 128               GR
#103 129               TB
#104 130               TB
#105 131               TB
#106 132               GR
#107 135               GR
#108 136               GR
#109 137               GR
#110 138               GR
#111 139               GR
#112 140               GR
#113 141               GR
#114 142               GR
#115 143               GR
#116 144               GR
#117 145               GR
#118 146               GR
#119 147               GR
#120 149               GR
#121 160               TB
#122 161               GR
#123 162               TB
#124 163               TB
#125 164               TB
#126 165               TB
#127 166               TB
#128 167               TB
#129 168               TB
#130 169               TB
#131 170               GR
#132 171               TB
#133 172               GR
#134 173               GR
#135 176               GR
#136 177               TB
#137 178               TB
#138 179               GR
#139 181               GR
#140 182               GR
#141 183               GR
#142 184               GR
#143 185               TB
#144 186               TB
#145 187               GR
#146 188               TB
#147 189               GR
#148 190               GR
#149 191               GR
#150 192               GR
#151 193               GR
#152 194               TB
#153 195               GR
#154 196               GR
#155 197               TB
#156 198               TB
#157 199               TB
#158 200               TB
#159 201               TB
#160 202               TB
#161 203               TB
#162 204               GR
 
print(paste("Total de pacientes estables:", nrow(stable_patients)))
#[1] "Total de pacientes estables: 162"
print(paste("Pacientes clasificados correctamente como 'Estable':", correctly_classified_count))
#[1] "Pacientes clasificados correctamente como 'Estable': 0"
 
tb_patients <- qphen %>% filter(TB_1 == 1)
predicted_statuses <- character(nrow(tb_patients))
for (i in 1:nrow(tb_patients)) {
  single_patient <- tb_patients[i, ]
  predicted_status <- classify_new_patient(
    new_record = single_patient,
    trained_classifiers = clasificadores,
    data = qphen
    )
  predicted_statuses[i] <- predicted_status
  }

results_df <- data.frame(
  id = tb_patients$id,
  predicted_status = predicted_statuses
  )

correctly_classified_count <- sum(results_df$predicted_status == "TB")
 
print("Resultados de la clasificación para los pacientes TB:")
#[1] "Resultados de la clasificación para los pacientes TB:"
print(results_df)
#id predicted_status
#1  37               GR
#2 102               GR
#3 148               TB
#4 174               GR
#5 180               TB
#6 205               TB
 
print(paste("Total de pacientes TB:", nrow(tb_patients)))
#[1] "Total de pacientes TB: 6"
print(paste("Pacientes clasificados correctamente como 'TB':", correctly_classified_count))
#[1] "Pacientes clasificados correctamente como 'TB': 3"
 
gr_patients <- qphen %>% filter(GR_1 == 1)
predicted_statuses <- character(nrow(gr_patients))
for (i in 1:nrow(gr_patients)) {
  single_patient <- gr_patients[i, ]
  predicted_status <- classify_new_patient(
    new_record = single_patient,
    trained_classifiers = clasificadores,
    data = qphen
    )
  predicted_statuses[i] <- predicted_status
  }

results_df <- data.frame(
  id = gr_patients$id,
  predicted_status = predicted_statuses
  )

correctly_classified_count <- sum(results_df$predicted_status == "GR")

print("Resultados de la clasificación para los pacientes GR:")
#[1] "Resultados de la clasificación para los pacientes GR:"
print(results_df)
#id predicted_status
#1 150               GR
#2 151               GR
#3 152               GR
#4 153               GR
#5 154               GR
#6 156               GR
#7 157               GR
#8 159               GR
 
print(paste("Total de pacientes GR:", nrow(gr_patients)))
#[1] "Total de pacientes GR: 8"
print(paste("Pacientes clasificados correctamente como 'GR':", correctly_classified_count))
#[1] "Pacientes clasificados correctamente como 'GR': 8"





