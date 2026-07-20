single_qubit_ansatz <- function(theta, phi) {
  qc_obj <- qc('single-qubit ansatz')
  qc_obj <- qubit(qc_obj, alpha = 1.0)
  qc_obj <- rx(qc_obj, 0, theta)
  qc_obj <- ry(qc_obj, 0, phi)
  return(qc_obj)
}

sample_single_qubit_expectation <- function(qc_obj, basis = "Z", shots = 1000) {
  # Rotate to measurement basis
  if (basis == "X") {
    qc_obj <- h(qc_obj, 0)
  } else if (basis == "Y") {
    qc_obj <- sdag(qc_obj, 0)
    qc_obj <- h(qc_obj, 0)
  }
  
  # Get state vector
  psi <- qc_obj$psi$data
  probabilities <- abs(psi)^2
  
  # Simulate shots
  counts <- c(0, 0)
  outcomes <- sample(0:1, size = shots, replace = TRUE, prob = probabilities)
  for (outcome in outcomes) {
    counts[outcome + 1] <- counts[outcome + 1] + 1
  }
  
  # Pauli eigenvalues: |0⟩ → +1, |1⟩ → -1
  eigenvalues <- c(1, -1)
  expectation <- sum(eigenvalues * (counts / shots))
  
  return(expectation)
}

theta <- pi / 3
phi <- pi / 4
qc_obj <- single_qubit_ansatz(theta, phi)

val_z <- pauli_expectation(qc_obj, 0)
val_z_sample <- sample_single_qubit_expectation(qc_obj, basis = "Z", shots = 9000)

pauli_expectation(qc_obj, 0) |> system.time()
#user  system elapsed 
#0.000   0.000   0.001 
sample_single_qubit_expectation(qc_obj, basis = "Z", shots = 9000) |> system.time()
#user  system elapsed 
#0.002   0.000   0.002 


two_qubit_ansatz <- function(theta1, phi1, theta2, phi2) {
  qc_obj <- qc('two-qubit ansatz')
  qc_obj <- reg(qc_obj, 2)
  
  # Encode features 1 and 2 onto qubit 0
  qc_obj <- rx(qc_obj, 0, theta1)
  qc_obj <- ry(qc_obj, 0, phi1)
  
  # Encode features 3 and 4 onto qubit 1
  qc_obj <- rx(qc_obj, 1, theta2)
  qc_obj <- ry(qc_obj, 1, phi2)
  
  # Entangling gate to capture correlations between the two qubits
  qc_obj <- cx(qc_obj, 0, 1)
  
  return(qc_obj)
}

measure_two_qubit_state_qvirus <- function(psi, target_state = c(0, 0), collapse = TRUE) {
  # Convert state to density matrix
  rho <- density(psi)
  
  # Build projector for the target basis state (e.g., |00⟩, |01⟩, etc.)
  # Create the base projector for each qubit
  proj_q0 <- if (target_state[1] == 0) Projector(zeros(1)) else Projector(ones(1))
  proj_q1 <- if (target_state[2] == 0) Projector(zeros(1)) else Projector(ones(1))
  
  # Expand each projector to act on the correct qubit index
  # Qubit 0 is the least significant bit (rightmost), so we reverse order
  op <- proj_q1  # acts on qubit 1 (MSB)
  op <- op * proj_q0  # acts on qubit 0 (LSB)
  
  # Compute probability: Tr(P * rho)
  prob <- sum(diag(op$data %*% rho$data))
  
  # Collapse if requested
  if (collapse) {
    collapsed <- op$data %*% psi$data
    norm_val <- Re(norm(collapsed, type = "2"))
    if (norm_val > 1e-10) {
      normed <- collapsed / norm_val
      return(list(prob = Re(prob), state = State(Tensor(normed))))
    } else {
      warning("Collapsed to zero-probability state.")
      return(list(prob = Re(prob), state = psi))
    }
  }
  
  return(list(prob = Re(prob), state = psi))
}

analytical_two_qubit_pauli_expectation <- function(psi, pauli_op_string) {
  # Define eigenvalues for each basis state
  eigenvalues <- switch(pauli_op_string,
                        "II" = c(1, 1, 1, 1),
                        "IX" = c(1, 1, -1, -1),
                        "IY" = c(1, 1, -1, -1),
                        "IZ" = c(1, 1, -1, -1),
                        "XI" = c(1, -1, 1, -1),
                        "XX" = c(1, -1, -1, 1),
                        "XY" = c(-1, 1, 1, -1),
                        "XZ" = c(1, -1, 1, -1),
                        "YI" = c(-1, 1, -1, 1),
                        "YX" = c(-1, 1, 1, -1),
                        "YY" = c(1, 1, -1, -1),
                        "YZ" = c(1, -1, -1, 1),
                        "ZI" = c(1, -1, 1, -1),
                        "ZX" = c(1, -1, -1, 1),
                        "ZY" = c(-1, 1, 1, -1),
                        "ZZ" = c(1, -1, -1, 1),
                        stop("Invalid Pauli operator string.")
  )
  
  # Compute probabilities analytically for each basis state
  probs <- numeric(4)
  for (i in 0:3) {
    bits <- c(i %% 2, i %/% 2)  # Convert index to binary: |q0, q1⟩
    result <- measure_two_qubit_state_qvirus(psi, target_state = bits, collapse = FALSE)
    probs[i + 1] <- result$prob
  }
  
  # Compute expectation value
  expectation_value <- sum(eigenvalues * probs)
  return(expectation_value)
}

two_qubit_pauli_expectation <- function(qc_obj, pauli_op_string, shots = 1000) {
  psi <- qc_obj$psi$data
  probabilities <- abs(psi)^2
  
  counts <- rep(0, 4)
  if (sum(probabilities) > 0) {
    outcomes <- sample(0:3, size = shots, replace = TRUE, prob = probabilities)
    for (outcome in outcomes) {
      counts[outcome + 1] <- counts[outcome + 1] + 1
    }
  }
  
  # Define eigenvalues for each basis state (|00>, |01>, |10>, |11>) for each Pauli string.
  # These are derived from the matrix representation of the Pauli tensor products.
  eigenvalues <- switch(pauli_op_string,
                        "II" = c(1, 1, 1, 1),
                        "IX" = c(1, 1, -1, -1), # Note: expectation of IX on a state |psi> is <psi|IX|psi> which is Tr(rho*IX)
                        "IY" = c(1, 1, -1, -1),
                        "IZ" = c(1, 1, -1, -1),
                        "XI" = c(1, -1, 1, -1),
                        "XX" = c(1, -1, -1, 1),
                        "XY" = c(-1, 1, 1, -1),
                        "XZ" = c(1, -1, 1, -1),
                        "YI" = c(-1, 1, -1, 1),
                        "YX" = c(-1, 1, 1, -1),
                        "YY" = c(1, 1, -1, -1),
                        "YZ" = c(1, -1, -1, 1),
                        "ZI" = c(1, -1, 1, -1),
                        "ZX" = c(1, -1, -1, 1),
                        "ZY" = c(-1, 1, 1, -1),
                        "ZZ" = c(1, -1, -1, 1),
                        stop("Invalid Pauli operator string.")
  )
  
  # Compute the expectation value from the counts and eigenvalues.
  expectation_value <- sum(eigenvalues * (counts / shots))
  
  return(expectation_value)
}

theta1 <- pi / 3   # e.g., normalized viral load
phi1   <- pi / 4   # e.g., normalized CD4 count
theta2 <- pi / 6   # e.g., TB status
phi2   <- pi / 2   # e.g., GR status
qc_obj <- two_qubit_ansatz(theta1, phi1, theta2, phi2)
# Sampling-based
expect_sample <- two_qubit_pauli_expectation(qc_obj, "ZZ", shots = 10000)
# Analytical
expect_analytical <- analytical_two_qubit_pauli_expectation(qc_obj$psi, "ZZ")
system.time({
  expect_analytical <- analytical_two_qubit_pauli_expectation(qc_obj$psi, "ZZ")
})
# user  system elapsed 
# 0.001   0.000   0.002
system.time({
  expect_sample <- two_qubit_pauli_expectation(qc_obj, "ZZ", shots = 1000000)
})
# user  system elapsed 
# 0.001   0.000   0.001
system.time({
  expect_sample <- two_qubit_pauli_expectation(qc_obj, "ZZ", shots = 1000000)
})
# user  system elapsed 
# 0.124   0.006   0.131 

theta1 <- pi / 5
phi1   <- pi / 7
theta2 <- pi / 4
phi2   <- pi / 6
qc_obj <- two_qubit_ansatz(theta1, phi1, theta2, phi2)
# Analytical
system.time({
  expect_analytical <- analytical_two_qubit_pauli_expectation(qc_obj$psi, "ZZ")
})
# user  system elapsed 
# 0.002   0.000   0.001 
# Sampling-based
system.time({
  expect_sample <- two_qubit_pauli_expectation(qc_obj, "ZZ", shots = 1000000)
})
# user  system elapsed 
# 0.002   0.000   0.002 
cat(sprintf("Test 1 — Analytical: %.4f | Sampled: %.4f\n", expect_analytical, expect_sample))
# Test 1 — Analytical: 0.6124 | Sampled: 0.6166
