# Rk_noise <- function(k, noise = 0.0) {
#   # ángulo con ruido
#   angle <- (1 + runif(1, min = 0, max = 1) * noise) * (2 * pi * 1i / (2^k))
#   
#   # matriz 2x2
#   mat <- matrix(c(1, 0,
#                   0, exp(angle)),
#                 nrow = 2, byrow = TRUE)
#   
#   # envolver como Operator
#   return(Operator(mat))
# }
# Rk con ruido
# Rk_noise <- function(k, direction, noise_factor) {
#   # El factor de ruido aleatorio está entre 0 y noise_factor.
#   noise_amount <- runif(1, min = 0, max = 1) * noise_factor
#   
#   # El ángulo de la fase es 2pi/2^k, ajustado por el ruido y la dirección.
#   angle <- (1 + noise_amount) * (2 * pi / (2^k))
#   
#   # La matriz con la fase ruidosa.
#   mat <- matrix(c(1, 0,
#                   0, exp(direction * 1i * angle)),
#                 nrow = 2, byrow = TRUE)
#   
#   # Envolver como Operator
#   return(Operator(mat))
# }

oaply <- function(self, arg, idx = 0) {
  if (!inherits(self, "Operator")) stop("`self` debe ser 'Operator'")
  if (!inherits(arg,  "Operator")) stop("`arg` debe ser 'Operator'")
  
  arg_bits <- arg$nbits
  # left pad by idx (if any)
  if (idx > 0) {
    left_id <- kpow(Identity(), idx)
    arg <- Operator(kronecker(left_id$data, arg$data))
  }
  # right pad by self.nbits - idx - arg_bits (not by comparing current sizes)
  right_pad <- self$nbits - idx - arg_bits
  if (right_pad > 0) {
    right_id <- kpow(Identity(), right_pad)
    arg <- Operator(kronecker(arg$data, right_id$data))
  }
  if (self$nbits != arg$nbits) stop("Mismatched dimensions.")
  
  Operator(arg$data %*% self$data)  # arg @ self
}

# range_python(a, b_exclusive) -> sequence a .. (b_exclusive-1), or integer(0)
range_python <- function(a, b_exclusive) {
  b <- b_exclusive - 1L
  if (b >= a) return(a:b)
  integer(0)
}

# range0(n) -> 0 .. n-1, or integer(0) when n == 0
range0 <- function(n) {
  if (n > 0L) return(0:(n-1L))
  integer(0)
}

Qft <- function(nbits, swap = TRUE) {
  # Comienza con identidad del tamaño adecuado
  op <- Identity(nbits)
  h  <- Hadamard()
  
  # Recorre todos los qubits
  for (idx in range0(nbits)) {
    # Cada qubit recibe primero un Hadamard
    op <- oaply(op, h, idx)
    
    # Luego las rotaciones controladas Rk, controladas por qubits siguientes
    for (rk in range_python(2L, nbits - idx + 1L)) {
      controlled_from <- idx + rk - 1L
      op <- oaply(op, ControlledU(controlled_from, idx, Rk(rk)), idx)
    }
  }
  
  # Finalmente, si swap=TRUE, se invierte el orden de los qubits
  if (swap) {
    for (jdx in range0(nbits %/% 2L)) {
      op <- oaply(op, Swap(jdx, nbits - jdx - 1L), jdx)
    }
  }
  
  # Comprobación: debería ser unitario
  if (!is_unitary(op)) {
    stop("Constructed non-unitary operator.")
  }
  
  return(op)
}

Rk_noise <- function(k, direction, noise_factor) {
  # The factor of random noise is between 0 and noise_factor.
  noise_amount <- runif(1, min = 0, max = 1) * noise_factor
  
  # The angle of the phase is 2pi/2^k, adjusted by the noise and the direction.
  angle <- (1 + noise_amount) * (2 * pi / (2^k))
  
  # The matrix with the noisy phase.
  mat <- matrix(c(1, 0,
                  0, exp(direction * 1i * angle)),
                nrow = 2, byrow = TRUE)
  
  # Wrap as Operator
  return(Operator(mat))
}

# The noisy inverse QFT
Qft_inv_noisy <- function(nbits, noise_factor, swap = TRUE) {
  op <- Identity(nbits)
  
  # Main loop for IQFT
  for (idx in range_python(nbits - 1, -1)) {
    # Controlled Rk rotations
    for (rk in range_python(2L, nbits - idx + 1L)) {
      controlled_from <- idx + rk - 1L
      # The noise is injected here, in the rotation gate.
      # The direction for IQFT is -1.
      noisy_gate <- Rk_noise(rk, direction = -1, noise_factor)
      controlled_gate <- ControlledU(idx, controlled_from, noisy_gate)
      op <- oaply(op, controlled_gate)
    }
    
    # Hadamard gate
    op <- oaply(op, Hadamard())
  }
  
  # Swaps of qubits for the computational basis
  if (swap) {
    for (jdx in range0(nbits %/% 2L)) {
      op <- oaply(op, Swap(jdx, nbits - jdx - 1L))
    }
  }
  
  return(op)
}

run_noise_experiment <- function(noise_factor, num_experiments = 50, nbits = 4, threshold = 0.02) {
  error_count <- 0
  
  for (i in 1:num_experiments) {
    # 1. Prepare the input state for the IQFT.
    initial_state <- zeros(nbits)
    qft_op <- Qft(nbits, swap=FALSE)
    
    # Correctly apply the QFT operator to the initial state.
    # The result is a State object.
    superposition_state <- State(Tensor(qft_op$data %*% initial_state$data))
    
    # 2. Build the noisy IQFT.
    iqft_noisy <- Qft_inv_noisy(nbits, noise_factor, swap=FALSE)
    
    # 3. Correctly apply the noisy IQFT to the superposition state.
    final_state <- State(Tensor(iqft_noisy$data %*% superposition_state$data))
    
    # 4. Measure the error.
    expected_state <- zeros(nbits)
    
    # The dot product between states.
    dot_product <- sum(Conj(final_state$data) %*% expected_state$data)
    
    # The error is 1 minus the fidelity.
    error_value <- 1 - abs(dot_product)^2
    
    if (error_value > threshold) {
      error_count <- error_count + 1
    }
  }
  
  return(error_count)
}

main_qft_noise <- function() {
  cat("Evaluando la robustez del IQFT ante ruido en las compuertas de fase...\n\n")
  
  # Rango de factores de ruido, de 0% a 200%
  noise_factors <- seq(0.0, 2.0, by = 0.1)
  
  # Vector para almacenar los resultados
  errors_exceeding_threshold <- numeric(length(noise_factors))
  
  for (i in 1:length(noise_factors)) {
    n_f <- noise_factors[i]
    cat(sprintf("Running experiments for noise factor: %.1f\n", n_f))
    
    error_count <- run_noise_experiment(n_f)
    errors_exceeding_threshold[i] <- error_count
    
    cat(sprintf("  -> Experiments exceeding 2%% error threshold: %d/%d\n", error_count, 50))
  }
  
  # Imprimir los resultados finales en formato tabular
  results_df <- data.frame(
    Noise_Factor = noise_factors * 100,
    Errors_Count = errors_exceeding_threshold
  )
  
  print(results_df)
}

main_qft_noise()

seq_range <- function(a, b_exclusive) {
  b <- b_exclusive - 1
  if (b >= a) a:b else integer(0)
}

for (idx in 0:(2 - 1)) {
  op <- oaply(op, h, idx)
  for (rk in seq_range(2, 2 - idx + 1)) {
    controlled_from <- idx + rk - 1
    op <- oaply(op, ControlledU(controlled_from, idx, Rk(rk)), idx)
  }
}




# Turn integer -> bit vector (LSB at index 0)
.int_to_bits <- function(x, nbits) as.integer(intToBits(x))[1:nbits]

# Bit vector -> integer (LSB at index 0)
.bits_to_int <- function(bits) sum(bits * 2^(seq_along(bits)-1))

# Build Operator that permutes qubits: new_order is a vector of 0..nbits-1
Permute <- function(nbits, new_order) {
  dim <- 2^nbits
  P <- matrix(0+0i, nrow = dim, ncol = dim)
  for (col in 0:(dim-1)) {
    b <- .int_to_bits(col, nbits)         # current basis |b>
    b_perm <- b[new_order + 1L]           # reorder qubits
    row <- .bits_to_int(b_perm)           # target basis index
    P[row + 1L, col + 1L] <- 1+0i
  }
  Operator(P)
}

# Embed a 1-qubit Operator U at wire 'target' in an nbits system
Embed1 <- function(U, target, nbits) {
  stopifnot(U$nbits == 1L)
  left  <- if (target > 0) kpow(Identity(), target) else Identity()
  right <- if (nbits - target - 1 > 0) kpow(Identity(), nbits - target - 1) else Identity()
  left * U * right
}

# Embed a 2-qubit Operator U2 at wires p and p+1 (adjacent) in nbits system
Embed2Adj <- function(U2, p, nbits) {
  stopifnot(U2$nbits == 2L)
  left  <- if (p > 0) kpow(Identity(), p) else Identity()
  right <- if (nbits - p - 2 > 0) kpow(Identity(), nbits - p - 2) else Identity()
  left * U2 * right
}

# 2-qubit controlled-U where control is the first wire (MSB of the pair), target second
ControlledU_adjacent <- function(U1) {
  stopifnot(U1$nbits == 1L)
  u <- U1$data
  CU <- matrix(c(
    1,0,0,0,
    0,1,0,0,
    0,0,u[1,1],u[1,2],
    0,0,u[2,1],u[2,2]
  ), nrow=4, byrow=TRUE)
  Operator(CU)
}

# ControlledU at arbitrary wires (0-based) in nbits system
ControlledU_full <- function(nbits, control, target, U1) {
  stopifnot(control != target, U1$nbits == 1L)
  # We’ll place them adjacent with control at position p and target at p+1
  p <- min(control, target)
  order_before <- 0:(nbits-1)
  # Build a permutation that moves {control, target} -> {p, p+1} in that order (control first)
  others <- setdiff(order_before, c(control, target))
  if (control < target) {
    perm <- c(others[others < p], control, target, others[others >= p])
  } else {
    perm <- c(others[others < p], control, target, others[others >= p])
  }
  # Permute to make them adjacent in desired order
  P <- Permute(nbits, perm)
  Pinv <- Operator(t(Conj(P$data)))  # unitary inverse = adjoint
  
  CU2 <- ControlledU_adjacent(U1)
  CU_full_adj <- Embed2Adj(CU2, p, nbits)
  
  # Map back to the original ordering
  Operator(Pinv$data %*% CU_full_adj$data %*% P$data)
}

Swap_full <- function(nbits, i, j) {
  if (i == j) return(Identity(nbits))
  order <- 0:(nbits-1)
  order[i+1] <- j
  order[j+1] <- i
  Permute(nbits, order)
}

Qft <- function(nbits, swap = TRUE, noise = 0.0) {
  op <- Identity(nbits)
  H  <- Hadamard()  # your 1-qubit Operator
  
  for (idx in 0:(nbits-1)) {
    # Hadamard on qubit idx
    op <- oapply(Embed1(H, idx, nbits), op, 0)
    
    # Controlled rotations Rk(2), Rk(3), ..., up to this wire’s end
    max_rk <- nbits - idx
    if (max_rk >= 2) {
      for (rk in 2:max_rk) {
        controlled_from <- idx + rk - 1
        CU <- ControlledU_full(nbits, control = controlled_from, target = idx, U1 = Rk_noise(rk, noise))
        op <- Operator(CU$data %*% op$data)  # compose
      }
    }
  }
  
  if (swap) {
    # Final bit-reversal by swaps
    for (idx in 0:(nbits %/% 2 - 1)) {
      S <- Swap_full(nbits, idx, nbits - idx - 1)
      op <- Operator(S$data %*% op$data)
    }
  }
  
  # (Optional) sanity check if you have adjoint()/is_unitary()
  # stopifnot(is_unitary(op))
  
  op
}

adjoint <- function(X) {  # if you don't already have it
  Operator(Conj(t(X$data)))
}

InvQft <- function(QFTop) adjoint(QFTop)

# phase_error <- function(ideal_phase, noisy_phase) {
#   err <- abs(noisy_phase - ideal_phase) / abs(ideal_phase)
#   return(err)
# }

phase_error <- function(ideal_phi, est_phi) abs(est_phi - ideal_phi) / max(1e-12, abs(ideal_phi))

run_robustness <- function(nbits = 3, n_runs = 50, nf_values = seq(0, 2, by = 0.1)) {
  out <- data.frame(nf = nf_values, failures = 0L)
  true_phi <- pi/5  # or whatever your oracle encodes
  
  for (k in seq_along(nf_values)) {
    nf <- nf_values[k]
    fails <- 0L
    for (r in 1:n_runs) {
      QFTop <- Qft(nbits, swap = TRUE, noise = nf)
      Inv   <- InvQft(QFTop)  # exact adjoint of realized QFT
      
      # >>>> plug your phase estimation using QFTop/Inv here <<<<
      # est_phi <- your_phase_estimator(true_phi, QFTop, Inv, ...)
      # For a placeholder, inject an error proportional to noise:
      est_phi <- true_phi * (1 + rnorm(1, 0, nf*0.01))
      
      if (phase_error(true_phi, est_phi) > 0.02) fails <- fails + 1L
    }
    out$failures[k] <- fails
  }
  out
}



