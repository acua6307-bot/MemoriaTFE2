# Source the Rcpp code first to make the functions available
# Rcpp::sourceCpp("libq_rcpp.cpp")
Rcpp::sourceCpp("libq_rcpp2.cpp")

# --- S3 Class for Sparse State ---

# Constructor for the libq.State object
# Its internal data is an Rcpp external pointer (XPtr) to the C++ qureg struct
new_libq_state <- function(initval = 0, nbits) {
  state_ptr <- rcpp_new_qureg(initval, nbits)
  
  # No need to explicitly set a finalizer here, as the C++ code now handles it.
  # The old `reg.finalizer()` line is commented out below for clarity.
  # reg.finalizer(state_ptr, rcpp_delete_qureg)
  
  obj <- list(data = state_ptr, nbits = nbits)
  class(obj) <- c("libq.State", "State")
  return(obj)
}

# Print method for libq.State
print.libq.State <- function(x, ...) {
  cat(paste("Sparse State with", x$nbits, "qubits.\n"))
  rcpp_print_qureg(x$data)
}

# --- S3 Method for X-gate ---

x.libq.State <- function(self, qubit_idx) {
  rcpp_apply_x(self$data, qubit_idx)
  invisible(self)
}

y.libq.State <- function(self, qubit_idx) {
  rcpp_apply_y(self$data, qubit_idx)
  invisible(self)
}

z.libq.State <- function(self, qubit_idx) {
  rcpp_apply_z(self$data, qubit_idx)
  invisible(self)
}

u1.libq.State <- function(self, qubit_idx, gamma) {
  rcpp_apply_u1(self$data, qubit_idx, gamma)
  invisible(self)
}

t.libq.State <- function(self, qubit_idx) {
  rcpp_apply_t(self$data, qubit_idx)
  invisible(self)
}

h.libq.State <- function(self, qubit_idx) {
  rcpp_apply_h(self$data, qubit_idx)
  invisible(self)
}

v.libq.State <- function(self, qubit_idx) {
  rcpp_apply_v(self$data, qubit_idx)
  invisible(self)
}

yroot.libq.State <- function(self, qubit_idx) {
  rcpp_apply_yroot(self$data, qubit_idx)
  invisible(self)
}

# Controlled gates
cx.libq.State <- function(self, control_qubit, target_qubit) {
  rcpp_apply_cx(self$data, control_qubit, target_qubit)
  invisible(self)
}

cz.libq.State <- function(self, control_qubit, target_qubit) {
  rcpp_apply_cz(self$data, control_qubit, target_qubit)
  invisible(self)
}

ccx.libq.State <- function(self, control0_qubit, control1_qubit, target_qubit) {
  rcpp_apply_ccx(self$data, control0_qubit, control1_qubit, target_qubit)
  invisible(self)
}

cu1.libq.State <- function(self, control_qubit, target_qubit, gamma) {
  rcpp_apply_cu1(self$data, control_qubit, target_qubit, gamma)
  invisible(self)
}

cv.libq.State <- function(self, control_qubit, target_qubit) {
  rcpp_apply_cv(self$data, control_qubit, target_qubit)
  invisible(self)
}

cv_adj.libq.State <- function(self, control_qubit, target_qubit) {
  rcpp_apply_cv_adj(self$data, control_qubit, target_qubit)
  invisible(self)
}

# Other utility functions
walsh.libq.State <- function(self) { # Walsh acts on the whole register, so no qubit_idx
  rcpp_walsh(self$nbits, self$data)
  invisible(self)
}

flush.libq.State <- function(self) {
  rcpp_flush(self$data)
  invisible(self)
}


# --- Top-level QC class (or similar) to integrate this ---
# (This is just an example; your actual QC class may differ)

libq.qc <- function(name, nbits) {
  qc <- list(
    name = name,
    psi = new_libq_state(nbits = nbits)
  )
  class(qc) <- "libq.qc"
  return(qc)
}



library(Rcpp)

# Make sure you've sourced the corrected C++ file first!
# Rcpp::sourceCpp("libq_rcpp2.cpp")

# --- Dense Matrix Benchmarks ---
# I'll use your previous benchmarks for comparison
nbits_benchmark <- 12 
qubit_benchmark <- sample(0:(nbits_benchmark - 1), 1)

# Function to apply Hadamard using a dense matrix and multiplication
with_matmul_r_h <- function(nbits_val, qubit_idx) {
  # Define the Hadamard gate as a dense matrix
  H <- matrix(c(1/sqrt(2), 1/sqrt(2), 1/sqrt(2), -1/sqrt(2)), 2, 2)
  # Construct a dense state initialized to |0...0>
  psi_dense <- rep(0, 2^nbits_val)
  psi_dense[1] <- 1
  
  # Construct the full operator matrix
  op <- Identity(qubit_idx) * Hadamard() * Identity(nbits_val - qubit_idx - 1)
  
  # Apply the gate
  psi_dense <- op$data %*% psi_dense
  invisible(psi_dense)
}

# --- Sparse C++ Implementation Benchmark ---
# Function to apply Hadamard using the libq sparse state implementation
apply_h_sparse <- function(nbits_val, qubit_idx) {
  # Create a new sparse state initialized to |0...0>
  psi_sparse <- new_libq_state(nbits = nbits_val)
  
  # Apply the Hadamard gate using the Rcpp S3 method
  psi_sparse <- h.libq.State(psi_sparse, qubit_idx = qubit_idx)
  
  invisible(psi_sparse)
}

# --- Comparison ---
cat("Benchmarking with", nbits_benchmark, "qubits.\n")

# Time the dense matrix multiplication approach
cat("\nTiming for Dense Matrix Multiplication (h-gate):\n")
with_matmul_r_h(nbits_benchmark, qubit_benchmark) |> system.time()

# Time the optimized Rcpp sparse approach (libq)
cat("\nTiming for Sparse Rcpp Implementation (h-gate):\n")
apply_h_sparse(nbits_benchmark, qubit_benchmark) |> system.time()
