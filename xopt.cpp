// xgates.cpp
// Rcpp integration for accelerated quantum gate applications.

#include <Rcpp.h>
#include <complex> // For std::complex

// [[Rcpp::plugins(cpp11)]] // Enable C++11 features for std::complex and other features


// --- New: Optimized X-gate implementation for benchmarking the "Premature Optimization" section ---
// This function avoids multiplications/additions by directly swapping elements,
// mimicking the textbook's "optimized" X-gate.
// [[Rcpp::export]]
void apply1_rcpp_x_opt(Rcpp::ComplexVector psi, int nbits, int target_qubit_idx) {
  int classical_bit_idx = nbits - target_qubit_idx - 1;
  int pow_2_index = 1 << classical_bit_idx; // Equivalent to 2^classical_bit_idx
  
  int total_elements = 1 << nbits;
  
  for (int g = 0; g < total_elements; g += (1 << (classical_bit_idx + 1))) {
    for (int i = g; i < g + pow_2_index; ++i) {
      // This is the "optimized" inner loop as described in the textbook for X-gate
      // psi[i] gets psi[i + q2]
      // psi[i + q2] gets psi[i]
      Rcomplex temp = psi[i]; // Temporarily store psi[i]
      psi[i] = psi[i + pow_2_index];
      psi[i + pow_2_index] = temp;
    }
  }
}