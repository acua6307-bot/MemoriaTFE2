// xgates.cpp
// Rcpp integration for accelerated quantum gate applications.

#include <Rcpp.h>
#include <complex> // For std::complex

// [[Rcpp::plugins(cpp11)]] // Enable C++11 features for std::complex and other features

// Function to apply a single-qubit gate to a state vector.
// psi: Rcpp::ComplexVector (mutable state vector reference)
// gate_elements: Rcpp::ComplexVector (gate as a flattened 1x4 array: g00, g01, g10, g11)
// nbits: Number of qubits in the state
// target_qubit_idx: 0-based index of the target qubit (MSB-first)
// [[Rcpp::export]]
void apply1_rcpp(Rcpp::ComplexVector psi, Rcpp::ComplexVector gate_elements, int nbits, int target_qubit_idx) {
  // Reverse the target qubit index to align with classical bit ordering (LSB-first)
  int classical_bit_idx = nbits - target_qubit_idx - 1;
  
  int pow_2_index = 1 << classical_bit_idx;
  
  // Correctly extract gate elements by constructing std::complex from Rcomplex members
  std::complex<double> g00(gate_elements[0].r, gate_elements[0].i);
  std::complex<double> g01(gate_elements[1].r, gate_elements[1].i);
  std::complex<double> g10(gate_elements[2].r, gate_elements[2].i);
  std::complex<double> g11(gate_elements[3].r, gate_elements[3].i);
  
  int total_elements = 1 << nbits;
  
  for (int g = 0; g < total_elements; g += (1 << (classical_bit_idx + 1))) {
    for (int i = g; i < g + pow_2_index; ++i) {
      // psi[i] and psi[i + pow_2_index] should implicitly convert to std::complex<double>
      // as they are used in arithmetic operations with std::complex<double>
      
      // Explicitly convert Rcomplex elements from psi to std::complex<double> for arithmetic
      std::complex<double> psi_i(psi[i].r, psi[i].i);
      std::complex<double> psi_i_plus_q2(psi[i + pow_2_index].r, psi[i + pow_2_index].i);
      
      std::complex<double> t1 = g00 * psi_i + g01 * psi_i_plus_q2;
      std::complex<double> t2 = g10 * psi_i + g11 * psi_i_plus_q2;
      
      // Assign the real and imaginary parts back to the Rcomplex struct in psi
      psi[i].r = t1.real();
      psi[i].i = t1.imag();
      psi[i + pow_2_index].r = t2.real();
      psi[i + pow_2_index].i = t2.imag();
    }
  }
}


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