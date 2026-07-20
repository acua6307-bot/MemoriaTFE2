// hadamard_cuda.cu
// Compile to shared library:
// nvcc -Xcompiler -fPIC -shared -O3 --gpu-architecture=sm_61 \
//      -ccbin /usr/bin/g++-10                                \
//      -I/usr/share/R/include                                \
//      -o libhadamard_cuda.so hadamard_cuda.cu

#include <cuda_runtime.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Complex.h>

// --- Device complex ops using double2 ---
__device__ __forceinline__ double2 cmul(const double2 a, const double2 b) {
  return make_double2(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x);
}
__device__ __forceinline__ double2 cadd(const double2 a, const double2 b) {
  return make_double2(a.x + b.x, a.y + b.y);
}

// --- Kernel: apply a 2x2 single-qubit gate to target qubit ---
__global__ void apply_gate_kernel(double2* psi, int nbits, int target_msb_idx,
                                  double2 g00, double2 g01, double2 g10, double2 g11) {

  int classical_bit_idx = nbits - target_msb_idx - 1;
  int stride = 1 << classical_bit_idx;
  int total = 1 << nbits;

  int groups = total >> (classical_bit_idx + 1); // total / (2*stride)
  int total_pairs = groups * stride;

  int pair_id = blockIdx.x * blockDim.x + threadIdx.x;
  if (pair_id >= total_pairs) return;

  int pairs_per_group = stride;
  int group = pair_id / pairs_per_group;
  int offset = pair_id % pairs_per_group;

  int base = (group << (classical_bit_idx + 1)); // group * (2*stride)
  int i = base + offset;
  int j = i + stride;

  double2 psi_i = psi[i];
  double2 psi_j = psi[j];

  double2 t1 = cadd(cmul(g00, psi_i), cmul(g01, psi_j));
  double2 t2 = cadd(cmul(g10, psi_i), cmul(g11, psi_j));

  psi[i] = t1;
  psi[j] = t2;
}

// --- Host-side CUDA wrapper, exposed with C linkage and default visibility ---
extern "C" __attribute__((visibility("default")))
SEXP apply1_cuda(SEXP psiSEXP, SEXP gateSEXP, SEXP nbitsSEXP, SEXP targetSEXP) {
  if (TYPEOF(psiSEXP) != CPLXSXP) Rf_error("psi must be a complex vector");

  bool gate_protected = false;
  if (TYPEOF(gateSEXP) != CPLXSXP) {
    gateSEXP = PROTECT(Rf_coerceVector(gateSEXP, CPLXSXP));
    gate_protected = true;
  }

  SEXP nbitsS = Rf_coerceVector(nbitsSEXP, INTSXP);
  SEXP targetS = Rf_coerceVector(targetSEXP, INTSXP);
  int nbits = INTEGER(nbitsS)[0];
  int target_msb_idx = INTEGER(targetS)[0];

  R_xlen_t len = XLENGTH(psiSEXP);
  R_xlen_t expected = (R_xlen_t)1 << nbits;
  if (len != expected) {
    if (gate_protected) UNPROTECT(1);
    Rf_error("psi length must be 2^nbits");
  }

  if (XLENGTH(gateSEXP) != 4) {
    if (gate_protected) UNPROTECT(1);
    Rf_error("gate must be length 4 complex vector (row-major g00,g01,g10,g11)");
  }

  // Extract pointers
  Rcomplex* psi_host = COMPLEX(psiSEXP);
  Rcomplex* gate_host = COMPLEX(gateSEXP);

  // Device buffer
  size_t bytes = (size_t)len * sizeof(double2);
  double2* d_psi = nullptr;
  cudaError_t err = cudaMalloc(&d_psi, bytes);
  if (err != cudaSuccess) {
    if (gate_protected) UNPROTECT(1);
    Rf_error("cudaMalloc failed");
  }

  // Host staging buffer
  double2* h_buf = (double2*)malloc(bytes);
  if (!h_buf) {
    cudaFree(d_psi);
    if (gate_protected) UNPROTECT(1);
    Rf_error("malloc failed");
  }

  for (R_xlen_t k = 0; k < len; ++k) {
    h_buf[k] = make_double2(psi_host[k].r, psi_host[k].i);
  }

  // Copy to device
  err = cudaMemcpy(d_psi, h_buf, bytes, cudaMemcpyHostToDevice);
  if (err != cudaSuccess) {
    free(h_buf);
    cudaFree(d_psi);
    if (gate_protected) UNPROTECT(1);
    Rf_error("cudaMemcpy H2D failed");
  }

  // Gate elements
  double2 g00 = make_double2(gate_host[0].r, gate_host[0].i);
  double2 g01 = make_double2(gate_host[1].r, gate_host[1].i);
  double2 g10 = make_double2(gate_host[2].r, gate_host[2].i);
  double2 g11 = make_double2(gate_host[3].r, gate_host[3].i);

  // Launch kernel
  int classical_bit_idx = nbits - target_msb_idx - 1;
  int stride = 1 << classical_bit_idx;
  int groups = (int)expected >> (classical_bit_idx + 1);
  int total_pairs = groups * stride;

  int threads = 256;
  int blocks = (total_pairs + threads - 1) / threads;

  apply_gate_kernel<<<blocks, threads>>>(d_psi, nbits, target_msb_idx, g00, g01, g10, g11);
  err = cudaDeviceSynchronize();
  if (err != cudaSuccess) {
    free(h_buf);
    cudaFree(d_psi);
    if (gate_protected) UNPROTECT(1);
    Rf_error("cudaDeviceSynchronize failed");
  }

  // Copy back
  err = cudaMemcpy(h_buf, d_psi, bytes, cudaMemcpyDeviceToHost);
  if (err != cudaSuccess) {
    free(h_buf);
    cudaFree(d_psi);
    if (gate_protected) UNPROTECT(1);
    Rf_error("cudaMemcpy D2H failed");
  }

  // Write back into psi vector (in-place)
  for (R_xlen_t k = 0; k < len; ++k) {
    psi_host[k].r = h_buf[k].x;
    psi_host[k].i = h_buf[k].y;
  }

  // Cleanup
  free(h_buf);
  cudaFree(d_psi);
  if (gate_protected) UNPROTECT(1);

  return psiSEXP;
}

