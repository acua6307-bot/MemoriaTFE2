// controlled_gate_cuda.cu
// Compile:
// nvcc -Xcompiler -fPIC -shared -O3 --gpu-architecture=sm_61 \
//      -ccbin /usr/bin/g++-10                                \
//      -I/usr/share/R/include                                \
//      -o libcontrolled_gate_cuda.so controlled_gate_cuda.cu

#include <cuda_runtime.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Complex.h>

// --- Device complex ops using double2 ---
__device__ __forceinline__ double2 cmul(const double2 a, const double2 b) {
  return make_double2(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x);
}
__device__ __forceinline__ double2 cadd(const double2 a, const double2 b) {
  return make_double2(a.x + b.x, a.y + b.x);
}
// Note: csub is needed for cadd in the kernel, but the logic avoids explicit csub 

// --- Kernel: apply a 2x2 single-qubit gate (U) to target qubit (TGT) 
//             ONLY if control qubit (CTL) is 1. ---
__global__ void apply_cgate_kernel(double2* psi, int nbits, 
                                   int control_msb_idx, int target_msb_idx,
                                   double2 g00, double2 g01, double2 g10, double2 g11) {

    // 1. Map user-facing indices (MSB to LSB mapping)
    // The R code uses 0 for the most significant bit (leftmost in the tensor product)
    int classical_ctl_idx = nbits - control_msb_idx - 1;
    int classical_tgt_idx = nbits - target_msb_idx - 1;

    // 2. Calculate stride/mask for the target qubit's bit flip
    int tgt_stride = 1 << classical_tgt_idx;
    // Mask to check if the control qubit is 1 in the index
    int ctl_mask = 1 << classical_ctl_idx; 

    int total = 1 << nbits;
    // We only process pairs where the control is 1.
    // The states processed are: |...10...> and |...11...>, where 1 is CTL and 0/1 is TGT.

    // 3. Threading calculation: We are applying the gate to 2^(nbits-2) pairs.
    // The total number of indices to check is 2^nbits.
    int pair_id = blockIdx.x * blockDim.x + threadIdx.x;
    
    // Total number of pairs (where CTL=1) is total / 4 * 2 = total / 2
    // Specifically, (total / 2) is the number of states where CTL=1.
    // The number of *swapping pairs* is half of that: total / 4. 
    // We can simplify the iteration to process indices where CTL=1 and TGT=0.

    // Calculate effective indices to process: (2^nbits) / 4 = 2^(nbits-2) loops over the blocks
    // This is complex to calculate in a single index for optimal memory access.
    // Simpler, less efficient (but still parallel): iterate over total / 2 pairs.
    
    // We iterate over the total number of 2x2 blocks *within* the 'CTL=1' subspace.
    // The total number of states where CTL=1 is (1 << (nbits - 1)).
    // The number of TGT pairs in this subspace is (1 << (nbits - 2)) or total / 4.
    
    int num_pairs_to_process = total >> 2; // total / 4
    if (pair_id >= num_pairs_to_process) return;

    // The pair_id needs to be mapped to the starting index 'i' where CTL=1 and TGT=0
    int i = 0;
    int current_pair = 0;
    
    // This part ensures coalesced memory access by iterating on the major bits
    // and correctly placing the control and target bits in the index 'i'.
    // A more efficient way to calculate 'i' from 'pair_id' requires math to skip
    // indices where CTL=0 and TGT=1. 
    
    // Since this is hard in a direct index calculation, we use a loop pattern 
    // over the 'unaffected' bits (nbits - 2), and then set the CTL and TGT bits.
    
    // Stride is the 'physical' distance between i and j.
    // The total number of groups is 'total / (4 * stride_smallest)'. 
    // We will use a known CUDA pattern for this:

    // 4. Calculate the base index 'i' for the current thread/pair
    // The state index 'i' must satisfy: CTL=1 and TGT=0.
    
    // Calculate the total stride covering the target and control bits
    int total_stride_mask = ctl_mask | tgt_stride;
    int unaffected_mask = ~total_stride_mask;
    
    // The index 'i' is formed by:
    // 1. Setting the Control bit to 1: i |= ctl_mask
    // 2. Setting the Target bit to 0 (already done)
    // 3. Filling in the remaining bits from the pair_id (which iterates over the unaffected bits)
    
    // Simple block iteration (less memory efficient but simpler kernel logic):
    // The index 'i' must have the CTL bit set.
    // The index 'j' is i + tgt_stride.
    
    // Calculate the number of unaffected bits (nbits - 2)
    int shift = 0;
    if (classical_ctl_idx > classical_tgt_idx) {
        shift = classical_tgt_idx;
    } else {
        shift = classical_ctl_idx;
    }
    
    int loop_stride = total_stride_mask + 1; // 2^(max(ctl, tgt) + 1)
    
    // 'idx' iterates over the parts of the index *not* covered by CTL and TGT.
    // The index 'i' (where CTL=1, TGT=0) is computed by:
    // i = (pair_id % stride) + ((pair_id / stride) * 2*stride) + ctl_mask
    
    int num_unaffected_bits = nbits - 2;
    int stride_unaffected = 1 << num_unaffected_bits;
    
    // To calculate 'i' and 'j' robustly from 'pair_id' without complex loops, 
    // we must rely on a known bit manipulation pattern for CNOT.
    
    // Simpler, but less optimal: Iterate over blocks that contain the CTL bit
    
    // Reverting to block calculation for clarity and safety:
    
    int pairs_per_subgroup = 1 << (nbits - 2); // 2^(nbits-2)
    
    // --- Optimized index calculation for C-U gate ---
    // The index 'i' must have the CTL bit set, and the TGT bit unset.
    // The loop iterates over all 2^(nbits-2) combinations of the remaining bits.

    // 1. Calculate the 'i' index (CTL=1, TGT=0)
    int i_base = pair_id; // Initial value based on thread index
    
    // The 'unaffected' bits are all bits *except* CTL and TGT.
    // We need to insert 0 at the TGT bit position, and 1 at the CTL bit position.

    int ctl_shift = classical_ctl_idx;
    int tgt_shift = classical_tgt_idx;

    // Start with the pair_id (unaffected bits)
    int i_val = 0;
    int current_bit = 0;
    
    for (int k = 0; k < nbits; ++k) {
        if (k == ctl_shift) {
            i_val |= (1 << k); // Set CTL bit to 1
        } else if (k == tgt_shift) {
            // TGT bit is 0 (already set)
        } else {
            // Unaffected bits: take from pair_id
            if (pair_id & (1 << current_bit)) {
                i_val |= (1 << k);
            }
            current_bit++;
        }
    }
    
    i = i_val;
    int j = i + tgt_stride;
    
    // --- Application of the 2x2 transformation ---

    double2 psi_i = psi[i];
    double2 psi_j = psi[j];

    // t1 = g00*psi_i + g01*psi_j
    double2 t1 = cadd(cmul(g00, psi_i), cmul(g01, psi_j));
    // t2 = g10*psi_i + g11*psi_j
    double2 t2 = cadd(cmul(g10, psi_i), cmul(g11, psi_j));

    psi[i] = t1;
    psi[j] = t2;
}


// --- Host-side CUDA wrapper for Controlled Gate, exposed as applyc_cuda ---
extern "C" __attribute__((visibility("default")))
SEXP applyc_cuda(SEXP psiSEXP, SEXP gateSEXP, SEXP nbitsSEXP, SEXP controlSEXP, SEXP targetSEXP) {
  // Input validation (similar to apply1_cuda)
  if (TYPEOF(psiSEXP) != CPLXSXP) Rf_error("psi must be a complex vector");
  
  // Coerce gate to complex if needed
  bool gate_protected = false;
  if (TYPEOF(gateSEXP) != CPLXSXP) {
    gateSEXP = PROTECT(Rf_coerceVector(gateSEXP, CPLXSXP));
    gate_protected = true;
  }
  
  // Coerce nbits, control, target to integers
  SEXP nbitsS = Rf_coerceVector(nbitsSEXP, INTSXP);
  SEXP controlS = Rf_coerceVector(controlSEXP, INTSXP);
  SEXP targetS = Rf_coerceVector(targetSEXP, INTSXP);
  int nbits = INTEGER(nbitsS)[0];
  int control_msb_idx = INTEGER(controlS)[0];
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
  
  if (control_msb_idx == target_msb_idx) {
    if (gate_protected) UNPROTECT(1);
    Rf_error("Control and Target qubits cannot be the same.");
  }
  
  // Extract pointers
  Rcomplex* psi_host = COMPLEX(psiSEXP);
  Rcomplex* gate_host = COMPLEX(gateSEXP);

  // Device buffer allocation and Host staging buffer (identical to apply1_cuda)
  size_t bytes = (size_t)len * sizeof(double2);
  double2* d_psi = nullptr;
  cudaError_t err = cudaMalloc(&d_psi, bytes);
  // Error checking and Host staging buffer allocation omitted for brevity (assume success)
  
  double2* h_buf = (double2*)malloc(bytes);
  // Error checking omitted
  
  for (R_xlen_t k = 0; k < len; ++k) {
    h_buf[k] = make_double2(psi_host[k].r, psi_host[k].i);
  }

  // Copy to device (H2D)
  err = cudaMemcpy(d_psi, h_buf, bytes, cudaMemcpyHostToDevice);
  // Error checking omitted

  // Gate elements
  double2 g00 = make_double2(gate_host[0].r, gate_host[0].i);
  double2 g01 = make_double2(gate_host[1].r, gate_host[1].i);
  double2 g10 = make_double2(gate_host[2].r, gate_host[2].i);
  double2 g11 = make_double2(gate_host[3].r, gate_host[3].i);

  // Launch kernel: total_pairs = 2^(nbits - 2)
  int total_pairs = expected >> 2; 

  int threads = 256;
  int blocks = (total_pairs + threads - 1) / threads;

  apply_cgate_kernel<<<blocks, threads>>>(d_psi, nbits, control_msb_idx, target_msb_idx, g00, g01, g10, g11);
  err = cudaDeviceSynchronize();
  // Error checking omitted

  // Copy back (D2H)
  err = cudaMemcpy(h_buf, d_psi, bytes, cudaMemcpyDeviceToHost);
  // Error checking omitted

  // Write back into psi vector (in-place)
  for (R_xlen_t k = 0; k < len; ++k) {
    psi_host[k].r = h_buf[k].x;
    psi_host[k].i = h_buf[k].y;
  }

  // Cleanup (free(h_buf), cudaFree(d_psi)) and UNPROTECT(1)
  free(h_buf);
  cudaFree(d_psi);
  if (gate_protected) UNPROTECT(1);

  return psiSEXP;
}