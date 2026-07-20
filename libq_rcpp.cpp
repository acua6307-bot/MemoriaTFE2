#include <Rcpp.h>
#include "libq_qureg.h"
#include <bitset> // Add this line to include the bitset header
#include <cmath>
#include <cstdlib>
#include <cstring>

// [[Rcpp::plugins(cpp11)]]

namespace libq {

static inline unsigned int hash64(state_t key, int width) {
  unsigned int k32 = (key & 0xFFFFFFFF) ^ (key >> 32);
  k32 *= 0x9e370001UL;
  k32 = k32 >> (32 - width);
  return k32;
}

state_t get_state(state_t a, qureg *reg) {
  unsigned int i = hash64(a, reg->hashw);
  while (reg->hash[i]) {
    if (reg->state[reg->hash[i] - 1] == a) {
      return reg->hash[i] - 1;
    }
    i++;
    if (i == static_cast<unsigned int>((1 << reg->hashw))) {
      break;
    }
  }
  return -1;
}

void libq_add_hash(state_t a, int pos, qureg *reg) {
  int mark = 0;
  
  int i = hash64(a, reg->hashw);
  while (reg->hash[i]) {
    i++;
    if (i == (1 << reg->hashw)) {
      if (!mark) {
        i = 0;
        mark = 1;
      } else {
        // TODO(rhundt): Handle full hashtable.
      }
    }
  }
  reg->hash[i] = pos + 1;
  if (reg->hash_caching && reg->hits < HASH_CACHE_SIZE) {
    reg->hash_hits[reg->hits] = i;
    reg->hits += 1;
  }
}

void libq_reconstruct_hash(qureg *reg) {
  reg->hash_computes += 1;
  
  if (reg->hash_caching && reg->hits < HASH_CACHE_SIZE) {
    for (int i = 0; i < reg->hits; ++i) {
      reg->hash[reg->hash_hits[i]] = 0;
      reg->hash_hits[i] = 0;
    }
    reg->hits = 0;
  } else {
    memset(reg->hash, 0, (1 << reg->hashw) * sizeof(int));
    memset(reg->hash_hits, 0, reg->hits * sizeof(int));
    reg->hits = 0;
  }
  for (int i = 0; i < reg->size; ++i) {
    libq_add_hash(reg->state[i], i, reg);
  }
}

static inline float probability(cmplx a) {
  return a.real() * a.real() + a.imag() * a.imag();
}

void libq_gate1(int target, cmplx m[4], qureg *reg) {
  int addsize = 0;
  
  libq_reconstruct_hash(reg);
  
  /* calculate the number of basis states to be added */
  for (int i = 0; i < reg->size; ++i) {
    /* determine whether XORed basis state already exists */
    if (get_state(reg->state[i] ^ (static_cast<state_t>(1) << target), reg) ==
    static_cast<state_t>(-1))
      addsize++;
  }
  
  /* allocate memory for the new basis states */
  if (addsize) {
    reg->state = static_cast<state_t *>(
      realloc(reg->state, (reg->size + addsize) * sizeof(state_t)));
    reg->amplitude = static_cast<cmplx *>(
      realloc(reg->amplitude, (reg->size + addsize) * sizeof(cmplx)));
    
    memset(&reg->state[reg->size], 0, addsize * sizeof(state_t));
    memset(&reg->amplitude[reg->size], 0, addsize * sizeof(cmplx));
    if (reg->size + addsize > reg->maxsize) {
      reg->maxsize = reg->size + addsize;
    }
  }
  
  char *done = static_cast<char *>(calloc(reg->size + addsize, sizeof(char)));
  int next_state = reg->size;
  float limit = (1.0 / (static_cast<state_t>(1) << reg->width)) * 1e-6;
  
  /* perform the actual matrix multiplication */
  for (int i = 0; i < reg->size; ++i) {
    if (!done[i]) {
      /* determine if the target of the basis state is set */
      int is_set = reg->state[i] & (static_cast<state_t>(1) << target);
      int xor_index =
        get_state(reg->state[i] ^ (static_cast<state_t>(1) << target), reg);
      cmplx tnot = xor_index >= 0 ? reg->amplitude[xor_index] : cmplx(0.0, 0.0);
      cmplx t = reg->amplitude[i];
      
      if (is_set) {
        reg->amplitude[i] = m[2] * tnot + m[3] * t;
      } else {
        reg->amplitude[i] = m[0] * t + m[1] * tnot;
      }
      
      if (xor_index >= 0) {
        if (is_set) {
          reg->amplitude[xor_index] = m[0] * tnot + m[1] * t;
        } else {
          reg->amplitude[xor_index] = m[2] * t + m[3] * tnot;
        }
      } else { /* new basis state will be created */
      if (std::abs(m[1].real()) == 0.0 && std::abs(m[1].imag()) == 0.0 && is_set) break;
      if (std::abs(m[2].real()) == 0.0 && std::abs(m[2].imag()) == 0.0 && !is_set) break;
      
      reg->state[next_state] =
        reg->state[i] ^ (static_cast<state_t>(1) << target);
      reg->amplitude[next_state] = is_set ? m[1] * t : m[2] * t;
      next_state += 1;
      }
      if (xor_index >= 0) {
        done[xor_index] = 1;
      }
    }
  }
  
  reg->size += addsize;
  free(done);
  
  /* remove basis states with extremely small amplitude */
  if (reg->hashw) {
    int decsize = 0;
    for (int i = 0, j = 0; i < reg->size; ++i) {
      if (probability(reg->amplitude[i]) < limit) {
        j++;
        decsize++;
      } else if (j) {
        reg->state[i - j] = reg->state[i];
        reg->amplitude[i - j] = reg->amplitude[i];
      }
    }
    
    if (decsize) {
      reg->size -= decsize;
      reg->amplitude = static_cast<cmplx *>(
        realloc(reg->amplitude, reg->size * sizeof(cmplx)));
      reg->state = static_cast<state_t *>(
        realloc(reg->state, reg->size * sizeof(state_t)));
    }
  }
  
  if (reg->size > (1 << (reg->hashw - 1)))
    Rcpp::Rcerr << "Warning: inefficient hash table (size " << reg->size << " vs hash " << (1 << reg->hashw) << ")\n";
}

// New core function for controlled superposition gates
void libq_cgate1(int control, int target, cmplx m[4], qureg *reg) {
  int addsize = 0;
  
  libq_reconstruct_hash(reg);
  
  /* calculate the number of basis states to be added */
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      if (get_state(reg->state[i] ^ (static_cast<state_t>(1) << target), reg) == static_cast<state_t>(-1)) {
        addsize++;
      }
    }
  }
  
  /* allocate memory for the new basis states */
  if (addsize) {
    reg->state = static_cast<state_t *>(realloc(reg->state, (reg->size + addsize) * sizeof(state_t)));
    reg->amplitude = static_cast<cmplx *>(realloc(reg->amplitude, (reg->size + addsize) * sizeof(cmplx)));
    
    memset(&reg->state[reg->size], 0, addsize * sizeof(state_t));
    memset(&reg->amplitude[reg->size], 0, addsize * sizeof(cmplx));
    if (reg->size + addsize > reg->maxsize) {
      reg->maxsize = reg->size + addsize;
    }
  }
  
  char *done = static_cast<char *>(calloc(reg->size + addsize, sizeof(char)));
  int next_state = reg->size;
  float limit = (1.0 / (static_cast<state_t>(1) << reg->width)) * 1e-6;
  
  /* perform the actual matrix multiplication */
  for (int i = 0; i < reg->size; ++i) {
    if (!done[i] && reg->bit_is_set(i, control)) {
      int is_set = reg->state[i] & (static_cast<state_t>(1) << target);
      int xor_index = get_state(reg->state[i] ^ (static_cast<state_t>(1) << target), reg);
      cmplx tnot = xor_index >= 0 ? reg->amplitude[xor_index] : cmplx(0.0, 0.0);
      cmplx t = reg->amplitude[i];
      
      if (is_set) {
        reg->amplitude[i] = m[2] * tnot + m[3] * t;
      } else {
        reg->amplitude[i] = m[0] * t + m[1] * tnot;
      }
      
      if (xor_index >= 0) {
        if (is_set) {
          reg->amplitude[xor_index] = m[0] * tnot + m[1] * t;
        } else {
          reg->amplitude[xor_index] = m[2] * t + m[3] * tnot;
        }
      } else {
        if (std::abs(m[1].real()) == 0.0 && std::abs(m[1].imag()) == 0.0 && is_set) break;
        if (std::abs(m[2].real()) == 0.0 && std::abs(m[2].imag()) == 0.0 && !is_set) break;
        
        reg->state[next_state] = reg->state[i] ^ (static_cast<state_t>(1) << target);
        reg->amplitude[next_state] = is_set ? m[1] * t : m[2] * t;
        next_state += 1;
      }
      if (xor_index >= 0) {
        done[xor_index] = 1;
      }
    }
  }
  
  reg->size += addsize;
  free(done);
  
  /* remove basis states with extremely small amplitude */
  if (reg->hashw) {
    int decsize = 0;
    for (int i = 0, j = 0; i < reg->size; ++i) {
      if (probability(reg->amplitude[i]) < limit) {
        j++;
        decsize++;
      } else if (j) {
        reg->state[i - j] = reg->state[i];
        reg->amplitude[i - j] = reg->amplitude[i];
      }
    }
    
    if (decsize) {
      reg->size -= decsize;
      reg->amplitude = static_cast<cmplx *>(realloc(reg->amplitude, reg->size * sizeof(cmplx)));
      reg->state = static_cast<state_t *>(realloc(reg->state, reg->size * sizeof(state_t)));
    }
  }
  
  if (reg->size > (1 << (reg->hashw - 1)))
    Rcpp::Rcerr << "Warning: inefficient hash table (size " << reg->size << " vs hash " << (1 << reg->hashw) << ")\n";
}

  
// Implementation of new_qureg() as a simple example
qureg* new_qureg(state_t initval, int width) {
  qureg* reg = new qureg;
  reg->width = width;
  reg->size = 1; // Start with one state
  reg->maxsize = 1;
  reg->amplitude = new cmplx[1];
  reg->state = new state_t[1];
  
  reg->amplitude[0] = cmplx(1.0f, 0.0f);
  reg->state[0] = initval;
  
  // Placeholder for hash table, not implemented in this simple example
  reg->hash = nullptr;
  reg->hashw = 0;
  
  Rcpp::Rcout << "Created a new sparse quantum register with " << width << " qubits." << std::endl;
  return reg;
}

// Implementation of delete_qureg()
void delete_qureg(qureg* reg) {
  if (reg) {
    if (reg->amplitude) delete[] reg->amplitude;
    if (reg->state) delete[] reg->state;
    if (reg->hash) delete[] reg->hash;
    delete reg;
    Rcpp::Rcout << "Deleted sparse quantum register." << std::endl;
  }
}

// Implementation of print_qureg()
void print_qureg(qureg* reg) {
  if (!reg) return;
  Rcpp::Rcout << "--- Sparse State (width=" << reg->width << ", size=" << reg->size << ") ---" << std::endl;
  for (int i = 0; i < reg->size; ++i) {
    Rcpp::Rcout << "Amplitude: " << reg->amplitude[i].real() << " + " << reg->amplitude[i].imag() << "i" << "  ";
    Rcpp::Rcout << "State: " << std::bitset<64>(reg->state[i]).to_string().substr(64 - reg->width) << std::endl;
  }
  Rcpp::Rcout << "------------------------------------------" << std::endl;
}

void print_qureg_stats(qureg *reg) {
  // Placeholder, as the implementation was not provided
  Rcpp::Rcout << "--- Sparse State Statistics ---" << std::endl;
  Rcpp::Rcout << "Number of qubits: " << reg->width << std::endl;
  Rcpp::Rcout << "Number of non-zero states: " << reg->size << std::endl;
  Rcpp::Rcout << "Max number of non-zero states: " << reg->maxsize << std::endl;
  Rcpp::Rcout << "-------------------------------" << std::endl;
}

// Simple implementation of the X-gate for sparse representation
void x(int target, qureg* reg) {
  if (!reg) return;
  // The X gate flips the target bit on every state
  for (int i = 0; i < reg->size; ++i) {
    reg->bit_xor(i, target);
  }
}

void y(int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    reg->bit_xor(i, target);
    if (reg->bit_is_set(i, target))
      reg->amplitude[i] *= cmplx(0, 1.0);
    else
      reg->amplitude[i] *= cmplx(0, -1.0);
  }
}

void z(int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, target)) {
      reg->amplitude[i] *= -1;
    }
  }
}

cmplx cexp(float phi) {
  return cmplx(std::cos(phi), 0.0) +
    cmplx(0.0, 1.0) * cmplx(std::sin(phi), 0.0);
}

void u1(int target, float gamma, qureg *reg) {
  cmplx z = cexp(gamma);
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, target)) {
      reg->amplitude[i] *= z;
    }
  }
}

void t(int target, qureg *reg) {
  cmplx z = cexp(M_PI / 4.0);
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, target)) {
      reg->amplitude[i] *= z;
    }
  }
}

void h(int target, qureg *reg) {
  static cmplx mh[4] = {cmplx(sqrt(1.0/2), 0), cmplx(sqrt(1.0/2), 0),
                        cmplx(sqrt(1.0/2), 0), cmplx(-sqrt(1.0/2), 0)};
  libq_gate1(target, mh, reg);
}
void v(int target, qureg *reg) {
  static cmplx mv[4] = {cmplx(0.5, 0.5), cmplx(0.5, 0.5),
                        cmplx(0.5, -0.5), cmplx(0.5, 0.5)};
  libq_gate1(target, mv, reg);
}
void yroot(int target, qureg *reg) {
  static cmplx myroot[4] = {cmplx(0.5, 0.5), cmplx(0.5, -0.5),
                            cmplx(0.5, -0.5), cmplx(0.5, 0.5)};
  libq_gate1(target, myroot, reg);
}

// Controlled gates
void cx(int control, int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      reg->bit_xor(i, target);
    }
  }
}

void cz(int control, int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      if (reg->bit_is_set(i, target)) {
        reg->amplitude[i] *= -1;
      }
    }
  }
}

void ccx(int control0, int control1, int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control0)) {
      if (reg->bit_is_set(i, control1)) {
        reg->bit_xor(i, target);
      }
    }
  }
}

// Implementations for the previously placeholder controlled gates
void cu1(int control, int target, float gamma, qureg* reg) {
  cmplx m[4] = {cmplx(1.0, 0.0), cmplx(0.0, 0.0),
                cmplx(0.0, 0.0), cexp(gamma)};
  libq_cgate1(control, target, m, reg);
}
void cv(int control, int target, qureg* reg) {
  cmplx m[4] = {cmplx(0.5, 0.5), cmplx(0.5, 0.5),
                cmplx(0.5, -0.5), cmplx(0.5, 0.5)};
  libq_cgate1(control, target, m, reg);
}
void cv_adj(int control, int target, qureg* reg) {
  cmplx m[4] = {cmplx(0.5, -0.5), cmplx(0.5, 0.5),
                cmplx(0.5, 0.5), cmplx(0.5, -0.5)};
  libq_cgate1(control, target, m, reg);
}

// The Walsh-Hadamard gate applies a Hadamard to all qubits
void walsh(int width, qureg* reg) {
  for(int i = 0; i < width; ++i) {
    h(i, reg);
  }
}

void flush(qureg* reg) {
  print_qureg_stats(reg);
}


// Rcpp wrappers to expose the C++ functions to R

// This function is now a direct finalizer. It is called when the R object is garbage collected.
// The `Rcpp::XPtr` is automatically created and managed by the `rcpp_new_qureg` function.
// We only need a function to clean up the C++ pointer itself.
// [[Rcpp::export]]
void rcpp_delete_qureg(libq::qureg* reg_ptr) {
  libq::delete_qureg(reg_ptr);
}

// The wrapper for creating a new qureg. This function creates the
// C++ object and then wraps it in an Rcpp::XPtr, telling the XPtr
// to take ownership of the memory (via the `true` argument).
// [[Rcpp::export]]
Rcpp::XPtr<libq::qureg> rcpp_new_qureg(unsigned long long initval, int width) {
  libq::qureg* reg = libq::new_qureg(initval, width);
  // Create an Rcpp external pointer and set a finalizer
  return Rcpp::XPtr<libq::qureg>(reg, true);
}

// The following wrappers are unchanged. They get the raw pointer from the XPtr.
// [[Rcpp::export]]
// [[Rcpp::export]]
void rcpp_print_qureg(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::print_qureg(reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_print_qureg_stats(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::print_qureg_stats(reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_x(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::x(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_y(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::y(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_z(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::z(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_u1(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit, float gamma) {
  libq::u1(target_qubit, gamma, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_t(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::t(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_h(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::h(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_v(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::v(target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_yroot(Rcpp::XPtr<libq::qureg> reg_ptr, int target_qubit) {
  libq::yroot(target_qubit, reg_ptr.get());
}

// Controlled gates
// [[Rcpp::export]]
void rcpp_apply_cx(Rcpp::XPtr<libq::qureg> reg_ptr, int control_qubit, int target_qubit) {
  libq::cx(control_qubit, target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_cz(Rcpp::XPtr<libq::qureg> reg_ptr, int control_qubit, int target_qubit) {
  libq::cz(control_qubit, target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_ccx(Rcpp::XPtr<libq::qureg> reg_ptr, int control0_qubit, int control1_qubit, int target_qubit) {
  libq::ccx(control0_qubit, control1_qubit, target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_cu1(Rcpp::XPtr<libq::qureg> reg_ptr, int control_qubit, int target_qubit, float gamma) {
  libq::cu1(control_qubit, target_qubit, gamma, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_cv(Rcpp::XPtr<libq::qureg> reg_ptr, int control_qubit, int target_qubit) {
  libq::cv(control_qubit, target_qubit, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_apply_cv_adj(Rcpp::XPtr<libq::qureg> reg_ptr, int control_qubit, int target_qubit) {
  libq::cv_adj(control_qubit, target_qubit, reg_ptr.get());
}

// Other utility functions
// [[Rcpp::export]]
void rcpp_walsh(int width, Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::walsh(width, reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_flush(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::flush(reg_ptr.get());
}

} // namespace libq

