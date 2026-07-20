// This is a complete, self-contained Rcpp source file.
// It combines the declarations from libq_qureg.h, the implementations
// from qureg.cc, apply.cc, and gates.cc, and the Rcpp wrappers.

#include <Rcpp.h>
#include <complex>
#include <cmath>
#include <stdio.h>
#include <string.h>
#include <cstdlib>
#include <vector>
#include <utility>
#include <iostream>

// [[Rcpp::plugins(cpp11)]]

//-----------------------------------------------------------------------------
// Combined Header & Core Data Structure (from libq_qureg.h)
//-----------------------------------------------------------------------------
namespace libq {

typedef std::complex<float> cmplx;
typedef unsigned long long state_t;
#define HASH_CACHE_SIZE (1024 * 64)

struct qureg_t {
  cmplx* amplitude;
  state_t* state;
  int width; /* number of qubits in the qureg */
  int size;  /* number of non-zero vectors */
  int maxsize; /* largest size reached */
  int hash_computes; /* how often is the hash table computed */
  int hashw; /* width of the hash array */
  int* hash;
  
  bool hash_caching; /* Cache hash values, optional */
  int* hash_hits;
  int  hits;
  
  bool bit_is_set(int index, int target) const {
    return state[index] & (static_cast<state_t>(1) << target);
  }
  void bit_xor(int index, int target) {
    state[index] ^= (static_cast<state_t>(1) << target);
  }
};
typedef struct qureg_t qureg;

// Core functions (declared here, defined below)
qureg* new_qureg(state_t initval, int width);
void delete_qureg(qureg* reg);
void print_qureg(qureg* reg);
void print_qureg_stats(qureg* reg);
void flush(qureg* reg);

// Helper and gate functions (declared here, defined below)
static inline unsigned int hash64(state_t key, int width);
state_t get_state(state_t a, qureg *reg);
void libq_add_hash(state_t a, int pos, qureg *reg);
static inline float probability(cmplx c);
static inline cmplx cexp(float phi);
void libq_gate1(int target, const cmplx m[4], qureg* reg);
void x(int target, qureg* reg);
void y(int target, qureg* reg);
void z(int target, qureg* reg);
void h(int target, qureg* reg);
void cx(int control, int target, qureg* reg);
void u1(int target, float gamma, qureg* reg);
void t(int target, qureg* reg);
void v(int target, qureg* reg);
void yroot(int target, qureg* reg);
void walsh(int width, qureg* reg);
void cz(int control, int target, qureg* reg);
void ccx(int control0, int control1, int target, qureg* reg);
void cu1(int control, int target, float gamma, qureg* reg);
void cv(int control, int target, qureg* reg);
void cv_adj(int control, int target, qureg* reg);

} // namespace libq

//-----------------------------------------------------------------------------
// Implementations (reconstructed and corrected from provided snippets)
//-----------------------------------------------------------------------------
namespace libq {

qureg* new_qureg(state_t initval, int width) {
  qureg* reg = (qureg*)malloc(sizeof(qureg));
  reg->width = width;
  reg->size = 1;
  reg->maxsize = 1 << width;
  reg->hash_computes = 0;
  reg->hash_caching = false;
  reg->hits = 0;
  reg->hashw = 16;
  
  reg->amplitude = (cmplx*)malloc(sizeof(cmplx) * reg->maxsize);
  reg->state = (state_t*)malloc(sizeof(state_t) * reg->maxsize);
  reg->hash = (int*)malloc(sizeof(int) * (1 << reg->hashw));
  reg->hash_hits = (int*)malloc(sizeof(int) * (1 << reg->hashw));
  
  reg->amplitude[0] = 1.0;
  reg->state[0] = initval;
  
  memset(reg->hash, 0, sizeof(int) * (1 << reg->hashw));
  libq_add_hash(reg->state[0], 0, reg);
  
  return reg;
}

void delete_qureg(qureg* reg) {
  if (reg) {
    free(reg->amplitude);
    free(reg->state);
    free(reg->hash);
    free(reg->hash_hits);
    free(reg);
  }
}

void print_qureg(qureg* reg) {
  printf("Qureg of width: %d\n", reg->width);
  for (int i = 0; i < reg->size; ++i) {
    printf("|");
    for (int j = reg->width - 1; j >= 0; --j) {
      if (reg->bit_is_set(i, j)) {
        printf("1");
      } else {
        printf("0");
      }
    }
    printf(">  %f + %fi\n", reg->amplitude[i].real(), reg->amplitude[i].imag());
  }
}

void print_qureg_stats(qureg* reg) {
  printf("Stats: size=%d, maxsize=%d, hash_computes=%d, hashw=%d, hits=%d\n",
         reg->size, reg->maxsize, reg->hash_computes, reg->hashw, reg->hits);
}

void flush(qureg* reg) {
  reg->size = 0;
  memset(reg->hash, 0, sizeof(int) * (1 << reg->hashw));
}

static inline float probability(cmplx c) {
  return c.real() * c.real() + c.imag() * c.imag();
}

static inline cmplx cexp(float phi) {
  return cmplx(cos(phi), sin(phi));
}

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
      i = 0;
    }
  }
  return -1;
}

void libq_add_hash(state_t a, int pos, qureg *reg) {
  int i = hash64(a, reg->hashw);
  while (reg->hash[i]) {
    i++;
    if (i == (1 << reg->hashw)) {
      i = 0;
    }
  }
  reg->hash[i] = pos + 1;
}

// A more robust and correct implementation of libq_gate1
void libq_gate1(int target, const cmplx m[4], qureg* reg) {
  std::vector<std::pair<state_t, cmplx>> temp_states;
  int old_size = reg->size;
  for (int i = 0; i < old_size; ++i) {
    state_t current_state = reg->state[i];
    cmplx old_amp = reg->amplitude[i];
    
    bool bit_is_set = reg->bit_is_set(i, target);
    state_t new_state = current_state ^ (static_cast<state_t>(1) << target);
    
    if (bit_is_set) {
      // The state is |...1...>. It evolves to m[2]*|...0...> + m[3]*|...1...>
      cmplx new_amp_0 = m[2] * old_amp;
      cmplx new_amp_1 = m[3] * old_amp;
      
      reg->amplitude[i] = new_amp_1; // Update in place for |...1...>
      if (std::abs(new_amp_0.real()) > 1e-9 || std::abs(new_amp_0.imag()) > 1e-9) {
        temp_states.push_back({new_state, new_amp_0});
      }
    } else {
      // The state is |...0...>. It evolves to m[0]*|...0...> + m[1]*|...1...>
      cmplx new_amp_0 = m[0] * old_amp;
      cmplx new_amp_1 = m[1] * old_amp;
      
      reg->amplitude[i] = new_amp_0; // Update in place for |...0...>
      if (std::abs(new_amp_1.real()) > 1e-9 || std::abs(new_amp_1.imag()) > 1e-9) {
        temp_states.push_back({new_state, new_amp_1});
      }
    }
  }
  
  for (const auto& p : temp_states) {
    // Find if the state already exists. This handles states merging.
    state_t pos = get_state(p.first, reg);
    if (pos != static_cast<state_t>(-1)) {
      reg->amplitude[pos] += p.second;
    } else {
      // If it doesn't exist, add it to the end.
      reg->state[reg->size] = p.first;
      reg->amplitude[reg->size] = p.second;
      libq_add_hash(p.first, reg->size, reg);
      reg->size++;
    }
  }
}

// Functions from gates.cc
void x(int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    reg->bit_xor(i, target);
  }
}

void y(int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    bool is_set = reg->bit_is_set(i, target);
    reg->bit_xor(i, target);
    if (is_set)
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

void h(int target, qureg *reg) {
  const float inv_sqrt2 = 1.0f / sqrt(2.0f);
  static const cmplx H_matrix[4] = {
    cmplx(inv_sqrt2, 0), cmplx(inv_sqrt2, 0),
    cmplx(inv_sqrt2, 0), cmplx(-inv_sqrt2, 0)
  };
  libq_gate1(target, H_matrix, reg);
}

void t(int target, qureg *reg) {
  static const cmplx mv[4] = {
    cmplx(1, 0), cmplx(0, 0),
    cmplx(0, 0), cexp(M_PI / 4)
  };
  libq_gate1(target, mv, reg);
}

void u1(int target, float gamma, qureg* reg) {
  static const cmplx mv[4] = {
    cmplx(1, 0), cmplx(0, 0),
    cmplx(0, 0), cexp(gamma)
  };
  libq_gate1(target, mv, reg);
}

void v(int target, qureg* reg) {
  static const cmplx mv[4] = {
    cmplx(0.5, 0.5), cmplx(0.5, 0.5),
    cmplx(0.5, -0.5), cmplx(0.5, 0.5)
  };
  libq_gate1(target, mv, reg);
}

void yroot(int target, qureg* reg) {
  static const cmplx mv[4] = {
    cmplx(0.5, 0.5), cmplx(-0.5, 0.5),
    cmplx(-0.5, 0.5), cmplx(0.5, 0.5)
  };
  libq_gate1(target, mv, reg);
}

void walsh(int width, qureg* reg) {
  for (int i = 0; i < width; ++i) {
    h(i, reg);
  }
}

void cx(int control, int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      reg->bit_xor(i, target);
    }
  }
}

void cz(int control, int target, qureg *reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control) && reg->bit_is_set(i, target)) {
      reg->amplitude[i] *= -1;
    }
  }
}

void ccx(int control0, int control1, int target, qureg* reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control0) && reg->bit_is_set(i, control1)) {
      reg->bit_xor(i, target);
    }
  }
}

void cu1(int control, int target, float gamma, qureg* reg) {
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control) && reg->bit_is_set(i, target)) {
      reg->amplitude[i] *= cexp(gamma);
    }
  }
}

void cv(int control, int target, qureg* reg) {
  static const cmplx mv[4] = {
    cmplx(0.5, 0.5), cmplx(0.5, -0.5),
    cmplx(0.5, -0.5), cmplx(0.5, 0.5)
  };
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      if (reg->bit_is_set(i, target)) {
        reg->amplitude[i] = mv[3] * reg->amplitude[i];
      } else {
        reg->amplitude[i] = mv[0] * reg->amplitude[i];
      }
    }
  }
}

void cv_adj(int control, int target, qureg* reg) {
  static const cmplx mv[4] = {
    cmplx(0.5, -0.5), cmplx(0.5, 0.5),
    cmplx(0.5, 0.5), cmplx(0.5, -0.5)
  };
  for (int i = 0; i < reg->size; ++i) {
    if (reg->bit_is_set(i, control)) {
      if (reg->bit_is_set(i, target)) {
        reg->amplitude[i] = mv[3] * reg->amplitude[i];
      } else {
        reg->amplitude[i] = mv[0] * reg->amplitude[i];
      }
    }
  }
}

} // namespace libq

// Rcpp Exported Functions
// Public API functions for managing the quantum register.
// [[Rcpp::export]]
Rcpp::XPtr<libq::qureg_t> rcpp_new_qureg(int initval, int width) {
  libq::qureg* reg = libq::new_qureg(initval, width);
  Rcpp::XPtr<libq::qureg> reg_ptr(reg, true);
  return reg_ptr;
}

// [[Rcpp::export]]
void rcpp_delete_qureg(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::delete_qureg(reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_print_qureg(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::print_qureg(reg_ptr.get());
}

// [[Rcpp::export]]
void rcpp_print_qureg_stats(Rcpp::XPtr<libq::qureg> reg_ptr) {
  libq::print_qureg_stats(reg_ptr.get());
}

// Gate functions for a single qubit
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

