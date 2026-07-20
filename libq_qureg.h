#ifndef LIBQ_QUREG_H_
#define LIBQ_QUREG_H_

#include <complex>
#include <cmath>

namespace libq {

// The core data structure for the sparse quantum register.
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
  
  // These are the two member functions mentioned in the textbook
  bool bit_is_set(int index, int target) {
    return state[index] & (static_cast<state_t>(1) << target);
  }
  void bit_xor(int index, int target) {
    state[index] ^= (static_cast<state_t>(1) << target);
  }
};
typedef struct qureg_t qureg;

// Public API functions for managing the quantum register.
qureg* new_qureg(state_t initval, int width);
void delete_qureg(qureg* reg);
void print_qureg(qureg* reg);
void print_qureg_stats(qureg* reg);

// Helper function from gates.cc
cmplx cexp(float phi);

// The core function for superposition gates
void libq_gate1(int target, cmplx m[4], qureg *reg);
// New core function for controlled superposition gates
void libq_cgate1(int control, int target, cmplx m[4], qureg *reg);

// Gate functions for a single qubit from gates.cc
void x(int target, qureg *reg);
void y(int target, qureg *reg);
void z(int target, qureg *reg);
void u1(int target, float gamma, qureg *reg);
void t(int target, qureg *reg);
void h(int target, qureg *reg);
void v(int target, qureg *reg);
void yroot(int target, qureg *reg);

// Controlled gate functions from gates.cc
void cx(int control, int target, qureg *reg);
void cz(int control, int target, qureg *reg);
void ccx(int control0, int control1, int target, qureg *reg);
void cu1(int control, int target, float gamma, qureg *reg);
void cv(int control, int target, qureg *reg);
void cv_adj(int control, int target, qureg *reg);

// Other utility functions
void walsh(int width, qureg *reg);
void flush(qureg* reg);

}  // namespace libq

#endif  // LIBQ_QUREG_H_