#include "Header.h"
#include <random>
#include <iostream>
#include <chrono>
#include <stdexcept>
#include <iomanip>
#include <cmath>

std::vector<std::vector<bool>> GF2_191_NB::mult_matrix;
bool GF2_191_NB::matrix_initialized = false;

uint64_t GF2_191_NB::mod_power(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) result = (result * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return result;
}

static std::vector<std::vector<int>> mult_index;
static std::vector<int> e;
static std::vector<int> idx;

void GF2_191_NB::initialize_mult_matrix() {
    if (matrix_initialized) return;
    const int p = 2 * M_NB + 1; 

    e.resize(M_NB);
    idx.assign(p, -1);

    int curr = 1;
    for (int i = 0; i < M_NB; i++) {
        e[i] = curr;
        idx[curr] = i;
        curr = (curr * 2) % p;
    }

    mult_matrix.assign(M_NB, std::vector<bool>(M_NB, false));
    for (int i = 0; i < M_NB; i++) {
        for (int j = 0; j < M_NB; j++) {
            int s1 = (e[i] + e[j]) % p;
            int s2 = (e[i] - e[j] + p) % p;
            if (idx[s1] != -1 || idx[s2] != -1)
                mult_matrix[i][j] = true;
        }
    }

    matrix_initialized = true;
}

GF2_191_NB::GF2_191_NB() : v(0) {}
GF2_191_NB::GF2_191_NB(const std::bitset<M_NB>& b) : v(b) {}
GF2_191_NB::GF2_191_NB(unsigned long long x) : v(x) {}

GF2_191_NB::GF2_191_NB(const std::string& s) {
    if (s.size() > M_NB)
        throw std::invalid_argument("String too long");
    v.reset();
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '1')
            v[M_NB - 1 - i] = 1;
        else if (s[i] != '0')
            throw std::invalid_argument("Invalid character");
    }
}

GF2_191_NB GF2_191_NB::from_string(const std::string& s) {
    std::bitset<M_NB> b;
    b.reset();
    for (size_t i = 0; i < s.size() && i < M_NB; i++) {
        if (s[i] == '1')
            b[M_NB - 1 - i] = 1;
    }
    return GF2_191_NB(b);
}

std::string GF2_191_NB::to_string() const {
    std::string s;
    for (int i = M_NB - 1; i >= 0; i--)
        s += v[i] ? '1' : '0';
    return s;
}

GF2_191_NB GF2_191_NB::zero() {
    return GF2_191_NB();
}

GF2_191_NB GF2_191_NB::one() {
    std::bitset<M_NB> ones;
    ones.set();
    return GF2_191_NB(ones);
}



bool GF2_191_NB::is_zero() const {
    return v.none();
}

bool GF2_191_NB::is_one() const {
    return v.all();
}

GF2_191_NB GF2_191_NB::operator+(const GF2_191_NB& b) const {
    return GF2_191_NB(v ^ b.v);
}

GF2_191_NB& GF2_191_NB::operator+=(const GF2_191_NB& other) {
    v ^= other.v;
    return *this;
}

bool GF2_191_NB::operator==(const GF2_191_NB& other) const {
    return v == other.v;
}

bool GF2_191_NB::operator!=(const GF2_191_NB& other) const {
    return v != other.v;
}

GF2_191_NB GF2_191_NB::square() const {
    std::bitset<M_NB> result;
    for (int i = 0; i < M_NB; i++) {
        result[(2 * i) % M_NB] = v[i];
    }
    return GF2_191_NB(result);
}

GF2_191_NB GF2_191_NB::operator*(const GF2_191_NB& b) const {
    if (!matrix_initialized) const_cast<GF2_191_NB*>(this)->initialize_mult_matrix();
    
    std::bitset<M_NB> result;
    result.reset();
    for (int k = 0; k < M_NB; k++) {
        bool acc = false;
        for (int i = 0; i < M_NB; i++) {
            for (int j = 0; j < M_NB; j++) {
                if (mult_matrix[i][j]) {
                    int ai = (i + k) % M_NB;
                    int bj = (j + k) % M_NB;
                    if (v[ai] && b.v[bj]) {
                        acc ^= 1;
                    }
                }
            }
        }
        result[k] = acc;
    }

    return GF2_191_NB(result);
}

bool GF2_191_NB::trace() const {
    bool sum = false;
    for (int i = 0; i < M_NB; i++) {
        sum ^= v[i];
    }
    return sum;
}

GF2_191_NB GF2_191_NB::power(const std::string& exp_str) const {
    if (is_zero()) {
        bool all_zero = true;
        for (char c : exp_str) {
            if (c != '0') {
                all_zero = false;
                break;
            }
        }
        if (all_zero) throw std::runtime_error("0^0 undefined");
        return zero();
    }
    
    GF2_191_NB r = one();
    GF2_191_NB b = *this;
    for (int i = exp_str.length() - 1; i >= 0; i--) {
        if (exp_str[i] == '1') {
            r = r * b;
        }
        if (i > 0) {
            b = b.square();
        }
    }
    
    return r;
}

GF2_191_NB GF2_191_NB::inverse() const {
    if (is_zero()) throw std::runtime_error("Inverse of zero");
    std::string exp(M_NB, '1');
    exp.back() = '0';

    return power(exp);
}



GF2_191_NB GF2_191_NB::random() {
    static std::mt19937_64 gen(std::random_device{}());
    std::bitset<M_NB> b;
    for (int i = 0; i < M_NB; i++)
        b[i] = gen() & 1;
    return GF2_191_NB(b);
}

void GF2_191_NB::print() const {
    std::cout << to_string() << std::endl;
}

inline uint64_t rdtsc() {
    unsigned int lo, hi;
    #ifdef _MSC_VER
        __asm {
            rdtsc
            mov lo, eax
            mov hi, edx
        }
    #else
        __asm__ __volatile__ ("rdtsc" : "=a" (lo), "=d" (hi));
    #endif
    return ((uint64_t)hi << 32) | lo;
}

void timer() {
    std::cout << "\n=== Time ===\n";
    
    const int N = 1000;
    GF2_191_NB a = GF2_191_NB::random();
    GF2_191_NB b = GF2_191_NB::random();

    auto t1 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < N; i++) { GF2_191_NB temp = a + b; }
    auto t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Add: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() / N << " ns\n";

    t1 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < N; i++) { GF2_191_NB temp = a * b; }
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Mul: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() / N << " ns\n";

    t1 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < N; i++) { GF2_191_NB temp = a.square(); }
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Sq: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() / N << " ns\n";

    t1 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < 100; i++) { GF2_191_NB temp = a.inverse(); }
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Inv: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() / 100 << " ns\n";

    t1 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < N; i++) { bool temp = a.trace(); }
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Trace: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() / N << " ns\n";

    std::cout << std::endl;
}

void cycles() {
    const int N = 1000;
    
    GF2_191_NB a = GF2_191_NB::random();
    GF2_191_NB b = GF2_191_NB::random();
    
    for (int i = 0; i < 100; i++) {
        GF2_191_NB temp = a + b;
        temp = a * b;
    }
   
    uint64_t start = rdtsc();
    for (int i = 0; i < N; i++) {
        GF2_191_NB temp = a + b;
    }
    uint64_t end = rdtsc();
    uint64_t add_cycles = (end - start) / N;

    start = rdtsc();
    for (int i = 0; i < N; i++) {
        GF2_191_NB temp = a * b;
    }
    end = rdtsc();
    uint64_t mul_cycles = (end - start) / N;
    
    start = rdtsc();
    for (int i = 0; i < N; i++) {
        GF2_191_NB temp = a.square();
    }
    end = rdtsc();
    uint64_t sqr_cycles = (end - start) / N;
   
    start = rdtsc();
    for (int i = 0; i < N; i++) {
        bool temp = a.trace();
    }
    end = rdtsc();
    uint64_t trace_cycles = (end - start) / N;
    
    start = rdtsc();
    for (int i = 0; i < 100; i++) {
        GF2_191_NB temp = a.inverse();
    }
    end = rdtsc();
    uint64_t inv_cycles = (end - start) / 100;

    std::cout << "\n=== PROCESSOR TICKS ===\n";
    std::cout << "Add: " << add_cycles << "\n";
    std::cout << "Mul: " << mul_cycles << "\n";
    std::cout << "Sq: " << sqr_cycles << "\n";
    std::cout << "Inv: " << inv_cycles << "\n";
    std::cout << "Trace : " << trace_cycles << "\n";
}
