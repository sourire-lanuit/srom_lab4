#ifndef HEADER_H
#define HEADER_H

#include <bitset>
#include <string>
#include <cstdint>
#include <vector>

const int M_NB = 191;

class GF2_191_NB {
private:
    std::bitset<M_NB> v; 
    static std::vector<std::vector<bool>> mult_matrix;
    static bool matrix_initialized;
    static void initialize_mult_matrix();
    static uint64_t mod_power(uint64_t base, uint64_t exp, uint64_t mod);

public:
    GF2_191_NB();
    GF2_191_NB(const std::bitset<M_NB>& v);
    GF2_191_NB(const std::string& s);
    GF2_191_NB(unsigned long long v);

    static GF2_191_NB zero();
    static GF2_191_NB one();

    GF2_191_NB operator+(const GF2_191_NB& other) const;
    GF2_191_NB& operator+=(const GF2_191_NB& other);
    GF2_191_NB operator*(const GF2_191_NB& other) const;
    bool operator==(const GF2_191_NB& other) const;
    bool operator!=(const GF2_191_NB& other) const;

    GF2_191_NB square() const;
    GF2_191_NB power(const std::string& exp_str) const;
    GF2_191_NB inverse() const;

    std::string to_string() const;
    static GF2_191_NB from_string(const std::string& s);

    bool is_zero() const;
    bool is_one() const;
    
    void print() const;
    bool trace() const;

    static GF2_191_NB random();

    friend std::ostream& operator<<(std::ostream& os, const GF2_191_NB& obj) {
        os << obj.to_string();
        return os;
    }
};

void timer();
void cycles();

#endif