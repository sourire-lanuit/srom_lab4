#include "Header.h"
#include <iostream>

int main() {
    std::string A_str, B_str, N_str;
    
    std::cout << "Enter A: ";
    std::cin >> A_str;
    std::cout << "Enter B: ";
    std::cin >> B_str;
    std::cout << "Enter N: ";
    std::cin >> N_str;

    GF2_191_NB A = GF2_191_NB::from_string(A_str);
    GF2_191_NB B = GF2_191_NB::from_string(B_str);
        
    std::cout << "\n=== RESULTS ===\n";
        
    GF2_191_NB sum = A + B;
    std::cout << "A + B = " << sum << std::endl;
        
    GF2_191_NB mul = A * B;
    std::cout << "A * B = " << mul << std::endl;
        
    GF2_191_NB sqr = A.square();
    std::cout << "A^2 = " << sqr << std::endl;
        
    bool tr = A.trace();
    std::cout << "Tr(A) = " << tr << std::endl;

    GF2_191_NB pow = A.power(N_str);
    std::cout << "A^N = " << pow << std::endl;
    
    if (!A.is_zero()) {
        GF2_191_NB inv = A.inverse();
        std::cout << "A^-1  = " << inv << std::endl;
        GF2_191_NB check = A * inv;
        std::cout << "Check A*A^-1 = " << check << "\n";
        }
        
    timer();
    cycles();
        
    return 0;
}