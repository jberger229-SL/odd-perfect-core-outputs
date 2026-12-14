#include "widths.hpp"
// Exercise the same GMP integer-root operation used in Computational Lemma 4.
#include <gmpxx.h>
#include <iostream>

int main() {
    unsigned checks = 0;
    for (unsigned bits : {2U, 31U, 64U, 257U, 1024U}) {
        mpz_class base = (mpz_class(1) << bits) + 3;
        for (unsigned degree : {2U, 4U, 6U, 12U, 100U, 1024U}) {
            mpz_class power;
            mpz_pow_ui(power.get_mpz_t(), base.get_mpz_t(), degree);
            for (int offset : {-1, 0, 1}) {
                mpz_class value = power + offset, root;
                int exact = mpz_root(root.get_mpz_t(), value.get_mpz_t(), degree);
                if (root != base - (offset < 0) || bool(exact) != (offset == 0))
                    return 1;
                ++checks;
            }
        }
    }
    std::cout << checks << " integer-root boundary checks passed\n";
}
