// Deterministic arithmetic cross-check for the large-target filters in Lemma 4.
// Compile twice, with each implementation of Field and sum_mod.
#define main fixed_source_program
#ifdef CHECK_REPLAY
#include "audit_batch.cpp"
#else
#include "batch.cpp"
#endif
#undef main
#include <array>

int main() {
    const std::array<int, 8> lengths{3, 5, 7, 11, 127, 353, 1009, 65537};
    const std::array<int, 7> exponents{1, 3, 9, 25, 49, 65537, 134217727};
    long decisions = 0, sums = 0;
    for (int t = 3; t <= 251; t += 2) {
        bool prime = true;
        for (int f = 2; f*f <= t; ++f)
            if (t % f == 0) prime = false;
        if (!prime) continue;
        Field field(t);
        for (int d : lengths) {
            // Evaluate the geometric sum via its defining recurrence; Fermat
            // permits reducing the length modulo t-1 only for x != 0,1.
            std::vector<bool> allowed(t);
            for (int x = 1; x < t; ++x) {
                int y = 0;
                if (x == 1) y = d % t;
                else for (int j = 0; j < d%(t-1); ++j) y = (1+x*y)%t;
                allowed[y] = true;
            }
            for (int b : exponents) for (int r = 0; r < t; ++r) {
                Z residue, base(r);
                mpz_powm_ui(residue.get_mpz_t(),base.get_mpz_t(),b,Z(t).get_mpz_t());
                int y = residue.get_si();
                bool possible = allowed[y] || (b == 1 && y == 1);
                if (field.rejects(d,b,r) == possible) return 1;
                ++decisions;
            }
        }
    }
    for (int p : {3,11,101,1723,393203}) for (int h : lengths) {
        Z power;
        mpz_ui_pow_ui(power.get_mpz_t(),p,h);
        Z target = (power-1)/(p-1);
        for (int b : exponents) if (b > 1) {
            if (sum_mod(p,h,b) != mpz_fdiv_ui(target.get_mpz_t(),b)) return 1;
            ++sums;
        }
    }
    std::cout << decisions << " field decisions; " << sums << " exact target residues; all matched\n";
}
