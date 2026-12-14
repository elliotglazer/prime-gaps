// Check the environment in one process. This cannot certify libm or the
// operations performed by another program or worker thread.
#include <cfenv>
#include <cfloat>
#include <iostream>
#include <limits>

template<class T> bool probe(const char *name) {
    using L = std::numeric_limits<T>;
    volatile T smallest = L::min();
    volatile T half = smallest / 2;
    volatile T twice = half * 2;
    std::cout << name << " radix " << L::radix << " digits " << L::digits
              << " exponents " << L::min_exponent << " to " << L::max_exponent
              << " subnormal round trip " << (half > 0 && twice == smallest) << '\n';
    return L::radix == 2 && L::is_iec559 && half > 0 && twice == smallest;
}

int main() {
    const bool nearest = std::fegetround() == FE_TONEAREST;
    std::cout << "Round to nearest " << nearest << " FLT_EVAL_METHOD " << FLT_EVAL_METHOD << '\n';
    return !(probe<double>("double") && probe<long double>("long double") &&
             nearest && FLT_EVAL_METHOD == 0 && DBL_MANT_DIG == 53 &&
             DBL_MIN_EXP <= -1021 && DBL_MAX_EXP >= 1024 &&
             LDBL_MANT_DIG == 64 && LDBL_MIN_EXP <= -16381 && LDBL_MAX_EXP >= 16384);
}
