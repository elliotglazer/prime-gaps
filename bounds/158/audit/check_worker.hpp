// Compiled into disposable copies. Check every scheduled cell and frequency.
#pragma once
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <limits>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error This audit needs assertions and separate, non-fast arithmetic
#endif
namespace arithmetic_check {
static_assert(FLT_EVAL_METHOD==0 && DBL_MANT_DIG==53 && LDBL_MANT_DIG==64);
static_assert(DBL_MIN_EXP<=-1021 && DBL_MAX_EXP>=1024);
static_assert(LDBL_MIN_EXP<=-16381 && LDBL_MAX_EXP>=16384);
template<class T> void verify() {
    static_assert(std::numeric_limits<T>::is_iec559 && std::numeric_limits<T>::radix==2);
    volatile T x=std::numeric_limits<T>::min(), y=x/2;
    assert(y>0 && 2*y==x);
    volatile T one=1, step=std::numeric_limits<T>::epsilon();
    assert(one+step/2==one && one+step>one);
}
inline void check() {
    assert(std::fegetround()==FE_TONEAREST);
    verify<double>();
    verify<long double>();
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
}
struct Guard {
    Guard(){check();}
    ~Guard(){check();}
};
static const Guard process;
// Validate the upper endpoint actually returned by both disk implementations.
// The margin on the squared result dominates rounding of the two input
// squares, their sum and both sides of the comparison. Below 1e-2000
// the additive norm floor already dominates sqrt(s).
inline long double norm(long double s,long double estimate) {
    assert(s>=0 && std::isfinite(s) && std::isfinite(estimate));
    if(s<1e-2000L) {
        assert(estimate>=1e-901L);
    } else {
        const auto square=estimate*estimate;
        assert(estimate>0 && std::isfinite(square) && square>=s*(1+1e-17L));
    }
    return estimate;
}
}
#ifdef CHECK_FAILURE_MODES
int main(int argc,char**) {
    if(argc==1) {
        arithmetic_check::Guard guard;
        arithmetic_check::norm(1,1+1e-15L);
    } else if(argc==2) {
        arithmetic_check::Guard guard;
        assert(std::fesetround(FE_DOWNWARD)==0);
    } else {
        arithmetic_check::norm(1,0.99L);
    }
}
#endif
