#pragma once
#include <cmath>

namespace ic {
// Heavy-tailed agreement score. Precompute the terms shared by all
// queries compared with the same prediction. Missing RI is neutral.
struct Retention {
  double centre=0,precision=0,constant=0;
  Retention()=default;
  Retention(int ri,int half) {
    if (ri<=0) return;
    centre=ri*1e-5;
    const double h=half>0 ? half*1e-5 : 60.;
    // Invert the 97.5th percentile of t(3) and add a 5-unit scale floor.
    const double t=h/3.182446305284263;
    const double v=t*t+25.;
    precision=1./(3.*v);
    // Relative to a uniform RI density of 1/3000, plus an empirical
    // preference for references with more precise predictions.
    constant=std::log(3000.*0.36755259694786135)-.5*std::log(v)-1.5*std::log(h/60.);
  }
  inline double operator()(double ri)const {
    const double delta=ri-centre;
    return constant-2.*std::log1p(precision*delta*delta);
  }
};
} // namespace ic
