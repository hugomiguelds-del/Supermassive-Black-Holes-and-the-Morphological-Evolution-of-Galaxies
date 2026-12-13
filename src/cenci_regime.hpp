#pragma once
// Cenci et al. (2021) regime diagnostics; no vector state is mutated here.
#include "cenci_warped_disc.hpp"
namespace abeg {
struct CenciRegimeDiagnostics {
 double critical_bh_mass_kg{std::numeric_limits<double>::infinity()};
 double self_gravity_disc_mass_kg{0.0};
 bool warp_exceeds_disc{false};
 bool disc_aligns_with_total{true};
};
inline double cenci_critical_warp_mass_kg(const SpinState& bh,double md,const CenciDiscParameters& p) {
 validate_cenci(p); bh.validate(p.spin_cap);
 if (!(md>0.0)||!std::isfinite(md)) throw std::invalid_argument("disc mass must be positive and finite");
 const double a=bh.a_star(); if(a==0.0) return std::numeric_limits<double>::infinity();
 const double alpha01=p.alpha/0.1, md4=md/(1.0e4*MSUN_KG), ratio=p.f_edd/(p.eta/0.1);
 return 1.0e7*MSUN_KG*std::pow(alpha01,-1.0/41.0)*std::pow(md4,35.0/82.0)*std::pow(ratio,-17.0/82.0)*std::pow(a,-25.0/82.0);
}
inline double cenci_self_gravity_mass_kg(const SpinState& bh,const CenciDiscParameters& p) {
 validate_cenci(p); bh.validate(p.spin_cap);
 const double m6=bh.mass_kg/(1.0e6*MSUN_KG), alpha01=p.alpha/0.1, ratio=p.f_edd/(p.eta/0.1);
 return 2.0e4*MSUN_KG*std::pow(alpha01,-1.0/45.0)*std::pow(m6,34.0/45.0)*std::pow(ratio,4.0/45.0);
}
inline bool cenci_disc_aligns_with_total(const Vec3& jbh,const Vec3& jd) {
 if(!(jbh.norm()>0.0)||!(jd.norm()>0.0)) throw std::invalid_argument("BH and disc angular momenta must be non-zero");
 return dot(jbh.unit(),jd.unit()) >= -jd.norm()/(2.0*jbh.norm());
}
inline CenciRegimeDiagnostics cenci_regime_diagnostics(const SpinState& bh,const Vec3& jd,double md,const CenciDiscParameters& p) {
 CenciRegimeDiagnostics d; d.critical_bh_mass_kg=cenci_critical_warp_mass_kg(bh,md,p);
 d.self_gravity_disc_mass_kg=cenci_self_gravity_mass_kg(bh,p);
 d.warp_exceeds_disc=bh.mass_kg>=d.critical_bh_mass_kg;
 d.disc_aligns_with_total=cenci_disc_aligns_with_total(bh.J_kg_m2_s,jd); return d;
}
struct CenciTimestepDiagnostics {
 double drain_seconds{std::numeric_limits<double>::infinity()},gm_limit_seconds{std::numeric_limits<double>::infinity()};
 double warp_propagation_seconds{0.0},prescribed_seconds{0.0};
};
// Equation (13): max[tau_nu2(Rwarp), 0.1 min(tau_gm,tau_drain)].
// This is the paper's prescribed interval, not a generic explicit-integrator stability guarantee.
inline CenciTimestepDiagnostics cenci_timestep_diagnostics(double md,double mdot,double tau_gm,double tau_warp) {
 if(!(md>=0.0)||!std::isfinite(md)||!(mdot>=0.0)||!std::isfinite(mdot)||
    !(tau_gm>0.0)||!std::isfinite(tau_gm)||!(tau_warp>=0.0)||!std::isfinite(tau_warp))
  throw std::invalid_argument("invalid Cenci timescale input");
 CenciTimestepDiagnostics d; if(mdot>0.0)d.drain_seconds=md/mdot;
 d.gm_limit_seconds=0.1*std::min(tau_gm,d.drain_seconds);
 d.warp_propagation_seconds=tau_warp; d.prescribed_seconds=std::max(tau_warp,d.gm_limit_seconds); return d;
}
} // namespace abeg
