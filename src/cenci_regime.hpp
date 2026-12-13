#pragma once
// Cenci et al. (2021) regime dispatch, compact-disc reorientation, and diagnostics.
// The compact-disc vector redistribution is an explicitly documented
// conservative closure choice; it is not claimed to reproduce private source code.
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
 if(!(md>0.0)||!std::isfinite(md)) throw std::invalid_argument("disc mass must be positive and finite");
 const double a=bh.a_star(); if(a==0.0)return std::numeric_limits<double>::infinity();
 const double alpha01=p.alpha/0.1, md4=md/(1.0e4*MSUN_KG), ratio=p.f_edd/(p.eta/0.1);
 return 1.0e7*MSUN_KG*std::pow(alpha01,-1.0/41.0)*std::pow(md4,35.0/82.0)*std::pow(ratio,-17.0/82.0)*std::pow(a,-25.0/82.0);
}
inline double cenci_self_gravity_mass_kg(const SpinState& bh,const CenciDiscParameters& p) {
 validate_cenci(p); bh.validate(p.spin_cap);
 const double m6=bh.mass_kg/(1.0e6*MSUN_KG), alpha01=p.alpha/0.1, ratio=p.f_edd/(p.eta/0.1);
 return 2.0e4*MSUN_KG*std::pow(alpha01,-1.0/45.0)*std::pow(m6,34.0/45.0)*std::pow(ratio,4.0/45.0);
}
inline bool cenci_disc_aligns_with_total(const Vec3& jb,const Vec3& jd) {
 if(!(jb.norm()>0.0)||!(jd.norm()>0.0))throw std::invalid_argument("BH and disc angular momenta must be non-zero");
 return dot(jb.unit(),jd.unit())>=-jd.norm()/(2.0*jb.norm());
}
inline CenciDiscParameters cenci_effective_parameters(const SpinState& bh,const Vec3& jd,const CenciDiscParameters& p) {
 CenciDiscParameters e=p; const double a=bh.a_star();
 const double c=(bh.J_kg_m2_s.norm()>0.0&&jd.norm()>0.0)?dot(bh.spin_axis(),jd.unit()):1.0;
 e.eta=1.0-isco((c>=0.0?1.0:-1.0)*a).specific_energy; return e;
}
inline CenciRegimeDiagnostics cenci_regime_diagnostics(const SpinState& bh,const Vec3& jd,double md,const CenciDiscParameters& p) {
 const auto e=cenci_effective_parameters(bh,jd,p); CenciRegimeDiagnostics d;
 d.critical_bh_mass_kg=cenci_critical_warp_mass_kg(bh,md,e);
 d.self_gravity_disc_mass_kg=cenci_self_gravity_mass_kg(bh,e);
 d.warp_exceeds_disc=bh.mass_kg>=d.critical_bh_mass_kg;
 d.disc_aligns_with_total=cenci_disc_aligns_with_total(bh.J_kg_m2_s,jd); return d;
}
// nu_1=A_nu1 R^(3/4), nu_2/nu_1=xi/(2 alpha^2), evaluated at R_warp.
inline double cenci_regime_warp_propagation_time_seconds(const SpinState& bh,const CenciDiscParameters& p) {
 validate_cenci(p); bh.validate(p.spin_cap); const double a=bh.a_star();
 if(!(a>0.0))return std::numeric_limits<double>::infinity();
 const double m6=bh.mass_kg/(1.0e6*MSUN_KG), alpha01=p.alpha/0.1, ratio=p.f_edd/(p.eta/0.1);
 const double rw=952.0*std::pow(p.xi,-4.0/7.0)*std::pow(m6,4.0/35.0)*std::pow(ratio,-6.0/35.0)*std::pow(a,4.0/7.0);
 const double rcm=rw*G_SI*bh.mass_kg/(C_SI*C_SI)*100.0;
 const double anu=9.0e6*std::pow(alpha01,4.0/5.0)*std::pow(m6,1.0/20.0)*std::pow(ratio,3.0/10.0);
 const double nu2=(p.xi/(2.0*p.alpha*p.alpha))*anu*std::pow(rcm,3.0/4.0);
 if(!(nu2>0.0)||!std::isfinite(nu2))throw std::runtime_error("invalid warp viscosity at R_warp");
 return rcm*rcm/nu2;
}
struct CenciTimestepDiagnostics {
 double drain_seconds{std::numeric_limits<double>::infinity()},gm_upper_seconds{std::numeric_limits<double>::infinity()};
 double warp_lower_seconds{0.0},maximum_allowed_seconds{0.0}; bool feasible{false};
};
inline CenciTimestepDiagnostics cenci_timestep_diagnostics(double md,double mdot,double gm,double warp) {
 if(!(md>=0.0)||!std::isfinite(md)||!(mdot>=0.0)||!std::isfinite(mdot)||!(gm>0.0)||!std::isfinite(gm)||!(warp>=0.0)||!std::isfinite(warp))
  throw std::invalid_argument("invalid Cenci timescale input");
 CenciTimestepDiagnostics d; if(mdot>0.0)d.drain_seconds=md/mdot;
 d.gm_upper_seconds=0.1*std::min(gm,d.drain_seconds); d.warp_lower_seconds=warp;
 d.maximum_allowed_seconds=d.gm_upper_seconds; d.feasible=warp<=d.gm_upper_seconds; return d;
}
struct CenciReorientationLedger { Vec3 total_before{},bh_after{},disc_after{}; double disc_angular_momentum_change{0.0}; bool disc_counteraligned{false}; };
inline CenciReorientationLedger apply_compact_disc_reorientation(SpinState& bh,Vec3& jd) {
 const double jb=bh.J_kg_m2_s.norm(), jdisc=jd.norm();
 if(!(jb>0.0)||!(jdisc>0.0))throw std::invalid_argument("compact-disc transition requires non-zero angular momentum");
 const Vec3 total=bh.J_kg_m2_s+jd; const double jt=total.norm();
 if(!(jt>0.0))throw std::domain_error("total angular momentum vanishes");
 const bool align=dot(bh.J_kg_m2_s.unit(),jd.unit())>=-jdisc/(2.0*jb); const Vec3 axis=total/jt;
 CenciReorientationLedger out; out.total_before=total; out.bh_after=axis*jb; out.disc_counteraligned=!align;
 out.disc_after=axis*((align?1.0:-1.0)*std::abs(jt-jb));
 out.disc_angular_momentum_change=(out.disc_after-jd).norm(); bh.J_kg_m2_s=out.bh_after; jd=out.disc_after;
 if((bh.J_kg_m2_s+jd-total).norm()>1e-12*std::max(jt,1.0))throw std::runtime_error("compact-disc reorientation violated angular momentum conservation");
 return out;
}
struct CenciRegimeStepLedger { CenciStepLedger evolution; CenciReorientationLedger reorientation; bool compact_disc_regime{false}; };
inline CenciRegimeStepLedger evolve_cenci_step_with_regime(SpinState& bh,Vec3& jd,double& md,
 double dmrest,double dmin,double dmout,const Vec3& jin,const Vec3& jout,double dt,const CenciDiscParameters& p) {
 CenciRegimeStepLedger out; const auto e=cenci_effective_parameters(bh,jd,p);
 const auto diag=cenci_regime_diagnostics(bh,jd,md,e); out.compact_disc_regime=diag.warp_exceeds_disc;
 if(out.compact_disc_regime) {
  out.reorientation=apply_compact_disc_reorientation(bh,jd);
  out.evolution=evolve_cenci_step(bh,jd,md,dmrest,dmin,dmout,jin,jout,0.0,p);
 } else {
  if(dt>0.0&&bh.a_star()>0.0) {
   const double mdot=dmrest/dt; const auto sc=cenci_scales(bh,jd,md,e);
   const auto td=cenci_timestep_diagnostics(md,mdot,sc.tau_gm_seconds,cenci_regime_warp_propagation_time_seconds(bh,e));
   if(!td.feasible||dt<td.warp_lower_seconds||dt>td.maximum_allowed_seconds)throw std::domain_error("timestep violates Cenci equation (13)");
  }
  out.evolution=evolve_cenci_step(bh,jd,md,dmrest,dmin,dmout,jin,jout,dt,p);
 }
 return out;
}
} // namespace abeg
