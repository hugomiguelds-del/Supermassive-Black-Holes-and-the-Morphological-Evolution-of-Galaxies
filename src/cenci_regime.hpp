#pragma once
#include "cenci_warped_disc.hpp"
namespace abeg {
struct CenciRegimeDiagnostics { double critical_bh_mass_kg{std::numeric_limits<double>::infinity()}; double self_gravity_disc_mass_kg{0}; bool warp_exceeds_disc{false}; bool disc_aligns_with_total{true}; };
inline double cenci_critical_warp_mass_kg(const SpinState& bh,double md,const CenciDiscParameters& p) {
 validate_cenci(p);bh.validate(p.spin_cap);if(!(md>0)||!std::isfinite(md))throw std::invalid_argument("disc mass must be positive and finite");const double a=bh.a_star();if(a==0)return std::numeric_limits<double>::infinity();
 const double alpha01=p.alpha/.1,md4=md/(1e4*MSUN_KG),ratio=p.f_edd/(p.eta/.1);return 1e7*MSUN_KG*std::pow(alpha01,-1./41)*std::pow(md4,35./82)*std::pow(ratio,-17./82)*std::pow(a,-25./82);
}
inline double cenci_self_gravity_mass_kg(const SpinState& bh,const CenciDiscParameters& p) {
 validate_cenci(p);bh.validate(p.spin_cap);const double m6=bh.mass_kg/(1e6*MSUN_KG),alpha01=p.alpha/.1,ratio=p.f_edd/(p.eta/.1);return 2e4*MSUN_KG*std::pow(alpha01,-1./45)*std::pow(m6,34./45)*std::pow(ratio,4./45);
}
inline bool cenci_disc_aligns_with_total(const Vec3& jb,const Vec3& jd) {if(!(jb.norm()>0)||!(jd.norm()>0))throw std::invalid_argument("BH and disc angular momenta must be non-zero");return dot(jb.unit(),jd.unit())>=-jd.norm()/(2*jb.norm());}
inline CenciDiscParameters cenci_effective_parameters(const SpinState& bh,const Vec3& jd,const CenciDiscParameters& p) {CenciDiscParameters e=p;const double a=bh.a_star(),c=(bh.J_kg_m2_s.norm()>0&&jd.norm()>0)?dot(bh.spin_axis(),jd.unit()):1;e.eta=1-isco((c>=0?1.:-1.)*a).specific_energy;return e;}
inline CenciRegimeDiagnostics cenci_regime_diagnostics(const SpinState& bh,const Vec3& jd,double md,const CenciDiscParameters& p) {const auto e=cenci_effective_parameters(bh,jd,p);CenciRegimeDiagnostics d;d.critical_bh_mass_kg=cenci_critical_warp_mass_kg(bh,md,e);d.self_gravity_disc_mass_kg=cenci_self_gravity_mass_kg(bh,e);d.warp_exceeds_disc=bh.mass_kg>=d.critical_bh_mass_kg;d.disc_aligns_with_total=cenci_disc_aligns_with_total(bh.J_kg_m2_s,jd);return d;}
inline double cenci_regime_warp_propagation_time_seconds(const SpinState& bh,const CenciDiscParameters& p) {
 validate_cenci(p);bh.validate(p.spin_cap);const double a=bh.a_star();if(!(a>0))return std::numeric_limits<double>::infinity();const double m6=bh.mass_kg/(1e6*MSUN_KG),alpha01=p.alpha/.1,ratio=p.f_edd/(p.eta/.1);
 const double rw=952*std::pow(p.xi,-4./7)*std::pow(m6,4./35)*std::pow(ratio,-6./35)*std::pow(a,4./7),rcm=rw*G_SI*bh.mass_kg/(C_SI*C_SI)*100;
 const double anu=9e6*std::pow(alpha01,4./5)*std::pow(m6,1./20)*std::pow(ratio,3./10),nu2=p.xi/(2*p.alpha*p.alpha)*anu*std::pow(rcm,3./4);
 if(!(nu2>0)||!std::isfinite(nu2))throw std::runtime_error("invalid warp viscosity at R_warp");return rcm*rcm/nu2;
}
struct CenciTimestepDiagnostics {double drain_seconds{std::numeric_limits<double>::infinity()},gm_upper_seconds{std::numeric_limits<double>::infinity()},warp_lower_seconds{0},maximum_allowed_seconds{0};bool feasible{false};};
inline CenciTimestepDiagnostics cenci_timestep_diagnostics(double md,double mdot,double gm,double warp) {if(!(md>=0)||!std::isfinite(md)||!(mdot>=0)||!std::isfinite(mdot)||!(gm>0)||!std::isfinite(gm)||!(warp>=0)||!std::isfinite(warp))throw std::invalid_argument("invalid Cenci timescale input");CenciTimestepDiagnostics d;if(mdot>0)d.drain_seconds=md/mdot;d.gm_upper_seconds=.1*std::min(gm,d.drain_seconds);d.warp_lower_seconds=warp;d.maximum_allowed_seconds=d.gm_upper_seconds;d.feasible=warp<=d.gm_upper_seconds;return d;}
struct CenciReorientationLedger {Vec3 total_before{},bh_after{},disc_after{};double disc_angular_momentum_change{0};bool disc_counteraligned{false};};
inline CenciReorientationLedger apply_compact_disc_reorientation(SpinState& bh,Vec3& jd) {const double jb=bh.J_kg_m2_s.norm(),jdisc=jd.norm();if(!(jb>0)||!(jdisc>0))throw std::invalid_argument("compact-disc transition requires non-zero angular momentum");const Vec3 total=bh.J_kg_m2_s+jd;const double jt=total.norm();if(!(jt>0))throw std::domain_error("total angular momentum vanishes");const bool align=dot(bh.J_kg_m2_s.unit(),jd.unit())>=-jdisc/(2*jb);const Vec3 axis=total/jt;CenciReorientationLedger o;o.total_before=total;o.bh_after=axis*jb;o.disc_counteraligned=!align;o.disc_after=axis*((align?1.:-1.)*std::abs(jt-jb));o.disc_angular_momentum_change=(o.disc_after-jd).norm();bh.J_kg_m2_s=o.bh_after;jd=o.disc_after;if((bh.J_kg_m2_s+jd-total).norm()>1e-12*std::max(jt,1.))throw std::runtime_error("compact-disc reorientation violated angular momentum conservation");return o;}
struct CenciRegimeStepLedger {CenciStepLedger evolution;CenciReorientationLedger reorientation;bool compact_disc_regime{false};};
inline CenciRegimeStepLedger evolve_cenci_step_with_regime(SpinState& bh,Vec3& jd,double& md,double dmrest,double dmin,double dmout,const Vec3& jin,const Vec3& jout,double dt,const CenciDiscParameters& p) {
 CenciRegimeStepLedger o;const auto e=cenci_effective_parameters(bh,jd,p);const auto diag=cenci_regime_diagnostics(bh,jd,md,e);o.compact_disc_regime=diag.warp_exceeds_disc;
 if(o.compact_disc_regime){o.reorientation=apply_compact_disc_reorientation(bh,jd);o.evolution=evolve_cenci_step(bh,jd,md,dmrest,dmin,dmout,jin,jout,0,p);}
 else {if(bh.J_kg_m2_s.norm()>0&&jd.norm()>0&&std::abs(dot(bh.spin_axis(),jd.unit()))<1e-12)throw std::domain_error("exactly perpendicular BH/disc orientation is singular in the published ISCO sign prescription");
 if(dt>0&&bh.a_star()>0){const double mdot=dmrest/dt;const auto sc=cenci_scales(bh,jd,md,e);const auto td=cenci_timestep_diagnostics(md,mdot,sc.tau_gm_seconds,cenci_regime_warp_propagation_time_seconds(bh,e));if(!td.feasible||dt<td.warp_lower_seconds||dt>td.maximum_allowed_seconds)throw std::domain_error("timestep violates Cenci equation (13)");}
 o.evolution=evolve_cenci_step(bh,jd,md,dmrest,dmin,dmout,jin,jout,dt,p);}return o;
}
}