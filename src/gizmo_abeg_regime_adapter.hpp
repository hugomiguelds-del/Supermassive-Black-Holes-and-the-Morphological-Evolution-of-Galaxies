#pragma once
#include "gizmo_abeg_spin_adapter.hpp"
#include "cenci_regime.hpp"
namespace abeg::gizmo_bridge {
// Regime-aware adapter. The legacy advance_particle remains available for baseline comparisons.
template<class ParticleLike>
inline CenciRegimeStepLedger advance_particle_regime(ParticleLike& p,const GasToDiscFlow& f,const CodeUnits& u,const CenciDiscParameters& cp) {
 if(!(u.mass_kg_per_code>0.0)||!(u.angular_momentum_SI_per_code>0.0)||!(u.time_s_per_code>0.0))
  throw std::invalid_argument("invalid GIZMO unit conversion");
 SpinState bh; bh.mass_kg=static_cast<double>(p.Sink_Mass)*u.mass_kg_per_code;
 bh.J_kg_m2_s=Vec3{double(p.ABEG_Spin_J[0]),double(p.ABEG_Spin_J[1]),double(p.ABEG_Spin_J[2])}*u.angular_momentum_SI_per_code;
 Vec3 jd=Vec3{double(p.ABEG_Disc_J[0]),double(p.ABEG_Disc_J[1]),double(p.ABEG_Disc_J[2])}*u.angular_momentum_SI_per_code;
 double md=double(p.Sink_Mass_Reservoir)*u.mass_kg_per_code;
 auto result=evolve_cenci_step_with_regime(bh,jd,md,f.dm_rest_code*u.mass_kg_per_code,
  f.dm_in_code*u.mass_kg_per_code,f.dm_out_code*u.mass_kg_per_code,
  f.dJ_in_code*u.angular_momentum_SI_per_code,f.dJ_out_code*u.angular_momentum_SI_per_code,
  f.dt_code*u.time_s_per_code,cp);
 p.Sink_Mass=bh.mass_kg/u.mass_kg_per_code; p.Sink_Mass_Reservoir=md/u.mass_kg_per_code;
 p.ABEG_Spin_J[0]=bh.J_kg_m2_s.x/u.angular_momentum_SI_per_code;
 p.ABEG_Spin_J[1]=bh.J_kg_m2_s.y/u.angular_momentum_SI_per_code;
 p.ABEG_Spin_J[2]=bh.J_kg_m2_s.z/u.angular_momentum_SI_per_code;
 p.ABEG_Disc_J[0]=jd.x/u.angular_momentum_SI_per_code;
 p.ABEG_Disc_J[1]=jd.y/u.angular_momentum_SI_per_code;
 p.ABEG_Disc_J[2]=jd.z/u.angular_momentum_SI_per_code;
 return result;
}
} // namespace abeg::gizmo_bridge
