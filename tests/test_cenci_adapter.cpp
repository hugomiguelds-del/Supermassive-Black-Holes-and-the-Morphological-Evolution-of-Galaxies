#include "../src/gizmo_abeg_regime_adapter.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace abeg;
using namespace abeg::gizmo_bridge;
static int checks=0;
static void check(bool ok,const std::string& msg){++checks;if(!ok)throw std::runtime_error("FAIL: "+msg);}
static void near(double x,double y,double tol,const std::string& msg){++checks;if(std::abs(x-y)>tol)throw std::runtime_error("FAIL: "+msg);}
struct MockParticle { double Sink_Mass{0},Sink_Mass_Reservoir{0}; double ABEG_Spin_J[3]{0,0,0},ABEG_Disc_J[3]{0,0,0}; };
int main(){
 const double M=1e7*M_SUN_KG,Jscale=G_SI*M*M/C_SI; CenciDiscParameters p;
 p.alpha=.1;p.xi=.7;p.f_edd=.005;p.eta=.1;p.spin_cap=.998;
 SpinState bh{M,{0,0,.5*Jscale}};Vec3 jd{0,1e5*Jscale,0};
 auto scales=cenci_scales(bh,jd,5e4*M_SUN_KG,p);
 check(scales.warp_radius_rg>0,"warp radius");check(scales.tau_gm_seconds>0,"gravito-magnetic timescale");check(scales.signed_spin>0,"prograde sign");
 CenciDiscParameters pa=p;pa.alpha=.2;CenciDiscParameters pf=p;pf.f_edd=.01;
 check(cenci_scales(bh,jd,5e4*M_SUN_KG,pa).tau_gm_seconds>scales.tau_gm_seconds,"alpha scaling");
 check(cenci_scales(bh,jd,5e4*M_SUN_KG,pf).tau_gm_seconds<scales.tau_gm_seconds,"Eddington scaling");
 near(cenci_bardeen_peterson_torque(bh,{0,0,1e5*Jscale},5e4*M_SUN_KG,p).norm(),0,1e-10*Jscale,"aligned BP torque");
 Vec3 mis{0,1e5*Jscale,0};Vec3 tau=cenci_bardeen_peterson_torque(bh,mis,5e4*M_SUN_KG,p);
 check(tau.norm()>0,"misaligned BP torque");near(dot(tau,bh.J_kg_m2_s),0,1e-10*tau.norm()*bh.J_kg_m2_s.norm(),"BP torque perpendicular to spin");
 const Vec3 Jbh0=bh.J_kg_m2_s,Jd0=mis;double md=5e4*M_SUN_KG;const double dm=1e-9*M,dt=.02*scales.tau_gm_seconds;
 const Vec3 jin{1e35,2e35,0},jout{.3e35,-.1e35,0};
 auto led=evolve_cenci_step(bh,mis,md,dm,2*dm,0,jin,jout,dt,p);
 near((bh.J_kg_m2_s+mis-Jbh0-Jd0-jin+jout).norm(),0,1e-11*(Jbh0.norm()+Jd0.norm()+jin.norm()),"BH-disc angular momentum conservation");
 near(led.dM_bh_kg+led.radiated_energy_J/(C_SI*C_SI),dm,1e-10*dm,"ISCO mass-energy accounting");
 near(led.eta_isco,1-isco(.5).specific_energy,1e-10,"ISCO efficiency");
 check(cross(bh.spin_axis(),Jbh0.unit()).norm()>1e-8,"BP changes spin direction");
 near(md,5e4*M_SUN_KG+dm,1e-10*md,"disc reservoir update");
 near((led.dJ_disc_out-jout).norm(),0,1e-12*jout.norm(),"disc outflow angular momentum");
 bool threw=false;try{SpinState b{M,{0,0,.5*Jscale}};Vec3 d{0,1e5*Jscale,0};double m=5e4*M_SUN_KG;evolve_cenci_step(b,d,m,0,0,0,{0,0,0},{0,0,0},.2*scales.tau_gm_seconds,p);}catch(const std::domain_error&){threw=true;}
 check(threw,"reject oversized BP timestep");
 MockParticle mp;mp.Sink_Mass=M/1e30;mp.Sink_Mass_Reservoir=5e4*M_SUN_KG/1e30;mp.ABEG_Spin_J[2]=.5*Jscale/1e45;mp.ABEG_Disc_J[1]=1e5*Jscale/1e45;
 CodeUnits units{1e30,1e45,1};GasToDiscFlow flow;flow.dm_rest_code=1e-9*M/1e30;flow.dm_in_code=2e-9*M/1e30;flow.dt_code=dt;flow.dJ_in_code={1e35/1e45,2e35/1e45,0};
 auto out=advance_particle(mp,flow,units,p);check(mp.Sink_Mass>M/1e30,"adapter writes BH mass");check(mp.ABEG_Spin_J[2]>0,"adapter writes spin");check(feedback_axis(mp).norm()>.999999,"feedback axis");check(out.a_after>0,"adapter ledger");
 MockParticle compact;const double Mb=1e9*M_SUN_KG,Jb=G_SI*Mb*Mb/C_SI;compact.Sink_Mass=Mb/1e30;compact.Sink_Mass_Reservoir=1e4*M_SUN_KG/1e30;compact.ABEG_Spin_J[2]=.5*Jb/1e45;compact.ABEG_Disc_J[2]=-.1*Jb/1e45;
 GasToDiscFlow cf;auto cr=advance_particle_regime(compact,cf,units,p);check(cr.compact_disc_regime,"regime-aware adapter selects compact branch");check(compact.ABEG_Spin_J[2]>0,"compact branch writes spin");
 std::cout<<"PASS: "<<checks<<" Cenci/adapter checks\n";
}