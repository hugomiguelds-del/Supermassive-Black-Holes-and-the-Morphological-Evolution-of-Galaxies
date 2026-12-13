#include "../src/cenci_regime.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace abeg;
static int n=0; static void ck(bool x,const char*m){++n;if(!x)throw std::runtime_error(m);}
static void near(double a,double b,const char*m){++n;if(std::abs(a-b)>1e-10*std::max(std::abs(b),1.0))throw std::runtime_error(m);}
int main(){
 const double M=1e7*MSUN_KG,J=G_SI*M*M/C_SI; SpinState b{M,{0,0,.5*J}};
 CenciDiscParameters p;p.alpha=.1;p.xi=.7;p.f_edd=.005;p.eta=.1;const double md=5e4*MSUN_KG;
 const double eta=1.0-isco(.5).specific_energy,ratio=.005/(eta/.1);
 near(cenci_critical_warp_mass_kg(b,md,p)/MSUN_KG,1e7*std::pow(5.,35./82.)*std::pow(ratio,-17./82.)*std::pow(.5,-25./82.),"critical mass");
 near(cenci_self_gravity_mass_kg(b,p)/MSUN_KG,2e4*std::pow(10.,34./45.)*std::pow(ratio,4./45.),"self-gravity mass");
 ck(cenci_disc_aligns_with_total(b.J_kg_m2_s,{0,0,md}),"aligned criterion");ck(!cenci_disc_aligns_with_total(b.J_kg_m2_s,{0,0,-.5*J}),"counter criterion");
 const double tw=cenci_regime_warp_propagation_time_seconds(b,p);ck(std::isfinite(tw)&&tw>0,"warp timescale");
 auto x=cenci_timestep_diagnostics(10,2,100,8);near(x.drain_seconds,5,"drain");near(x.maximum_allowed_seconds,.5,"upper");ck(!x.feasible,"infeasible interval");
 auto y=cenci_timestep_diagnostics(100,1,20,.2);ck(y.feasible,"feasible interval");auto z=cenci_timestep_diagnostics(100,0,20,.2);ck(std::isinf(z.drain_seconds),"zero accretion");ck(z.feasible,"zero accretion feasible");
 bool threw=false;try{cenci_disc_aligns_with_total({0,0,0},{1,0,0});}catch(const std::invalid_argument&){threw=true;}ck(threw,"reject zero J");
 SpinState ba{M,{0,0,.5*J}};Vec3 da{.2*J,0,.1*J};Vec3 ta=ba.J_kg_m2_s+da;double jb=ba.J_kg_m2_s.norm();
 auto ra=apply_compact_disc_reorientation(ba,da);near((ba.J_kg_m2_s+da-ta).norm(),0,"alignment conserves total J");near(ba.J_kg_m2_s.norm(),jb,"preserve BH |J|");ck(!ra.disc_counteraligned,"alignment branch");
 SpinState bc{M,{0,0,.5*J}};Vec3 dc{0,0,-.9*J};Vec3 tc=bc.J_kg_m2_s+dc;
 auto rc=apply_compact_disc_reorientation(bc,dc);near((bc.J_kg_m2_s+dc-tc).norm(),0,"counter branch conserves J");ck(rc.disc_counteraligned,"counter branch");ck(dot(bc.J_kg_m2_s,dc)<0,"opposed final vectors");
 const double Mb=1e9*MSUN_KG,Jb=G_SI*Mb*Mb/C_SI;SpinState big{Mb,{0,0,.5*Jb}};Vec3 d{0,0,-.1*Jb};double mdisc=1e4*MSUN_KG;Vec3 t=big.J_kg_m2_s+d;
 auto rr=evolve_cenci_step_with_regime(big,d,mdisc,0,0,0,{0,0,0},{0,0,0},1e10,p);
 ck(rr.compact_disc_regime,"dispatcher selects compact branch");near((big.J_kg_m2_s+d-t).norm(),0,"dispatcher conserves J");ck(dot(big.J_kg_m2_s,d)<0,"dispatcher counter-aligns");
 std::cout<<"PASS: "<<n<<" Cenci regime checks\n";
}