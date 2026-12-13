#include "../src/cenci_regime.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace abeg;
static int n=0;
static void check(bool v,const char*m){++n;if(!v)throw std::runtime_error(m);}
static void near(double a,double b,const char*m){++n;if(std::abs(a-b)>1e-11*std::max(std::abs(b),1.0))throw std::runtime_error(m);}
int main(){
 const double M=1e7*MSUN_KG,J0=G_SI*M*M/C_SI; SpinState bh{M,{0,0,.5*J0}};
 CenciDiscParameters p; p.alpha=.1;p.xi=.7;p.f_edd=.005;p.eta=.1; const double md=5e4*MSUN_KG;
 near(cenci_critical_warp_mass_kg(bh,md,p)/MSUN_KG,1e7*std::pow(5.,35./82.)*std::pow(.005,-17./82.)*std::pow(.5,-25./82.),"critical mass");
 near(cenci_self_gravity_mass_kg(bh,p)/MSUN_KG,2e4*std::pow(10.,34./45.)*std::pow(.005,4./45.),"self gravity mass");
 check(cenci_disc_aligns_with_total(bh.J_kg_m2_s,{0,0,md}),"aligned criterion");
 check(!cenci_disc_aligns_with_total(bh.J_kg_m2_s,{0,0,-.5*J0}),"counter-aligned criterion");
 auto a=cenci_timestep_diagnostics(10.,2.,100.,8.); near(a.drain_seconds,5.,"drain"); near(a.gm_limit_seconds,.5,"10 percent min"); near(a.prescribed_seconds,8.,"warp timescale max");
 auto b=cenci_timestep_diagnostics(100.,1.,20.,.2); near(b.prescribed_seconds,2.,"GM/drain branch");
 auto c=cenci_timestep_diagnostics(100.,0.,20.,.2); check(std::isinf(c.drain_seconds),"zero accretion drain"); near(c.prescribed_seconds,2.,"zero accretion interval");
 bool threw=false;try{cenci_disc_aligns_with_total({0,0,0},{1,0,0});}catch(const std::invalid_argument&){threw=true;}check(threw,"reject zero J");
 std::cout<<"PASS: "<<n<<" Cenci regime checks\n";
}
