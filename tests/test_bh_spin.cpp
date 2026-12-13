#include "../src/bh_spin.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace abeg;
static int checks=0;
static void check(bool ok,const std::string& msg){++checks;if(!ok)throw std::runtime_error("FAIL: "+msg);}
static void near(double x,double y,double tol,const std::string& msg){check(std::abs(x-y)<=tol,msg);}
int main(){
 const auto k0=isco(0.0);near(k0.r_g_units,6.0,1e-10,"Schwarzschild ISCO radius");near(k0.specific_energy,std::sqrt(8.0/9.0),1e-10,"Schwarzschild ISCO energy");near(k0.specific_angular_momentum,2.0*std::sqrt(3.0),1e-10,"Schwarzschild ISCO angular momentum");
 const auto kp=isco(.8),kr=isco(-.8);check(kp.r_g_units<6&&kr.r_g_units>6,"prograde/retrograde ISCO ordering");check(kp.specific_energy<kr.specific_energy,"prograde ISCO energy");
 const double M=4.3e6*M_SUN_KG;SpinState bh{M,{0,0,.8*G_SI*M*M/C_SI}};near(bh.a_star(),.8,1e-12,"dimensionless spin definition");
 const double dm=1e-6*M;auto l=evolve_spin(bh,dm,{0,0,1},{0,0,0},1);check(bh.mass_kg>M,"BH mass increases");check(l.a_after>l.a_before,"prograde accretion spins up");near(l.bh_mass_gained_kg+l.radiated_energy_J/(C_SI*C_SI),dm,1e-7*dm,"rest mass energy accounting");
 SpinState retro{M,{0,0,.6*G_SI*M*M/C_SI}};double ar=retro.a_star();evolve_spin(retro,1e-6*M,{0,0,-1},{0,0,0},1);check(retro.a_star()<ar,"retrograde accretion spins down");
 SpinState b2{M,{0,0,.5*G_SI*M*M/C_SI}};Vec3 tau{1e40,-2e40,3e40};auto l2=evolve_spin(b2,0,{0,0,1},tau,10);near((l2.angular_momentum_from_external_torque+l2.equal_opposite_angular_momentum_to_disc).norm(),0,1e-20,"torque reaction closes");
 SpinState b3{M,{0,0,.4*G_SI*M*M/C_SI}},b4{M,{.4*G_SI*M*M/C_SI,0,0}};evolve_spin(b3,1e-7*M,{0,0,1},{0,0,0},1);evolve_spin(b4,1e-7*M,{1,0,0},{0,0,0},1);near(b3.a_star(),b4.a_star(),1e-12,"rotational covariance");
 bool threw=false;try{evolve_spin(bh,-1,{0,0,1},{0,0,0},1);}catch(const std::invalid_argument&){threw=true;}check(threw,"negative accreted mass rejected");
 threw=false;try{SpinState over{M,{0,0,1.001*G_SI*M*M/C_SI}};over.validate();}catch(const std::domain_error&){threw=true;}check(threw,"super-Kerr state rejected");
 std::cout<<"PASS: "<<checks<<" checks\n";
}