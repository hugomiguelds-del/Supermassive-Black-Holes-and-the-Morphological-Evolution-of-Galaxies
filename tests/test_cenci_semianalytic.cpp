#include "../src/cenci_regime.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace abeg;
static Vec3 run(int n,const SpinState& init,const Vec3& disc,double md,const CenciDiscParameters&p,double T){
 SpinState b=init;Vec3 d=disc;double m=md;for(int i=0;i<n;++i)evolve_cenci_step(b,d,m,0,0,0,{0,0,0},{0,0,0},T/n,p);return b.J_kg_m2_s;
}
int main(){
 const double M=1e7*MSUN_KG,J=G_SI*M*M/C_SI;SpinState b{M,{0,0,.5*J}};Vec3 d{0,1e5*J,0};
 CenciDiscParameters p;p.alpha=.1;p.xi=.7;p.f_edd=.005;p.eta=.1;
 const auto sc=cenci_scales(b,d,5e4*MSUN_KG,p);const double tw=cenci_regime_warp_propagation_time_seconds(b,p),T=.05*sc.tau_gm_seconds;
 if(!(tw<.0025*sc.tau_gm_seconds))throw std::runtime_error("reference steps do not resolve warp propagation");
 auto coarse=run(1,b,d,5e4*MSUN_KG,p,T),medium=run(2,b,d,5e4*MSUN_KG,p,T),ref=run(20,b,d,5e4*MSUN_KG,p,T);
 const double ec=(coarse-ref).norm()/J,em=(medium-ref).norm()/J;
 if(!(em<ec&&std::isfinite(ec)&&std::isfinite(em)))throw std::runtime_error("step-halving convergence failed");
 std::cout<<"PASS: semi-analytic convergence; coarse_error="<<ec<<" medium_error="<<em<<" (in initial J units)\n";
}