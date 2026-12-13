#include "../src/gizmo_abeg_regime_adapter.hpp"
#include <iostream>
#include <stdexcept>
using namespace abeg;
static int checks=0;
static void check(bool x,const char*m){++checks;if(!x)throw std::runtime_error(m);}
int main(){
 struct Mock { double Sink_Mass{0},Sink_Mass_Reservoir{0}; double ABEG_Spin_J[3]{0,0,0},ABEG_Disc_J[3]{0,0,0}; };
 const double M=1e7*M_SUN_KG,J=G_SI*M*M/C_SI;
 CenciDiscParameters p; p.alpha=.1;p.xi=.7;p.f_edd=.005;p.eta=.1;
 Mock m; m.Sink_Mass=M/1e30;m.Sink_Mass_Reservoir=5e4*M_SUN_KG/1e30;
 m.ABEG_Spin_J[2]=.5*J/1e45;m.ABEG_Disc_J[1]=1e5*J/1e45;
 CodeUnits u{1e30,1e45,1.0}; GasToDiscFlow f; f.dm_rest_code=0;f.dt_code=0;
 auto r=advance_particle_regime(m,f,u,p);
 check(!r.compact_disc_regime,"ordinary warped-disc regime selected");
 check(m.Sink_Mass==M/1e30,"BH mass preserved with zero accretion");
 check(m.ABEG_Spin_J[2]>0,"BH spin vector persisted");
 // Compact-disc branch uses a larger BH and counter-aligned reservoir.
 const double Mb=1e9*M_SUN_KG,Jb=G_SI*Mb*Mb/C_SI;
 Mock c; c.Sink_Mass=Mb/1e30;c.Sink_Mass_Reservoir=1e4*M_SUN_KG/1e30;
 c.ABEG_Spin_J[2]=.5*Jb/1e45;c.ABEG_Disc_J[2]=-.1*Jb/1e45;
 auto q=advance_particle_regime(c,f,u,p);
 check(q.compact_disc_regime,"compact-disc regime selected");
 check(c.ABEG_Spin_J[2]>0,"compact branch spin written back");
 std::cout<<"PASS: "<<checks<<" regime adapter checks\n";
}
