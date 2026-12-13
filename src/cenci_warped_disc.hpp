#pragma once
// Cenci et al. (2021) one-zone warped-disc/Bardeen-Petterson torque prescription.
// SI units. This implements the published subgrid vector torque, not a resolved
// 1-D warped-disc PDE or GRMHD calculation.

#include "bh_spin.hpp"
#include <limits>

namespace abeg {
constexpr double SECONDS_PER_MYR = 1.0e6 * 365.25 * 86400.0;
constexpr double MSUN_KG = M_SUN_KG;

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}

struct CenciDiscParameters {
    double alpha{0.1};
    double xi{0.7};
    double f_edd{5.0e-3};
    double eta{0.1};
    double spin_cap{0.998};
};

struct CenciScales {
    double warp_radius_rg{0.0};
    double tau_gm_seconds{std::numeric_limits<double>::infinity()};
    double jdisc_over_jbh{0.0};
    double signed_spin{0.0};
};

inline void validate_cenci(const CenciDiscParameters& p) {
    if (!(p.alpha>0.0 && p.alpha<1.0) || !(p.xi>0.0) ||
        !(p.f_edd>0.0) || !(p.eta>0.0 && p.eta<1.0) ||
        !(p.spin_cap>0.0 && p.spin_cap<=0.998))
        throw std::invalid_argument("invalid Cenci warped-disc parameters");
}

inline CenciScales cenci_scales(const SpinState& bh, const Vec3& Jdisc,
                                double Mdisc_kg, const CenciDiscParameters& p) {
    validate_cenci(p);
    bh.validate(p.spin_cap);
    if (!(Mdisc_kg>=0.0) || !std::isfinite(Mdisc_kg))
        throw std::invalid_argument("disc mass must be finite and non-negative");
    const double a=bh.a_star();
    CenciScales s;
    s.signed_spin = (bh.J_kg_m2_s.norm()>0.0 && Jdisc.norm()>0.0 &&
                     dot(bh.spin_axis(),Jdisc.unit())<0.0) ? -a : a;
    if (a<=0.0) return s;
    const double M6=bh.mass_kg/(1.0e6*MSUN_KG);
    const double alpha01=p.alpha/0.1;
    const double eta01=p.eta/0.1;
    const double ratio=p.f_edd/eta01;
    const double Rwarp=952.0*std::pow(p.xi,-4.0/7.0)*
        std::pow(M6,4.0/35.0)*std::pow(ratio,-6.0/35.0)*
        std::pow(a,4.0/7.0);
    const double tauMyr=0.17*std::pow(p.xi,-5.0/7.0)*
        std::pow(alpha01,58.0/35.0)*std::pow(M6,-2.0/35.0)*
        std::pow(ratio,-32.0/35.0)*std::pow(a,5.0/7.0);
    s.warp_radius_rg=Rwarp;
    s.tau_gm_seconds=tauMyr*SECONDS_PER_MYR;
    const double Jbh=bh.J_kg_m2_s.norm();
    if (Jbh>0.0 && Mdisc_kg>0.0) {
        const double alpha01_825=std::pow(alpha01,8.0/25.0);
        const double Mdisc4=Mdisc_kg/(1.0e4*MSUN_KG);
        s.jdisc_over_jbh=2.8*alpha01_825*std::pow(M6,-47.0/25.0)*
            std::pow(Mdisc4,7.0/5.0)*std::pow(ratio,-7.0/25.0)/a;
    }
    return s;
}

inline Vec3 cenci_bardeen_peterson_torque(const SpinState& bh,
                                          const Vec3& Jdisc,
                                          double Mdisc_kg,
                                          const CenciDiscParameters& p) {
    if (bh.J_kg_m2_s.norm()==0.0 || Jdisc.norm()==0.0 || p.f_edd==0.0)
        return {0,0,0};
    const CenciScales s=cenci_scales(bh,Jdisc,Mdisc_kg,p);
    const Vec3 jbh=bh.spin_axis();
    const Vec3 jd=Jdisc.unit();
    const Vec3 bracket=std::sin(PI/7.0)*jd+
                       std::cos(PI/7.0)*cross(jbh,jd);
    // Equation (8) of Cenci et al. (2021).
    return cross(bh.J_kg_m2_s,bracket)*(-1.0/s.tau_gm_seconds);
}

struct CenciStepLedger {
    double dm_rest_kg{0.0};
    double dM_bh_kg{0.0};
    double dM_disc_kg{0.0};
    double radiated_energy_J{0.0};
    double eta_isco{0.0};
    double warp_radius_rg{0.0};
    double tau_gm_seconds{0.0};
    Vec3 dJ_bh_isco{};
    Vec3 dJ_bh_bp{};
    Vec3 dJ_disc_in{};
    Vec3 dJ_disc_out{};
    Vec3 dJ_disc_reaction{};
    double a_before{0.0}, a_after{0.0};
};

inline CenciStepLedger evolve_cenci_step(
    SpinState& bh, Vec3& Jdisc, double& Mdisc_kg,
    double dm_rest_kg, double dm_in_kg, double dm_out_kg,
    const Vec3& dJ_in, const Vec3& dJ_out, double dt_seconds,
    const CenciDiscParameters& p)
{
    validate_cenci(p);
    bh.validate(p.spin_cap);
    if (!(dt_seconds>=0.0) || !std::isfinite(dt_seconds) ||
        !(dm_rest_kg>=0.0) || !(dm_in_kg>=0.0) || !(dm_out_kg>=0.0) ||
        !std::isfinite(dm_rest_kg+dm_in_kg+dm_out_kg))
        throw std::invalid_argument("invalid Cenci timestep or mass flow");
    if (dm_rest_kg > Mdisc_kg+dm_in_kg+1e-12*std::max(1.0,Mdisc_kg+dm_in_kg))
        throw std::domain_error("disc reservoir overdrawn");

    CenciStepLedger out;
    out.a_before=bh.a_star();
    out.dm_rest_kg=dm_rest_kg;
    const Vec3 disc_axis=(Jdisc.norm()>0.0)?Jdisc.unit():
                         (bh.J_kg_m2_s.norm()>0.0?bh.spin_axis():Vec3{0,0,1});
    const double alignment=(bh.J_kg_m2_s.norm()>0.0)?
        dot(bh.spin_axis(),disc_axis):1.0;
    const double signed_a=(alignment>=0.0?1.0:-1.0)*bh.a_star();
    const KerrISCO k=isco(signed_a);
    const double dMbh=k.specific_energy*dm_rest_kg;
    const double dErad=(1.0-k.specific_energy)*dm_rest_kg*C_SI*C_SI;
    const double lambda=k.specific_angular_momentum*G_SI*bh.mass_kg/C_SI;
    const Vec3 acc_axis=(bh.J_kg_m2_s.norm()>0.0)?bh.spin_axis():disc_axis;
    const Vec3 dJisco=acc_axis*(std::copysign(1.0,alignment)*lambda*dm_rest_kg);
    CenciDiscParameters effective=p;
    effective.eta=1.0-k.specific_energy;
    const CenciScales scales=cenci_scales(bh,Jdisc,Mdisc_kg,effective);
    const Vec3 torqueBP=cenci_bardeen_peterson_torque(bh,Jdisc,Mdisc_kg,effective);

    if (std::isfinite(scales.tau_gm_seconds) && scales.tau_gm_seconds>0.0 &&
        dt_seconds/scales.tau_gm_seconds>0.05)
        throw std::domain_error("BP step too large: require dt/tau_gm <= 0.05");

    const Vec3 dJbp=torqueBP*dt_seconds;
    const Vec3 dJbh=dJisco+dJbp;
    SpinState candidate=bh;
    candidate.mass_kg += dMbh;
    candidate.J_kg_m2_s += dJbh;
    candidate.validate(p.spin_cap,1e-9);

    const double newMdisc=Mdisc_kg+dm_in_kg-dm_rest_kg-dm_out_kg;
    if (newMdisc < -1e-12*std::max(1.0,Mdisc_kg+dm_in_kg))
        throw std::domain_error("disc reservoir became negative");
    const Vec3 newJdisc=Jdisc+dJ_in-dJ_out-dJbh;

    out.dM_bh_kg=dMbh;
    out.dM_disc_kg=dm_in_kg-dm_rest_kg-dm_out_kg;
    out.radiated_energy_J=dErad;
    out.eta_isco=1.0-k.specific_energy;
    out.warp_radius_rg=scales.warp_radius_rg;
    out.tau_gm_seconds=scales.tau_gm_seconds;
    out.dJ_bh_isco=dJisco;
    out.dJ_bh_bp=dJbp;
    out.dJ_disc_in=dJ_in;
    out.dJ_disc_out=dJ_out;
    out.dJ_disc_reaction=dJbh*(-1.0);
    out.a_after=candidate.a_star();

    bh=candidate;
    Jdisc=newJdisc;
    Mdisc_kg=std::max(0.0,newMdisc);
    return out;
}
} // namespace abeg
