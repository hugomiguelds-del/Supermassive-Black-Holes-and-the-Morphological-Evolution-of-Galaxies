#pragma once
// ABEG Kerr-spin core: standalone C++17 module.
// State variables: BH mass M and spin angular-momentum vector J.
// Dimensionless spin a*=c|J|/(G M^2) is derived, never independently drifted.
// SI units throughout. This module is NOT a complete Cenci et al. warped-disc solver.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace abeg {
constexpr double G_SI = 6.67430e-11;
constexpr double C_SI = 299792458.0;
constexpr double M_SUN_KG = 1.98847e30;
constexpr double PI = 3.1415926535897932384626433832795;

struct Vec3 {
    double x{0.0}, y{0.0}, z{0.0};
    Vec3 operator+(const Vec3& b) const { return {x+b.x,y+b.y,z+b.z}; }
    Vec3 operator-(const Vec3& b) const { return {x-b.x,y-b.y,z-b.z}; }
    Vec3 operator*(double s) const { return {x*s,y*s,z*s}; }
    Vec3 operator/(double s) const { return {x/s,y/s,z/s}; }
    Vec3& operator+=(const Vec3& b) { x+=b.x; y+=b.y; z+=b.z; return *this; }
    double norm2() const { return x*x+y*y+z*z; }
    double norm() const { return std::sqrt(norm2()); }
    Vec3 unit() const {
        const double n=norm();
        if (!(n>0.0) || !std::isfinite(n)) throw std::invalid_argument("zero/non-finite vector");
        return *this/n;
    }
};
inline Vec3 operator*(double s,const Vec3& v){ return v*s; }
inline double dot(const Vec3& a,const Vec3& b){ return a.x*b.x+a.y*b.y+a.z*b.z; }

struct KerrISCO {
    double r_g_units;
    double specific_energy;
    double specific_angular_momentum;
};

inline KerrISCO isco(double signed_a) {
    if (!std::isfinite(signed_a) || std::abs(signed_a)>0.9980000001)
        throw std::invalid_argument("signed Kerr spin must satisfy |a| <= 0.998");
    const double a=signed_a;
    const double z1=1.0+std::cbrt(1.0-a*a)*(std::cbrt(1.0+a)+std::cbrt(1.0-a));
    const double z2=std::sqrt(3.0*a*a+z1*z1);
    const double s=(a>=0.0)?1.0:-1.0;
    const double rad=std::max(0.0,(3.0-z1)*(3.0+z1+2.0*z2));
    const double r=3.0+z2-s*std::sqrt(rad);
    const double root_r=std::sqrt(r);
    const double common=r*r-3.0*r+2.0*a*root_r;
    if (!(common>0.0)) throw std::runtime_error("ISCO expression outside stable domain");
    const double denom=root_r*std::sqrt(common);
    const double energy=(r*r-2.0*r+a*root_r)/(r*std::sqrt(common));
    const double l=(r*r-2.0*a*root_r+a*a)/denom;
    if (!(energy>0.0 && energy<=1.0 && l>0.0))
        throw std::runtime_error("invalid Kerr ISCO result");
    return {r,energy,l};
}

struct SpinState {
    double mass_kg{0.0};
    Vec3 J_kg_m2_s{};
    double a_star() const {
        if (!(mass_kg>0.0) || !std::isfinite(mass_kg))
            throw std::domain_error("BH mass must be positive and finite");
        return C_SI*J_kg_m2_s.norm()/(G_SI*mass_kg*mass_kg);
    }
    Vec3 spin_axis() const { return J_kg_m2_s.unit(); }
    void validate(double cap=0.998, double tol=1e-10) const {
        if (!(mass_kg>0.0) || !std::isfinite(mass_kg))
            throw std::domain_error("BH mass must be positive and finite");
        const double a=a_star();
        if (!std::isfinite(a) || a>cap+tol)
            throw std::domain_error("Kerr spin bound exceeded; reduce timestep or revise torque model");
    }
};

struct StepLedger {
    double rest_mass_accreted_kg{0.0}, bh_mass_gained_kg{0.0}, radiated_energy_J{0.0};
    Vec3 angular_momentum_from_accretion{}, angular_momentum_from_external_torque{};
    Vec3 equal_opposite_angular_momentum_to_disc{};
    double a_before{0.0}, a_after{0.0}, isco_radius_rg{0.0}, radiative_efficiency{0.0};
};

inline StepLedger evolve_spin(SpinState& bh, double dm_rest_kg,
    const Vec3& disc_angular_momentum_axis, const Vec3& torque_on_bh_Nm,
    double dt_seconds, double spin_cap=0.998) {
    bh.validate(spin_cap);
    if (!(dm_rest_kg>=0.0) || !std::isfinite(dm_rest_kg))
        throw std::invalid_argument("accreted rest mass must be finite and non-negative");
    if (!(dt_seconds>=0.0) || !std::isfinite(dt_seconds))
        throw std::invalid_argument("dt must be finite and non-negative");
    if (!std::isfinite(torque_on_bh_Nm.x) || !std::isfinite(torque_on_bh_Nm.y) ||
        !std::isfinite(torque_on_bh_Nm.z))
        throw std::invalid_argument("torque must be finite");
    const Vec3 disc_axis=disc_angular_momentum_axis.unit();
    StepLedger out;
    out.a_before=bh.a_star();
    double signed_a=0.0;
    if (bh.J_kg_m2_s.norm()>0.0) {
        const double alignment=dot(bh.spin_axis(),disc_axis);
        signed_a=(alignment>=0.0?1.0:-1.0)*out.a_before;
    }
    const KerrISCO k=isco(signed_a);
    const double dM_bh=k.specific_energy*dm_rest_kg;
    const double dE=(1.0-k.specific_energy)*dm_rest_kg*C_SI*C_SI;
    const double l_si=k.specific_angular_momentum*G_SI*bh.mass_kg/C_SI;
    const Vec3 dJ_acc=disc_axis*(l_si*dm_rest_kg);
    const Vec3 dJ_torque=torque_on_bh_Nm*dt_seconds;
    SpinState candidate=bh;
    candidate.mass_kg += dM_bh;
    candidate.J_kg_m2_s += dJ_acc+dJ_torque;
    candidate.validate(spin_cap,1e-9);
    out.rest_mass_accreted_kg=dm_rest_kg;
    out.bh_mass_gained_kg=dM_bh;
    out.radiated_energy_J=dE;
    out.angular_momentum_from_accretion=dJ_acc;
    out.angular_momentum_from_external_torque=dJ_torque;
    out.equal_opposite_angular_momentum_to_disc=dJ_torque*(-1.0);
    out.a_after=candidate.a_star();
    out.isco_radius_rg=k.r_g_units;
    out.radiative_efficiency=1.0-k.specific_energy;
    bh=candidate;
    return out;
}
} // namespace abeg
