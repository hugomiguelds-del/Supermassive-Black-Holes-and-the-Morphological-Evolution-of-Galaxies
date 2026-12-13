#pragma once
// Thin bridge between the standalone ABEG Cenci kernel and a GIZMO-like
// particle record. The caller must invoke this at the sink accretion update
// point and must NOT also add the same dm_rest to Sink_Mass a second time.

#include "cenci_warped_disc.hpp"

namespace abeg::gizmo_bridge {

struct CodeUnits {
    double mass_kg_per_code{1.0};
    double angular_momentum_SI_per_code{1.0};
    double time_s_per_code{1.0};
};

struct GasToDiscFlow {
    double dm_rest_code{0.0};
    double dm_in_code{0.0};
    double dm_out_code{0.0};
    Vec3 dJ_in_code{};
    Vec3 dJ_out_code{};
    double dt_code{0.0};
};

template <class ParticleLike>
inline CenciStepLedger advance_particle(
    ParticleLike& p, const GasToDiscFlow& flow,
    const CodeUnits& u, const CenciDiscParameters& params)
{
    if (!(u.mass_kg_per_code>0.0) ||
        !(u.angular_momentum_SI_per_code>0.0) ||
        !(u.time_s_per_code>0.0))
        throw std::invalid_argument("invalid GIZMO unit conversion");

    SpinState bh;
    bh.mass_kg = static_cast<double>(p.Sink_Mass)*u.mass_kg_per_code;
    bh.J_kg_m2_s = Vec3{
        static_cast<double>(p.ABEG_Spin_J[0]),
        static_cast<double>(p.ABEG_Spin_J[1]),
        static_cast<double>(p.ABEG_Spin_J[2])
    }*u.angular_momentum_SI_per_code;

    Vec3 Jdisc{
        static_cast<double>(p.ABEG_Disc_J[0]),
        static_cast<double>(p.ABEG_Disc_J[1]),
        static_cast<double>(p.ABEG_Disc_J[2])
    };
    Jdisc=Jdisc*u.angular_momentum_SI_per_code;
    double Mdisc=static_cast<double>(p.Sink_Mass_Reservoir)*u.mass_kg_per_code;

    const Vec3 dJin=flow.dJ_in_code*u.angular_momentum_SI_per_code;
    const Vec3 dJout=flow.dJ_out_code*u.angular_momentum_SI_per_code;
    const auto ledger=evolve_cenci_step(
        bh,Jdisc,Mdisc,
        flow.dm_rest_code*u.mass_kg_per_code,
        flow.dm_in_code*u.mass_kg_per_code,
        flow.dm_out_code*u.mass_kg_per_code,
        dJin,dJout,
        flow.dt_code*u.time_s_per_code,
        params);

    p.Sink_Mass=bh.mass_kg/u.mass_kg_per_code;
    p.Sink_Mass_Reservoir=Mdisc/u.mass_kg_per_code;
    p.ABEG_Spin_J[0]=bh.J_kg_m2_s.x/u.angular_momentum_SI_per_code;
    p.ABEG_Spin_J[1]=bh.J_kg_m2_s.y/u.angular_momentum_SI_per_code;
    p.ABEG_Spin_J[2]=bh.J_kg_m2_s.z/u.angular_momentum_SI_per_code;
    p.ABEG_Disc_J[0]=Jdisc.x/u.angular_momentum_SI_per_code;
    p.ABEG_Disc_J[1]=Jdisc.y/u.angular_momentum_SI_per_code;
    p.ABEG_Disc_J[2]=Jdisc.z/u.angular_momentum_SI_per_code;
    return ledger;
}

template <class ParticleLike>
inline Vec3 feedback_axis(const ParticleLike& p) {
    return Vec3{
        static_cast<double>(p.ABEG_Spin_J[0]),
        static_cast<double>(p.ABEG_Spin_J[1]),
        static_cast<double>(p.ABEG_Spin_J[2])
    }.unit();
}

} // namespace abeg::gizmo_bridge
