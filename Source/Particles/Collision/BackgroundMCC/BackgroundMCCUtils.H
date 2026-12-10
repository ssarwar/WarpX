/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef WARPX_BACKGROUND_MCC_UTILS_H_
#define WARPX_BACKGROUND_MCC_UTILS_H_

#include "BackgroundMCCKinematics.H"
#include "Utils/WarpXConst.H"

#include <AMReX_REAL.H>
#include <AMReX_Random.H>

#include <cmath>
#include <limits>

namespace BackgroundMCCUtils
{
    /** Resolve rare collision, angular and rotational tails in single-Real builds. */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
    uniformDouble (amrex::RandomEngine const& engine) noexcept
    {
#ifdef BL_USE_FLOAT
#if defined(__SYCL_DEVICE_ONLY__)
        mkl::rng::device::uniform<double> distribution;
        double const draw = mkl::rng::device::generate(distribution, *engine.engine);
        constexpr double almost_one = 1.0 - .5 * std::numeric_limits<double>::epsilon();
        return draw < almost_one ? draw : almost_one;
#else
        // Use the existing AMReX engine with a native double draw, avoiding
        // bounded-integer range rejection in the GPU acceptance path.
        AMREX_IF_ON_DEVICE((
            double draw;
            AMREX_HIP_OR_CUDA(draw = hiprand_uniform_double(engine.rand_state);,
                              draw = curand_uniform_double(engine.rand_state);)
            return draw == 1 ? 0 : draw;
        ))
        AMREX_IF_ON_HOST((
            auto const high = amrex::Random_int(1u << 27, engine);
            auto const low = amrex::Random_int(1u << 26, engine);
            return (double(high) * 67108864.0 + double(low)) * 0x1p-53;
        ))
#endif
#else
        return amrex::Random(engine);
#endif
    }
    /** Physical one-event probability conditional on a majorant attempt.
     *
     * Attempt thinning must use p(nu)/p(nu_max), not nu/nu_max. The latter
     * suppresses physical rates when nu_max*dt is not small, even when nu*dt
     * is well resolved. expm1 retains the small-optical-depth limit.
     */
    template <typename Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
    conditionalEventProbability (Real const local_optical_depth,
                                 Real const attempt_probability) noexcept
    {
        return attempt_probability > Real(0)
                   ? -std::expm1(-local_optical_depth) / attempt_probability
                   : Real(0);
    }

    /** Electron lookup energy (eV) and ordinary speed (m/s) in the sampled
     * neutral's rest frame. The incident velocity is proper, the neutral's is ordinary.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
    getElectronNeutralCollisionParameters (
        BackgroundMCCKinematics::Vector3 incident, BackgroundMCCKinematics::Vector3 const& neutral,
        double electron_mass, double& energy, amrex::ParticleReal& speed) noexcept
    {
        using namespace BackgroundMCCKinematics;
        constexpr double inv_c2 = PhysConst::inv_c2_v<double>;
        double const neutral_speed_sq = dot(neutral, neutral);
        if (neutral_speed_sq > 0) {
            double const gamma = 1.0 / std::sqrt(1.0 - neutral_speed_sq * inv_c2);
            double const boost = gamma * gamma / ((gamma + 1) * PhysConst::c2_v<double>);
            incident = boostToRest(incident, neutral, gamma, boost);
        }
        double const u2 = dot(incident, incident);
        double const gamma = std::sqrt(1.0 + u2 * inv_c2);
        energy = electron_mass * u2 / ((gamma + 1) * PhysConst::q_e_v<double>);
        speed = static_cast<amrex::ParticleReal>(std::sqrt(u2) / gamma);
    }
}

#endif // WARPX_BACKGROUND_MCC_UTILS_H_
