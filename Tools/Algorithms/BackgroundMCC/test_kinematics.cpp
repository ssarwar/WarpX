/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#include "Particles/Collision/BackgroundMCC/BackgroundMCCElasticKinematics.H"
#include "Particles/Collision/BackgroundMCC/BackgroundMCCIonizationKinematics.H"
#include "Particles/Collision/BackgroundMCC/BackgroundMCCUtils.H"

#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuLaunch.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
    struct Case
    {
        double m_energy, m_loss, m_target_mass, m_cosine, m_share;
        int m_kind;
        ScatteringAngleModel m_angle;
    };

    // Independent on-shell kinetic energy, avoiding subtraction of rest energies.
    long double
    kineticEnergy (amrex::ParticleReal const* u, long double mass)
    {
        long double u2 = 0;
        for (int d = 0; d < 3; ++d) {
            u2 += static_cast<long double>(u[d]) * u[d];
        }
        auto const c2 = static_cast<long double>(PhysConst::c2_v<double>);
        return mass * u2 / ((std::sqrt(1 + u2 / c2) + 1) * PhysConst::q_e_v<double>);
    }
    void checkNeutralFrame ()
    {
        // Collinear boosts subtract rapidities exactly. Include a co-moving pair,
        // opposing velocities and a relativistic electron on a moving molecule.
        constexpr int count = 5;
        amrex::GpuArray<double, count> const electron{0.0, 1.e-6, 8.e-7, 1.0, 8.0};
        amrex::GpuArray<double, count> const neutral{0.0, 1.e-6, -2.e-6, 0.0, 3.e-6};
        amrex::Gpu::DeviceVector<double> result(2 * count);
        auto* values = result.data();
        amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE (int i) noexcept {
            constexpr double c = PhysConst::c_v<double>;
            amrex::ParticleReal speed;
            BackgroundMCCUtils::getElectronNeutralCollisionParameters(
                {0, 0, c * std::sinh(electron[i])}, {0, 0, c * std::tanh(neutral[i])},
                PhysConst::m_e_v<double>, values[2*i], speed);
            values[2*i+1] = speed;
        });
        amrex::Vector<double> host(result.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, result.begin(), result.end(), host.begin());
        constexpr double rest = PhysConst::m_e_v<double> * PhysConst::c2_v<double>
                                / PhysConst::q_e_v<double>;
        for (int i = 0; i < count; ++i) {
            double const rapidity = electron[i] - neutral[i];
            double const energy = 2 * rest * std::pow(std::sinh(rapidity / 2), 2);
            double const speed = PhysConst::c_v<double> * std::abs(std::tanh(rapidity));
            AMREX_ALWAYS_ASSERT(std::abs(host[2*i] - energy) < 1.e-24 + 2.e-13 * energy);
            AMREX_ALWAYS_ASSERT(std::abs(host[2*i+1] - speed) < 1.e-10 +
                8 * std::numeric_limits<amrex::ParticleReal>::epsilon() * speed);
        }
    }

    void checkSuperelasticAtRest ()
    {
        constexpr int count = 16384;
        constexpr double me = PhysConst::m_e_v<double>;
        constexpr double mass = 28.0134 * PhysConst::m_u_v<double>;
        constexpr double release = 0.005;
        amrex::Gpu::DeviceVector<amrex::ParticleReal> result(3 * count);
        auto* values = result.data();
        amrex::ParallelForRNG(count, [=] AMREX_GPU_DEVICE
            (int i, amrex::RandomEngine const& engine) noexcept {
                amrex::ParticleReal nx, ny, nz;
                // Fix the conditional table angle. An electron at rest has no incident axis.
                bool const valid = BackgroundMCCElasticKinematics::computeRotation(
                    0, 0, 0, 0, 0, 0, me, mass, -release, 1, engine,
                    values[3*i], values[3*i+1], values[3*i+2], nx, ny, nz, 0);
                if (!valid) { values[3*i] = std::numeric_limits<amrex::ParticleReal>::quiet_NaN(); }
            });
        amrex::Vector<amrex::ParticleReal> host(result.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, result.begin(), result.end(), host.begin());
        // Two-body decay of a system initially at rest, with final target mass M-Q/c².
        double const mass_loss = release * PhysConst::q_e_v<double> / PhysConst::c2_v<double>;
        double const exact = release * (mass - 0.5 * mass_loss) / (mass + me);
        double first = 0, second = 0;
        for (int i = 0; i < count; ++i) {
            auto const* u = host.data() + 3*i;
            AMREX_ALWAYS_ASSERT(std::abs(kineticEnergy(u, me) - exact) <
                16 * std::numeric_limits<amrex::ParticleReal>::epsilon() * exact);
            double const mu = u[2] / std::hypot(double(u[0]), double(u[1]), double(u[2]));
            first += mu;
            second += mu * mu;
        }
        // Uniform cos(theta) on [-1,1], with eight standard errors for each moment.
        AMREX_ALWAYS_ASSERT(std::abs(first / count) < 8 * std::sqrt(1.0 / (3 * count)));
        AMREX_ALWAYS_ASSERT(std::abs(second / count - 1.0/3) < 8 * std::sqrt(4.0 / (45 * count)));
    }
} // namespace

int
main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        checkNeutralFrame();
        checkSuperelasticAtRest();
        constexpr double me = PhysConst::m_e_v<double>;
        constexpr double c2 = PhysConst::c2_v<double>;
        constexpr double qe = PhysConst::q_e_v<double>;
        amrex::Vector<Case> cases;
        for (auto const mass_number : {28.0134, 31.9988}) {
            auto const mass = mass_number * PhysConst::m_u_v<double>;
            auto const rest = mass * c2 / qe;
            for (auto const loss : {0.0, 8.0, 15.0}) {
                auto const threshold = loss * (1 + me / mass) + loss * loss / (2 * rest);
                for (auto const excess : {1.e-10, 1.e-8, 1.e-5, 1.0, 1.e3, 1.e9}) {
                    for (auto const cosine : {-1.0, -.5, 0.0, .5, 1.0}) {
                        cases.push_back({threshold + excess, loss, mass, cosine, 0,
                                         loss == 0 ? 0 : 1, ScatteringAngleModel::IAA});
                    }
                }
            }
            for (auto const excess : {.001, .1, 1., 100., 1.e6, 1.e9, 1.e11}) {
                for (auto const share : {0., 1.e-8, .01, .25, .5}) {
                    for (auto const angle :
                         {ScatteringAngleModel::IAA, ScatteringAngleModel::Forward,
                          ScatteringAngleModel::Backward, ScatteringAngleModel::Isotropic}) {
                        cases.push_back({15.59 + excess, 15.59, mass - me, 0, share, 2, angle});
                    }
                }
            }
            // Above a shell binding, but below its recoil-shifted threshold,
            // no three-product state exists. The source must remain unchanged.
            for (auto const energy : {15.0, 15.59, 15.5902}) {
                cases.push_back(
                    {energy, 15.59, mass - me, 0, .5, 3, ScatteringAngleModel::Backward});
            }
        }
        amrex::Gpu::DeviceVector<Case> device_cases(cases.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                         device_cases.begin());
        amrex::Gpu::DeviceVector<amrex::ParticleReal> device_results(12 * cases.size());
        auto const* inputs = device_cases.data();
        auto* results = device_results.data();
        amrex::ParallelForRNG(
            static_cast<int>(cases.size()),
            [=] AMREX_GPU_DEVICE(int i, amrex::RandomEngine const& engine) noexcept {
                auto const state = inputs[i];
                auto* r = results + 12 * i;
                r[0] = 0;
                r[1] = 0;
                r[2] = static_cast<amrex::ParticleReal>(
                    BackgroundMCCKinematics::properSpeedFromKineticEnergy(state.m_energy, me));
                for (int d = 3; d < 12; ++d) {
                    r[d] = 0;
                }
                if (state.m_kind == 0) {
                    BackgroundMCCElasticKinematics::compute(
                        r[0], r[1], r[2], 0, 0, 0, me, state.m_target_mass, state.m_cosine, engine,
                        r[3], r[4], r[5], r[9], r[10], r[11]);
                } else if (state.m_kind == 1) {
                    BackgroundMCCElasticKinematics::computeExcitation(
                        r[0], r[1], r[2], 0, 0, 0, me, state.m_target_mass,
                        static_cast<amrex::ParticleReal>(state.m_loss), state.m_cosine, engine,
                        r[3], r[4], r[5], r[9], r[10], r[11]);
                } else {
                    auto const accepted = BackgroundMCCIonizationKinematics::compute(
                        r[0], r[1], r[2], 0, 0, 0, me, state.m_target_mass,
                        static_cast<amrex::ParticleReal>(state.m_loss),
                        static_cast<amrex::ParticleReal>(state.m_share), state.m_angle, engine,
                        r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[10], r[11]);
                    if (state.m_kind == 3) {
                        r[6] = accepted ? 1 : 0;
                    } else if (!accepted) {
                        r[3] = std::numeric_limits<amrex::ParticleReal>::quiet_NaN();
                    }
                }
            });
        amrex::Vector<amrex::ParticleReal> host(device_results.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, device_results.begin(), device_results.end(),
                         host.begin());
        std::array<double, 3> max_errors{};
        int failures = 0;
        auto const tolerance = 512 * std::numeric_limits<amrex::ParticleReal>::epsilon();
        for (std::size_t i = 0; i < cases.size(); ++i) {
            auto const& state = cases[i];
            auto const* r = host.data() + 12 * i;
            if (state.m_kind == 3) {
                for (int d = 3; d < 12; ++d) {
                    if (r[d] != 0) {
                        throw std::runtime_error("Inadmissible ionization changed outputs");
                    }
                }
                continue;
            }
            auto const mass =
                state.m_target_mass + (state.m_kind == 1 ? state.m_loss * qe / c2 : 0);
            auto const initial = kineticEnergy(r, me);
            auto const final = kineticEnergy(r + 3, me) + kineticEnergy(r + 6, me) +
                               kineticEnergy(r + 9, mass) + state.m_loss;
            auto const error = static_cast<double>(std::abs(final - initial) / initial);
            max_errors[state.m_kind] = std::max(max_errors[state.m_kind], error);
            bool valid = std::isfinite(error) && error < tolerance;
            for (int d = 0; d < 3; ++d) {
                auto const residual = me * (r[d] - r[3 + d] - r[6 + d]) - mass * r[9 + d];
                valid = valid && std::abs(residual) < tolerance * me * r[2];
            }
            if (!valid) {
                if (failures < 12 || state.m_kind == 2) {
                    std::cout << "Failed kind=" << state.m_kind << " E=" << state.m_energy
                              << " loss=" << state.m_loss << " mu=" << state.m_cosine
                              << " share=" << state.m_share << " angle=" << int(state.m_angle)
                              << " relative energy error=" << error << '\n';
                }
                ++failures;
            }
        }
        std::cout << "Elastic/excitation/ionization maximum relative energy errors: "
                  << max_errors[0] << ' ' << max_errors[1] << ' ' << max_errors[2] << '\n';
        if (failures != 0) {
            throw std::runtime_error(std::to_string(failures) + " MCC conservation checks failed");
        }
    }
    amrex::Finalize();
}
