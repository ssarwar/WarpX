/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#include "Particles/Collision/BackgroundMCC/BackgroundMCCElasticKinematics.H"
#include "Particles/Collision/BackgroundMCC/BackgroundMCCSpectator.H"
#include "Particles/Collision/BackgroundMCC/BackgroundMCCThermalRotation.H"

#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuLaunch.H>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
    void checkForwardSpectator ()
    {
        // Two angular basis functions exchange all probability between the
        // unchanged and J=0 -> J=2 outcomes over a tiny but nonzero angle.
        // Its cosine rounds to one even in double precision.
        constexpr double deflection = 1e-24;
        amrex::Vector<double> energies{0, 2};
        amrex::Vector<int> offsets{0, 3, 6};
        float const y = static_cast<float>(std::sqrt(.5 * deflection));
        amrex::Vector<float> angles{0, y, 1, 0, y, 1};
        amrex::Vector<float> basis{1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0,
                                    1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0};
        amrex::Vector<float> weights(56, 0);
        weights[12] = weights[28 + 12] = 1;
        weights[17] = weights[28 + 17] = 1;
        amrex::Vector<BackgroundMCCSpectator::Alias> aliases{{1, 0, 0}};
        amrex::Gpu::DeviceVector<double> de(energies.size()), result(2);
        amrex::Gpu::DeviceVector<int> di(offsets.size());
        amrex::Gpu::DeviceVector<float> da(angles.size()), db(basis.size()), dw(weights.size());
        amrex::Gpu::DeviceVector<BackgroundMCCSpectator::Alias> dl(aliases.size());
        auto upload = [] (auto const& host, auto& device) {
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), device.begin());
        };
        upload(energies, de);
        upload(offsets, di);
        upload(angles, da);
        upload(basis, db);
        upload(weights, dw);
        upload(aliases, dl);
        BackgroundMCCSpectator::Executor sampler;
        sampler.m_energies = de.data();
        sampler.m_energy_count = 2;
        sampler.m_maximum_energy = 2;
        sampler.m_angle_offsets = di.data();
        sampler.m_angles = da.data();
        sampler.m_angular_basis = db.data();
        sampler.m_weights = dw.data();
        sampler.m_initial_alias = dl.data();
        sampler.m_population_count = 1;
        sampler.m_state_count = 1;
        auto* output = result.data();
        amrex::ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
            output[0] = sampler.sample(1, 1 - deflection, .5, .5, .5, deflection).m_loss;
            output[1] = sampler.sample(1, 1, .5, .5, .5, 0).m_loss;
        });
        amrex::Vector<double> host(2);
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, result.begin(), result.end(), host.begin());
        AMREX_ALWAYS_ASSERT(host[0] == 6 * .0002477204284695341 && host[1] == 0);
        std::cout << "PASS: spectator outcomes retain sub-ulp forward deflections\n";
    }

    struct Case
    {
        double m_energy, m_loss, m_cosine;
        double m_mass = 28.0134 * 1.66053906660e-27;
        double m_deflection = -1;
    };
    struct Result
    {
        double m_energy_error, m_angle_error, m_outgoing, m_momentum_error;
        bool m_valid;
    };

    // Independent scalar energy-budget solve, with no implementation quadratic.
    // Above the continuation band, the larger physical root lies in [0,E-loss].
    double
    outgoingReference (Case value, double m, double mass)
    {
        double const p = std::sqrt(value.m_energy * (value.m_energy + 2 * m));
        double const final_mass = mass + value.m_loss;
        double lo = 0, hi = value.m_energy - value.m_loss;
        for (int i = 0; i < 100; ++i) {
            double const t = (lo + hi) / 2;
            double const q = std::sqrt(t * (t + 2 * m));
            double const deflection = value.m_deflection >= 0
                ? value.m_deflection : 1 - value.m_cosine;
            double const recoil2 = (p - q) * (p - q) + 2 * p * q * deflection;
            double const recoil =
                recoil2 / (std::sqrt(final_mass * final_mass + recoil2) + final_mass);
            if (t + recoil < value.m_energy - value.m_loss) {
                lo = t;
            } else {
                hi = t;
            }
        }
        return (lo + hi) / 2;
    }
    void
    checkIndependentSampler ()
    {
        using Model = BackgroundMCCThermalRotation;
        constexpr int draws = 8192;
        double const loss = .0014863225708172047;
        amrex::Vector<Model::Alias> ah{{.3, 1, 0}, {1, 1, 1},  {.9, 1, 2},
                                       {.9, 2, 0}, {.9, 2, 1}, {1, 2, 2}};
        amrex::Vector<double> ch{.1, .7, 1, .3, .6, 1};
        amrex::Vector<Model::Cell> sh{{0, 3}, {3, 3}};
        amrex::Vector<Model::Outcome> oh{{-loss, loss}, {0, 0}, {loss, 0}};
        amrex::Vector<amrex::ParticleReal> rh{1, 2};
        amrex::Gpu::DeviceVector<Model::Alias> aliases(ah.size());
        amrex::Gpu::DeviceVector<double> cdf(ch.size());
        amrex::Gpu::DeviceVector<Model::Cell> cells(sh.size());
        amrex::Gpu::DeviceVector<Model::Outcome> outcomes(oh.size());
        amrex::Gpu::DeviceVector<amrex::ParticleReal> rates(rh.size());
        auto upload = [] (auto const &host, auto &device) {
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), device.begin());
        };
        upload(ah, aliases);
        upload(ch, cdf);
        upload(sh, cells);
        upload(oh, outcomes);
        upload(rh, rates);
        Model::Executor executor;
        executor.m_loss_alias = aliases.data();
        executor.m_cdf = cdf.data();
        executor.m_cells = cells.data();
        executor.m_outcomes = outcomes.data();
        executor.m_rates = rates.data();

        amrex::Vector<Case> cases;
        for (double relative : {-1e-8, 2e-11, 1e-10, 1e-8}) {
            for (double cosine : {-1., .3, .8, 1.}) {
                cases.push_back({loss * (1 + relative), loss, cosine});
            }
        }
        amrex::Gpu::DeviceVector<Case> inputs(cases.size());
        upload(cases, inputs);
        amrex::Gpu::DeviceVector<int> samples(draws * cases.size());
        auto const *input = inputs.data();
        auto *output = samples.data();
        amrex::Vector<int> host(samples.size());
        for (bool cumulative : {false, true}) {
            executor.m_cumulative = cumulative;
            amrex::ParallelFor(
                static_cast<int>(samples.size()), [=] AMREX_GPU_DEVICE(int i) noexcept {
                    int const j = i % draws;
                    auto const value = input[i / draws];
                    Model::Executor::Interpolation const state{0, .25, 1.25, value.m_energy};
                    unsigned reversed = 0;
                    for (int bit = 0; bit < 13; ++bit) {
                        reversed = (reversed << 1) | ((unsigned(j) >> bit) & 1u);
                    }
                    // Use Hammersley quadrature for the two independent uniforms.
                    auto const result =
                        executor.sample(state, (j + .5) / draws, (reversed + .5) / draws);
                    output[i] = result.m_loss < 0 ? 0 : result.m_loss == 0 ? 1 : 2;
                });
            amrex::Gpu::copy(amrex::Gpu::deviceToHost, samples.begin(), samples.end(),
                             host.begin());
            for (std::size_t k = 0; k < cases.size(); ++k) {
                bool const allowed = cases[k].m_energy >= cases[k].m_loss;
                double expected[3]{.75 * .1 + .5 * .3, .75 * .6 + .5 * .3,
                                   allowed ? .75 * .3 + .5 * .4 : 0};
                if (!allowed) {
                    expected[1] += .75 * .3 + .5 * .4;
                }
                double const sum = 1.25;
                int count[3]{};
                for (int j = 0; j < draws; ++j) {
                    ++count[host[k * draws + j]];
                }
                for (int j = 0; j < 3; ++j) {
                    if (std::abs(double(count[j]) / draws - expected[j] / sum) > 8. / draws) {
                        std::cerr << "Case " << k << " cumulative=" << cumulative << " label=" << j
                                  << " allowed=" << allowed
                                  << " actual=" << double(count[j]) / draws
                                  << " expected=" << expected[j] / sum << '\n';
                        throw std::runtime_error("Incorrect energy-only threshold or row mixture");
                    }
                }
                if (!allowed && count[2] != 0) {
                    throw std::runtime_error("Sampled a subthreshold rotational excitation");
                }
            }
        }
        std::cout
            << "PASS: independent aliases, strict thresholds and unchanged gain probabilities\n";
    }

    void checkMovingRecoil ()
    {
        constexpr double c = PhysConst::c_v<double>;
        constexpr double qe = PhysConst::q_e_v<double>;
        constexpr double me = PhysConst::m_e_v<double>;
        constexpr double rest = me * c * c / qe;
        amrex::Vector<Case> cases;
        for (double mass : {28.0134 * 1.66053906660e-27, 31.9988 * 1.66053906660e-27}) {
            for (double energy : {.02, 1., 2.5e6, 1e9}) {
                for (double loss : {-.01, 0., .01}) {
                    for (double cosine : {-1., -.3, .3, 1.}) {
                        cases.push_back({energy, loss, cosine, mass, 1 - cosine});
                    }
                }
            }
        }
        amrex::Gpu::DeviceVector<Case> inputs(cases.size());
        amrex::Gpu::DeviceVector<double> errors(cases.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(), inputs.begin());
        auto const* in = inputs.data();
        auto* out = errors.data();
        amrex::ParallelForRNG(
            static_cast<int>(cases.size()),
            [=] AMREX_GPU_DEVICE(int i, amrex::RandomEngine const& rng) noexcept {
                auto const value = in[i];
                // Build a moving-target initial state using the scalar Lorentz
                // transform, then check the full laboratory four-momentum.
                double const vx = 120, vy = -230, vz = 340;
                double const v2 = vx * vx + vy * vy + vz * vz;
                double const gamma = 1 / std::sqrt(1 - v2 / (c * c));
                double const u = c * std::sqrt(value.m_energy * (value.m_energy + 2 * rest)) / rest;
                double const coefficient = gamma * (1 + value.m_energy / rest) +
                                           gamma * gamma / (gamma + 1) * u * vz / (c * c);
                auto const ux = static_cast<amrex::ParticleReal>(coefficient * vx);
                auto const uy = static_cast<amrex::ParticleReal>(coefficient * vy);
                auto const uz = static_cast<amrex::ParticleReal>(u + coefficient * vz);
                amrex::ParticleReal ex, ey, ez, ix, iy, iz;
                bool const valid = BackgroundMCCElasticKinematics::computeRotation(
                    ux, uy, uz, vx, vy, vz, me, value.m_mass, value.m_loss, value.m_cosine, rng, ex,
                    ey, ez, ix, iy, iz, value.m_deflection);
                if (!valid) {
                    out[i] = 1;
                    return;
                }
                double const initial_u2 = double(ux) * ux + double(uy) * uy + double(uz) * uz;
                double const final_u2 = double(ex) * ex + double(ey) * ey + double(ez) * ez;
                double const recoil_u2 = double(ix) * ix + double(iy) * iy + double(iz) * iz;
                double const final_mass = value.m_mass + value.m_loss * qe / (c * c);
                double const before =
                    me * initial_u2 / (qe * (1 + std::sqrt(1 + initial_u2 / (c * c)))) +
                    value.m_mass * gamma * gamma * v2 / (qe * (gamma + 1));
                double const after =
                    me * final_u2 / (qe * (1 + std::sqrt(1 + final_u2 / (c * c)))) +
                    final_mass * recoil_u2 / (qe * (1 + std::sqrt(1 + recoil_u2 / (c * c)))) +
                    value.m_loss;
                double const px =
                    me * (double(ex) - ux) + final_mass * ix - value.m_mass * gamma * vx;
                double const py =
                    me * (double(ey) - uy) + final_mass * iy - value.m_mass * gamma * vy;
                double const pz =
                    me * (double(ez) - uz) + final_mass * iz - value.m_mass * gamma * vz;
                double const momentum_scale =
                    me * std::sqrt(initial_u2) + value.m_mass * gamma * std::sqrt(v2);
                out[i] = amrex::max(std::abs(after - before) / (before + std::abs(value.m_loss)),
                                    std::sqrt(px * px + py * py + pz * pz) / momentum_scale);
            });
        amrex::Vector<double> result(cases.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, errors.begin(), errors.end(), result.begin());
        double const tolerance = sizeof(amrex::ParticleReal) == 4 ? 2e-6 : 1e-10;
        for (double error : result) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                error < tolerance,
                "Moving-target rotational collision did not conserve laboratory four-momentum.");
        }
        std::cout << "PASS: moving-target rotational four-momentum conservation\n";
    }

} // namespace

int
main (int argc, char *argv[])
{
    amrex::Initialize(argc, argv);
    {
        constexpr double c = PhysConst::c_v<double>;
        constexpr double qe = PhysConst::q_e_v<double>;
        constexpr double me = PhysConst::m_e_v<double>;
        constexpr double m = me * c * c / qe;
        amrex::Vector<Case> cases;
        for (double mass : {28.0134 * 1.66053906660e-27, 31.9988 * 1.66053906660e-27}) {
            for (double loss : {.0014863225708172047, .0017828927734694198, .02, .1}) {
                for (double shift :
                     {-1e-5, -1e-8, -1e-12, 0., 1e-12, 1e-8, 1e-5, 2e-5, 3e-5, 1e-4, 1e-2}) {
                    for (double cosine : {-1., -.3, 0., .3, .8, 1.}) {
                        // Compare the actual energy represented by particle precision.
                        amrex::ParticleReal const u = static_cast<amrex::ParticleReal>(
                            c * std::sqrt(loss * (1 + shift) * (loss * (1 + shift) + 2 * m)) / m);
                        double const actual = m * (double(u) * u / (c * c)) /
                                              (std::sqrt(1 + double(u) * u / (c * c)) + 1);
                        cases.push_back({actual, loss, cosine, mass});
                    }
                }
            }
            for (double energy : {0., 1e-12, .01, 1e4, 2.5e6, 1e9}) {
                for (double loss : {-.01, 0.}) {
                    for (double cosine : {-1., 0., 1.}) {
                        cases.push_back({energy, loss, cosine, mass});
                    }
                }
            }
            for (double energy : {.02, 1e4, 2.5e6, 1e9}) {
                for (double loss : {-.01, 0., .01}) {
                    for (double deflection : {1e-24, 1e-16, 1e-8, .1, 1., 2.}) {
                        cases.push_back({energy, loss, 1 - deflection, mass, deflection});
                    }
                }
            }
        }
        amrex::Gpu::DeviceVector<Case> inputs(cases.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(), inputs.begin());
        amrex::Gpu::DeviceVector<Result> outputs(cases.size());
        auto const *in = inputs.data();
        auto *out = outputs.data();
        amrex::ParallelForRNG(
            static_cast<int>(cases.size()),
            [=] AMREX_GPU_DEVICE(int i, amrex::RandomEngine const &engine) noexcept {
                auto const state = in[i];
                auto const u = static_cast<amrex::ParticleReal>(
                    c * std::sqrt(state.m_energy * (state.m_energy + 2 * m)) / m);
                amrex::ParticleReal ex, ey, ez, ix, iy, iz;
                double const target = state.m_mass * c * c / qe;
                bool valid = true;
                if (state.m_loss == 0 && state.m_deflection >= 0) {
                    BackgroundMCCElasticKinematics::compute(
                        0, 0, u, 0, 0, 0, me, state.m_mass, state.m_cosine, engine,
                        ex, ey, ez, ix, iy, iz, state.m_deflection);
                } else {
                    valid = BackgroundMCCElasticKinematics::computeRotation(
                        0, 0, u, 0, 0, 0, me, state.m_mass, state.m_loss, state.m_cosine, engine,
                        ex, ey, ez, ix, iy, iz, state.m_deflection);
                }
                out[i] = {0, 0, 0, 0, valid};
                if (valid) {
                    double const e2 = double(ex) * ex + double(ey) * ey + double(ez) * ez;
                    double const i2 = double(ix) * ix + double(iy) * iy + double(iz) * iz;
                    double const ke = m * e2 / (c * c * (1 + std::sqrt(1 + e2 / (c * c))));
                    double const ki =
                        (target + state.m_loss) * i2 / (c * c * (1 + std::sqrt(1 + i2 / (c * c))));
                    out[i].m_outgoing = ke;
                    double const factor = (target + state.m_loss) / m;
                    double const px = ex + factor * ix, py = ey + factor * iy;
                    double const pz = ez + factor * iz - u;
                    out[i].m_momentum_error = std::sqrt(px * px + py * py + pz * pz) /
                                              amrex::max(double(u) + std::sqrt(e2), 1.0);
                    out[i].m_energy_error =
                        std::abs(ke + ki + state.m_loss - state.m_energy) /
                        amrex::max(state.m_energy + std::abs(state.m_loss), .001);
                    // A scattering angle exists only if both momenta define directions.
                    if (u > 0 && e2 > 0) {
                        out[i].m_angle_error = std::abs(double(ez) / std::sqrt(e2) - state.m_cosine);
                    }
                    if (state.m_deflection > 0 && state.m_deflection < 2) {
                        double const expected = state.m_deflection * (2 - state.m_deflection);
                        out[i].m_angle_error = amrex::max(out[i].m_angle_error,
                            std::abs((double(ex) * ex + double(ey) * ey) / e2 / expected - 1));
                    }
                }
            });
        amrex::Vector<Result> result(cases.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, outputs.begin(), outputs.end(), result.begin());
        double const tolerance = sizeof(amrex::ParticleReal) == 4 ? 2e-6 : 1e-10;
        int restricted = 0, continued = 0;
        for (std::size_t i = 0; i < cases.size(); ++i) {
            auto const value = cases[i];
            double const target = value.m_mass * c * c / qe;
            double const available = value.m_energy - value.m_loss;
            // Avoid classifying the double-precision velocity reconstruction's
            // final ulp as a threshold violation; both neighboring sides are tested.
            if (std::abs(available) > 8 * std::numeric_limits<double>::epsilon() *
                                          std::max(value.m_energy, std::abs(value.m_loss)) &&
                result[i].m_valid != (available >= 0)) {
                throw std::runtime_error("Incorrect nominal rotational threshold");
            }
            restricted += !result[i].m_valid;
            if (!result[i].m_valid) {
                continue;
            }
            bool const continuation =
                value.m_loss > 0 && available <= 2 * m / target * value.m_energy;
            double const expected =
                continuation ? std::max(available, 0.) : outgoingReference(value, m, target);
            double const scale = std::max(value.m_energy + std::abs(value.m_loss), .001);
            double const energy_tolerance = continuation ? 2 * m / target + tolerance : tolerance;
            if (!std::isfinite(result[i].m_outgoing) || result[i].m_outgoing < 0 ||
                std::abs(result[i].m_outgoing - expected) / scale > tolerance ||
                result[i].m_energy_error > energy_tolerance ||
                result[i].m_momentum_error > tolerance || result[i].m_angle_error > tolerance) {
                std::cerr << "E=" << value.m_energy << " loss=" << value.m_loss
                          << " cosine=" << value.m_cosine << " continued=" << continuation
                          << " outgoing=" << result[i].m_outgoing << " expected=" << expected
                          << " energy_error=" << result[i].m_energy_error
                          << " angle_error=" << result[i].m_angle_error << '\n';
                throw std::runtime_error("Independent-angle recoil reference mismatch");
            }
            continued += continuation;
            if (value.m_energy == 2.5e6 && value.m_loss == .01 &&
                value.m_deflection == 1e-24 && value.m_mass == cases.front().m_mass) {
                auto const stored_u = static_cast<amrex::ParticleReal>(
                    c * std::sqrt(value.m_energy * (value.m_energy + 2 * m)) / m);
                double const u2 = double(stored_u) * stored_u;
                double const before = me * u2 / (qe * (1 + std::sqrt(1 + u2 / (c * c))));
                std::cout << "Stored loss for a forward 10 meV transfer at 2.5 MeV: "
                          << before - result[i].m_outgoing << " eV\n";
            }
        }
        if (restricted == 0 || continued == 0) {
            throw std::runtime_error("Threshold test missed forbidden or continuation cases");
        }
        std::cout
            << "PASS: nominal thresholds, independent angles, recoil and bounded continuation\n";
    }
    checkIndependentSampler();
    checkMovingRecoil();
    checkForwardSpectator();
    amrex::Finalize();
}
