# Copyright 2026 The WarpX Community
#
# This file is part of WarpX.
#
# License: BSD-3-Clause-LBNL

"""Check the momentum inputs passed to the Gaussian flux sampler.

Inspect the generated species parameters before sampling. A missing scalar
defaults to zero in the C++ reader, so checking particle counts alone would
miss a source that creates the right number of particles at rest.
"""

import pytest

from pywarpx import picmi
from pywarpx.Bucket import Bucket


@pytest.fixture(params=[picmi.AnalyticFluxDistribution, picmi.UniformFluxDistribution])
def flux_inputs(request):
    """Use a named source to check that each key stays scoped to its distribution."""

    def inputs(weighted=True, **kwargs):
        source = request.param(
            flux=1.0e16,
            surface_flux_position=0.0,
            flux_normal_axis="z",
            flux_direction=1,
            gaussian_flux_momentum_distribution=weighted,
            **kwargs,
        )
        layout = picmi.PseudoRandomLayout(n_macroparticles_per_cell=1)
        species = Bucket("electrons")
        source.distribution_initialize_inputs(0, layout, species, None, "dist0")
        return species.argvattrs

    return inputs


def test_gaussian_flux_expressions(flux_inputs):
    """Normalize both the named drift expression and the literal width by c."""
    params = flux_inputs(
        momentum_expressions=[None, None, "2*u0"],
        momentum_spread_expressions=[None, None, "1.e5"],
        u0=1.0e6,
    )
    assert params["dist0.momentum_distribution_type"] == "gaussianflux"
    assert params["dist0.uz_m"] == f"(2*u0)/{picmi.constants.c}"
    assert params["dist0.uz_th"] == f"(1.e5)/{picmi.constants.c}"
    assert "dist0.uz_mean_function(x,y,z)" not in params
    assert "dist0.uz_std_function(x,y,z)" not in params


def test_gaussian_flux_zero_spread(flux_inputs):
    """A cold source still needs the Gaussian sampler's drift parameter."""
    params = flux_inputs(directed_velocity=[0.0, 0.0, 2.0e6])
    assert params["dist0.uz_m"] == 2.0e6 / picmi.constants.c
    assert params["dist0.uz_th"] == 0.0


def test_unweighted_flux_spatial_momentum(flux_inputs):
    """The ordinary momentum parser can evaluate x at the injection point."""
    params = flux_inputs(
        weighted=False, momentum_expressions=[None, None, "1.e5*(1+x)"]
    )
    assert params["dist0.momentum_distribution_type"] == "parse_momentum_function"
    assert "1.e5*(1+x)" in params["dist0.momentum_function_uz(x,y,z)"]


@pytest.mark.parametrize(
    "field", ["momentum_expressions", "momentum_spread_expressions"]
)
def test_gaussian_flux_rejects_spatial_momenta(flux_inputs, field):
    """Even a tangential component must be constant for Gaussian flux injection."""
    with pytest.raises(ValueError, match="position-dependent"):
        flux_inputs(**{field: [None, "1.e5*(1+x)", None]})
