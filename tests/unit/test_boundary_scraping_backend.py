# Copyright 2026 The WarpX Community
#
# This file is part of WarpX.
#
# License: BSD-3-Clause-LBNL

import pytest

from pywarpx import picmi


@pytest.mark.parametrize("backend", ["bp", "bp4", "bp5"])
def test_boundary_scraping_adios_backend(backend):
    """Preserve the generic BP extension as well as explicit ADIOS2 versions."""
    diag = picmi.ParticleBoundaryScrapingDiagnostic(
        name="scraped", period=1, warpx_openpmd_backend=backend
    )
    diag.diagnostic_initialize_inputs()
    assert diag._diagnostic.openpmd_backend == backend
