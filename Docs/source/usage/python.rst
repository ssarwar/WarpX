.. _usage-picmi:
.. _usage-picmi-run:

Inputs: PICMI Python Script
===========================

This documents on how to use WarpX as a Python script (e.g., ``python3 PICMI_script.py``).

WarpX uses the `PICMI standard <https://github.com/picmi-standard/picmi>`__ for its Python input files.
Complete example input files can be found in :ref:`the examples section <usage-examples>`.

.. tip::

   If you enjoy AI/LLM/agentic workflows, see our :ref:`AI (LLM)-Assisted Input File Design <ai_input_design>` section, too.

In the input file, instances of classes are created defining the various aspects of the simulation.
A variable of type :py:class:`pywarpx.picmi.Simulation` is the central object to which all other options are passed, defining the simulation time, field solver, registered species, etc.

Once the simulation is fully configured, it can be used in one of two modes.
**Interactive** use is the most common and can be :ref:`extended with custom runtime functionality <usage-python-extend>`:

.. tab-set::

   .. tab-item:: Interactive

      :py:meth:`~pywarpx.picmi.Simulation.step`: run directly from Python

   .. tab-item:: Preprocessor

      :py:meth:`~pywarpx.picmi.Simulation.write_input_file`: create an :ref:`inputs file for a WarpX executable <running-cpp-parameters>`

When run directly from Python, one can also extend WarpX with further custom user logic.
See the :ref:`detailed workflow page <usage-python-extend>` on how to extend WarpX from Python.

.. _usage-picmi-parameters:

Simulation and Grid Setup
-------------------------

.. autopydantic_model:: pywarpx.picmi.Simulation
    :inherited-members: BaseModel
    :members: step, add_species, add_fluid_species, add_laser, add_applied_field, add_interaction, add_diagnostic, write_input_file

.. autopydantic_model:: pywarpx.picmi.Cartesian3DGrid
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.Cartesian2DGrid
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.Cartesian1DGrid
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.CylindricalGrid
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.EmbeddedBoundary
    :inherited-members: BaseModel

Field solvers define the updates of electric and magnetic fields.
Any of them is passed as :py:data:`~picmistandard.PICMI_AnySolver` to ``Simulation(solver=...)``.

.. autopydantic_model:: pywarpx.picmi.ElectromagneticSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ElectrostaticSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.HybridPICSolver
    :inherited-members: BaseModel

Object that allows smoothing of fields.

.. autopydantic_model:: pywarpx.picmi.BinomialSmoother
    :inherited-members: BaseModel

Evolve Schemes
--------------

These define the scheme use to evolve the fields and particles.
An instance of one of these would be passed as the `evolve_scheme` into the `Simulation`.

.. autopydantic_model:: pywarpx.picmi.ExplicitEvolveScheme
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ThetaImplicitEMEvolveScheme
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.SemiImplicitEMEvolveScheme
    :inherited-members: BaseModel

There are several support classes use to specify components of the evolve schemes

.. autopydantic_model:: pywarpx.picmi.PicardNonlinearSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.NewtonNonlinearSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.GMRESLinearSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.PETScKSPLinearSolver
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.CurlCurlMLMGPreconditioner
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.JacobiPreconditioner
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.PETScPreconditioner
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.AlgMGPreconditioner
    :inherited-members: BaseModel

Constants
---------

For convenience, the PICMI interface defines the following constants,
which can be used directly inside any PICMI script. The values are in SI units.

- ``picmi.constants.c``: The speed of light in vacuum.
- ``picmi.constants.ep0``: The vacuum permittivity :math:`\epsilon_0`
- ``picmi.constants.mu0``: The vacuum permeability :math:`\mu_0`
- ``picmi.constants.q_e``: The elementary charge (absolute value of the charge of an electron).
- ``picmi.constants.m_e``: The electron mass
- ``picmi.constants.m_p``: The proton mass

Applied fields
--------------

Instances of the classes below need to be passed as :py:data:`~picmistandard.PICMI_AnyAppliedField` to the method `add_applied_field` of the `Simulation` class.

.. autopydantic_model:: pywarpx.picmi.AnalyticInitialField
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ConstantAppliedField
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.AnalyticAppliedField
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.LoadInitialField
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.PlasmaLens
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.Mirror
    :inherited-members: BaseModel

Diagnostics
-----------

.. autopydantic_model:: pywarpx.picmi.ParticleDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ParticleBoundaryScrapingDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.FieldDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.TimeAveragedFieldDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ElectrostaticFieldDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.Checkpoint
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ReducedDiagnostic
    :inherited-members: BaseModel

Lab-frame diagnostics diagnostics are used when running boosted-frame simulations.

.. autopydantic_model:: pywarpx.picmi.LabFrameParticleDiagnostic
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.LabFrameFieldDiagnostic
    :inherited-members: BaseModel

Particles
---------

Species objects are a collection of particles with similar properties.
For instance, background plasma electrons, background plasma ions and an externally injected beam could each be their own particle species.

.. autopydantic_model:: pywarpx.picmi.Species
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.MultiSpecies
    :inherited-members: BaseModel

Fluids use mesh fields and are registered with ``Simulation.add_fluid_species`` without
a particle layout. Their model and parameters are described under
:ref:`running-cpp-parameters-fluids`. The low-level interface exposes
``pywarpx.new_fluid_species(name, **parameters)`` and ``pywarpx.fluids``; its parameter
names are identical to text inputs. Finalizing a simulation clears this registry.

.. autopydantic_model:: pywarpx.picmi.FluidSpecies
    :inherited-members: BaseModel

Particle distributions can be used for to initialize particles in a particle species.
Any of them is passed as :py:data:`~picmistandard.PICMI_AnyDistribution` to ``Species(initial_distribution=...)``.

.. autopydantic_model:: pywarpx.picmi.GaussianBunchDistribution
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.UniformDistribution
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.AnalyticDistribution
    :inherited-members: BaseModel

For a worked example of surface injection with either flux distribution, see
:ref:`usage-picmi-gaussian-flux`.

.. autopydantic_model:: pywarpx.picmi.UniformFluxDistribution
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.AnalyticFluxDistribution
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ParticleListDistribution
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.FromFileDistribution
    :inherited-members: BaseModel

Particle layouts determine how to microscopically place macro particles in a grid cell.
Any of them is passed as :py:data:`~picmistandard.PICMI_AnyLayout` to ``Simulation.add_species``.

.. autopydantic_model:: pywarpx.picmi.GriddedLayout
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.PseudoRandomLayout
    :inherited-members: BaseModel

Other operations related to particles:

.. autopydantic_model:: pywarpx.picmi.CoulombCollisions
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.DSMCCollisions
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.MCCCollisions
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.ProtonImpactIonizationCollisions
    :inherited-members: BaseModel

For complete N2/O2 production process dictionaries, see
:ref:`usage-collision-data` and :ref:`usage-beam-air`.

.. autofunction:: pywarpx.iaa_air.load_iaa_air_processes

.. autopydantic_model:: pywarpx.picmi.FieldIonization
    :inherited-members: BaseModel

.. _usage-picmi-gaussian-flux:

Gaussian flux injection
~~~~~~~~~~~~~~~~~~~~~~~

Use ``gaussian_flux_momentum_distribution=True`` with
:py:class:`~pywarpx.picmi.UniformFluxDistribution` or
:py:class:`~pywarpx.picmi.AnalyticFluxDistribution` to sample particles crossing a surface.
The tangential components follow ordinary Gaussians.
WarpX weights the Gaussian along the surface normal by the outgoing normal momentum.
This favors faster particles, so the mean of the emitted particles generally differs
from the center of the input Gaussian.

This source emits electrons through the plane :math:`z=0.125\,\mathrm{m}` in the positive
:math:`z` direction. The flux is in :math:`\mathrm{m}^{-2}\,\mathrm{s}^{-1}`.
The Gaussian center and standard deviation are proper velocities
:math:`\gamma v_i` in :math:`\mathrm{m}\,\mathrm{s}^{-1}`.

.. code-block:: python

    from pywarpx import picmi

    source = picmi.AnalyticFluxDistribution(
        flux=1.0e16,
        surface_flux_position=0.125,
        flux_normal_axis="z",
        flux_direction=1,
        gaussian_flux_momentum_distribution=True,
        momentum_expressions=[None, None, "2*u0"],
        momentum_spread_expressions=[None, None, "1.e5"],
        u0=1.0e6,
    )
    electrons = picmi.Species(
        name="electrons", particle_type="electron", initial_distribution=source
    )
    layout = picmi.PseudoRandomLayout(n_macroparticles_per_cell=1)

Register the source with ``sim.add_species(electrons, layout=layout)`` on a grid
that contains the plane. Here the Gaussian center is :math:`2.0\times10^6` m/s
and the width is :math:`10^5` m/s. The expected mean normal proper velocity
after weighting is approximately :math:`2.005\times10^6` m/s.
The same source can be specified by replacing the two expression arguments and
``u0`` with ``directed_velocity=[0, 0, 2.0e6]`` and ``rms_velocity=[0, 0, 1.0e5]``.

WarpX resolves the three components in :math:`x, y, z` order.

* Each ``None`` in ``momentum_expressions`` uses the corresponding component of
  ``directed_velocity``. A zero spread preserves the specified drift.
* If all entries of ``momentum_spread_expressions`` are ``None``, WarpX uses
  ``rms_velocity``. Once any spread expression is supplied, the remaining
  ``None`` entries mean zero spread on those axes.

.. important::

   The ``gaussianflux`` sampler reads all six momentum parameters once at initialization.
   Expressions may use numbers and named constants. A reference to a particle coordinate
   (``x``, ``y`` or ``z``) in a mean or spread raises ``ValueError`` during input generation.
   The ``flux`` expression of an analytic source can still vary with position and time.
   Setting ``gaussian_flux_momentum_distribution=False`` permits spatial momentum
   expressions and changes the distribution by removing the normal flux weighting.

Laser Pulses
------------

Laser profiles can be used to initialize laser pulses in the simulation.
Any of them is passed as :py:data:`~picmistandard.PICMI_AnyLaser` to ``Simulation.add_laser``.

.. autopydantic_model:: pywarpx.picmi.GaussianLaser
    :inherited-members: BaseModel

.. autopydantic_model:: pywarpx.picmi.AnalyticLaser
    :inherited-members: BaseModel

Laser injectors control where to initialize laser pulses on the simulation grid.
Any of them is passed as :py:data:`~picmistandard.PICMI_AnyLaserInjection` to ``Simulation.add_laser``.

.. autopydantic_model:: pywarpx.picmi.LaserAntenna
    :inherited-members: BaseModel


Type Aliases
------------

The types of the parameters name the classes that they accept, e.g., :py:data:`~picmistandard.PICMI_AnySolver` for a field solver.
These `type aliases of the PICMI standard <https://picmi.readthedocs.io/en/latest/standard/types.html>`__ accept the WarpX classes of that kind, which derive from the classes of the standard:

.. picmi-kinds::
