.. _pythonapi_stats:

---------------------------------
:mod:`openmc.stats` -- Statistics
---------------------------------

Univariate Probability Distributions
------------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: myclass.rst

   openmc.stats.Univariate
   openmc.stats.Discrete
   openmc.stats.Uniform
   openmc.stats.PowerLaw
   openmc.stats.Maxwell
   openmc.stats.Watt
   openmc.stats.Tabular
   openmc.stats.Legendre
   openmc.stats.Mixture
   openmc.stats.Normal
   openmc.stats.DecaySpectrum

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: myfunction.rst

   openmc.stats.delta_function
   openmc.stats.fusion_neutron_spectrum
   openmc.stats.muir

Angular Distributions
---------------------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: myclass.rst

   openmc.stats.UnitSphere
   openmc.stats.PolarAzimuthal
   openmc.stats.Isotropic
   openmc.stats.Monodirectional
   openmc.stats.MeshAngular

Spatial Distributions
---------------------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: myclass.rst

   openmc.stats.Spatial
   openmc.stats.CartesianIndependent
   openmc.stats.CylindricalIndependent
   openmc.stats.SphericalIndependent
   openmc.stats.Box
   openmc.stats.Point
   openmc.stats.MeshSpatial
   openmc.stats.PointCloud

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: myfunction.rst

   openmc.stats.spherical_uniform
   openmc.stats.cylindrical_uniform
