----------------------------------------------------------
:mod:`openmc.mgxs` -- Multi-Group Cross Section Generation
----------------------------------------------------------

Energy Groups
-------------

Module Variables
++++++++++++++++

.. autodata:: openmc.mgxs.GROUP_STRUCTURES
    :annotation:

Functions 
+++++++++

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myfunction.rst

    openmc.mgxs.convert_flux_groups
    openmc.mgxs.build_fine_group_structure

Classes
+++++++

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclass.rst

    openmc.mgxs.EnergyGroups

Multi-group Cross Sections
--------------------------

.. autodata:: openmc.mgxs.MGXS_TYPES

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclassinherit.rst

    openmc.mgxs.MGXS
    openmc.mgxs.MatrixMGXS
    openmc.mgxs.AbsorptionXS
    openmc.mgxs.CaptureXS
    openmc.mgxs.Chi
    openmc.mgxs.Current
    openmc.mgxs.DiffusionCoefficient
    openmc.mgxs.FissionXS
    openmc.mgxs.InverseVelocity
    openmc.mgxs.KappaFissionXS
    openmc.mgxs.MultiplicityMatrixXS
    openmc.mgxs.NuFissionMatrixXS
    openmc.mgxs.PhotonTransferMatrixXS
    openmc.mgxs.ReducedAbsorptionXS
    openmc.mgxs.ScatterXS
    openmc.mgxs.ScatterMatrixXS
    openmc.mgxs.ScatterProbabilityMatrix
    openmc.mgxs.TotalXS
    openmc.mgxs.TransportXS
    openmc.mgxs.ArbitraryXS
    openmc.mgxs.ArbitraryMatrixXS
    openmc.mgxs.MeshSurfaceMGXS

Multi-delayed-group Cross Sections
----------------------------------

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclassinherit.rst

    openmc.mgxs.MDGXS
    openmc.mgxs.MatrixMDGXS
    openmc.mgxs.ChiDelayed
    openmc.mgxs.DelayedNuFissionXS
    openmc.mgxs.DelayedNuFissionMatrixXS
    openmc.mgxs.Beta
    openmc.mgxs.DecayRate

Multi-group Cross Section Libraries
-----------------------------------

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclass.rst

    openmc.mgxs.Library
