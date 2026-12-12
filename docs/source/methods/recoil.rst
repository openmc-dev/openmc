.. _methods_recoil:

=================
Recoil Production
=================

.. currentmodule:: openmc

When :attr:`Settings.recoil_production` is enabled, supported
continuous-energy neutron reactions create the residual nucleus left by the
reaction, and optionally the light ions it emits (protons, deuterons, tritons,
helions, and alpha particles), as secondary particles. A
:class:`ParticleProductionFilter` scores their production by species and
energy, giving primary knock-on atom (PKA) and gas-production spectra. The
secondary particles are not transported; OpenMC removes them from the
secondary bank once they have been scored.

--------------------
Kinematic Framework
--------------------

Conservation of momentum
------------------------

For a neutron incident on a stationary target nucleus, momentum conservation
gives the momentum of the residual nucleus in terms of the momenta of the other
emitted particles:

.. math::
    :label: recoil-momentum

    \mathbf{p}_R = \mathbf{p}_{n,\mathrm{in}} - \sum_i \mathbf{p}_i ,

where :math:`\mathbf{p}_{n,\mathrm{in}}` is the incident neutron momentum and
:math:`\mathbf{p}_i` is the momentum of emitted particle :math:`i`. Target
thermal motion in elastic scattering is discussed in
:ref:`methods_recoil_elastic`. Relativistic effects are ignored, so the recoil
energy is

.. math::
    :label: recoil-energy

    E_R = \frac{|\mathbf{p}_R|^2}{2M_R},

where :math:`M_R` is the ground-state nuclear mass of the residual. Conservation
of charge and nucleon number identifies the residual nuclide.

Reconstruction procedure
------------------------

Applying :eq:`recoil-momentum` requires the momenta of all other particles
emitted in the event. For each neutron collision, OpenMC:

1. Selects the reaction and samples the emitted particles whose distributions
   are given in the processed data: the outgoing neutron used for transport,
   any additional neutrons in reactions that emit several, and photons;
2. Constructs the emitted light ions, whose distributions are absent from the
   processed data;
3. Determines the residual momentum and energy from :eq:`recoil-momentum` and
   :eq:`recoil-energy`; and
4. Creates the residual and any emitted light ions as secondary particles.

Enabling recoil production leaves the treatment of transported neutrons
unchanged. For a reaction that emits several neutrons, such as (n,2n), OpenMC's
transport treatment banks copies of the sampled neutron with the same energy
and direction to reproduce the evaluated multiplicity, or scales its weight
when the yield is not an integer. Using these identical copies in
:eq:`recoil-momentum` would give residual momenta with unphysical correlations
and, in some events, more kinetic energy than the reaction releases. The recoil
reconstruction therefore samples each additional neutron independently from
the same distribution.

Photon momentum is much smaller than that of a neutron or light ion with
comparable kinetic energy, so OpenMC neglects it except in radiative capture,
where photons are the only emitted particles. The additional neutrons and
capture photons sampled for the reconstruction are subject to the energy
budget described below and are not transported.

Energy budget
-------------

Because OpenMC constructs the products one at a time, each product must leave
enough energy for those that follow. Number the emitted particles
:math:`i=1,\dots,N` in the order in which they are constructed, and call the
system that remains after the first :math:`i` have been emitted *state*
:math:`i`. State :math:`i` has momentum
:math:`\mathbf{P}_i=\mathbf{p}_{n,\mathrm{in}}-\sum_{j=1}^{i}\mathbf{p}_j` and
mass :math:`M_i=M_R+\sum_{j=i+1}^{N}m_j`, the sum of the ground-state masses of
the products it still contains. State 0 is the system before any emission; its
mass :math:`M_0` is the sum of the masses of all final products, because the
rest-mass difference between the initial and final particles enters through the
energy release :math:`Q`. State :math:`N` is the residual. The internal energy
of state :math:`i`, the energy available in its rest frame for the relative
motion of its products and for excitation, is

.. math::
    :label: recoil-budget

    U_i = E_{\mathrm{in}} + Q - \sum_{j=1}^{i}E_j
          - \frac{|\mathbf{P}_i|^2}{2M_i} ,

where :math:`E_{\mathrm{in}}` is the incident neutron energy, :math:`E_j` is
the laboratory kinetic energy of emitted particle :math:`j`, and :math:`Q` is
the energy released by the reaction (:ref:`methods_recoil_q`). The initial
internal energy is

.. math::
    :label: recoil-u0

    U_0 = E_{\mathrm{in}} + Q - \frac{|\mathbf{p}_{n,\mathrm{in}}|^2}{2M_0} .

OpenMC requires :math:`U_i\ge0` after every emission, so that the completed
final state assigns no more kinetic energy than the reaction provides. The
transported neutron is sampled first. In elastic and inelastic scattering, it
is the only emitted particle, the residual is its momentum complement, and the
constraint is not checked, so the transported neutron is never altered. In
other reactions, if the transported neutron already makes :math:`U_1` negative,
OpenMC creates no residual for the event. An additional neutron that makes
:math:`U_i` negative is resampled (:ref:`methods_recoil_multiparticle`), and
capture photons are rescaled so that the energy balance closes exactly
(:ref:`methods_recoil_capture`).

Light-ion emission
------------------

Light ions have no distributions in the processed data, so OpenMC constructs
each one in the rest frame of the emitting state with an energy that satisfies
the constraint. When particle :math:`i+1` is a light ion, state :math:`i`
splits into the ion and state :math:`i+1`, with :math:`M_i=m_{i+1}+M_{i+1}`. In
the rest frame of state :math:`i` (denoted by the superscript "cm"), the two
carry equal and opposite momenta, so energy conservation divides :math:`U_i`
among their kinetic energies and the internal energy of state :math:`i+1`:

.. math::
    :label: recoil-cm-balance

    U_i = E_{i+1}^{\mathrm{cm}} + \frac{m_{i+1}}{M_{i+1}}E_{i+1}^{\mathrm{cm}}
          + U_{i+1} .

Setting :math:`U_{i+1}=0` gives the largest allowed ion energy,

.. math::
    :label: recoil-max-energy

    E_{\max}^{\mathrm{cm}} = U_i\,\frac{M_{i+1}}{M_i} .

OpenMC samples :math:`E_{i+1}^{\mathrm{cm}}\le E_{\max}^{\mathrm{cm}}`, either
from the light-ion surrogate (:ref:`methods_recoil_light_ions`) or, for a
two-body channel, by setting :math:`E_{i+1}^{\mathrm{cm}}=E_{\max}^{\mathrm{cm}}`.
Solving :eq:`recoil-cm-balance` then gives the internal energy of the next
state,

.. math::

    U_{i+1} = U_i - E_{i+1}^{\mathrm{cm}}\,\frac{M_i}{M_{i+1}} .

The ion momentum is transformed to the laboratory frame with a Galilean boost
by the velocity of state :math:`i`,

.. math::
    :label: recoil-boost

    \mathbf{p}_{i+1} = m_{i+1}\frac{\mathbf{P}_i}{M_i}
                       + \mathbf{p}_{i+1}^{\mathrm{cm}} ,

which gives :math:`\mathbf{P}_{i+1}=\mathbf{P}_i-\mathbf{p}_{i+1}` for the next
emission. After the last emission, :eq:`recoil-budget` becomes

.. math::
    :label: recoil-excitation

    E_x = U_N = E_{\mathrm{in}} + Q - \sum_{i=1}^{N} E_i - E_R .

The energy :math:`E_x` is the part of the reaction energy not carried as
kinetic energy by any product. It is used only for bookkeeping; OpenMC creates
no excited secondary and simulates no later decay. For an exact two-body
channel, :math:`E_x=0` apart from roundoff.

.. _methods_recoil_q:

Reaction energy release
-----------------------

ENDF File 3 supplies two evaluated Q values: the mass-difference value
:math:`Q_M` and the reaction value :math:`Q_I`, which also accounts for the
excitation of a specified residual level [ENDF102]_. OpenMC reads
:math:`Q_M`, the excitation energy :math:`E_T^*` of a metastable target, and
the residual-breakup flag LR from the optional HDF5 attributes
``q_mass_difference``, ``excitation_energy``, and ``breakup_flag``. For a
metastable target, evaluated :math:`Q_M` values include :math:`E_T^*`,
following the convention described by Brown et al. [Fete2006]_, and OpenMC
uses them as given.

OpenMC selects :math:`Q` according to the reaction type:

- Elastic scattering uses :math:`Q=0`, because the target remains in its
  initial state.
- Named discrete levels whose residual remains intact, namely the inelastic
  levels (MT=51--90) and the charged-particle levels (MT=600--848, excluding
  the continuum reactions MT=649, 699, 749, and 799), use :math:`Q_I`, which
  already includes the target and residual excitations.
- All other supported reactions use evaluated :math:`Q_M` when it is
  available. Otherwise, OpenMC computes a mass-derived Q value from the
  ground-state masses of the target and final products and adds
  :math:`E_T^*` (zero if the attribute is absent). These reactions include
  continuum inelastic scattering (MT=91), the continuum charged-particle
  reactions (MT=649, 699, 749, 799, and 849), the summed charged-particle
  reactions (MT=103--107), radiative capture (MT=102), multiparticle reactions
  such as (n,2n), (n,np), and (n,n\ :math:`\alpha`), and inelastic levels
  whose residual breaks up, for which :math:`Q_I` describes only the formation
  of the excited intermediate nucleus.

For a discrete level, :math:`Q_I` should not exceed the energy available for a
ground-state residual. If it does by more than 1 eV when :math:`Q_M` is
present, or by more than 0.25 MeV when :math:`Q` is mass-derived, OpenMC
disables recoil production for that reaction with a warning. A smaller excess
is treated as rounding, and the available value is used. For a continuum
charged-particle reaction, the residual must be left above the last discrete
level, so OpenMC reserves the minimum residual excitation
:math:`E_{R,\min}^*=Q_M-Q_I` when sampling the emitted ion
(:ref:`methods_recoil_light_ions`). This requires :math:`Q_M`; without it,
:math:`E_{R,\min}^*=0`.

------------------------------
Reaction-Specific Treatments
------------------------------

The framework above determines the residual once the momenta of all other
emitted particles are known. How those momenta are obtained depends on what
the processed data provide. Reactions not covered below produce no residual or
light-ion secondaries.

.. _methods_recoil_elastic:

Elastic scattering
------------------

For elastic scattering, the sampled outgoing neutron momentum
:math:`\mathbf{p}_{n,\mathrm{out}}` defines the momentum transfer
:math:`\mathbf{q}=\mathbf{p}_{n,\mathrm{in}}-\mathbf{p}_{n,\mathrm{out}}`.
OpenMC assigns the recoiling target the direction of :math:`\mathbf{q}` and the
energy

.. math::
    :label: recoil-elastic

    E_R = \frac{|\mathbf{q}|^2}{2M_T} ,

which is the final kinetic energy of a target initially at rest. The target
mass :math:`M_T` is the atomic weight ratio times the neutron mass, consistent
with the processed outgoing-neutron kinematics. When OpenMC samples target
motion in its free-gas and resonance-scattering treatments, the motion affects
:math:`\mathbf{q}` through the sampled outgoing neutron, and the moving
nucleus's final laboratory energy differs from :eq:`recoil-elastic`. OpenMC
still reports :eq:`recoil-elastic`, the momentum-transfer energy conventionally
used in PKA and displacement models. Target motion is sampled only at low
neutron energies, where elastic recoils fall below typical displacement
thresholds.

Inelastic scattering
--------------------

For discrete inelastic levels (MT=51--90) with an intact residual, the sampled
outgoing neutron and :eq:`recoil-momentum` determine the residual momentum; the
momentum of later de-excitation photons is neglected. Continuum inelastic
scattering (MT=91) uses the same momentum complement, with the unresolved
residual excitation varying from event to event. The reconstruction is exact
relative to the processed neutron distribution.

An excited residual can decay by emitting a nuclear particle, which the ENDF LR
flag identifies [ENDF102]_. An absent flag, LR=0, or photon-only decay (LR=31)
uses the intact-residual treatment above. OpenMC supports breakup into one
light ion and a daughter nucleus, indicated by LR=22, 28, 32, 33, and 34 for
alpha, proton, deuteron, triton, and helion emission; for example, inelastic
levels of :math:`^7`\ Li that decay to a triton and an alpha particle have
LR=33. The treatment applies to MT=51--91 and requires that the outgoing neutron
be the only other product, so it is not applied when the processed reaction
also lists photons. Breakup into more than one light ion, such as the decay of
excited :math:`^{12}`\ C into three alpha particles, is not supported, nor is
breakup indicated for reactions other than inelastic scattering. For these,
OpenMC issues an initialization warning and creates no secondaries for the
reaction.

For a supported breakup, the sampled neutron is the first emitted particle, so
the ion pair is state 1, and the light ion is constructed as a two-body
emission from it using the energy release of the complete reaction. Because LR
identifies the emitted particle but not the daughter excitation or the
correlated breakup directions, both daughters are assumed to be in their ground
states, so the ion receives :math:`E_{\max}^{\mathrm{cm}}` from
:eq:`recoil-max-energy`, and the ion direction is sampled isotropically in the
rest frame of the pair. If :math:`U_1<0`, OpenMC creates no secondaries for the
event. Breakup is constructed only with the default ``'statistical'``
light-ion model.

Discrete charged-particle levels and other two-body channels
------------------------------------------------------------

The processed data contain no distributions for the light ions emitted in
discrete charged-particle levels, but two-body kinematics fixes the ion energy.
The MT ranges 600--648, 650--698, 700--748, 750--798, and 800--848 identify the
emission of a proton, deuteron, triton, helion, or alpha particle that leaves
the residual in a named level. With :math:`Q=Q_I`, the ion is the only emitted
particle and receives :math:`E_1^{\mathrm{cm}}=U_0M_1/M_0`, so the two products
exhaust the available energy. Kinematics does not determine the emission
direction, so OpenMC samples it isotropically in the center-of-mass frame and
applies :eq:`recoil-boost`.

A summed charged-particle reaction (MT=103--107) or multi-particle channel can
also leave the residual in a single final state. Light nuclei with no bound or
:math:`\gamma`-decaying excited states---:math:`^1`\ H, :math:`^2`\ H,
:math:`^3`\ H, :math:`^3`\ He, :math:`^4`\ He, :math:`^6`\ He, :math:`^8`\ He,
and :math:`^9`\ Be [Tilley1987]_ [Tilley1992]_ [Tilley2002]_
[Tilley2004]_---must remain in their ground state whenever the residual stays
intact (for example, :math:`^3`\ He(n,p)\ :math:`^3`\ H,
:math:`^6`\ Li(n,t)\ :math:`^4`\ He, :math:`^{12}`\ C(n,\ :math:`\alpha`)\
:math:`^9`\ Be, and :math:`^6`\ Li(n,nd)\ :math:`^4`\ He). OpenMC applies the
same two-body endpoint to the final emitted ion of any non-continuum channel
that leaves one of these residuals, provided that the processed reaction
contains no photon products and no residual breakup is indicated.

.. _methods_recoil_multiparticle:

Multiple-neutron and mixed-particle emission
--------------------------------------------

Reactions such as (n,2n), (n,3n), (n,np), and (n,n\ :math:`\alpha`) emit
several particles. Processed data supply a single-neutron marginal distribution
and a multiplicity, without a joint distribution for the neutrons of one event.
The transported neutron is left unchanged, and each additional neutron is
sampled independently from the same marginal. A sample is accepted only if
:math:`U_i` from :eq:`recoil-budget` remains nonnegative; otherwise the neutron
is resampled, up to a limited number of attempts. Any light ions are then
emitted sequentially in the rest frame of the remaining system using the
surrogate. Their order is randomized so that no ion systematically receives a
larger share of the budget.

If the transported neutron already makes :math:`U_1` negative, or no acceptable
additional neutron is found, OpenMC creates no residual for the event, because
it never creates a residual whose identity assumes an emitted neutron that is
missing from its momentum balance. Residual production is therefore slightly
lower than the reaction rate. For (n,2n) on medium-mass nuclides at 14--20 MeV,
0.1--2% of events create no residual, almost always because the transported
neutron alone exhausts the energy budget.

.. _methods_recoil_capture:

Radiative capture
-----------------

For radiative capture, the emitted particles in :eq:`recoil-momentum` are
photons, each with momentum of magnitude :math:`E_\gamma/c`. The processed data
provide inclusive photon yields and energy-angle distributions, generally
without an event-by-event sequence of transitions. OpenMC rounds each photon
product's yield :math:`y` stochastically to :math:`\lfloor y\rfloor` or
:math:`\lfloor y\rfloor+1`, with probability equal to the fractional part of
:math:`y`, and samples the photon energies and directions independently. The
sampled photons generally do not conserve energy, so OpenMC multiplies all
photon energies and momenta by a common factor :math:`\lambda` chosen to leave
no unassigned energy. With :math:`S` and :math:`\mathbf{P}_\gamma` the total
energy and momentum of the unscaled photons, setting :math:`E_x=0` in
:eq:`recoil-excitation` gives

.. math::
    :label: recoil-capture

    E_{\mathrm{in}} + Q - \lambda S
    - \frac{|\mathbf{p}_{n,\mathrm{in}}-\lambda\mathbf{P}_\gamma|^2}{2M_R} = 0 ,

a quadratic in :math:`\lambda` that is solved in a numerically stable form. The
scaling preserves the sampled multiplicity and directions. When no photon is
sampled, the residual receives the incident momentum. The reconstruction
photons are sampled separately from any photons created for transport. For a
single photon, the construction is the exact two-body solution; for several
photons, the result depends on the assumed independence, because the sampled
photons lack the correlations of a physical de-excitation cascade.

.. _methods_recoil_absorption:

Absorption reactions
--------------------

Which absorption reaction occurred is not otherwise needed for neutron
transport. OpenMC samples it, consuming one random number, only when recoil
production is enabled. With analog absorption, the sampled MT is also assigned
to the event, so a :class:`ReactionFilter` resolves (n,\ :math:`\gamma`), (n,p),
(n,\ :math:`\alpha`), and fission absorptions. With recoil production disabled,
analog absorption events keep the generic MT=101, or the sampled fission MT when
the collision banked fission sites. Enabling recoil production therefore changes
what a reaction filter reports for absorption events.

With survival biasing, OpenMC samples a nonfission absorption reaction, creates
its secondaries with the corresponding absorbed weight, and continues the
neutron to a scattering event. A :class:`ReactionFilter` consequently reports
the scattering MT rather than the implicit absorption MT. Use analog absorption
(``settings.survival_biasing = False``) for reaction-resolved absorption PKA
tallies.

.. _methods_recoil_light_ions:

-------------------
Light-Ion Surrogate
-------------------

Two-body kinematics fixes the ion energy for discrete charged-particle levels,
but not in continuum (MT=649, 699, 749, 799, and 849) and summed
charged-particle (MT=103--107) reactions, where the residual can be left in a
range of excitation energies, or in multiparticle reactions, where several
products share the available energy. Rather than adding charged-particle
distributions to its data libraries, OpenMC samples the ion energy and
direction from a surrogate model fitted to evaluated charged-particle
distributions, so existing libraries can be used unchanged. The
``light_ion_model='none'`` setting omits the light ions instead, so the
residual recoils against the neutrons alone.

Energy distribution
-------------------

In the Weisskopf--Ewing model [Weisskopf1940]_, the probability of emitting a
light ion with center-of-mass kinetic energy :math:`E` is

.. math::
    :label: recoil-weisskopf

    P(E)\,\mathrm{d}E \propto E\,\sigma_{\mathrm{inv}}(E)\,\rho_D(E_D^*)\,\mathrm{d}E ,

where :math:`\sigma_{\mathrm{inv}}` is the cross section for the inverse
reaction in which the daughter absorbs the ion, and :math:`\rho_D` is the
density of daughter states at the excitation :math:`E_D^*` remaining after
emission. OpenMC retains the phase-space factor :math:`E` and replaces the
other two factors with empirical ones, giving the probability density of the
center-of-mass ion energy

.. math::
    :label: recoil-light-ion

    f(E) \propto E\,T_C(E)\left(1-\frac{E}{E_{\max}^{\mathrm{shape}}}\right)^{\nu},
    \qquad 0 < E < E_{\max}^{\mathrm{event}} ,

where :math:`T_C` is a Coulomb-suppression factor, :math:`\nu` is a fitted
exponent, :math:`E_{\max}^{\mathrm{shape}}` sets the shape of the spectrum, and
:math:`E_{\max}^{\mathrm{event}}` limits sampling to the current event budget.

Tunneling through a Coulomb potential gives the Gamow factor
:math:`\exp[-2\pi\eta(E)]` [Gamow1928]_, which captures the leading low-energy
behavior of the inverse cross section for a charged ion [Alexander1990]_. The
Sommerfeld parameter is

.. math::
    :label: recoil-sommerfeld

    \eta(E) = \alpha Z_bZ_D\sqrt{\frac{m_{\mathrm{red}}c^2}{2E}},
    \qquad m_{\mathrm{red}}=\frac{m_bM_D}{m_b+M_D},

where :math:`\alpha` is the fine-structure constant, and :math:`Z_b`,
:math:`m_b` and :math:`Z_D`, :math:`M_D` are the atomic numbers and masses of
the ion and daughter. The barrier height at the touching radius is
approximately

.. math::
    :label: recoil-coulomb-barrier

    V_C = \frac{\alpha\hbar c\,Z_bZ_D}{r_0\left(A_b^{1/3}+A_D^{1/3}\right)},

where :math:`A_b` and :math:`A_D` are the mass numbers and :math:`r_0` is a
fitted radius coefficient. OpenMC uses the smooth factor

.. math::
    :label: recoil-barrier

    T_C(E) = \left\{1+\exp\left(2\pi g\,[\eta(E)-\eta(V_C)]\right)\right\}^{-1},

which equals one half at :math:`E=V_C`, suppresses emission below the barrier,
and approaches one above it. The fitted coefficient :math:`g` scales the
idealized Coulomb exponent to compensate empirically for effects that a
one-dimensional barrier omits. OpenMC evaluates :math:`\ln T_C` directly to
avoid overflow far below the barrier.

The last factor in :eq:`recoil-light-ion` replaces the daughter level density.
The more energy the ion takes, the less excitation remains in the daughter and
the fewer daughter states are accessible. In the simplest pre-equilibrium
models, the density of states with a fixed number of excitations varies as a
power of the excitation energy [Ericson1960]_ [Williams1971]_. For a channel
that emits only this ion, the daughter excitation is proportional to
:math:`E_{\max}^{\mathrm{shape}}-E`, which gives the factor
:math:`(1-E/E_{\max}^{\mathrm{shape}})^{\nu}`. The exponent :math:`\nu` is
fitted rather than taken from these models; because evaluated spectra combine
compound, pre-equilibrium, and direct emission [Koning2012]_, it represents
their combined energy dependence.

The two energy limits play different roles. The shape scale
:math:`E_{\max}^{\mathrm{shape}}` is the largest energy the ion could have if
it were the only particle emitted and the daughter were left in its ground
state. It is :eq:`recoil-max-energy` for that single-ion channel, with the Q
value obtained from ground-state masses plus :math:`E_T^*`, so it depends only
on the incident energy, the target, and the ion species. The event limit
:math:`E_{\max}^{\mathrm{event}}` is :eq:`recoil-max-energy` evaluated with the
internal energy :math:`U_i` remaining in the event being reconstructed, which
excludes the energy carried by earlier products, such as the neutron in an
(n,n\ :math:`\alpha`) reaction. In continuum charged-particle reactions, OpenMC
subtracts :math:`E_{R,\min}^*` from :math:`U_i` before applying
:eq:`recoil-max-energy`. OpenMC truncates :eq:`recoil-light-ion` at
:math:`E_{\max}^{\mathrm{event}}` and renormalizes it, so the spectrum shape
does not depend on what else is emitted in the event. If the shape scale is
smaller than the event limit, for example because a required mass is
unavailable, OpenMC raises it to the event limit.

Angular distribution
--------------------

Nearly all evaluated light-ion angular distributions for continuum and summed
charged-particle reactions use the Kalbach--Mann representation (ENDF File 6,
LANG=2) [Kalbach1988]_ [ENDF102]_,

.. math::
    :label: recoil-kalbach

    f(\mu) = \frac{a}{2\sinh a}\left[\cosh(a\mu)+r\sinh(a\mu)\right],

where :math:`\mu` is the cosine of the center-of-mass emission angle relative
to the incident neutron direction, :math:`a` is the angular slope, and
:math:`r` is the pre-equilibrium fraction. OpenMC adopts the same form, with
slope :math:`a=s_a\,a_{\mathrm{K88}}`, where :math:`s_a` is a fitted multiplier
and :math:`a_{\mathrm{K88}}` is Kalbach's 1988 systematics,

.. math::
    :label: recoil-kalbach-slope

    a_{\mathrm{K88}} = 0.04X_1 + 1.8\times10^{-6}X_1^3 + 6.7\times10^{-7}mX_3^4,
    \qquad X_1 = \min(e_a,130)\frac{e_b}{e_a},
    \qquad X_3 = \min(e_a,41)\frac{e_b}{e_a},

with energies in MeV, :math:`m=2` for alpha particles and 1 for the other ions,
and entrance and exit channel energies :math:`e_a` and :math:`e_b` that include
the liquid-drop separation energies given by Kalbach [Kalbach1988]_.

The processed data do not retain :math:`r`. Fast ions are more likely to escape
before the nucleus equilibrates and therefore retain more memory of the
incident direction, and pre-equilibrium emission generally becomes more
important with increasing incident energy [Kalbach1988]_ [Koning2012]_. OpenMC
models the log odds of :math:`r` as a linear function of dimensionless reaction
variables,

.. math::
    :label: recoil-logistic

    \ln\frac{r}{1-r} = c_0 + c_1x
      + c_2\ln\left(1+\frac{E_{\mathrm{in}}}{E_0}\right)
      + c_3A_D^{-1/3} + c_4\frac{N_D-Z_D}{A_D},

where :math:`x=E/E_{\max}^{\mathrm{shape}}` is the outgoing-energy fraction,
:math:`E_0=10` MeV is a fixed energy scale, and :math:`N_D` is the daughter
neutron number. The logistic form keeps :math:`0 < r < 1`. The :math:`x` term lets
faster ions be more forward peaked, the logarithmic term lets :math:`r`
increase with incident energy, and the :math:`A_D^{-1/3}` and neutron-excess
terms let :math:`r` depend on the size and composition of the daughter, which
affect how strongly equilibrium charged-particle emission is suppressed. Each
term reflects a physically expected trend, but the linear form is empirical.

Sampling
--------

To sample an ion energy, OpenMC evaluates the logarithm of
:eq:`recoil-light-ion` on a fixed 64-interval tabulation of
:math:`[0,E_{\max}^{\mathrm{event}}]`, forms the cumulative distribution, and
inverts it, so the cost per ion is fixed. It then samples :math:`\mu` from
:eq:`recoil-kalbach` and a uniform azimuth and applies :eq:`recoil-boost` and
the budget update.

Coefficients
------------

The coefficients were fitted to evaluated center-of-mass charged-particle
energy and angular distributions from ENDF/B-VIII.1, JEFF-4.0, and TENDL-2025
at incident energies from 1 to 20 MeV. Named discrete levels and the two-body
summed reactions described above were excluded, as were evaluated spectra with
appreciable probability above the event limit. The energy coefficients minimize
a cross-section-weighted distance between the model and evaluated cumulative
distributions, with penalties on the first two energy moments; the angular
coefficients minimize the analogous distance in :math:`\mu`, with a penalty on
the mean cosine. A single set of coefficients is shared by all target nuclides
and ion species:

.. list-table::
   :header-rows: 1
   :widths: 15 20 20 45

   * - Coefficient
     - Value
     - Equation
     - Role
   * - :math:`r_0`
     - 1.43163970 fm
     - :eq:`recoil-coulomb-barrier`
     - Effective radius for the Coulomb barrier
   * - :math:`g`
     - 0.45709436
     - :eq:`recoil-barrier`
     - Scale on the WKB-inspired exponent
   * - :math:`\nu`
     - 1.12661746
     - :eq:`recoil-light-ion`
     - Exponent of the remaining-energy factor
   * - :math:`c_0`
     - -8.42909
     - :eq:`recoil-logistic`
     - Intercept
   * - :math:`c_1`
     - 4.89255
     - :eq:`recoil-logistic`
     - Outgoing-energy fraction
   * - :math:`c_2`
     - 9.85086
     - :eq:`recoil-logistic`
     - Incident-energy dependence
   * - :math:`c_3`
     - -7.85305
     - :eq:`recoil-logistic`
     - Daughter-size dependence
   * - :math:`c_4`
     - 5.69894
     - :eq:`recoil-logistic`
     - Daughter neutron excess
   * - :math:`s_a`
     - 0.99102
     - :eq:`recoil-kalbach`
     - Multiplier on Kalbach's 1988 slope

------------------
Production Scoring
------------------

Each residual nucleus or light ion is created with the statistical weight of
the reaction that produced it. A production tally accumulates these weights in
bins defined by the birth properties, after which the particle is removed. The
resulting spectra therefore describe particle production. Binning by nuclear
identity and kinetic energy gives species-resolved PKA spectra, and combining
these bins with filters on the reaction channel and on cell, material, or mesh
separates the contributions by reaction and region.

.. _methods_recoil_limitations:

-----------
Limitations
-----------

- Relativistic kinematics, atomic electron binding in the mass balance, and
  the momentum of de-excitation photons other than capture photons are
  neglected.
- The residual nucleus is treated as free; lattice binding and slowing down
  are not modeled. Residual excitation and isomeric states are not represented
  in the secondary particles.
- :math:`S(\alpha,\beta)` and NCrystal scattering, fission, and reactions
  whose exclusive products cannot be inferred from the processed data, such as
  MT=5, create no recoil secondary particles.
- Particle-breakup modes other than single-ion breakup after inelastic
  scattering create no recoil secondary particles. Files without target
  excitation or breakup metadata use zero excitation or an intact residual.
- Particle-unbound residuals (such as :math:`^8`\ Be from
  :math:`^9`\ Be(n,2n) or :math:`^{10}`\ B(n,t)) are scored as the residual
  nucleus rather than decayed into their breakup products (for example,
  :math:`2\alpha`).
- Multiparticle final states are built from independently sampled marginal
  distributions rather than correlated joint distributions. Events that cannot
  be completed within the energy budget create no recoil secondary particles.
- The light-ion surrogate reproduces broad trends in evaluated distributions
  but omits optical-model transmission coefficients, explicit level densities,
  channel competition, and direct-reaction amplitudes.
- Only continuous-energy transport produces recoil secondary particles.
  Multigroup mode, including random ray, ignores the setting with a warning.

----------
References
----------

.. [ENDF102] A. Trkov, M. Herman, and D. A. Brown, eds., *ENDF-6 Formats
   Manual: Data Formats and Procedures for the Evaluated Nuclear Data Files
   ENDF/B-VI, ENDF/B-VII and ENDF/B-VIII*, CSEWG Document ENDF-102,
   BNL-203218-2018-INRE (2018).
   `<https://www.nndc.bnl.gov/endfdocs/ENDF-102-2018.pdf>`_

.. [Fete2006] D. Brown, G. Hedstrom, and T. Hill, *User's Guide to fete:
   From ENDF To ENDL*, UCRL-SM-218496 (2006).
   `<https://nuclear.llnl.gov/CNP/fete/userguide.pdf>`_

.. [Gamow1928] G. Gamow, "Zur Quantentheorie des Atomkernes,"
   *Zeitschrift für Physik* **51**, 204-212 (1928).
   `<https://doi.org/10.1007/BF01343196>`_

.. [Weisskopf1940] V. F. Weisskopf and D. H. Ewing, "On the Yield of Nuclear
   Reactions with Heavy Elements," *Physical Review* **57**, 472-485 (1940).
   `<https://doi.org/10.1103/PhysRev.57.472>`_

.. [Kalbach1988] C. Kalbach, "Systematics of Continuum Angular Distributions:
   Extensions to Higher Energies," *Physical Review C* **37**, 2350-2370
   (1988). `<https://doi.org/10.1103/PhysRevC.37.2350>`_

.. [Koning2012] A. J. Koning and D. Rochman, "Modern Nuclear Data Evaluation
   with the TALYS Code System," *Nuclear Data Sheets* **113**, 2841-2934
   (2012). `<https://doi.org/10.1016/j.nds.2012.11.002>`_

.. [Alexander1990] J. M. Alexander, M. T. Magda, and S. Landowne, "Inverse
   Reactions and the Statistical Evaporation Model: Ingoing-Wave
   Boundary-Condition and Optical Models," *Physical Review C* **42**,
   1092-1100 (1990). `<https://doi.org/10.1103/PhysRevC.42.1092>`_

.. [Ericson1960] T. Ericson, "The Statistical Model and Nuclear Level
   Densities," *Advances in Physics* **9**, 425-511 (1960).
   `<https://doi.org/10.1080/00018736000101239>`_

.. [Williams1971] F. C. Williams, "Particle-Hole State Density in the Uniform
   Spacing Model," *Nuclear Physics A* **166**, 231-240 (1971).
   `<https://doi.org/10.1016/0375-9474(71)90426-X>`_

.. [Tilley1987] D. R. Tilley, H. R. Weller, and H. H. Hasan, "Energy Levels
   of Light Nuclei A = 3," *Nuclear Physics A* **474**, 1-60 (1987).

.. [Tilley1992] D. R. Tilley, H. R. Weller, and G. M. Hale, "Energy Levels
   of Light Nuclei A = 4," *Nuclear Physics A* **541**, 1-104 (1992).
   `<https://doi.org/10.1016/0375-9474(92)90635-W>`_

.. [Tilley2002] D. R. Tilley et al., "Energy Levels of Light Nuclei A = 5,
   6, 7," *Nuclear Physics A* **708**, 3-163 (2002).
   `<https://doi.org/10.1016/S0375-9474(02)00597-3>`_

.. [Tilley2004] D. R. Tilley et al., "Energy Levels of Light Nuclei A = 8,
   9, 10," *Nuclear Physics A* **745**, 155-362 (2004).
