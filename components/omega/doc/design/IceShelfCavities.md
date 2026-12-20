(omega-design-ice-shelf-cavities)=

# Ice-Shelf Cavities

## Table of Contents

1. [Overview](#1-overview)
2. [Requirements](#2-requirements)
3. [Algorithmic Formulation](#3-algorithmic-formulation)
4. [Design](#4-design)
5. [Verification and Testing](#5-verification-and-testing)
6. [Choices and Open Questions](#6-choices-and-open-questions)

## 1 Overview

This design lets Omega simulate the ocean beneath ice shelves: the weight of the ice on the ocean, the drag of its base,
melting and freezing there, and the mixing beneath it. The ice can change during a run, so cavities can thin, close and
open as the ice comes to rest on the bed or lifts off it.

The first uses are idealized and realistic tests in which the ice is prescribed. Coupling to the MALI ice-sheet model
comes later, and the design leaves room for it.

Cavities rely on wetting and drying, which has its own design. That design covers thin films, limits on the flow out of
thin columns, ice too heavy to float, and the pressure gradient at steep ice. This one covers everything that depends on
the ice itself. With both, a column whose ice reaches the bed becomes a thin film. No cells need to be removed, and the
bathymetry does not need to be dug out to keep the column wet.

**Nothing in this document is final.** Every choice is open to change in review, during implementation and after
testing. [Section 6](#6-choices-and-open-questions) lists the main ones, with the evidence that would change each.

The following are outside this design:

- **A new vertical coordinate for cavities.** One is being developed for MPAS-Ocean and Polaris and is still changing.
  This design works with the existing coordinate and lists what a new one would need
  ([Section 3.2](#32-vertical-coordinate)).
- **Coupling to MALI**, beyond making sure that the interfaces suit it ([Section 4.5](#45-later-coupling-to-mali)).
- **Reading forcing that varies in time.** The tests need it, but so do tides, restoring and surface forcing, so it will
  have its own design.
- **New turbulence closures.** See [Section 2.12](#212-desired-a-better-closure-under-ice).

## 2 Requirements

### 2.1 Requirement: Ice rests on the ocean by its weight

The ocean feels the weight of the ice as a surface pressure, and its surface adjusts until the two balance. The ice draft
is a result, never an input. This is what coupling requires, since the ice-sheet model supplies a weight.

### 2.2 Requirement: The ice can change during a run

The ice load and the area of floating ice can change while the model runs. Grounding lines advance and retreat without
stopping the run, removing cells or changing the bathymetry.

### 2.3 Requirement: Melting and freezing

Melting and freezing are computed from the ocean state next to the ice, using the freezing point of TEOS-10 at the
pressure of the ice base. They exchange water and heat with the ocean.

### 2.4 Requirement: One stress at the ice base

Drag on the ocean, melting and vertical mixing all use the same friction velocity.

### 2.5 Requirement: No arbitrary length scale

The depth over which ocean properties are sampled for melting comes from the state of the ocean, not a prescribed length.
A prescribed length remains available, to reproduce other models and experiment protocols. The depths in use in other
models range from the top cell to 30 m. None has a physical basis, and melt rates depend strongly on the choice
([Gwyther et al., 2020](https://doi.org/10.1016/j.ocemod.2020.101569)).

### 2.6 Requirement: Vertical mixing responds to the ice

Mixing beneath the ice responds to the drag of the ice and to the buoyancy of meltwater.

### 2.7 Requirement: Conservation

Water, heat and salt exchanged with the ice are conserved to round-off and reported in their own budget terms. Frazil
that forms beneath ice shelves is reported separately from frazil in the open ocean.

### 2.8 Requirement: Works with the coordinates Polaris provides

Columns under ice work both when all layers are active, pressed down by the ice, and when the uppermost layers are
inactive because the initial condition says so. Polaris already makes initial conditions of both kinds.

### 2.9 Requirement: No effect without land ice

Answers are bit-for-bit unchanged in runs without land ice.

### 2.10 Requirement: Exact restart

Runs with land ice restart exactly, including while the ice is changing.

### 2.11 Desired: A coordinate that changes during a run

The set of active layers and the reference thicknesses should be able to change as the ice does. The work on a new
coordinate in Polaris and MPAS-Ocean is the likely source of the requirements.

### 2.12 Desired: A better closure under ice

KPP was not designed for the boundary layer under an ice shelf. Alternatives deserve serious study once this design is in
place ([Section 3.6](#36-vertical-mixing-under-ice)).

### 2.13 Desired: Melt that depends on stratification and slope

Meltwater suppresses the turbulence that brings heat to the ice, so transfer coefficients should not be constant
([Yung et al., 2025](https://doi.org/10.5194/tc-19-5827-2025)). The melt code should allow them to vary.

## 3 Algorithmic Formulation

### 3.1 Land ice and its weight

Four fields describe the ice:

| Field | Meaning |
| --- | --- |
| load, $L$ | weight of the ice per unit area of the cell (Pa) |
| ice fraction, $a$ | fraction of the cell covered by land ice, floating or grounded |
| floating fraction, $a_f$ | fraction of the cell covered by floating ice |
| land-ice mask | whether the cell belongs to land ice rather than to the open ocean and sea ice |

The load, ice fraction and floating fraction can change during a run. The mask is proposed to stay fixed, as in MPAS-Ocean,
because E3SM's coupler sets the ocean's domain when it initializes.

The ocean's surface pressure is

$$
p^{surf} = p^{atm} + p^{sea\,ice} + L^{cap},
$$ (cav-surface-pressure)

where $L^{cap}$ is the part of the load that the column can float, from the wetting-and-drying design. It is the full load
wherever the ice floats.

New loads are brought in gradually, by linear interpolation between forcing records in standalone runs. Adding a load in
a single step sets off waves and opens films abruptly. In MISOMIP experiments, E3SM spreads each change in MALI's load
over a coupling interval for the same reason.

The initial sea-surface height is close to balance with the ice, but not exact. Polaris settles it with short runs that
have no melting, so Omega needs a mode with only the weight and drag of the ice.

### 3.2 Vertical coordinate

The first version uses the existing {ref}`p-star coordinate <omega-design-vert-coord>`, with the minimum layer thickness
from the wetting-and-drying design. There are two cases:

- **All layers active.** The ice presses the top of the column down, and every layer thins in proportion. This is
  simple, but layers slope with the ice base, and a film at depth still has every layer. With 60 layers of 5 cm, it
  holds 3 m of water.
- **Inactive layers at the top.** The initial condition sets the first active layer, `MinLayerCell`, deeper under thicker
  ice. Layers are less distorted, and films have fewer layers.

The second case already has partial support, which has to be completed first: every vertical loop must start at
`MinLayerCell` (E3SM-Project/Omega#434), and its indexing in files must be consistent (E3SM-Project/Omega#348).

A coordinate that adapts as the ice changes would need `MinLayerCell` and the reference thicknesses to change during a
run, with a conservative remapping when they do. Neither is designed here, but nothing here should assume that they are
constant.

Layers that slope steeply with the ice base are the hardest case for the pressure gradient. The
{ref}`finite-volume scheme <omega-design-pressure-grad-high-order>`, already the default, has no error at rest when
temperature and salinity vary linearly with pressure and do not vary horizontally at fixed pressure. Its own design notes
that coordinates under ice shelves are untested. If errors at rest are too large ([Section 5.4](#54-polaris-rest-under-a-sloping-ice-base)),
the fourth-order version is the next step.

### 3.3 Stress at the ice base

The friction velocity under ice is

$$
u_*^2 = C_d \left( |{\bf u}_1|^2 + U_t^2 \right),
$$ (cav-ustar)

where ${\bf u}_1$ is the velocity in the top active layer and $U_t$ represents tides that the model does not resolve. The
drag coefficient follows the law of the wall, with limits:

$$
C_d = \min\left(C_{max},\; \max\left(C_{min},\;
  \left[\frac{\kappa}{\ln\left(1 + z_1/z_0\right)}\right]^2\right)\right),
$$ (cav-drag)

where $z_1$ is half the geometric thickness of the top layer, $z_0$ the roughness length and $\kappa = 0.4$.

The law of the wall only holds close to the ice. Beneath Larsen C Ice Shelf in weak flow, that was within about 2.5 m.
Ocean models rarely have layers that thin, so $C_{min}$ is the usual constant coefficient, and ordinary layers have
ordinary constant drag. Only thin layers have more. NEMO and MPAS-Ocean limit their log-law bottom drag the same way. With
$z_0 = 0.3$ mm, the two meet at a layer thickness of 1.8 m for $C_{min} = 2.5\times10^{-3}$, and 0.24 m for the
$4.48\times10^{-3}$ that E3SM uses. In a 5 cm layer, $C_d = 8.1\times10^{-3}$.

Thin layers are where a constant coefficient does most harm, and Omega will have them near grounding lines.
[Burchard et al. (2022)](https://doi.org/10.1029/2021MS002925) found errors in melt of 22–30% from constant drag in
layers thinner than 0.5 m, and almost none with the law of the wall. In NEMO, coarser vertical resolution changed
melt by 6% with the law of the wall and 22% with the usual averaging over 30 m
([Vallot et al., 2026](https://doi.org/10.5194/tc-20-1997-2026)). The evidence is not all on one side:
[Patmore et al. (2023)](https://doi.org/10.1175/JPO-D-22-0034.1) saw little difference in MITgcm.

The drag on the ocean is $C_d\, |{\bf u}_1|\, {\bf u}_1$, weighted by the ice fraction. It is implicit, like bottom drag.

### 3.4 Ocean properties seen by the ice

The temperature and salinity used for melting are averages over the diagnosed boundary layer:

$$
(\Theta_w, S_w) = \frac{1}{h_w} \int_{z_s - h_w}^{z_s} (\Theta, S)\, dz,
\qquad
h_w = \max\left(\Delta z_1,\; \min\left(h_{bl},\; \Delta z\right)\right),
$$ (cav-far-field)

where $z_s$ is the height of the ice base, $h_{bl}$ the boundary-layer depth, $\Delta z_1$ the thickness of the top layer
and $\Delta z$ that of the column.

The melt equations were developed for properties within the mixed layer. In large-eddy simulations of Larsen C, the
transfer coefficients they need hardly changed with sampling depth in the top 15 m of the mixed layer, but they failed
below it ([Vreugdenhil et al., 2022](https://doi.org/10.1175/JPO-D-21-0166.1)). Averaging within the boundary layer, and
never beyond it, follows from that.

The boundary-layer depth comes from the previous step, because mixing needs the melt rate and melt needs the depth. It is
saved in restarts. On the first step of a new run, the top layer alone is used.

A fixed depth can be chosen instead, and is required when KPP is off, as in the ISOMIP+ protocol.

### 3.5 Melting and freezing

The melt rate $m$ (kg m⁻² s⁻¹, positive for melting) and the properties at the ice base, $\Theta_b$ and $S_b$, follow from
three equations:

$$
\begin{aligned}
L_f\, m &= \rho_{sw} c_p^0\, u_{\ast} \Gamma_T \left(\Theta_w - \Theta_b\right), \\
S_b\, m &= \rho_{sw}\, u_{\ast} \Gamma_S \left(S_w - S_b\right), \\
\Theta_b &= \Theta_f(S_b, p_b),
\end{aligned}
$$ (cav-three-equations)

where $L_f$ is the latent heat of fusion, $c_p^0$ the TEOS-10 heat capacity, $\Gamma_T$ and $\Gamma_S$ the transfer
coefficients, $\Theta_f$ the freezing Conservative Temperature (`Eos::calcCtFreezingTeos10`) and $p_b$ the pressure at the
ice base. Heat conducted into the ice is neglected at first, as in E3SM's default.

Taking $\Theta_f$ to be linear in salinity makes this a quadratic for $S_b$, which needs no iteration. Linearized about
$S_w$, the melt rate is in error by up to 1.3%. Solving once more, linearized about the first $S_b$, reduces that to less
than $10^{-6}$ for salinities of 0–35 g/kg, pressures to 2500 dbar and thermal driving to 5 °C, so the design uses two
passes.

Melting occurs only on floating ice, so $m$ is weighted by the floating fraction. It does not act on a film or where the
ice is too heavy to float. Films cannot freeze onto the ice.

**Where the fluxes go.** The ocean gains mass $a_f m$ and exchanges heat with it in the top active layer. Meltwater is
fresh and enters at the temperature of the ice base. Freezing removes fresh water at the same temperature and leaves the
salt behind, so there is no salt flux. The mixing scheme, not a prescribed profile, spreads the meltwater down. This
differs from MPAS-Ocean, which spreads it exponentially over 10 m, and it usually gives less melt, since a thin fresh
layer insulates the ice.

**Transfer coefficients.** E3SM uses $\Gamma_T = 2.95\times10^{-3}$ and $\Gamma_S = 8.42\times10^{-5}$. These were chosen
with 10 m sampling, so they will need recalibrating here. Models needed values of $\Gamma_T$ from 0.011 to 0.2 to produce
the same melt in ISOMIP+ ([Yung et al., 2026](https://doi.org/10.5194/tc-20-2053-2026)), so no single value is right for
every model.

**Frazil.** The {ref}`frazil scheme <omega-design-frazil>` acts under floating ice as elsewhere, except in films. Where
the land-ice mask is set, its water, heat and salt are accumulated separately. In standalone runs, they leave the ocean.
In coupled runs, they will go to the land ice rather than to sea ice.

### 3.6 Vertical mixing under ice

{ref}`KPP <omega-design-kppmix>` is the first choice because Omega already has it, and it uses the same boundary-layer depth
as [Section 3.4](#34-ocean-properties-seen-by-the-ice). Where there is land ice, it changes as follows:

- The friction velocity is that of the ice base, [](#cav-ustar), in proportion to the ice fraction. It must be passed to
  KPP explicitly. KPP's friction velocity now comes only from wind and sea-ice stress. With implicit top drag, MPAS-Ocean's
  KPP receives no friction velocity from the ice at all.
- The surface buoyancy flux, $B_f$, includes melting and freezing.
- The boundary layer is no deeper than the Ekman depth, $0.7\, u_*/|f|$. Where melting is stabilizing, it is also no
  deeper than the Obukhov length, $u_*^3/(\kappa B_f)$. [Large et al. (1994)](https://doi.org/10.1029/94RG01872) include
  both limits, but Omega does not yet have them. They are proposed only under land ice, so other answers do not change.
- The minimum depth used under sea ice, and Langmuir mixing, do not apply.

For a friction velocity of 5 mm s⁻¹, the Ekman limit is 25 m near Antarctica. The Obukhov limit is about 50 m at a melt
rate of 1 m yr⁻¹ and 1.7 m at 30 m yr⁻¹. Strong melting therefore samples temperature and salinity close to the ice, which
reduces the melt.

There is no consensus on mixing schemes in cavities. In the ISOMIP+ experiments with each model's own physics, ROMS and
MPAS-Ocean used KPP, NEMO used a turbulent kinetic energy scheme, and FVCOM used Mellor-Yamada.
[Begeman et al. (2022)](https://doi.org/10.5194/tc-16-277-2022) suggest that KPP may not be suitable. KPP is therefore
compared in a single column with the algebraic closure of
[Jenkins (2021)](https://doi.org/10.1175/JPO-D-20-0096.1) ([Section 5.3](#53-polaris-a-single-column-under-ice)). That
closure uses a mixing length in the boundary layer and Richardson-number mixing below it, so it should suit GPUs as well
as KPP does.

Replacing KPP under ice, whether with that closure or with a scheme that predicts turbulent kinetic energy, such as
$k$-$\epsilon$, is a follow-on effort with its own design.

## 4 Design

### 4.1 Data types and parameters

#### 4.1.1 Parameters

```yaml
Omega:
  LandIce:
    Mode: None                  # None | PressureOnly | Melt
    TimeVarying: false
    TopDrag:
      DragCoeffMin: 4.48e-3
      DragCoeffMax: 1.0e-1
      RoughnessLength: 3.0e-4   # m
    Melt:
      HeatTransferCoeff: 2.95e-3
      SaltTransferCoeff: 8.42e-5
      UnresolvedTidalSpeed: 0.05  # m s^-1
      SampleDepth: BoundaryLayer  # BoundaryLayer | Fixed
      FixedSampleDepth: 10.0      # m
  VertMix:
    KPP:
      LandIceEkmanLimit: true
      LandIceObukhovLimit: true
```

`PressureOnly` applies the weight of the ice and its drag, without melting. It is used to settle the initial sea surface.
Setting `DragCoeffMax` equal to `DragCoeffMin` gives constant drag. Omega stops at initialization if:

- `Mode` is not `None` and wetting and drying is not enabled (a check to add once wetting and drying is complete);
- `SampleDepth` is `BoundaryLayer` and KPP is not enabled;
- the linear equation of state is used with `Melt`, until a matching freezing point is defined for it.

#### 4.1.2 Class/structs/data types

```c++
/// Land ice on the ocean surface, and what it exchanges with the ocean
class LandIce {
 public:
   LandIceMode Mode;

   // Ice, read from forcing or received from the coupler
   Array1DReal LandIcePressure;         ///< weight of the ice [Pa]
   Array1DReal LandIceFraction;         ///< floating or grounded [0-1]
   Array1DReal LandIceFloatingFraction; ///< floating only [0-1]
   Array1DI4 LandIceMask;               ///< fixed during a run

   // Ocean state seen by the ice
   Array1DReal FrictionVelocity;        ///< [m s^-1]
   Array1DReal FarFieldTemp;            ///< [degC]
   Array1DReal FarFieldSalt;            ///< [g kg^-1]

   // Exchange with the ice
   Array1DReal InterfaceTemp;           ///< [degC]
   Array1DReal InterfaceSalt;           ///< [g kg^-1]
   Array1DReal FreshwaterFlux;          ///< into the ocean [kg m^-2 s^-1]
   Array1DReal HeatFlux;                ///< into the ocean [W m^-2]
};
```

All are registered as fields, in a `LandIce` group for output and a `LandIceForcing` group for input.

### 4.2 Methods

```c++
/// Set the load that wetting and drying caps and applies
void updateLoad(WettingDrying *WetDry, const TimeInstant &Time);

/// Friction velocity and drag coefficient from the top active layer
void computeStress(const OceanState *State, const VertCoord *VCoord);

/// Average temperature and salinity over the boundary layer
void computeFarField(const Array3DReal &Tracers, const VertCoord *VCoord,
                     const Array1DReal &BoundaryLayerDepth);

/// Melt rate and fluxes from the friction velocity and far-field properties
void computeMelt(const Array1DReal &BasePressure);
```

The three equations are solved by a functor with no dependence on the mesh, so that a CTest can call it directly:

```c++
struct IceOceanInterface {
   Real HeatTransferCoeff;
   Real SaltTransferCoeff;

   KOKKOS_FUNCTION void
   operator()(Real &MeltRate, Real &InterfaceTemp, Real &InterfaceSalt,
              Real FarFieldTemp, Real FarFieldSalt, Real BasePressure,
              Real FrictionVelocity) const;
};
```

The transfer coefficients are members for now. Making them depend on stratification would change only this functor.

Once per step, in order:

1. `updateLoad`, then the cap in `WettingDrying`;
2. `computeStress`, `computeFarField` with the previous step's boundary-layer depth, and `computeMelt`;
3. melt fluxes are added to the surface thickness and tracer forcing, and checked against the water available in thin
   columns;
4. KPP computes the new boundary-layer depth from the new stress and buoyancy flux.

### 4.3 Changes to existing code

| Code | Change |
| --- | --- |
| `SfcCoupling`, `Forcing` | surface pressure includes the capped load; land-ice forcing stream |
| `VertMix` | implicit drag at the top as well as the bottom |
| `KPPMix` | friction velocity and buoyancy flux under ice; Ekman and Obukhov limits; `OSBLDepth` in restarts |
| `Frazil` | separate totals where the land-ice mask is set |
| surface thickness and tracer tendencies | melt fluxes |
| global statistics | water, heat and salt exchanged with land ice, and frazil beneath it |

Surface fluxes from the atmosphere and sea ice, and surface restoring, are zero where the land-ice mask is set.

### 4.4 Prerequisites

| Feature | Needed for |
| --- | --- |
| wetting and drying, with RK4 at least | everything but fully floating cavities |
| vertical loops that start at `MinLayerCell` (E3SM-Project/Omega#434, E3SM-Project/Omega#348) | inactive top layers |
| forcing interpolated linearly in time (its own design) | ice that changes during a run |
| interior restoring of temperature and salinity | ISOMIP+ |
| sea level held at a boundary | ISOMIP+, so that meltwater and displaced water can leave |
| support for Omega in the Polaris ISOMIP+ tasks (E3SM-Project/polaris#844) | ISOMIP+ |

Each is built in its own pull requests. Interpolated forcing has to do the following for this design:

- interpolate the load and both fractions between dated records;
- read the record after the current one, so that a change is always known in advance;
- restart exactly in the middle of an interval.

Work on fully floating cavities (stress, melting and mixing) can start before wetting and drying is complete.

### 4.5 Later: coupling to MALI

In E3SM, the coupler can compute melting itself from the far-field temperature and salinity and the transfer velocities,
and return the fluxes to both the ocean and MALI. The design keeps these quantities separate for that reason:
`computeStress` and `computeFarField` produce what the coupler needs, and `computeMelt` can be skipped when the fluxes are
received instead.

## 5 Verification and Testing

Thresholds marked *proposed* are starting points, to be revised once results exist.

### 5.1 CTest: melt equations

A range of temperature, salinity, pressure and friction velocity. Pass if:

- the three equations are satisfied to a relative error of $10^{-5}$;
- melt is zero when the far field is at the freezing point and positive when it is warmer;
- nearly fresh water gives a finite melt rate;
- the heat lost by the ocean equals the latent heat of the melt to round-off.

This tests requirements 2.3 and 2.7.

### 5.2 CTest: stress, sampling and fluxes

Columns with one layer, many layers, inactive top layers and films. Pass if the drag coefficient respects its limits and
equals the law of the wall between them, averages of a linear profile over the boundary layer are exact, and nothing melts
or freezes where the ice is grounded.

This tests requirements 2.4, 2.5 and 2.8.

### 5.3 Polaris: a single column under ice

A column under horizontal and gently sloping ice, forced by a prescribed current and warm water, following
[Jenkins (2021)](https://doi.org/10.1175/JPO-D-20-0096.1). Run with top layers from 0.1 to 20 m, with KPP as designed here,
with Richardson-number mixing alone and, in a Python reference, with Jenkins's closure. Two results are reported:

- **Resolution.** Melt should change by less than 20% (*proposed*) for top layers up to 5 m.
- **Closure.** Melt rate, boundary-layer depth and stratification with each scheme, compared with Jenkins's closure and
  with published large-eddy simulations. This decides how soon the follow-on work on closures is needed. It is not a pass
  or fail test.

This tests requirements 2.4, 2.5 and 2.6.

### 5.4 Polaris: rest under a sloping ice base

A cavity with a sloping ice base and a vertical ice front, with no melting, run for 10 days with all layers active and with
inactive top layers. Pass if:

- with temperature and salinity linear in pressure, speeds stay below 1 mm s⁻¹ (*proposed*);
- with the stratification of ISOMIP+, speeds stay below 1 cm s⁻¹ (*proposed*).

This tests requirements 2.1 and 2.8.

### 5.5 Polaris: ISOMIP+ Ocean0, Ocean1 and Ocean2

These use the [ISOMIP+ protocol](https://doi.org/10.5194/gmd-9-2471-2016), with its constant mixing coefficients and a
fixed sampling depth, so that results can be compared with the 12 published configurations
([Yung et al., 2026](https://doi.org/10.5194/tc-20-2053-2026)). Pass if Omega falls within the spread of those models:

| Experiment | Quantity | Published |
| --- | --- | --- |
| Ocean0 | melt below 300 m, by tuning $\Gamma_T$ | 30 ± 2 m yr⁻¹, with $\Gamma_T$ of 0.011–0.2 |
| Ocean1, year 20 | mean melt | 4–12 m yr⁻¹ |
| Ocean1, year 20 | overturning | 0.20–0.25 Sv in most models, up to 0.39 Sv |
| Ocean1, year 20 | barotropic circulation in the cavity | 0.26 ± 0.17 Sv |
| Ocean2, year 20 | deep and shallow overturning in the cavity | 8.2 ± 2.4 and −7.6 ± 2.4 mSv |

Each is then repeated with the physics of this design, and the differences are reported. Water, heat and salt budgets must
close to round-off in all of them.

This tests requirements 2.1, 2.3, 2.5 and 2.7.

### 5.6 Polaris: ISOMIP+ wetting and drying

The ISOMIP+ ice thickens (`drying`) or thins (`wetting`) by 1% and then 2% over 12 hours, with a film under grounded ice.
Run with RK4 and with the split-explicit scheme. Pass if:

- the area of film grows in `drying` and shrinks in `wetting`;
- no layer falls below the minimum thickness;
- water budgets close to round-off;
- speeds stay below 5 m s⁻¹ (*proposed*);
- a restart partway through gives identical answers.

This tests requirements 2.1, 2.2, 2.7 and 2.10.

### 5.7 No effect without land ice

The Polaris `omega_pr` suite gives bit-for-bit the same answers as before.

This tests requirement 2.9.

A realistic global run with Antarctic cavities, with melt compared with satellite estimates, is a demonstration to follow
this work, not a condition for completing it.

## 6 Choices and Open Questions

### 6.1 Choices and what would change them

| Choice | Main reason | What would change it |
| --- | --- | --- |
| cavities require wetting and drying | grounding lines move, and there is no need for digging | a need for fixed cavities before wetting and drying is ready |
| existing p-star coordinate, with optional inactive top layers | works with what Polaris makes now | results from the new coordinate, or large errors at rest |
| finite-volume pressure gradient of second order | already the default, and exact for linear profiles | failing the rest test |
| law-of-the-wall drag above a constant minimum | right in thin layers, harmless in thick ones | the single-column test showing no benefit, or too much drag in films |
| sample temperature and salinity over the diagnosed boundary layer | has a physical basis and adapts to the flow | KPP's depth proving unreliable under ice, or oscillating from step to step |
| meltwater into the top layer | leaves mixing to the mixing scheme | melt too sensitive to the thickness of the top layer |
| KPP first | available now | the single-column test, or poor melt patterns in ISOMIP+ |
| land-ice mask fixed during a run | E3SM's coupler sets the ocean domain at initialization | a coupler that allows the domain to change |
| no heat conduction into the ice | E3SM's default, and an effect of about 10% at most | cold cavities with a large bias in melt |

### 6.2 Open questions

- **Coefficients.** What should $\Gamma_T$ and $\Gamma_S$ be tuned to: the ISOMIP+ target, melt observed at a few sites,
  or satellite estimates from a global run? What roughness length suits ice shelves, and should it match $C_{min}$?
- **Boundary-layer depth in the first layers.** When the diagnosed depth is less than the top layer, sampling returns to
  the top layer, and melt again depends on resolution. Is the law of the wall for temperature and salinity, as in
  Burchard et al. (2022), worth adding?
- **Feedback.** Melt depends on the boundary-layer depth, which depends on melt. If the pair oscillates, should the depth
  be smoothed in time?
- **Partly covered cells.** At calving fronts and grounding lines, a single column has both open ocean and ice above it.
  Weighting by area is simple. Is it good enough for KPP, which has one boundary-layer depth per column?
- **Frazil where the ice has gone.** If the mask is fixed and the ice melts away, frazil there is still counted as belonging
  to land ice. What should receive it in coupled runs?
