(omega-design-wetting-drying)=

# Wetting and Drying

## Table of Contents

1. [Overview](#1-overview)
2. [Requirements](#2-requirements)
3. [Algorithmic Formulation](#3-algorithmic-formulation)
4. [Design](#4-design)
5. [Verification and Testing](#5-verification-and-testing)
6. [Choices and Open Questions](#6-choices-and-open-questions)

## 1 Overview

Omega cannot yet run where the water column becomes very thin: nothing stops a layer from losing more water than it
holds, and several terms divide by layer thickness. This design lets columns thin to a small minimum and fill again,
conservatively, with both the fourth-order Runge-Kutta (`RungeKutta4`) and split-explicit (`SplitExplicitRK2`)
steppers.

It serves two uses:

- coasts, where tides and surges flood and drain the land;
- ice-shelf cavities, where the ice comes to rest on the bed or lifts off it. The ice-shelf cavities design requires
  wetting and drying, so that cavities can thin, close and open without removing cells or digging into the bathymetry.

The approach is a thin film. Every active layer keeps a minimum pseudo-thickness, so a "dry" column is one in which
every layer is at that minimum. Water leaving a layer is scaled back to what the layer holds above the minimum, and the
velocity is scaled by the same factor. Water can always flow in, unless ice too heavy to lift is in the way.

Most of these choices come from MPAS-Ocean, where wetting and drying with a thin film under ice shelves has been worked
out over the past year, and from what did not work there.

**Nothing in this document is final.** Every choice is open to change in review, during implementation and after
testing. [Section 6](#6-choices-and-open-questions) lists the main ones, with the evidence that would change each.

The following terms are used throughout:

| Term | Meaning |
| --- | --- |
| minimum, $\tilde h_{min}$ | the smallest pseudo-thickness an active layer may have |
| film | a column in which every active layer is at the minimum |
| thin column | a column close enough to a film that its closures change ([Section 3.1](#31-films-and-thin-columns)) |
| load | pressure on the ocean surface from floating or grounded ice |

## 2 Requirements

### 2.1 Requirement: No layer falls below the minimum

No active layer falls below the minimum pseudo-thickness, other than by round-off. This is a property of the algorithm,
not the result of clipping, which would create water.

### 2.2 Requirement: Conservation

Water, heat, salt and tracers are conserved to round-off, including in columns that dry and fill. A uniform tracer stays
uniform.

### 2.3 Requirement: RK4 and split-explicit

Wetting and drying works with `RungeKutta4` and `SplitExplicitRK2`. Coupled runs need the split-explicit scheme, and RK4
has no mode splitting, which makes it the simpler reference. The design covers both from the start. RK4 is implemented
first, but the work is not done until both pass the tests in [Section 5](#5-verification-and-testing). Other steppers
stop with an error if wetting and drying is enabled.

### 2.4 Requirement: Multiple layers

Columns with many layers can dry. Cavities and stratified coasts both need this.

### 2.5 Requirement: Films stay at rest, and water can return

A film with nothing driving it does not move, on any bathymetry. When a neighbor's water level rises above a film, water
flows in without first building up behind a closed edge.

### 2.6 Requirement: Water sinks never go unpaid

Evaporation, and freezing onto an ice shelf, can ask a thin column for more water than it has. The missing water is taken
from other cells in the same step wherever possible. Anything still owed is recorded, kept through
restarts and included in the water budget. Coupled runs conserve water only if the ocean supplies all the water that
other components have counted.

### 2.7 Requirement: Loads heavier than the water can float

The surface can carry a load heavier than the column can float, as under grounded ice. Such a load neither drives a flow
in the film nor lets water in, until a neighbor's water level is high enough to lift it.

### 2.8 Requirement: No effect away from thin columns

With wetting and drying enabled, answers are bit-for-bit the same as with it disabled if no column is thin.

### 2.9 Requirement: Exact restart and independence from decomposition

Runs restart exactly, and answers do not depend on the number of tasks or threads beyond what Omega already allows.

### 2.10 Requirement: Failures are reported where they happen

If a layer falls below the minimum by more than round-off, the run stops and reports the cell, layer, thickness and time.

### 2.11 Desired: Subgrid wetting and drying

Cells that are partly wet, using the bathymetry within them, would improve coastlines and grounding lines at a given
resolution. This design wets and dries whole cells. It should not make subgrid treatment harder to add.

### 2.12 Desired: Other steppers

The limiter should be reusable by a future Adams-Bashforth split-explicit stepper.

## 3 Algorithmic Formulation

Notation follows the {ref}`split time stepping design <split-time-stepping>`: $i$ is a cell, $e$ an edge, $k$ a layer,
$\tilde h$ the layer pseudo-thickness and $\tilde H$ the column total. $N_i$ is the number of active layers.

### 3.1 Films and thin columns

A film has $\tilde H_{min,i} = N_i\, \tilde h_{min}$. One factor describes how close each column is to being a film:

$$
s_i = \min\left(1, \max\left(0,
  \frac{\tilde H_i - \tilde H_{min,i} - H_{lo}}{H_{hi} - H_{lo}}\right)\right).
$$ (wd-thin-factor)

It is 0 in films and other columns with less than $H_{lo}$ of water above the minimum, and exactly 1 in columns with
more than $H_{hi}$. On edges, $s_e$ is the smaller of the two cell values. Every closure that changes in thin columns
([Section 3.9](#39-closures-in-thin-columns)) uses this factor, so they all change in the same places.

The proposed minimum is 5 cm per layer. In MPAS-Ocean's ISOMIP+ tests, 1 mm films left layers a few centimeters thick
next to layers of several meters near the grounding line, and those runs failed. A film of 5 cm layers did not. The cost
is that a film in a column with many layers is not very thin: 60 active layers hold 3 m of water.

### 3.2 Target thickness with a minimum

The {ref}`p-star coordinate <omega-design-vert-coord>` stretches all layers of a column in proportion, so its target
$\tilde h^{p\star}_k$ can be below the minimum in some layers even when the column as a whole has enough water. The
target becomes

$$
\tilde h^{target}_k = \lambda\, \tilde h^{p\star}_k + (1 - \lambda)\, \frac{\tilde H}{N},
\qquad
\lambda = \min\left(1,
  \frac{\tilde H/N - \tilde h_{min}}{\tilde H/N - \min_k \tilde h^{p\star}_k}\right).
$$ (wd-target)

This moves the layers toward equal thickness by just enough that the thinnest is at the minimum. The sum over the column
is unchanged, no iteration is needed, and $\lambda = 1$ gives the original target, bit-for-bit, where no layer is below
the minimum or the layers are already equal. In a film, every layer is at the minimum.

The column total used for the target must be the one at the **end** of the step. Today, Omega uses the total at the
start of the step, so layers below the top move toward an out-of-date target and the top layer absorbs the column's
entire change. For example, if a 1 m column of ten 10 cm layers loses 6 cm in a step, the top layer thins to 4 cm and the
others do not change. With the total at the end of the step, every layer thins to 9.4 cm. The projected total is

$$
\tilde H^{proj}_i = \tilde H^n_i -
  \Delta t \left[\nabla \cdot \sum_k \tilde h_{e,k}\, u^{tr}_{e,k}\right]_i +
  \Delta t \sum_k S_{i,k},
$$ (wd-projected-total)

where $u^{tr}$ is the transport velocity and $S$ is the sum of all sources and sinks of water. MPAS-Ocean projects the
column in the same way. This change affects every run, so it is a separate pull request that comes first
([Section 4.4](#44-prerequisites)).

### 3.3 The outflow limiter

Let $F_{e,k} = \tilde h_{e,k}\, u^{tr}_{e,k}$ be the thickness flux out of cell $i$, with $l_e$ the edge length and $A_i$
the cell area. In one step, layer $k$ would lose

$$
O_{i,k} = \frac{\Delta t}{A_i} \sum_{e} l_e \max(F_{e,k}, 0).
$$ (wd-outflow)

The water it can give is what it holds above the minimum, less its share of the water that surface sinks will take from
the column at a rate $Q_i \ge 0$:

$$
D_{i,k} = \left(\tilde h^n_{i,k} - \tilde h_{min}\right)
  \left(1 - \frac{\Delta t\, Q_i}{\tilde H^n_i - \tilde H_{min,i}}\right).
$$ (wd-available)

[Section 3.7](#37-sinks-larger-than-the-water-available) makes sure that the last factor is never negative. In a film,
$D_{i,k} = 0$. Sources of water, such as rain, are not counted. The limiter for each layer and edge is

$$
\varphi_{i,k} = \min\left(1, \frac{D_{i,k}}{O_{i,k}}\right),
\qquad
\varphi_{e,k} = \varphi_{d(e,k),k},
$$ (wd-limiter)

where $d(e,k)$ is the cell the water leaves. $\varphi = 1$ where there is no outflow. Several properties matter:

- **Only outflow is limited.** Inflow and edges at rest are left alone. In MPAS-Ocean, closing the edges of a dry cell
  that were at rest let water build up behind them, and the film then filled at tens of meters per second when the edges
  opened.
- **The limit is per layer, not per column.** With column-wise limits in MPAS-Ocean's split-explicit scheme, the top
  layer of a floating film accelerated until the run failed. Limiting each layer also keeps the whole column at or above
  its minimum.
- **It closes gradually.** $\varphi$ goes to 0 smoothly as the layer approaches the minimum, so no separate velocity ramp
  is planned.
- **It acts on the total transport velocity**, including the submesoscale eddy velocity.

The factor scales the prognostic velocity as well as the flux, so a dry layer's velocity is zero and cannot grow unseen
behind a closed edge. It never scales an individual force. Under an ice shelf, the pressure gradients from the ice and
from the sea surface nearly cancel, and in MPAS-Ocean, scaling one and not the other produced speeds of 27 m s⁻¹.

### 3.4 RK4

Every stage is limited against the thickness at the **start** of the step, using the full $\Delta t$:

1. Before the tendencies of stage $s$ are computed, the limiter is computed from that stage's velocity and flux
   thickness, with $\tilde h^n$ in [](#wd-available).
2. The stage's velocity is scaled by $\varphi$, and everything in the stage uses the scaled velocity.

With this, $\tilde h^n + \Delta t\, R^{(s)} \ge \tilde h_{min}$ for the thickness tendency $R^{(s)}$ of each stage.
The new thickness is a weighted average of these four, since the RK4 weights $\frac16, \frac13, \frac13, \frac16$ are
positive and sum to 1. It is therefore also at or above the minimum, and so are the intermediate states, which use at
most the full $\Delta t$. No limiting is needed after the stages are combined.

### 3.5 Split-explicit

**Stage 1** (baroclinic velocity) is unchanged, except that the incoming velocity has already been limited. The
barotropic and baroclinic velocities are recomputed from the limited velocity, so that they still add up to it.

**Stage 2** (barotropic subcycles) limits column outflow in every subcycle. With $B_i = B'_i + \rho_0 g b_i$ the column's
barotropic pressure and $\hat F_e$ the barotropic flux of the corrector,

$$
\hat\varphi_i = \min\left(1,
  \frac{B_i - \rho_0 g \tilde H_{min,i}}
       {\frac{\Delta t_{bt}}{A_i} \sum_e l_e \max(\hat F_e, 0)}\right).
$$ (wd-barotropic-limiter)

The factor of the cell that the water leaves scales both the corrector's flux, including the flux accumulated for
Stage 3, and the corrected barotropic velocity. The predictor is not limited, as in MPAS-Ocean, but its column pressure
is not allowed below zero.

Finding $\hat\varphi$ for a cell needs the flux on all of its edges, so each subcycle uses up one more halo layer. The
barotropic stepper already tracks how many halo layers each subcycle uses, and exchanges halos when they run out. It will
count one more per subcycle, and the minimum `BarotropicHaloWidth` rises to match.

**Stage 3** (thickness and tracers) applies the per-layer limiter of [Section 3.3](#33-the-outflow-limiter) to the
corrected transport velocity. This guarantees the minimum, whatever happened in Stage 2. Transport that it removes from
one layer is offered to other layers on the same edge that flow the same way and still have water:

$$
\delta F_e = \min\left(\Lambda_e, \sum_{k \in open} r_{e,k}\right),
\qquad
\Lambda_e = \sum_k (1 - \varphi_{e,k})\, F_{e,k},
$$ (wd-lost-transport)

where $r_{e,k}$ is this edge's share of the water still available in layer $k$ of the cell the water leaves. A cell's
available water is divided among its edges in proportion to $\Lambda_e$. The gain $\delta F_e$ is divided among the layers
in proportion to $r_{e,k}$. This is done once, not iterated.

Any transport still lost makes the sum of the layers differ from the barotropic flux. Stage 3 already resets $B'$ from
the layer thicknesses at the end of each outer iteration, which absorbs the difference.

### 3.6 Loads heavier than the water can float

Ice that floats pushes water out of the column below it until the two balance. If the load $L_i$ (Pa) is too heavy for
that, the column thins to a film, and the rest of the load is left with nothing to balance it. The part passed to the
model as surface pressure is therefore capped at what the column would float once it had thinned to a film:

$$
L^{cap}_i = \min\left(L_i,\; \rho_f g \max\left(0, -z^{floor}_i - \Delta z^{film}_i\right)\right),
\qquad
E_i = \frac{L_i - L^{cap}_i}{\rho_f g},
$$ (wd-load-cap)

where $\Delta z^{film}_i$ is the geometric thickness of a film in cell $i$ and $\rho_f$ is the density of seawater used
for flotation, which must match the ice-sheet model's. $E_i$ is the load that remains, in meters of water. The cap uses
the thickness of a film, not the current thickness. Otherwise, floating ice that grew heavier would never push any water
out. The level that the water in cell $i$ would stand at without the load is its head,
$\eta^*_i = \eta_i + L^{cap}_i / (\rho_f g)$.

Water may enter a cell with $E_i > 0$ only from a neighbor $j$ whose water can lift the ice:

$$
\eta^*_j > \eta^*_i + E_i .
$$ (wd-lift-ice)

Otherwise the edge is closed to flow into cell $i$, and its velocity is set to zero. Without this rule, water pushed under
grounded ice is trapped there. The cap and $E_i$ are computed at the start of the step and held through it.

The cap assumes that sea level is near $z = 0$. Where tides or surges are large, a film just inland of the grounding line
would feel a small imbalance.

### 3.7 Sinks larger than the water available

Before the dynamics, each cell's demand for water is compared with what its column holds above the minimum. The demand is
the water that surface fluxes will remove in the step, plus anything already owed. Frazil is not part of it. The ocean
computes frazil itself, so frazil can simply be limited to the water available. The demand is met from each of the
following in turn, within the same step:

1. **The cell's own column.** The coordinate spreads the loss over all its layers.
2. **Its nearest neighbors,** in proportion to the water they can spare.
3. **The rest of its region.** Every cell in the same region gives the same fraction of its spare water. This step uses
   global sums.
4. **Debt.** What the region cannot cover is kept as a debt in the cell. It is written to the log and to restarts, and
   counted in the water budget.

This follows the scheme that E3SM's MISOMIP experiments use for ice melt that exceeds the ice available. Repaying from
neighbors alone was not always enough there, which is why the third step exists.

The water taken from other cells is fresh, as it is for the original flux, so their salt and other tracers stay behind.
It leaves with its own heat content, and the difference from the heat content of the original flux is added to the energy
correction that Omega already reports to the coupler.

Regions come from an integer label on each cell. With no labels, the whole domain is one region. **How to define regions
for wetting and drying away from ice shelves is the largest open question in this design**
([Section 6.2](#62-open-questions)).

### 3.8 Pressure gradient where water does not overlap

The {ref}`finite-volume pressure gradient <omega-design-pressure-grad-high-order>` compares two columns at the same
pressure. At a steep ice base or grounding line, one column may have no water at that pressure, and the scheme then
extrapolates temperature and salinity from its nearest layer. This is harmless across a fraction of a layer, but not
across the tens of meters between a film and a deep neighbor.

Where the distance is more than about one layer, the acceleration blends to the centered scheme, which uses only the
temperature and salinity of the layers themselves:

$$
a_{e,k} = w_{e,k}\, a^{FV}_{e,k} + (1 - w_{e,k})\, a^{C}_{e,k},
\qquad
w_{e,k} = \min\left(1, \max\left(0, 2 - d_{e,k}\right)\right),
$$ (wd-pgf-blend)

where $d_{e,k}$ is how far the middle of the edge layer lies outside either column's range of pressure, in units of the
thickness of the layer being extrapolated.

This can also act on thick columns under a sloping ice base, where no column is thin. It therefore has its own option, off
by default, so that it does not conflict with [Requirement 2.8](#28-requirement-no-effect-away-from-thin-columns).

### 3.9 Closures in thin columns

| Term | In thin columns |
| --- | --- |
| flux thickness | $\tilde h_{e,k} = s_e\, \tilde h^{flux}_{e,k} + (1 - s_e)\, \tilde h^{up}_{e,k}$, where $\tilde h^{flux}$ is the configured choice and $\tilde h^{up}$ is the upwind thickness |
| vertical viscosity | $(1 - s_e)\, \nu_{thin}$ is added, with $\nu_{thin} = 0.1$ m² s⁻¹, which couples the film to the drag at its top and bottom |
| bottom and top drag | implicit, in the same solve as vertical viscosity; with both, drag cannot reverse the flow however thin the layer |
| KPP, shear and convective mixing, submesoscale eddies | their contributions are multiplied by $s$ |
| vertical advection of momentum | divides by the mean edge thickness, not the flux thickness |

Upwinding means that an edge carries only as much water as the cell it leaves holds. The last row changes existing code.
Next to a film, the upwind thickness can be a few centimeters even though the mean is meters. Dividing by it amplified
surges next to films in MPAS-Ocean, and changing to the mean there turned a 25–73 m s⁻¹ jet into filling at about
5 m s⁻¹. Omega has the same form today, in `VertAdv::computeVelocityVAdvTend`. Answers are unchanged with the default
`FluxThicknessType: Center`, for which the two thicknesses are the same.

## 4 Design

### 4.1 Data types and parameters

#### 4.1.1 Parameters

```yaml
Omega:
  WettingDrying:
    Enable: false
    MinLayerPseudoThickness: 0.05  # m, per active layer
    ThinColumnLower: 5.0           # m above a film, H_lo
    ThinColumnUpper: 10.0          # m above a film, H_hi
    ThinColumnViscosity: 0.1       # m^2 s^-1
    FlotationDensity: 1028.0       # kg m^-3
    ShortfallSpread: Region        # None | Neighbors | Region
  PressureGrad:
    BlendWhereNoOverlap: false
```

Omega stops at initialization if wetting and drying is enabled with an unsupported stepper, if the minimum is not
positive, if `ThinColumnUpper` is not greater than `ThinColumnLower`, or if any layer of the initial condition is thinner
than the minimum.

#### 4.1.2 Class/structs/data types

A new class holds the state shared by the steppers and the closures:

```c++
/// Thin films, the outflow limiter, and loads and sinks in thin columns
class WettingDrying {
 public:
   bool Enabled;
   Real MinLayerThick; ///< minimum pseudo-thickness per layer [m]

   Array1DReal ThinFactorCell;  ///< 0 in films, 1 in thick columns
   Array1DReal ThinFactorEdge;  ///< smaller of the two cell values
   Array2DReal OutflowFactor;   ///< limiter on edges, per layer

   Array1DReal SurfaceLoad;     ///< requested load [Pa], set by its owner
   Array1DReal CappedLoad;      ///< part passed to the dynamics [Pa]
   Array1DReal ExcessLoad;      ///< remainder, in meters of water

   Array1DReal WaterDebt;       ///< water still owed [kg m^-2], in restarts
   Array1DI4 ShortfallRegion;   ///< region label; all 1 if not supplied
};
```

`SurfaceLoad` is general: the ice-shelf cavities design fills it from land ice, and tests can read it from a file.
`WaterDebt` is the only new prognostic field. The limiter has no memory from one step to the next, so nothing else needs
to be in restarts.

### 4.2 Methods

```c++
/// Factor describing how close each column is to a film
void computeThinFactor(const Array1DReal &TotalPseudoThickness);

/// Split SurfaceLoad into CappedLoad and ExcessLoad, and close edges where
/// water cannot lift the load
void computeLoads(const Array1DReal &SshCell);

/// Meet water sinks from the column, its neighbors and its region. Returns
/// the sinks each cell can supply and updates WaterDebt
void settleSinks(const Array2DReal &PseudoThickness, const Array1DReal &Sink,
                 Real Dt);

/// Compute OutflowFactor from a transport velocity and flux thickness, against
/// the thickness at the start of the step
void computeOutflowFactor(const Array2DReal &StartThickness,
                          const Array2DReal &TransportVelocity,
                          const Array2DReal &FluxPseudoThickEdge, Real Dt);

/// Scale velocities by OutflowFactor
void limitVelocity(const Array2DReal &NormalVelocity,
                   const Array2DReal &TransportVelocity) const;

/// Offer transport lost to the limiter to other layers of the edge
void redistributeTransport(const Array2DReal &TransportVelocity) const;

/// Stop and report if any layer is below the minimum
void checkMinimum(const Array2DReal &PseudoThickness) const;
```

The barotropic limiter is a separate kernel inside the barotropic stepper, because it works on single-layer fields and the
stepper's own halo.

### 4.3 Changes to existing code

| Code | Change |
| --- | --- |
| `VertCoord::computeTargetThickness` | projected column total; blend of [](#wd-target) |
| `PseudoThicknessAuxVars` | blend of configured and upwind flux thickness |
| `RungeKutta4Stepper` | limit each stage's velocity; limit the new state in `prepareNextStep`, where the first stage's auxiliary variables are computed |
| `SplitExplicitRK2Stepper` | recompute the split from the limited velocity; limiter and redistribution in Stage 3 |
| `SplitExplicitBarotropicPCStepper` | subcycle limiter; one more halo layer per subcycle |
| `VertMix`, `KPPMix`, submesoscale eddies | thin-column factor; thin-column viscosity; implicit top drag |
| `VertAdv::computeVelocityVAdvTend` | divide by the mean edge thickness |
| `PressureGradFiniteVolume` | blend of [](#wd-pgf-blend) |
| `SfcCoupling` | add `CappedLoad` to the surface pressure, rather than overwriting it |

### 4.4 Prerequisites

These are needed but are built in their own pull requests:

| Feature | Needed for |
| --- | --- |
| target thickness from the projected column total ([Section 3.2](#32-target-thickness-with-a-minimum)) | both steppers; changes answers in all runs |
| split-explicit layer fluxes that sum to the barotropic flux with upwinding (E3SM-Project/Omega#784) | split-explicit |
| split-explicit Coriolis term that does no net work (E3SM-Project/Omega#675) | split-explicit |
| sea level prescribed at a boundary, varying in time | drying slope |
| bottom drag that depends on water depth (Manning) | drying slope |

The parabolic bowl has no forcing and no drag, so work on the limiter and RK4 can start before the last two are ready.

## 5 Verification and Testing

Thresholds marked *proposed* are starting points, to be revised once results exist.

### 5.1 CTest: limiter

Random thicknesses near the minimum, random velocities and a few dry cells, on the test meshes. Pass if, after one update,
no layer is below the minimum beyond round-off, water is conserved to round-off, a uniform tracer stays uniform, and
the factor is exactly 1 wherever a layer could supply its outflow.

This tests requirements 2.1, 2.2, 2.8 and 2.10.

### 5.2 CTest: target thickness

Columns from a film to full depth, with partial bottom cells and different movement weights. Pass if the target sums to
the column total to round-off, no layer is below the minimum, and the result is bit-for-bit the p-star target where no
layer was below the minimum.

This tests requirements 2.1, 2.4 and 2.8.

### 5.3 CTest: loads and sinks

Loads lighter and heavier than flotation, with neighbors on either side of the head that would lift the ice. Sinks that
need each of the four steps of [Section 3.7](#37-sinks-larger-than-the-water-available). Pass if:

- a load that the column can float is passed on in full, even when the column has not yet adjusted to it;
- edges open and close as [](#wd-lift-ice) requires;
- water removed plus debt equals the demand to round-off.

This tests requirements 2.6 and 2.7.

### 5.4 Polaris: thin columns at rest

A basin with a flat water surface and sloping sides that rise above it, with many layers, run for 10 days with each
stepper. A second case has a film under a load heavier than flotation beside a deep cavity. Pass if:

- with uniform temperature and salinity, speeds stay at round-off in the first case;
- with stratification and the load, speeds stay below 1 cm s⁻¹ (*proposed*);
- films do not move.

This tests requirements 2.3, 2.4, 2.5 and 2.7.

### 5.5 Polaris: parabolic bowl

Water oscillates in a parabolic basin, with a moving shoreline and an exact solution
([Thacker, 1981](https://doi.org/10.1017/S0022112081001882)). Run at 20, 10 and 5 km, as in Compass, with one layer and
with several, with each stepper. Pass if the root-mean-square error in water depth falls at close to first order, with a
fitted rate of at least 0.8 (*proposed*).

This tests requirements 2.1, 2.2, 2.3 and 2.4.

### 5.6 Polaris: drying slope

A tide floods and drains a uniform slope, with bottom drag, compared with the analytic solution and the ROMS results of
[Warner et al. (2013)](https://doi.org/10.1016/j.cageo.2013.05.004). Run the barotropic, baroclinic and convergence cases
being ported in E3SM-Project/polaris#192, with each stepper. Pass if the water level along the slope matches the analytic
solution as closely as MPAS-Ocean's does at the same resolution (*proposed*).

This tests requirements 2.1, 2.2, 2.3 and 2.5.

The split-explicit scheme is judged against the exact or reference solution in 5.5 and 5.6, not cell by cell against RK4.

### 5.7 Conservation, restart and decomposition

The two cases above are also run with restarts partway and with different numbers of tasks and threads. Pass if restarts
are exact, decomposition does not change answers, and water, heat and salt are conserved to round-off.

This tests requirements 2.2 and 2.9.

### 5.8 No effect away from thin columns

The Polaris `omega_pr` suite with wetting and drying enabled and disabled. Pass if answers are bit-for-bit the same in
every case with no thin column. The cost of enabling it is measured on one CPU and one GPU machine and reported.

This tests requirement 2.8.

## 6 Choices and Open Questions

### 6.1 Choices and what would change them

| Choice | Main reason | What would change it |
| --- | --- | --- |
| cavities require wetting and drying | one treatment of thin columns, with no digging | a cavity use that cannot afford it, or is held up by it |
| per-layer outflow limiter | column-wise limits failed in MPAS-Ocean | a multi-layer case where layers close unevenly and shear grows |
| no velocity ramp | the limiter already closes gradually, and ramps slow the filling of films | jets into films that upwinding, viscosity and drag do not control |
| 5 cm minimum per layer | 1 mm films failed next to grounding lines | coastal tests that need thinner films, or too much water held in deep films |
| one thin-column factor for all closures | all change in the same places | a closure that clearly needs its own range, most likely viscosity on shallow shelves |
| limiting every barotropic subcycle | the column cannot be overdrawn within the subcycles | cost, if one limit per step proves enough |
| centered pressure gradient where water does not overlap | no extrapolation across large distances | errors at rest under ice; the higher-order scheme could replace the blend |
| whole cells only | simpler, and enough for the target tests | grounding-line melt or coastal flooding that depends too strongly on resolution |

### 6.2 Open questions

- **Regions for the water shortfall.** Ice shelves have natural drainage basins. Coasts do not. Options include one region
  for the whole ocean, regions drawn around stretches of coast, or the nearest ice-shelf basin or river basin. Whoever
  defines them also has to supply them for every mesh. Is the third step of
  [Section 3.7](#37-sinks-larger-than-the-water-available) ever needed away from ice shelves?
- **Surface heat fluxes on films.** A film has little heat capacity, so heating or cooling over a dry cell can drive its
  temperature to extremes. Should surface heat fluxes be scaled by the thin-column factor? That would leave energy to
  return to the coupler.
- **Where the pressure gradient is blended.** The finite-volume scheme sums increments up from the sea floor, so
  extrapolation in one layer affects the layers above it. Blending the increments may work better than blending the
  final acceleration.
- **Load that changes quickly.** The cap is held for a step. A load that crosses flotation within a step can open a film
  suddenly, so the cavities design brings new loads in gradually. Is that enough?
- **Pressure below the film.** Should tides and surges enter the cap of [Section 3.6](#36-loads-heavier-than-the-water-can-float)
  by using a local sea level rather than $z = 0$?
