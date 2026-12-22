Methodology
=============



Linearization of heat losses and pipe investment costs
--------------------------------------------------------
 The maximal mass flow :math:`\dot{m}`  with the corresponding velocities :math:`v` of each considered piping diameter :math:`d` must be determined to linearize the maximal thermal power flow in a district heating pipe with length l. Subsequently, the heat losses of the district heating network pipes can be determined for each diameter. The relationship between the investment costs and heat losses of a pipe with regard to the maximal thermal power flow is modeled with a linear regression.

Initial Assumptions
^^^^^^^^^^^^^^^^^^^^

 * The considered heat carrier medium is liquid water and, therefore, incompressible
 * Temperature changes are assumed to be smaller than :math:`\Delta`T = 40 °C, neglecting temperature dependencies of the fluid properties (e.g.,density :math:`\rho`, heat capacity and dynamic viscosity :math:`\mu`).

Calculations
^^^^^^^^^^^^^
The following equations are used to form a full non-linear thermo-hydraulic model of a district heating pipe.

Calculating the pressure loss between the nodes :math:`i` and :math:`j`:

.. math::

  \Delta p_{ij} = f_{ij} \cdot \frac{\text{l}_{ij}}{d_{ij}} \cdot \frac{v_{ij}^2}{2} \cdot \rho

Calculating the Reynolds Number:

.. math::

  Re_{ij} = \frac{\rho \cdot v_{ij} \cdot d_{ij}}{\mu}

Calculate the friction factor for a turbulent flow (Re > 2300) with pipe roughness :math:`\epsilon`

.. math::

  f_{ij} = \left[ -1.8 \cdot \log \left( \left(\frac{\varepsilon}{3.7 \cdot d_{ij}}\right)^{1.11} + \frac{6.9}{Re_{ij}} \right) \right]^{-2}

An iterative calculation (using SciPy) is performed to determine the maximum velocity in a pipe with a given inner diameter. The specific pressure drop per meter pipe length should range from 70 Pa/m to 350 Pa/m and the initial velocity is 0.5 m/s.

.. math::

  v_{max} = \sqrt{\frac{2 \cdot \Delta p_{max} \cdot d}{f \cdot \rho}}

After calculating the maximum speed the maximum flow rate can be calculated using :math:`\dot{m} = \rho \cdot v \cdot A` with the pipe's cross-sectional area A.

The heat loss of an insulated pipe buried underground is calculated per meter of pipe at design conditions. It depends on the difference between the supply temperature :math:`T_{supply}` (``temperatures.supply``) and the undisturbed ground temperature at pipe depth :math:`T_{ground}` (``ground.temperature``):

.. math::

  \dot{q}_{loss} = \frac{T_{supply} - T_{ground}}{R}

The temperature drop of the water along the pipe is neglected, so the specific heat loss :math:`\dot{q}_{loss}` (W/m) is constant over the length of a pipe. Only the heat loss of the supply pipe is considered. This is a deliberate simplification: the heat loss of the return pipe and the mutual thermal influence of the two pipes are not included, so :math:`\dot{q}_{loss}` is not the total loss per meter of trench.

The combined thermal resistance :math:`R` of the soil and the pipe insulation per unit length (m·K/W) is:

.. math::

  R = \frac{1}{2\pi} \left( \frac{1}{k_{g}} \cdot \ln{\frac{4h}{r \cdot d_{o}}} + \frac{1}{k_{insul}} \cdot \ln{r} \right)

where :math:`d_{o}` is the outer diameter of the steel pipe, :math:`r` is the ratio of the jacket diameter to :math:`d_{o}` (so that :math:`r \cdot d_{o}` is the jacket diameter), :math:`h` is the laying depth from the ground surface to the pipe axis (``piping.depth``), and :math:`k_{g}` and :math:`k_{insul}` are the thermal conductivities of the ground (``ground.thermal_conductivity``) and the insulation (``piping.thermal_conductivity``). The thermal resistances of the steel pipe and the jacket pipe are neglected. The inner diameter :math:`d_{i}` (``piping.diameters[].inner``) is the diameter :math:`d` used in the hydraulic equations above.

.. figure:: ../img/pipe_geometry.png
   :alt: Schematic of a buried pipe with the laying depth h measured from the ground surface to the pipe axis, and a pipe cross-section showing water, steel pipe, insulation and jacket pipe with the inner diameter d_i, outer steel pipe diameter d_o, jacket diameter D, and the radii r_R = d_o/2 and r_M = D/2.

   Laying depth, diameters and radii of a buried district heating pipe (not to scale). Generated with ``docs/img/pipe_geometry.py``.

With the jacket diameter :math:`D = r \cdot d_{o}`, the ground term :math:`\ln(4h / D)` approximates the exact solution :math:`\text{arcosh}(2h / D)` for a pipe with a uniform surface temperature below a ground surface of uniform temperature [#helbig]_. Expressed with the jacket radius :math:`r_{M} = D / 2`, the same term is :math:`\ln(2h / r_{M})`. Note that :math:`r` without an index is the diameter ratio, not a radius. The implementation, :py:func:`topotherm.hydraulic.thermal_resistance`, returns the reciprocal :math:`1/R` in W/(m·K).

.. [#helbig] Helbig, U., Weidlich, I. (2021), *Wärme- und Kälteschutz von Rohrleitungen*, in: Horlacher, H., Helbig, U. (eds.), *Rohrleitungen*, Springer, eq. 19 and 24. https://doi.org/10.1007/978-3-642-45027-3_56-2

Linear regression
^^^^^^^^^^^^^^^^^^

To represent the piping diameters in a MILP, they are simplified to continuous and linear. The linearization has the form of :math:`y = a \cdot x + b`, where :math:`y` is the dependent variable, :math:`x` is the independent variable, and the factors :math:`a` and :math:`b` are the regression coefficients.

Both regressions use the maximal thermal power flow of each available diameter as :math:`x`. The dependent variable :math:`y` is the specific heat loss :math:`\dot{q}_{loss}` for the thermal losses, and the specific pipe costs assigned by the user (``piping.diameters[].cost``) for the investment costs.

.. figure:: ../img/regression.png
   :alt: Two scatter plots of heat losses in W/m and investment costs in €/m against thermal capacity in MW for each nominal diameter, each with its linear regression line.

   Linear regressions of the specific heat losses (left) and investment costs (right) for the default settings (DN 25 to DN 600). Generated with ``docs/img/regression.py``.

Mixed-integer formulations for district heating network design
---------------------------------------------------------------

Graphical representation
^^^^^^^^^^^^^^^^^^^^^^^^^

A graph representation of a district heating network is used to represent pipes, internal nodes, supply, and sinks. The pipes correspond to the graph's edges and the network's junctions to the nodes. The network consists of a feed and return network with edges of opposite directions. This superstructure contains all possible connections and pathways from the heat source to the sinks.

.. figure:: ../img/graph.png

Single Time Step Formulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The bidirectionality of the network (two edges per pipe) is explicitly considered and modeled in the single time step formulation of topotherm. In order to allow flows in the opposite direction, every potential pipe :math:`ij` is also modeled in the direction :math:`ji`.

* The heat balance of the pipe

.. math::

  \dot{Q}_{ij,0} - \dot{Q}_{ij,1} -\left(a_{therm} \cdot \dot{Q}_{ij,0} + b_{therm} \cdot \lambda_{ij} \right) \cdot \text{l}_{ij}  = 0  \qquad \forall ij \in \mathcal{A}_{int}

Note: thermal losses are determined by the linear regression coefficients :math:`a_{therm}` and :math:`b_{therm}` while the binary variable :math:`\lambda_{ij}` represents the flow direction of the considered pipe.

* A big-M constraint is formulated to enforce zero thermal power flow if the direction :math:`ij` is not used.

.. math::

 \dot{Q}_{ij,0} \leq \dot{Q}_{max,cons} \cdot \lambda_{ij} \qquad \forall ij \in {\mathcal{A}_{int}}


* Each consumer connection to the district heating grid is modeled as unidirectional, and thus no heat feed-in from a consumer is possible. Consequently, the node energy conservation is formulated as follows:

.. math::

  \dot{Q}_{ni,0} - \dot{Q}_{jn,1} - \dot{Q}_{c,n} + \dot{Q}_{p,n} = 0 \qquad \forall n \in \mathcal{N}, \; (ni, jn) \in  {\mathcal{A}_{int}}

* Enforcement of unidirectional use of a pipe:

.. math::

  \lambda_{ij} + \lambda_{ji} \leq 1 \qquad \forall ij \in {\mathcal{A}_{int}} \;

The annuity method distributes investment costs of pipes or heat sources over the defined life span :math:`n_{years}` with an interest rate :math:`w`.

.. math::

  an = \frac{(1+w)^{n_{years}} \cdot w}{(1+w)^{n_{years}} -1}

Finally, the objective function minimizes the district heating network's total investment and operational costs. The investment costs are determined by the linear regression factors :math:`a_{cost}` and :math:`b_{cost}`. By introducing full load hours flh, the investment and operational costs are weighted.

.. math::

 \text{min} \; \bigg\{& \sum_{p \in {\mathcal{N}_p}} {\dot{Q}_{\text{inst},p}} \cdot {c_{\text{inv},p}} \cdot an_p  + \sum_{p \in {\mathcal{N}_p}} \dot{Q}_{p} \cdot {c_{\text{fuel},p}} \cdot {\text{flh}}  \\ & + \sum_{ij \in \mathcal{A}_{int}} \left(a_{cost} \cdot (\dot{Q}_{ij,0}+\dot{Q}_{ji,0}) + b_{cost} \cdot (\lambda_{ij}+\lambda_{ji}) \right) \cdot {\text{l}_{ij}} \cdot an_{pipe} \bigg\}

Multiple Time Step Formulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In order to optimize district heating systems with multiple time steps and changing flow directions, the sts formulation needs to be expanded. Not only the bidirectional operation of the pipe has to be modeled, but also a binary variable has to be incorporated to model the decision if a pipe is built independent of the flow direction. As with the sts formulation, only equations in direction :math:`ij` are provided below and :math:`t` refers to the set of all considered hourly timesteps.

The constraints of mts are as follows:

* The heating power balance of each pipe (aligned with the STS loss linearization):

.. math::

  \dot{Q}_{ij,0}[t] - \dot{Q}_{ij,1}[t] - \left(a_{therm} \cdot \dot{Q}_{ij,0}[t] + b_{therm} \cdot \lambda_{ij}[t]\right) \cdot \text{l}_{ij} = 0  \qquad \forall ij \in {\mathcal{A}_{int}}, \forall t \in \mathcal{T}

* Mapping between flow direction in each time step and the pipe building decision (ensuring a built pipe is active in exactly one direction per time step):

.. math::

  \lambda_{ij}[t] + \lambda_{ji}[t] = \lambda_{\text{built},ij} \qquad \forall ij \in {\mathcal{A}_{int}}, \forall t \in \mathcal{T}

* Zero thermal flow if the direction :math:`ij` of a pipe is not used.

.. math::

  \dot{Q}_{ij,0}[t] \leq \dot{Q}_{max,cons} \cdot \lambda_{ij}[t] \qquad \forall ij \in {\mathcal{A}_{int}}, \forall t \in \mathcal{T}

* The maximal thermal power inflow ̇at each time step is limited to the maximal thermal capacity of a pipe and to the binary decision.

.. math::

  &\dot{Q}_{ij,0}[t] \leq {\dot{Q}_{\text{cap},ij}} \qquad & \forall ij \in {\mathcal{A}_{int}}, \forall t \in \mathcal{T} \\ & {\dot{Q}_{\text{cap},ij}} \leq \dot{Q}_{max,cons} \cdot {\lambda_{\text{built},ij}} \qquad & \forall ij \in {\mathcal{A}_{int}}

Objective function:

.. math::

  \text{min} \;  \bigg\{& \sum_{p \in \mathcal{N}_{p}} \dot{Q}_{\text{inst},p} \cdot c_{\text{inv},p} \cdot an_p  + \sum_{t \in \mathcal{T}} \sum_{p \in \mathcal{N}_{p}} \dot{Q}_{p}[t] \cdot c_{\text{fuel},p} \cdot \text{flh}   \\ & + \sum_{ij \in \mathcal{A}_{int}} \left(a_{cost} \cdot \dot{Q}_{\text{cap},ij} + b_{cost} \cdot \lambda_{\text{built},p} \right) \cdot \text{l}_{ij} \cdot an_{pipe} \bigg\}


The forced expansion is modified for an economic expansion by eliminating the constraints of all sink connections and modifying the objective function with economic indicators, such as revenue maximization.

Assumptions of the multiple time step formulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

 * The flow direction of a pipe is re-decided in every time step (``λ_ij[t]``), while the decision if a pipe is built (``λ_built``) and with it the maximal thermal capacity :math:`\dot{Q}_{\text{cap},ij}`, is taken once for all time steps.
 * The full load hours of each source are derived automatically as the demand-weighted mean of the sinks per time step.
 * The same linear regressions for thermal losses and investment costs as in the single time step formulation apply.

Sensitivity formulation
^^^^^^^^^^^^^^^^^^^^^^^^

Both the single and the multiple time step formulation can run in a sensitivity mode (``optimization_mode="sensitivity"``). As in the economic expansion, the constraint that every consumer has to be connected is eliminated: the demand of a consumer only enters the nodal balance if its connection pipe is built. One additional constraint enforces a minimum total amount of delivered heat energy, with the quota :math:`\dot{Q}_{\text{tot}}` provided by the user through the model sets (``q_snk_tot``):

.. math::

  \sum_{c \in \mathcal{N}_c} \lambda_{\text{built},c} \cdot \text{flh}_{c} \cdot \dot{Q}_{c} \geq \dot{Q}_{\text{tot}}

The model then selects the cheapest set of consumers to connect that satisfies the coverage quota. Assumptions:

 * The quota :math:`\dot{Q}_{\text{tot}}` is given in kWh and weighted by the full load hours of each consumer, as in the economic formulation.
 * The mode is intended for sensitivity analyses of connection decisions; the resulting economics are sensitivity values and should not be used as regression targets.

Units and economic parameters
-----------------------------

Source of truth is ``topotherm.settings.Economics``. Power is in kW, energy
(:math:`\dot{Q} \cdot \text{flh}`) in kWh, money in € or €/year:

.. list-table::
   :header-rows: 1

   * - Quantity
     - Settings field / YAML key
     - Unit
     - Used as
   * - Heat production cost
     - ``economics.source_price``
     - €/kWh
     - ``P_source[k,t] * source_price[k][t] * flh_src[k,t]`` (OPEX)
   * - Heat selling price
     - ``economics.heat_price``
     - €/kWh
     - ``heat_price * q_snk * flh_snk`` (revenue)
   * - Source investment cost
     - ``economics.source_c_inv``
     - €/kW_th
     - ``P_source_inst[k] * source_c_inv[k] * annuity`` (CAPEX)
   * - Pipe investment cost
     - ``piping.diameters[].cost``
     - €/m
     - regression ``a_cost``, ``b_cost`` per metre, is annualized in the model