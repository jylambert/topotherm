"""
This module contains the optimization models for the single-timestep
district heating network design.
"""

import numpy as np
import pyomo.environ as pyo

from topotherm.models.calc import annuity
from topotherm.settings import Economics, Settings


def create(
    matrices: dict,
    sets: dict,
    p_max_pipe_const,
    regression_inst: dict,
    regression_losses: dict,
    economics: Economics = Settings().economics,
    optimization_mode: str = "forced",
):
    """
    Create the optimization model for the thermo-hydraulic coupled with
    single time step operation.

    Parameters
    ----------
    matrices : dict
        Dictionary with the matrices of the district heating network with keys
        ``a_i``, ``a_src``, ``a_snk``, ``l_i``, ``q_snk``, ``flh_snk``, ``flh_src``.
    sets : dict
        Dictionary with the sets for the optimization, obtained from ``matrices``.
    regression_inst : dict
        Dictionary with the regression coefficients for the thermal capacity.
    regression_losses : dict
        Dictionary with the regression coefficients for the heat losses.
    economics : topotherm.settings.Economics
        Object with the economic parameters.
    optimization_mode : str
        Optimization mode, either ``'economic'`` for economic or ``'forced'``
        for forced operation.

    Returns
    -------
    pyomo.environ.ConcreteModel
        pyomo model.
    """
    # Check if the optimization mode is implemented
    if optimization_mode not in ["economic", "forced", "sensitivity"]:
        raise NotImplementedError(
            "Optimization mode %s not implemented" % optimization_mode
        )
    if optimization_mode == "sensitivity":
        if "q_snk_tot" not in sets.keys():
            raise ValueError(
                "total amount of heat demand to cover q_snk_tot needs to be defined"
            )

    # Initialize model
    mdl = pyo.ConcreteModel()
    mdl.matrices = matrices
    mdl.economics = economics
    mdl.sets = sets
    mdl.optimization_mode = optimization_mode

    # Define index sets
    mdl.set_n_i = pyo.Set(
        initialize=range(sets["a_i_shape"][1]),
        doc="Number of pipe connections supply/return line",
    )
    mdl.set_n_p = pyo.Set(
        initialize=range(sets["a_src_shape"][1]), doc="Number of producers"
    )
    mdl.set_n_c = pyo.Set(
        initialize=range(sets["a_snk_shape"][1]), doc="Number of consumers"
    )
    mdl.set_n = pyo.Set(
        initialize=range(sets["a_i_shape"][0]), doc="Nodes in supply/return line"
    )
    mdl.set_t = pyo.Set(initialize=[0], doc="Time steps")
    mdl.dirs = pyo.Set(initialize=["ij", "ji"], doc="Set of pipe directions.")
    mdl.flow = pyo.Set(initialize=["in", "out"], doc="Flow direction in the pipe")
    mdl.set_con_ij = pyo.Set(
        initialize=sets["connection_snk_ij"], doc="Pipes with consumer in direction ij"
    )
    mdl.set_con_ji = pyo.Set(
        initialize=sets["connection_snk_ji"], doc="Pipes with consumer in direction ji"
    )

    mdl.consumer_edges = pyo.Set(
        initialize=[
            (
                i,
                np.where(
                    (
                        matrices["a_i"][
                            np.where(matrices["a_snk"][:, i] == 1)[0].item(), :
                        ]
                        == 1
                    )
                    | (
                        matrices["a_i"][
                            np.where(matrices["a_snk"][:, i] == 1)[0].item(), :
                        ]
                        == -1
                    )
                )[0].item(),
            )
            for i in range(sets["a_snk_shape"][1])
        ],
        dimen=2,
        doc="Assign to each consumer the corresponding pipe",
    )

    mdl.consumer_edges_only = pyo.Set(
        initialize=[
            np.where(
                (
                    matrices["a_i"][np.where(matrices["a_snk"][:, i] == 1)[0].item(), :]
                    == 1
                )
                | (
                    matrices["a_i"][np.where(matrices["a_snk"][:, i] == 1)[0].item(), :]
                    == -1
                )
            )[0].item()
            for i in range(sets["a_snk_shape"][1])
        ]
    )

    # Define parameters
    mdl.annuity_pipes = annuity(economics.pipes_c_irr, economics.pipes_lifetime)

    def _annuity_rule(m, p):
        return annuity(
            rate=economics.source_c_irr[p], lifetime=economics.source_lifetime[p]
        )

    mdl.annuity_src = pyo.Param(
        mdl.set_n_p,
        initialize=_annuity_rule,
        within=pyo.NonNegativeReals,
        doc="Source-side annuity factor [-]",
    )

    # Define the combined set for pipes with consumers in both directions
    mdl.cons = pyo.Set(
        initialize=[("ij", edge) for edge in sets["connection_snk_ij"]]
        + [("ji", edge) for edge in sets["connection_snk_ji"]],
        dimen=2,
        doc="Pipes with consumer in both directions",
    )

    # Define variables
    mdl.P = pyo.Var(
        mdl.dirs,
        mdl.flow,
        mdl.set_n_i,
        mdl.set_t,
        domain=pyo.NonNegativeReals,
        initialize=lambda m, d, i, j, t: p_max_pipe_const[j],
        bounds=lambda m, d, i, j, t: (0, p_max_pipe_const[j]),
        doc="Heat power at the pipes",
    )

    # Building decisions of a pipe
    mdl.lambda_ = pyo.Var(
        mdl.dirs,
        mdl.set_n_i,
        initialize=1,
        domain=pyo.Binary,
        doc="Binary direction decisions",
    )

    # Definition of thermal power for each time step and each source
    mdl.P_source = pyo.Var(
        mdl.set_n_p,
        mdl.set_t,
        doc="Thermal power of the source",
        domain=pyo.NonNegativeReals,
        bounds=lambda m, i, t: (0, economics.source_max_power[i]),
        initialize=lambda m, i, t: economics.source_max_power[i],
    )

    # Definition of thermal capacity of each source
    mdl.P_source_inst = pyo.Var(
        mdl.set_n_p,
        doc="Thermal capacity of the heat source",
        domain=pyo.NonNegativeReals,
        bounds=lambda _, i: (
            economics.source_min_power[i],
            economics.source_max_power[i],
        ),
        initialize=lambda _, i: economics.source_max_power[i],
    )

    # Definition of constraints
    def heat_source_inst(m, j, t):
        """Never exceed the installed capacity of the heat source."""
        return m.P_source[j, t] <= m.P_source_inst[j]

    mdl.cons_heat_source_inst = pyo.Constraint(
        mdl.set_n_p,
        mdl.set_t,
        rule=heat_source_inst,
        doc="Upper bound for the heat source supply delivery",
    )

    def nodal_power_balance(m, j, t):
        """REFERENCE DIRECTION: left to right
                P_ji, in            P_ji, out
        PIPE    <-------    NODE    <-------    PIPE
                ------->            ------->
                P_ij, out           P_ij, in

        Energy balance system: out - in = 0
        """
        pipe_to_node = sum(
            m.P["ji", "in", k, t] - m.P["ij", "out", k, t] for k in sets["a_i_in"][j]
        )
        node_to_pipe = sum(
            m.P["ij", "in", k, t] - m.P["ji", "out", k, t] for k in sets["a_i_out"][j]
        )
        sources = sum(-m.P_source[k, t] for k in sets["a_src_in"][j])
        sink = 0
        if len(sets["a_i_in"][j]) == 0 and len(sets["a_i_out"][j]) == 0:
            raise ValueError("Node %s is not connected. Check preprocessing." % j)
        if mdl.optimization_mode == "forced":
            sink = sum(matrices["q_snk"][k, t] for k in sets["a_snk_out"][j])
        elif (mdl.optimization_mode == "economic") | (
            mdl.optimization_mode == "sensitivity"
        ):
            sink = sum(
                (m.lambda_["ij", sets["a_i_in"][j][0]]) * matrices["q_snk"][k, t]
                for k in sets["a_snk_out"][j]
                if len(sets["a_i_in"][j]) > 0
            ) + sum(
                (m.lambda_["ji", sets["a_i_out"][j][0]]) * matrices["q_snk"][k, t]
                for k in sets["a_snk_out"][j]
                if len(sets["a_i_out"][j]) > 0
            )
        expr = node_to_pipe + pipe_to_node + sources + sink == 0
        return expr

    mdl.cons_nodal_balance = pyo.Constraint(
        mdl.set_n, mdl.set_t, rule=nodal_power_balance, doc="Nodal Power Balance"
    )

    def power_balance_pipe(m, d, j, t):
        """Power balance for the pipes.

        P_ji, out            P_ji, in
        <-------    PIPE    <-------
        ------->            ------->
        P_ij, in            P_ij, out

        """
        # flows into and out of pipe
        flows = m.P[d, "in", j, t] - m.P[d, "out", j, t]
        # thermal losses calculation
        variable = regression_losses["a"][j] * m.P[d, "in", j, t]
        fix = regression_losses["b"][j] * m.lambda_[d, j]
        return flows - (variable + fix) * matrices["l_i"][j] == 0

    mdl.cons_power_balance_pipe = pyo.Constraint(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        rule=power_balance_pipe,
        doc="Power balance pipe",
    )

    def power_bigm_P(m, d, j, t):
        lhs = m.P[d, "in", j, t] - p_max_pipe_const[j] * m.lambda_[d, j]
        rhs = 0
        return lhs <= rhs

    mdl.cons_power_bigm_P = pyo.Constraint(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        rule=power_bigm_P,
        doc="Big-M constraint for power flow",
    )

    def connection_to_consumer_eco(m, d, j):
        return m.lambda_[d, j] <= sets[f"lambda_snk_{d}"][j]

    def connection_to_consumer_fcd(m, d, j):
        return m.lambda_[d, j] == sets[f"lambda_snk_{d}"][j]

    if (optimization_mode == "economic") | (optimization_mode == "sensitivity"):
        msg_ = """Constraint if houses have their own connection-pipe
            and set the direction (ij)"""
        mdl.cons_connection_to_consumer = pyo.Constraint(
            mdl.cons, rule=connection_to_consumer_eco, doc=msg_
        )
    elif optimization_mode == "forced":
        msg_ = """Constraint if houses have their own connection-pipe
            and set the direction (ij)"""
        mdl.cons_connection_to_consumer = pyo.Constraint(
            mdl.cons, rule=connection_to_consumer_fcd, doc=msg_
        )

    def one_pipe(m, j):
        return m.lambda_["ij", j] + m.lambda_["ji", j] <= 1

    mdl.one_pipe = pyo.Constraint(
        mdl.set_n_i, rule=one_pipe, doc="Just one Direction for each pipe"
    )

    mdl.is_built = pyo.Expression(
        mdl.set_n_i,
        rule=lambda m, j: mdl.lambda_["ij", j] + mdl.lambda_["ji", j],
        doc="direction sum; 1 == pipe in use",
    )

    mdl.direction = pyo.Expression(
        mdl.set_n_i,
        mdl.set_t,
        rule=lambda m, j, t: m.lambda_["ij", j] - m.lambda_["ji", j],
        doc="Flow direction: 1 == ij, -1 == ji, 0 == not in use",
    )

    # TODO: Develop total energy conservation equation for the eco mode
    # (testing needed if beneficial)
    if optimization_mode == "forced":

        def total_energy_cons(m, t):
            sources = sum(m.P_source[k, t] for k in m.set_n_p)
            pipes_ij = sum(
                m.P["ij", "in", k, t] - m.P["ij", "out", k, t] for k in m.set_n_i
            )
            pipes_ji = sum(
                m.P["ji", "in", k, t] - m.P["ji", "out", k, t] for k in m.set_n_i
            )
            demand = sum(matrices["q_snk"][k, t] for k in m.set_n_c)
            return sources - pipes_ij - pipes_ji - demand == 0

        mdl.cons_total_energy_cons = pyo.Constraint(
            mdl.set_t, rule=total_energy_cons, doc="Total energy conservation"
        )

    if optimization_mode == "sensitivity":

        def total_energy_qc(m):
            total = 0

            for t in mdl.set_t:
                # 'ij' direction
                for j in mdl.set_con_ij:
                    # nodes incoming in ij: a_i[:, j] == -1
                    neg_indices = np.where(matrices["a_i"][:, j] == -1)[0]
                    # consumer indices in ij directions at negative nodes
                    sink_indices = np.where(matrices["a_snk"][neg_indices, :][0] == 1)[
                        0
                    ]

                    energy_ij = (
                        m.lambda_["ij", j]
                        * matrices["q_snk"][sink_indices, t]
                        * matrices["flh_snk"][sink_indices, t]
                    )
                    total += energy_ij

                # 'ji' direction,
                for j in mdl.set_con_ji:
                    # same in other direction, i.e., 1 instead of -1
                    pos_indices = np.where(matrices["a_i"][:, j] == 1)[0]
                    sink_indices = np.where(matrices["a_snk"][pos_indices, :][0] == 1)[
                        0
                    ]

                    energy_ji = (
                        m.lambda_["ji", j]
                        * matrices["q_snk"][sink_indices, t]
                        * matrices["flh_snk"][sink_indices, t]
                    )
                    total += energy_ji

            return total >= sets["q_snk_tot"]

        mdl.total_energy_qc = pyo.Constraint(rule=total_energy_qc)

        # ToDo reintroduce consecutive optimizations
        # def consecutive_optimizations(m, j):
        #    """Force consistency between previous steps and the current one.
        #    This forces to connect previously connected sinks."""
        #    return (
        #        sets["lambda_b_previous"][j] <= m.lambda_["ij", j] + m.lambda_["ji", j]
        #    )

        # mdl.consecutive_opt = pyo.Constraint(
        #    mdl.consumer_edges_only, rule=consecutive_optimizations
        # )

    # Changed this also into an expression and tried the new quicksum function
    def revenue_rule(m):
        total = 0
        for t in m.set_t:
            for j in m.set_n:
                for k in sets["a_snk_out"][j]:
                    if len(sets["a_i_in"][j]) > 0:
                        total += (
                            m.lambda_["ij", sets["a_i_in"][j].item()]
                            * matrices["flh_snk"][k, t]
                            * matrices["q_snk"][k, t]
                        )
                    if len(sets["a_i_out"][j]) > 0:
                        total += (
                            m.lambda_["ji", sets["a_i_out"][j].item()]
                            * matrices["flh_snk"][k, t]
                            * matrices["q_snk"][k, t]
                        )
        return -m.economics.heat_price * total

    mdl.revenue = pyo.Expression(rule=revenue_rule, doc="Revenue")

    # Changed this also into an expression and tried the new quicksum function (should be faster for bigger networks)
    mdl.opex_source = pyo.Expression(
        expr=pyo.quicksum(
            mdl.P_source[k, t]
            * economics.source_price[k][t]
            * matrices["flh_src"][k, t]
            for t in mdl.set_t
            for k in mdl.set_n_p
        ),
        doc="OPEX Source",
    )

    def pipe_cap(k):
        return mdl.P["ij", "in", k, 0] + mdl.P["ji", "in", k, 0]

    # CAREFUL HARDCODED FOR 0 TIME STEPS
    def pipe_var(k):
        return (
            pipe_cap(k)
            * regression_inst["a"][k]
            * matrices["l_i"][k]
            * mdl.annuity_pipes
        )

    def pipe_fix(k):
        return (
            regression_inst["b"][k]
            * (mdl.lambda_["ij", k] + mdl.lambda_["ji", k])
            * matrices["l_i"][k]
            * mdl.annuity_pipes
        )

    mdl.pipe_capacity = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_cap(k))
    mdl.pipe_capex_var = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_var(k))
    mdl.pipe_capex_fix = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_fix(k))

    # Todo @Amedeo We could also drop mdl.pipe_capex in my opinion or is it needed in postprocessing?
    mdl.pipe_capex = pyo.Expression(
        mdl.set_n_i, rule=lambda m, k: pipe_var(k) + pipe_fix(k)
    )
    # Changed this also into an expression and tried the new quicksum function (should be faster for bigger networks)
    mdl.capex_pipes = pyo.Expression(
        expr=pyo.quicksum(mdl.pipe_capex[k] for k in mdl.set_n_i),
        doc="Total CAPEX of pipes",
    )

    mdl.capex_source = pyo.Expression(
        expr=pyo.quicksum(
            mdl.P_source_inst[k] * mdl.economics.source_c_inv[k] * mdl.annuity_src[k]
            for k in mdl.set_n_p
        ),
        doc="CAPEX Source",
    )

    mdl.obj = pyo.Objective(
        expr=mdl.capex_source + mdl.capex_pipes + mdl.opex_source + mdl.revenue,
        doc="Objective function",
    )
    return mdl
