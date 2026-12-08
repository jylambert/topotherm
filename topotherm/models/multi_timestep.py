"""This module contains the optimization models for the multiple-timestep
district heating network design.

"""

import numpy as np
import pyomo.environ as pyo

from topotherm.models.calc import annuity
from topotherm.settings import Economics, Settings

__all__ = ["create"]


def create(
    matrices: dict,
    sets: dict,
    p_max_pipe_const,
    regression_inst,
    regression_losses,
    economics: Economics = Settings().economics,
    optimization_mode: str = "forced",
) -> pyo.ConcreteModel:
    # Hyperlink to economics delete if settings not properly formated
    """
    Create the optimization model for the thermo-hydraulic system with
    multiple time step operation.

    Parameters
    ----------
    matrices : dict
        Matrices of the district heating network with keys
        ``a_i``, ``a_src``, ``a_snk``, ``l_i``, ``q_snk``, ``flh_snk``, ``flh_src``.
    sets : dict
        Sets for the optimization, obtained from ``matrices``.
    regression_inst : dict
        Regression coefficients for the thermal capacity.
    regression_losses : dict
        Regression coefficients for the heat losses.
    economics : Economics
        Economic parameters of the system.
    optimization_mode : str
        Optimization mode, either ``'economic'`` for economic optimization
        or ``'forced'`` for forced operation.

    Returns
    -------
    pyo.ConcreteModel
        Multiple time-step optimization model.
    """

    # Check if the optimization mode is implemented
    if optimization_mode not in ["economic", "forced", "sensitivity"]:
        raise NotImplementedError(
            "Optimization mode %s not implemented" % optimization_mode
        )
    if optimization_mode == "sensitivity":
        if "q_snk_tot" not in sets.keys():
            raise ValueError(
                "total amount of heat demand to cover q_snk_tot needs" " to be defined"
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
    mdl.set_t = pyo.Set(initialize=range(matrices["q_snk"].shape[1]), doc="Time steps")
    mdl.dirs = pyo.Set(initialize=["ij", "ji"], doc="Set of pipe directions.")
    mdl.flow = pyo.Set(initialize=["in", "out"], doc="Flow direction in the pipe")

    # Define parameters
    mdl.annuity_pipes = annuity(economics.pipes_c_irr, economics.pipes_lifetime)

    def _annuity_rule(m, p):
        return annuity(
            rate=economics.source_c_irr[p],
            lifetime=economics.source_lifetime[p])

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

    mdl.forced_edges = pyo.Set(
        initialize=list(sets["connection_snk_ij"]) + list(sets["connection_snk_ji"]),
        doc="Pipes with a consumer in direction ij or ji",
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

    # Define variables
    mdl.P = pyo.Var(
        mdl.dirs,
        mdl.flow,
        mdl.set_n_i,
        mdl.set_t,
        domain= pyo.NonNegativeReals,
        initialize= lambda m, d, i, j, t: p_max_pipe_const[j],
        bounds= lambda m, d, i, j, t: (0, p_max_pipe_const[j]),
        doc="Heat power at the pipes",
    )

    mdl.P_cap = pyo.Var(mdl.set_n_i,
                        doc="Thermal capacity of each pipe",
                        domain=pyo.NonNegativeReals,
                        initialize=lambda m, j: p_max_pipe_const[j],
                        bounds=lambda m, j: (0, p_max_pipe_const[j])                        )

    # Binaries for the chosen direction of a pipe
    mdl.lambda_ = pyo.Var(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        initialize=1,
        domain=pyo.Binary,
        doc="Binary direction decisions",
    )

    # Binary building decision of a pipe
    mdl.lambda_b = pyo.Var(
        mdl.set_n_i, initialize=1,
        domain=pyo.Binary, doc="Binary building decision"
    )

    mdl.P_source = pyo.Var(
        mdl.set_n_p,
        mdl.set_t,
        doc="Thermal power of the source",
        domain=pyo.NonNegativeReals,
        bounds=lambda m, i, t: (0, economics.source_max_power[i]),
        initialize=lambda m, i, t: economics.source_max_power[i],
    )

    mdl.P_source_inst = pyo.Var(
        mdl.set_n_p,
        doc="Thermal capacity of the heat source",
        domain=pyo.NonNegativeReals,
        bounds=lambda m, i: (
            economics.source_min_power[i],
            economics.source_max_power[i],
        ),
        initialize=lambda m, i: economics.source_max_power[i],
    )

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
        if optimization_mode == "forced":
            sink = sum(matrices["q_snk"][k, t] for k in sets["a_snk_out"][j])
        elif (optimization_mode == "economic") | (optimization_mode == "sensitivity"):
            sink = sum(m.lambda_b[k] for k in sets["a_snk_out_edge"][j]) * sum(
                matrices["q_snk"][k, t] for k in sets["a_snk_out"][j]
            )
        return node_to_pipe + pipe_to_node + sources + sink == 0

    mdl.cons_nodal_balance = pyo.Constraint(
        mdl.set_n,
        mdl.set_t,
        rule=nodal_power_balance,
        doc="Nodal power balance for each time step",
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
        variable = (
            regression_losses["a"][j]
            * m.P[d, "in", j, t]
        )
        fix = regression_losses["b"][j] * m.lambda_[d, j, t]
        return flows - (variable + fix) * matrices["l_i"][j] == 0

    mdl.cons_power_balance_pipe = pyo.Constraint(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        rule=power_balance_pipe,
        doc="Power balance for each pipe and time step",
    )

    def power_bigm_P(m, d, j, t):
        lhs = m.P[d, "in", j, t] - p_max_pipe_const[j] * m.lambda_[d, j, t]
        rhs = 0
        return lhs <= rhs

    mdl.cons_power_bigm_P = pyo.Constraint(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        rule=power_bigm_P,
        doc="Big-M constraint for power flow",
    )

    def power_max_p_built_const(m, j):
        return m.P_cap[j] - p_max_pipe_const[j] * m.lambda_b[j] <= 0

    mdl.cons_power_max_P_built_const = pyo.Constraint(
        mdl.set_n_i,
        rule=power_max_p_built_const,
        doc="Maximum Powerflow constant i->j / j->i",
    )

    def power_max_p_built(m, d, j, t):
        return m.P[d, "in", j, t] - m.P_cap[j] <= 0

    mdl.cons_power_max_P_built = pyo.Constraint(
        mdl.dirs,
        mdl.set_n_i,
        mdl.set_t,
        rule=power_max_p_built,
        doc="Maximum Powerflow according to capacity i->j / j->i",
    )

    def built_usage_mapping(m, j, t):
        return m.lambda_["ij", j, t] + m.lambda_["ji", j, t] == m.lambda_b[j]

    mdl.cons_built_usage_mapping_help1 = pyo.Constraint(
        mdl.set_n_i,
        mdl.set_t,
        rule=built_usage_mapping,
        doc="Map lambda direction according to lambda_built",
    )

    def one_pipe(m, j, t):
        return m.lambda_["ij", j, t] + m.lambda_["ji", j, t] <= 1

    mdl.one_pipe = pyo.Constraint(
        mdl.set_n_i, mdl.set_t, rule=one_pipe, doc="Just one Direction for each pipe"
    )

    def connection_to_consumer_eco(m, d, j, t):
        return m.lambda_[d, j, t] <= sets[f"lambda_snk_{d}"][j]

    def connection_to_consumer_fcd(m, d, j, t):
        return m.lambda_[d, j, t] == sets[f"lambda_snk_{d}"][j]

    if (optimization_mode == "economic") | (optimization_mode == "sensitivity"):
        msg_ = """Constraint if houses have their own connection-pipe
            and set the direction (ij or ji)"""
        mdl.cons_connection_to_consumer = pyo.Constraint(
            mdl.cons, mdl.set_t, rule=connection_to_consumer_eco, doc=msg_
        )

    elif optimization_mode == "forced":
        msg_ = """Constraint if houses have their own connection-pipe
            and set the direction (ij or ji)"""
        mdl.cons_connection_to_consumer = pyo.Constraint(
            mdl.cons, mdl.set_t, rule=connection_to_consumer_fcd, doc=msg_
        )

        def connection_to_consumer_built_fcd(m, j):
            return m.lambda_b[j] >= 1

        mdl.cons_connection_forced = pyo.Constraint(
            mdl.forced_edges,
            rule=connection_to_consumer_built_fcd,
            doc="The house connection has to be built to satisfy the demand",
        )

        def total_energy_conservation(m, t):
            return (
                sum(m.P_source[k, t] for k in m.set_n_p)
                - sum(m.P["ij", "in", k, t] - m.P["ij", "out", k, t] for k in m.set_n_i)
                - sum(m.P["ji", "in", k, t] - m.P["ji", "out", k, t] for k in m.set_n_i)
                - sum(matrices["q_snk"][k, t] for k in m.set_n_c)
                == 0
            )

        mdl.cons_total_energy_cons = pyo.Constraint(
            mdl.set_t, rule=total_energy_conservation, doc="Total energy conservation"
        )

    if optimization_mode == "sensitivity":

        def total_energy_qc(m):
            return (
                sum(
                    sum(
                        m.lambda_b[j]
                        * matrices["flh_snk"][k, t]
                        * matrices["q_snk"][k, t]
                        for k, j in m.consumer_edges
                    )
                    for t in m.set_t
                )
                >= sets["q_snk_tot"]
            )

        mdl.total_energy_qc = pyo.Constraint(rule=total_energy_qc)

        # ToDo reintroduce consecutive optimizations
        #def consecutive_optimizations(m, j):
        #    """Force consistency between previous steps and the current one.
        #    This forces to connect previously connected sinks."""
        #    return m.lambda_b[j] >= sets["lambda_b_previous"][j]

        #mdl.consecutive_opt = pyo.Constraint(
        #    mdl.consumer_edges_only, rule=consecutive_optimizations
        #)

    # Changed this also into an expression and tried the new quicksum function
    def revenue_rule(m):
        return -economics.heat_price * pyo.quicksum(
            m.lambda_b[j] * matrices["flh_snk"][k, t] * matrices["q_snk"][k, t]
            for k, j in m.consumer_edges
            for t in m.set_t
        )
    mdl.revenue = pyo.Expression(rule=revenue_rule, doc="Revenue")

    mdl.is_built = pyo.Expression(
        mdl.set_n_i,
        rule=lambda m, j: m.lambda_b[j],
        doc="1 == pipe is built",
    )
    mdl.direction = pyo.Expression(
        mdl.set_n_i,
        mdl.set_t,
        rule=lambda m, j, t: m.lambda_["ij", j, t] - m.lambda_["ji", j, t],
        doc="Flow direction: 1 == ij, -1 == ji, 0 == not in use",
    )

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
        return mdl.P_cap[k]

    def pipe_var(k):
        return mdl.P_cap[k] * regression_inst["a"][k] *  matrices["l_i"][k] * mdl.annuity_pipes

    def pipe_fix(k):
        return regression_inst["b"][k] * mdl.lambda_b[k] * matrices["l_i"][k] * mdl.annuity_pipes

    mdl.pipe_capacity = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_cap(k))
    mdl.pipe_capex_var = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_var(k))
    mdl.pipe_capex_fix = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_fix(k))

    #Todo @Amedeo We could also drop mdl.pipe_capex in my opinion or is it needed in postprocessing?
    mdl.pipe_capex = pyo.Expression(mdl.set_n_i, rule=lambda m, k: pipe_var(k) + pipe_fix(k))
    # Changed this also into an expression and tried the new quicksum function (should be faster for bigger networks)
    mdl.capex_pipes = pyo.Expression(
        expr=pyo.quicksum(mdl.pipe_capex[k] for k in mdl.set_n_i),
        doc="Total CAPEX of pipes",
    )

    mdl.capex_source = pyo.Expression(
        expr=pyo.quicksum(
            mdl.P_source_inst[k]
            * mdl.economics.source_c_inv[k]
            * mdl.annuity_src[k]
            for k in mdl.set_n_p
        ),
        doc="CAPEX Source",
    )

    mdl.obj = pyo.Objective(
        expr=mdl.capex_source + mdl.capex_pipes + mdl.opex_source + mdl.revenue,
        doc="Objective function",
    )

    return mdl
