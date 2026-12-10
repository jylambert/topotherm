"""Create sets for the optimization. The sets are used to define the variables
and constraints.
"""

import numpy as np


def _as_2d(matrix) -> np.ndarray:
    """Ensure incidence/adjacency arrays are 2D (handles single-column 1D vectors)."""
    arr = np.asarray(matrix)
    return arr[:, np.newaxis] if arr.ndim == 1 else arr


def create(matrices: dict) -> dict:
    """
    Create sets for the optimization. The sets are used to define variables
    and constraints. Depending on the matrices, the sets are computed with the
    defined directions (``i -> j`` as reference).

    Parameters
    ----------
    matrices : dict
        Matrices of the district heating network with keys:
        - ``a_i`` : Incidence matrix (rows: nodes, columns: edges).
        - ``a_src`` : Adjacency matrix for producers (rows: nodes, columns: supply IDs).
        - ``a_snk`` : Adjacency matrix for sinks (rows: nodes, columns: consumer IDs).

    Returns
    -------
    dict
        Sets for the optimization containing:
        - ``connection_snk_ij`` : Indices of sinks connected to the network in direction ``i -> j``.
        - ``lambda_snk_ij`` : Binary vector (1 where sinks are connected in direction ``i -> j``).
        - ``connection_snk_ji`` : Indices of sinks connected to the network in direction ``j -> i``.
        - ``lambda_snk_ji`` : Binary vector (1 where sinks are connected in direction ``j -> i``).
        - ``a_i_out`` : Dict mapping node index → array of outgoing pipe indices (``i -> j`` is ``+1``).
        - ``a_i_in`` : Dict mapping node index → array of incoming pipe indices (``i -> j`` incoming is ``-1``).
        - ``a_src_in`` : Dict mapping producer index → array of incoming pipe indices (``-1``).
        - ``a_snk_out`` : Dict mapping consumer index → array of outgoing pipe indices (``+1``).
        - ``a_snk_out_edge`` : Dict mapping consumer index → array of adjacent edge indices.

    """
    a_i = _as_2d(matrices["a_i"])
    a_src = _as_2d(matrices["a_src"])
    a_snk = _as_2d(matrices["a_snk"])

    s = {}
    # Shapes of matrices
    s["a_i_shape"] = a_i.shape  # (rows 0, columns 1)
    s["a_src_shape"] = a_src.shape
    s["a_snk_shape"] = a_snk.shape

    # where sinks are connected to the network; plain Python ints so that the
    # values are safe as pyomo Set members / indices (pyomo >= 6.11 refuses to
    # serialize numpy scalars in ComponentUIDs)
    sinks = np.where(a_snk.sum(axis=1) == 1)[0]

    s["connection_snk_ij"] = np.where(a_i[sinks, :].sum(axis=0) == -1)[0].tolist()
    s["lambda_snk_ij"] = np.zeros(s["a_i_shape"][1])
    s["lambda_snk_ij"][s["connection_snk_ij"]] = 1

    s["connection_snk_ji"] = np.where(a_i[sinks, :].sum(axis=0) == 1)[0].tolist()
    s["lambda_snk_ji"] = np.zeros(s["a_i_shape"][1])
    s["lambda_snk_ji"][s["connection_snk_ji"]] = 1

    # create a dict with {row: [outgoing pipes], row: [ingoing pipes]}
    s["a_i_out"] = {}
    s["a_i_in"] = {}
    for i in range(s["a_i_shape"][0]):
        s["a_i_out"][i] = np.where(a_i[i, :] == 1)[0]
        s["a_i_in"][i] = np.where(a_i[i, :] == -1)[0]

    s["a_src_in"] = {}
    for i in range(s["a_src_shape"][0]):
        s["a_src_in"][i] = np.where(a_src[i, :] == -1)[0]

    s["a_snk_out"] = {}
    s["a_snk_out_edge"] = {}
    for i in range(s["a_snk_shape"][0]):
        s["a_snk_out"][i] = np.where(a_snk[i, :] == 1)[0]
        if a_snk[i, :].any() == 1:
            s["a_snk_out_edge"][i] = np.where((a_i[i, :] == 1) | (a_i[i, :] == -1))[0]
        else:
            s["a_snk_out_edge"][i] = []

    return s
