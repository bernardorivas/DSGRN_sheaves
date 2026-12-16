### Continuation.py
### MIT LICENSE 2024 Alex Dowling

from itertools import combinations
from operator import index as _index

import DSGRN
import numpy as np
import pychomp

from .CechCell import CechCell, top_cech_cell
from .Sheaf import Sheaf
from ._blowup import gradient_pruning as _gradient_pruning, morse_supports as _morse_supports


class _FaceGraph:
    """Cubical transition graph without an arbitrary endpoint's wall labels."""

    def __init__(self, grid, level):
        self.blowup_complex = grid
        self.dim = grid.dimension()
        self.level = level
        self.legacy = False
        self.digraph = pychomp.DiGraph()
        for x in grid(self.dim):
            self.digraph.add_vertex(x)

    def complex(self):
        return self.blowup_complex

    def adjacencies(self):
        return self.digraph.adjacencies

    def adjacency_lists(self):
        return self.digraph.adjacency_lists

    def digraph_verts(self):
        return self.digraph.vertices()

    def digraph_edges(self):
        return self.digraph.edges()


def _grid_boxes(parameter_graph):
    network = parameter_graph.network()
    # Ordinary thresholds, one dummy threshold for a leaf, plus the padding.
    return [2 * (max(1, len(network.outputs(n))) + 2) for n in range(network.size())]


def blank_stg(parameter_graph):
    """Allocate just the common cubical grid and empty outgoing rows."""
    return _FaceGraph(pychomp.CubicalComplex(_grid_boxes(parameter_graph)), None)


def stg_union(stg_list, parameter_graph):
    """Union the given rook-field transitions row by row on the common grid.

    The returned graph has no endpoint labelling. Its SCCs and grading are
    computed from the union itself when constructing the sheaf.
    """
    graphs = list(stg_list)
    if not graphs:
        return blank_stg(parameter_graph)
    boxes = _grid_boxes(parameter_graph)
    levels = set()
    for stg in graphs:
        if not isinstance(stg, (DSGRN.Blowup.CubicalBlowupGraph, _FaceGraph)) or stg.legacy:
            raise ValueError("Expected cubical rook-field maps with legacy=False")
        if stg.complex().boxes() != boxes:
            raise ValueError("All transition graphs must use the parameter graph's cubical grid")
        if stg.level is not None:
            levels.add(stg.level)
    if len(levels) > 1:
        raise ValueError("Cannot union different rook-field levels")
    result = _FaceGraph(graphs[0].complex(), next(iter(levels), None))
    rows = [stg.adjacency_lists() for stg in graphs]
    for x, row in result.adjacency_lists().items():
        for source in rows:
            row.update(source[x])
    return result


def build_parameter_complex(parameter_graph, parameter_indices=None, dim=None,
                            length_cap=2, level=3):
    """Return the parameter-cell DAG and the rook-field map on each cell.

    Top cells use the requested cubical rule level (F3 by default). Each
    lower cell receives the union of the incident endpoint maps. Supply
    selected indices for a local computation on a large parameter graph.
    """
    param_dim = parameter_graph.dimension()
    if dim is None:
        dim = param_dim
    if parameter_indices is None:
        parameter_indices = range(parameter_graph.size())
    indices = sorted({_index(i) for i in parameter_indices})
    if not indices or indices[0] < 0 or indices[-1] >= parameter_graph.size():
        raise ValueError("Provide at least one parameter and use valid parameter indices")
    if dim < 0:
        raise ValueError("The dimension must be nonnegative")
    if level not in range(5):
        raise ValueError("Expected a cubical rule level from 0 to 4")

    pc = pychomp.DirectedAcyclicGraph()
    top = {}
    stgs = {}
    for i in indices:
        cell = top[i] = top_cech_cell(parameter_graph, i, dim)
        pc.add_vertex(cell)
        stgs[cell] = DSGRN.Blowup.CubicalBlowupGraph(
            parameter_graph.parameter(i), level=level, legacy=False)

    # Preserve the Cech construction, including the one-sided boundary cells.
    # A face can be reached by several joins. Collect all sources first so
    # even a high-dimensional face is materialized only once.
    neighbors = {}
    for i in indices:
        adjacent = sorted(j for j in parameter_graph.adjacencies(i, "codim1") if j in top)
        neighbors[i] = adjacent + [i] * max(0, dim + 1 - len(adjacent))
    sources = {}
    for codim in range(1, dim + 1):
        for i in indices:
            for combo in combinations(neighbors[i], codim):
                others = [top[j] for j in combo]
                cells = others + [top[i]]
                if codim >= length_cap and any(
                    len({c[d] for c in cells}) > length_cap for d in range(param_dim)
                ):
                    continue
                joined = top[i].join(others, dim - codim)
                cell = joined.permute()
                pc.add_vertex(cell)
                sources.setdefault(cell, set()).update((i, *combo))
                for child in joined.get_child_cells():
                    child = child.permute()
                    if child in pc.vertices():
                        pc.add_edge(cell, child)
                expanded = CechCell(cell.inequality_sets, cell.dim + 1, cell.labels)
                if expanded in pc.vertices():
                    pc.add_edge(cell, expanded)

    # Process higher cells first, including children reached via other joins.
    for cell, ids in sources.items():
        for child in pc.adjacencies(cell):
            if child in sources:
                ids.update(sources[child])
        maps = [stgs[top[i]] for i in sorted(ids)]
        stgs[cell] = maps[0] if len(maps) == 1 else stg_union(maps, parameter_graph)
    return pc, stgs


def morse_restriction(stalk_0, stalk_1):
    """Rows index target sets and columns index source sets containing them."""
    return [[int(target.issubset(source)) for source in stalk_0] for target in stalk_1]


def _restriction_matrix(source, target):
    """Exploit disjoint SCC supports to find the one possible parent per row."""
    owners = {x: j for j, cells in enumerate(source) for x in cells}
    matrix = np.zeros((len(target), len(source)), dtype=np.uint8)
    for i, cells in enumerate(target):
        j = owners.get(next(iter(cells)))
        if j is not None and cells.issubset(source[j]):
            matrix[i, j] = 1
    return matrix


def attractor_sheaf(parameter_complex, stg_dict, prune_grad='none'):
    """Build the GF(2) sheaf of Morse-set supports and containment maps.

    Use 'some' for gradient pruning on top parameter cells only. The default
    'none' preserves unpruned stalks. 'all' requires a single labelling at
    every cell and is undefined on a union of distinct endpoint maps.
    """
    dim = max(cell.dim for cell in parameter_complex.vertices())
    grading = [set() for _ in range(dim + 1)]
    stalks = {}
    grades = {}
    # A one-sided boundary may have precisely the same map and pruning as
    # its endpoint. Reuse that result within this construction only.
    supports = {}
    for cell in parameter_complex.vertices():
        stg = stg_dict[cell]
        prune = _gradient_pruning(prune_grad, cell, dim)
        key = (stg, prune)
        if key not in supports:
            supports[key] = _morse_supports(stg, prune)
        groups = supports[key]
        grades[cell] = sorted(groups)
        stalks[cell] = [groups[v] for v in grades[cell]]
        grading[cell.dim].add(cell)
    restrictions = {(a, b): _restriction_matrix(stalks[a], stalks[b])
                    for a, b in parameter_complex.edges()}
    return Sheaf(pychomp.Poset(parameter_complex), grading, stalks, restrictions, morse_grades=grades)
