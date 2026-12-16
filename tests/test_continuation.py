"""Compare edge sheaves with full PyCHomP reductions on the same grids."""

import DSGRN
import pychomp
import pytest

import DSGRN_sheaves as sheaves
from DSGRN_sheaves._blowup import graph_and_grading


MIXED = "X : (X)(~Y)\nY : (X)(Y)"
TOGGLE = "X : ~Y\nY : ~X"


def reference_stalk(stg, graph, prune):
    """Use the given adjacency iteration order for PyCHomP's SCC numbering."""
    grid = stg.complex()
    dag, grading = pychomp.FlowGradedComplex(grid, stg.digraph.adjacencies)
    matrix = pychomp.ConnectionMatrix(grading)
    expected = DSGRN.Blowup.MorseGraph(stg, dag, grading, matrix, prune_grad=prune)

    _, actual = graph_and_grading(stg, prune)
    assert [actual.value(x) for x in grid] == [grading.value(x) for x in grid]
    assert graph.vertices() == expected.vertices()
    assert set(graph.edges()) == set(expected.edges())
    for v in expected.vertices():
        assert graph.vertex_label(v) == expected.vertex_label(v)
    # morse_nodes_from_section indexes each basis in ascending grade order.
    return [frozenset(x for x in grid(grid.dimension()) if grading.value(x) == v)
            for v in sorted(expected.vertices())]


@pytest.mark.parametrize("level", range(4))
@pytest.mark.parametrize("spec,pair", [
    pytest.param(MIXED, (26, 426), id="threshold-swap"),
    pytest.param(MIXED, (27, 47), id="logic-change"),
    pytest.param(TOGGLE, (1, 4), id="toggle"),
])
def test_edge_sheaf(spec, pair, level):
    pg = DSGRN.ParameterGraph(DSGRN.Network(spec, edge_blowup="none"))
    assert pair[1] in pg.adjacencies(pair[0], "codim1")
    pc, stgs = sheaves.build_parameter_complex(pg, pair, dim=1, level=level)
    endpoints = {
        sheaves.top_cech_cell(pg, i, dim=1): DSGRN.Blowup.CubicalBlowupGraph(
            pg.parameter(i), level=level, strict_intersection=True)
        for i in pair
    }
    left, right = endpoints
    face = left.join([right], dim=0)
    assert set(stgs) == pc.vertices()
    assert pc.adjacencies(face) == set(endpoints)
    assert {c for c in pc.vertices() if c.dim == 1} == set(endpoints)

    # Boundary faces have one incident endpoint. The shared face has both.
    for cell, stg in stgs.items():
        incident = [cell] if cell.dim == 1 else pc.adjacencies(cell)
        grid = endpoints[left].complex()
        assert stg.complex().boxes() == grid.boxes()
        assert stg.digraph.vertices() == set(grid(grid.dimension()))
        for x in stg.digraph.vertices():
            union = set().union(*(endpoints[c].digraph.adjacencies(x) for c in incident))
            assert stg.digraph.adjacencies(x) == union

    shf = sheaves.attractor_sheaf(pc, stgs, prune_grad="some")
    graphs = sheaves.build_morse_dict(pc, stgs, prune_grad="some")
    for cell, stg in stgs.items():
        expected = reference_stalk(stg, graphs[cell], prune=cell.dim == 1)
        assert shf.stalk(cell) == expected
    for source, target in pc.edges():
        # Rows and columns follow each actual stalk's basis ordering.
        expected = [[int(child <= parent) for parent in shf.stalk(source)]
                    for child in shf.stalk(target)]
        assert shf.restriction(source, target).tolist() == expected


@pytest.mark.parametrize("pair", [(26, 426), (27, 47)])
def test_mixed_continuation_after_cleaning(pair):
    pg = DSGRN.ParameterGraph(DSGRN.Network(MIXED, edge_blowup="none"))
    pc, stgs = sheaves.build_parameter_complex(pg, pair, dim=1, level=3)
    raw = sheaves.attractor_sheaf(pc, stgs, prune_grad="some")
    cleaned = sheaves.clean_stalks(raw)
    left, right = [sheaves.top_cech_cell(pg, i, dim=1) for i in pair]
    face = left.join([right], dim=0)
    # Exactly one raw generator has zero restriction on both sides.
    assert len(raw.stalk(face)) == 4
    assert len(cleaned.stalk(face)) == 3
    assert sheaves.betti_numbers(raw) == [4, 0]
    assert sheaves.betti_numbers(cleaned) == [3, 0]

    def children(endpoint, column):
        matrix = cleaned.restriction(face, endpoint)
        return [s for s, bit in zip(cleaned.stalk(endpoint), matrix[:, column]) if bit]

    if pair == (26, 426):
        column = cleaned.stalk(face).index(frozenset({202, 203, 204}))
        assert children(left, column) == [{202}]
        assert children(right, column) == [{204}]
    else:
        column = next(i for i, s in enumerate(cleaned.stalk(face)) if len(s) == 9)
        assert children(left, column) == [{205}]
        assert sorted(children(right, column), key=len) == [
            {212}, {203, 204, 205, 211, 213, 219, 220, 221}]
