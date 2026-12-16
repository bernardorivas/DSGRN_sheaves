"""Shared-face consistency, component identifiers and branch compatibility."""

from importlib import import_module

import DSGRN
import numpy as np
import pychomp
import pytest

import DSGRN_sheaves as S


def mixed():
    return DSGRN.ParameterGraph(DSGRN.Network("X : (X)(~Y)\nY : (X)(Y)", edge_blowup="none"))


def test_compatible_grid_and_rule_levels():
    pg = mixed()
    stg = DSGRN.Blowup.CubicalBlowupGraph
    a = stg(pg.parameter(26))
    b = stg(pg.parameter(426))
    empty = S.blank_stg(pg)
    assert empty.digraph.vertices() == a.digraph.vertices()
    assert not empty.digraph.edges()
    assert S.stg_union([empty, a], pg).adjacency_lists() == a.adjacency_lists()
    union = S.stg_union([a, b], pg)
    assert union.level == 3 and not union.legacy
    assert not hasattr(union, 'labelling')
    with pytest.raises(ValueError, match='levels'):
        S.stg_union([a, stg(pg.parameter(426), level=1)], pg)
    with pytest.raises(ValueError, match='legacy'):
        S.stg_union([a, stg(pg.parameter(426), legacy=True)], pg)
    with pytest.raises(ValueError, match='grid'):
        S.stg_union([a, stg(labelling=[0]*4, num_thresholds=[1, 1])], pg)


def test_no_gradient_from_unrelated_parameter():
    pc, graphs = S.build_parameter_complex(mixed(), [27, 47], dim=1)
    with pytest.raises(ValueError, match="no single gradient"):
        S.attractor_sheaf(pc, graphs, prune_grad="all")
    with pytest.raises(ValueError, match="prune_grad"):
        S.attractor_sheaf(pc, graphs, prune_grad="unknown")


def test_two_dimensional_face_and_coboundaries():
    pg = DSGRN.ParameterGraph(DSGRN.Network("X : ~Y\nY : ~X"))
    ids = [0, 1, 3, 4]
    pc, graphs = S.build_parameter_complex(pg, iter(ids), dim=2)
    center = next(c for c in pc.vertices() if len(pc.adjacencies(c)) == 4)
    assert center.dim == 0
    for x in graphs[center].digraph.vertices():
        assert graphs[center].digraph.adjacencies(x) == set().union(
            *(graphs[S.top_cech_cell(pg, i, 2)].digraph.adjacencies(x) for i in ids))
    raw = S.attractor_sheaf(pc, graphs, prune_grad="some")
    for shf in (raw, S.clean_stalks(raw)):
        delta = S.build_coboundary_maps(shf)
        assert not (delta[1] @ delta[0]).any()


def test_cleaned_basis_keeps_actual_morse_vertices():
    pg = mixed()
    pc, graphs = S.build_parameter_complex(pg, [26, 426], dim=1)
    raw = S.attractor_sheaf(pc, graphs, prune_grad="some")
    cleaned = S.clean_stalks(raw)
    mg = S.build_morse_dict(pc, graphs, prune_grad="some")
    ones = cleaned.GF.Ones(sum(len(cleaned.stalk(c)) for c in cleaned.grading[0]))
    nodes = S.morse_nodes_from_section(cleaned, mg, ones)
    for cell in cleaned.grading[0]:
        groups = dict(zip(raw.morse_grades[cell], raw.stalk(cell)))
        assert [groups[v] for v in nodes[cell]] == cleaned.stalk(cell)
    assert any(raw.morse_grades[c] != cleaned.morse_grades[c] for c in nodes)


def test_plot_uses_local_vertex_labels(monkeypatch):
    pg = mixed()
    a = S.top_cech_cell(pg, 26, 1)
    b = S.top_cech_cell(pg, 426, 1)
    pc, graphs = S.build_parameter_complex(pg, [26, 426], dim=1)
    face = a.join([b], 0)
    cleaned = S.clean_stalks(S.attractor_sheaf(pc, graphs, prune_grad="some"))
    module = import_module("DSGRN_sheaves.Figures.ParameterComplexFigure")
    seen = []
    def capture(graph, stg, grading, **kwargs):
        cells = cleaned.stalk(face)[0]
        grade = grading.value(next(iter(cells)))
        assert kwargs['morse_nodes'] == [graph.vertex_label(grade)[0]]
        seen.append(grade)
    monkeypatch.setattr(module, "PlotMorseSets", capture)
    S.plot_stg(graphs[face], [cleaned.stalk(face)[0]], visible=False)
    assert seen == [cleaned.morse_grades[face][0]]


def test_full_matrix_fallback(monkeypatch):
    pg = mixed()
    pc, graphs = S.build_parameter_complex(pg, [27, 47], dim=1)
    expected = S.attractor_sheaf(pc, graphs, prune_grad="some")
    for name in ("ConleyMorseSetsFromSTG", "ConleyMorseGraphFromSTG"):
        monkeypatch.delattr(DSGRN.Blowup, name, raising=False)
    calls = []
    reference = pychomp.ConnectionMatrix
    def compute(grading):
        calls.append(grading)
        return reference(grading)
    monkeypatch.setattr(pychomp, "ConnectionMatrix", compute)
    actual = S.attractor_sheaf(pc, graphs, prune_grad="some")
    assert calls
    assert actual.stalk_dict == expected.stalk_dict
    assert actual.morse_grades == expected.morse_grades
    for edge in pc.edges():
        np.testing.assert_array_equal(actual.restriction(*edge), expected.restriction(*edge))
