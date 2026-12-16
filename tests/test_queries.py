"""Exercise the query API and sheaf criteria on the nine toggle parameters."""

from math import inf

import DSGRN
import pytest

import DSGRN_sheaves as sheaves


@pytest.fixture
def toggle():
    return DSGRN.ParameterGraph(DSGRN.Network("X : ~Y\nY : ~X"))


@pytest.mark.parametrize("query_type, expected", [
    (sheaves.SaddleNodeQuery, {(1, 4), (3, 4), (4, 5), (4, 7)}),
    (sheaves.PitchforkQuery, set()),
    (sheaves.CuspQuery, {(0, 1, 3, 4), (4, 5, 7, 8)}),
    (sheaves.IsolaLoopQuery, {(1, 2, 4, 5), (3, 4, 6, 7)}),
    (sheaves.IsolaQuery, {(1, 4, 5), (3, 4, 7)}),
    (sheaves.HysteresisQuery, {(1, 3, 4), (1, 4, 7), (3, 4, 5), (4, 5, 7)}),
    (sheaves.SwallowtailQuery, set()),
])
def test_toggle_queries(toggle, query_type, expected):
    query = query_type(toggle)
    assert query.param_grade_dict == {i: 2 if i == 4 else 1 for i in range(9)}
    # Symmetries can change the order in which a match is returned.
    assert {tuple(sorted(path)) for path in query.execute()} == expected


def test_general_hysteresis(toggle):
    query = sheaves.GeneralHysteresisQuery(toggle, 3)
    assert query.param_grading[1] == [4]
    paths = {tuple(sorted(path)) for path in query.execute()}
    assert paths == {(1, 3, 4), (1, 4, 7), (3, 4, 5), (4, 5, 7)}


def test_selected_stability_indices(toggle):
    grades = DSGRN.Blowup.StabilityQuery(
        toggle.network(), param_indices=[7, 4, 1], level=3, legacy=False)
    query = sheaves.SaddleNodeQuery(toggle, param_stability=grades)
    assert grades == {1: {1, 7}, 2: {4}}
    assert query.param_grade_dict[0] == -inf
    assert {tuple(path) for path in query.execute()} == {(4, 1), (4, 7)}


def test_mixed_logic_and_order_neighbors():
    """Keep both the local logic edges and the threshold swap 26 to 426."""
    net = DSGRN.Network("X : (X)(~Y)\nY : (X)(Y)", edge_blowup="none")
    grades = DSGRN.Blowup.StabilityQuery(
        net, param_indices=[426, 26, 27, 47], level=3, legacy=False)
    query = sheaves.BifurcationQuery(
        DSGRN.ParameterGraph(net), ["a", "b"], [("a", "b")],
        param_grading=grades, match_grading={2: ["a", "b"]},
        coho_criteria=[{"dim": 1, "predicate": lambda groups: len(groups[0]) == 3}])
    assert {tuple(sorted(edge)) for edge in query.execute()} == {
        (26, 27), (27, 47), (26, 426)}
