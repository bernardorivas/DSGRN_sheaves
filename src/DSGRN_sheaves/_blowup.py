"""Rook-field computations shared by stalks, attractor queries and plots."""

from DSGRN import Blowup
import pychomp


def gradient_pruning(mode, cell, dim):
    if mode not in ('none', 'some', 'all'):
        raise ValueError("prune_grad must be 'none', 'some' or 'all'")
    return mode == 'all' or (mode == 'some' and cell.dim == dim)


def _check_pruning(stg, prune_grad):
    if prune_grad and not hasattr(stg, 'gradient_directions'):
        raise ValueError("A shared face has no single gradient. Use prune_grad='some' or 'none'.")


def graph_and_grading(stg, prune_grad):
    """Grade the supplied rows, including when they describe a shared face."""
    _check_pruning(stg, prune_grad)
    if hasattr(Blowup, 'ConleyMorseGraphFromSTG'):
        return Blowup.ConleyMorseGraphFromSTG(stg, prune_grad=prune_grad)
    # Earlier DSGRN builds with the same cubical rules use the full matrix.
    dag, grading = pychomp.FlowGradedComplex(stg.complex(), stg.digraph.adjacencies)
    matrix = pychomp.ConnectionMatrix(grading)
    graph = Blowup.MorseGraph(stg, dag, grading, matrix, prune_grad=prune_grad)
    return graph, grading


def group_cells(stg, graph, grading):
    """Group top cells once, retaining the SCC grade as the vertex identifier."""
    groups = {v: set() for v in graph.vertices()}
    for x in stg.digraph.vertices():
        v = grading.value(x)
        if v in groups:
            groups[v].add(x)
    return {v: frozenset(xs) for v, xs in groups.items()}


def morse_supports(stg, prune_grad):
    """Skip DAG reachability and reduction when only the stalk basis is needed."""
    _check_pruning(stg, prune_grad)
    if hasattr(Blowup, 'ConleyMorseSetsFromSTG'):
        return Blowup.ConleyMorseSetsFromSTG(stg, prune_grad=prune_grad)
    graph, grading = graph_and_grading(stg, prune_grad)
    return group_cells(stg, graph, grading)
