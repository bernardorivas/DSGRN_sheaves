
from .BifurcationQuery import BifurcationQuery

class PitchforkQuery(BifurcationQuery):

    def __init__(self, parameter_graph, param_stability=None):
        if param_stability is None:
            param_stability = "stability"
        
        vertices = ['a','b']
        edges = [('a','b')]
        match_grading = {1 : ['a'], 2 : ['b']}
        coho_criteria = [{
                          'predicate' : lambda sc : len(sc[0]) == 1,
                          'dim' : 1,
                          'clean_stalks' : True
                         }]
        super().__init__(parameter_graph, vertices, edges, 
                         param_stability, match_grading, coho_criteria)