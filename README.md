# DSGRN Sheaves

This fork of [Alex Dowling’s DSGRN_sheaves](https://github.com/AlexDowling/DSGRN_sheaves) tracks Morse sets across parameter regions using the cubical rook-field maps in `DSGRN.Blowup`. The sheaf package handles parameter cells, stalks, restrictions, cohomology and bifurcation queries. DSGRN computes the dynamics on each supplied transition graph.

## Installation

Use a DSGRN checkout with the cubical rook-field rules and the `legacy=False` option. For large examples, use the accelerated `faster-dsgrn` checkout with `ConleyMorseSetsFromSTG`. From this repository, with a sibling DSGRN checkout and an activated environment, run

```bash
python -m pip install -e ../DSGRN
python -m pip install -e '.[test]'
python -m pytest -q
```

The small examples also work with [DSGRN revision 2d64cb3](https://github.com/bernardorivas/DSGRN/tree/2d64cb36015f0f2d221aba85dfcc9c25bbec55c1). In that case the package computes the full PyCHomP connection matrix on the same transition rows. The notebooks need Jupyter and the Graphviz executable.

## Follow one Mixed-2 threshold swap

```python
import DSGRN as D
import DSGRN_sheaves as S

network = D.Network("X : (X)(~Y)\nY : (X)(Y)", edge_blowup="none")
pg = D.ParameterGraph(network)
pc, maps = S.build_parameter_complex(pg, [26, 426], dim=1, level=3)
left, right = [S.top_cech_cell(pg, i, 1) for i in (26, 426)]
face = left.join([right], dim=0)

raw = S.attractor_sheaf(pc, maps, prune_grad="some")
shf = S.clean_stalks(raw)
j = shf.stalk(face).index(frozenset({202, 203, 204}))
for endpoint in (left, right):
    column = shf.restriction(face, endpoint)[:, j]
    print([sorted(xs) for xs, bit in zip(shf.stalk(endpoint), column) if bit])
print(S.betti_numbers(shf))
```

The shared Morse set restricts to `{202}` at parameter 26 and `{204}` at 426. The cleaned sheaf has Betti numbers `[3, 0]`. These are sheaf cohomology dimensions over the field of two elements. Each individual Morse set has its own Conley index.

## What is graded?

- At each selected parameter, `DSGRN.Blowup.CubicalBlowupGraph` evaluates the requested rule level with `legacy=False`. The default is F3. The parameter-complex dimension `dim` is independent of the rook-field rule `level` and the phase-space dimension.
- A shared face receives the **pointwise union** of its incident maps. Each map sends a top cell to a set of outgoing neighbors. The union combines those neighbors on the same ordered grid. Its strongly connected components (SCCs) determine its own flow grading. Lower-dimensional phase cells inherit the minimum incident top-cell grade.
- The basis of a stalk consists of the retained Morse sets, represented as immutable sets of top-cell IDs. `shf.morse_grades[cell]` gives the associated SCC grades in basis order, even after cleaning. Grade numbers are local to each map. `shf.grading` groups parameter cells by dimension.
- A restriction matrix has a column for each face basis element and a row for each target basis element. An entry is one precisely when the target set is contained in the face set. `clean_stalks` removes columns vanishing on all surviving targets.
- `prune_grad="some"` applies gradient pruning at top parameter cells only. Bifurcation queries use this setting by default. The direct `attractor_sheaf` call retains the original `"none"` default. `"all"` needs one labelling at every cell and raises an error for a shared transition union.

## Tutorials

- [Toggle switch](Tutorials/ToggleSwitchTutorial.ipynb) builds paths and loops and displays Morse sets.
- [Cusp search](Tutorials/SearchingCusps.ipynb) computes stability and runs a bifurcation query on a three-dimensional network.
- [Six-dimensional EMT](Tutorials/EMTContinuation.ipynb) compares the two sides of an Ovol2 threshold swap and displays both restriction matrices. The accelerated helper avoids constructing thousands of Morse arrows when the sheaf needs only the Morse sets.

For EMT, pass selected indices and a local dimension to `build_parameter_complex`. Omitting the indices requests the entire parameter graph. The essential model has 21,563,136 parameters. The global stability and graph-matching queries can also scan the whole graph.
