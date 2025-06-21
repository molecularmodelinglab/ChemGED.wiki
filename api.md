# API Reference

This page provides detailed documentation for all the classes and functions in the ChemGED package.

## ApproximateChemicalGED

### *class* src.chemged.ApproximateChemicalGED(cost_matrix)

Bases: [`object`](https://docs.python.org/3/library/functions.html#object)

Calculator for approximate graph edit distance (GED) between two chemical graphs.

* **Parameters:**
  **cost_matrix** ([*ChemicalGEDCostMatrix*](#src.chemged.ChemicalGEDCostMatrix)) – the cost matrix that defines the costs of node and edge edit operations
  on the chemical graphs.

### Notes

This implements a bipartite graph matching algorithm to approximate GED[1]_.

The algorithm requires a way to compute the cost matrix of node and edge edit operations
between two graphs. The cost matrix between two graphs is defined square matrix of size
number of nodes in graph 1 + number of nodes in graph 2.

$$
$$

\\mathbf{C} =
\\begin{bmatrix}
c_{1,1} & c_{1,2} & \\cdots & c_{1,m} & c_{1,\\epsilon} & \\infty & \\cdots & \\infty \\\\
c_{2,1} & c_{2,2} & \\cdots & c_{2,m} & \\infty & c_{2,\\epsilon} & \\ddots & \\vdots \\\\
\\vdots & \\vdots & \\ddots & \\vdots & \\vdots & \\ddots & \\ddots & \\infty \\\\
c_{n,1} & c_{n,2} & \\cdots & c_{n,m} & \\infty & \\cdots & \\infty & c_{n,\\epsilon}\\\\
c_{\\epsilon, 1} & \\infty & \\cdots & \\infty & 0 & 0 & \\cdots & 0 \\\\
\\infty & c_{\\epsilon, 2} & \\ddots & \\vdots & 0 & 0 & \\ddots & \\vdots \\\\
\\vdots & \\ddots & \\ddots & \\infty & \\vdots & \\ddots & \\ddots & 0 \\\\
\\infty & \\cdots & \\infty & c_{\\epsilon, m} & 0 & \\cdots & 0 & 0 \\\\
\\end{bmatrix}

where $c_{n,m}$ is the cost of substituting node $n$ in graph $n1$
with node $m$ in graph $n2$, $c_{n,\\epsilon}$ is the cost of deleting
a node from $n1$, and $c_{\\epsilon,m}$ is the cost of inserting node
$m$ from $n2$ into $n1$.

Nodes can only be deleted or inserted once, so only the diagonals are populated in the
insertion (bottom left) and deletion (upper right) sections of the cost matrix.
The cost of doing another insertion or deletion is set to infinity, as it is not allowed.
Particularly, we set it to the largest integer value to avoid numerical issues with the
implementation of Munkres algorithm used by SciPy.
The bottom right is always 0, as it represents the cost of substituting a missing node with
another missing node, which has no cost.

Then the Munkres algorithm is applied to find the optimal assignment of nodes and edges
between the two graphs that minimizes the total cost of the edit operations.
These costs are then summed to approximate the graph edit distance

### References

* <a id='id1'>**[1]**</a> Neuhaus, C., & Bunke, H. (2007). A graph edit distance based on the maximal common subgraph with application to structural document image recognition. In Document Analysis Systems VII (pp. 188-199). IEEE.

#### compute_ged(chemical1: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, chemical2: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, return_assignment: [Literal](https://docs.python.org/3/library/typing.html#typing.Literal)[False]) → [float](https://docs.python.org/3/library/functions.html#float)

#### compute_ged(chemical1: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, chemical2: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, return_assignment: [Literal](https://docs.python.org/3/library/typing.html#typing.Literal)[True]) → [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[float](https://docs.python.org/3/library/functions.html#float), [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)[[tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[Any](https://docs.python.org/3/library/typing.html#typing.Any), ...], [dtype](https://numpy.org/doc/stable/reference/generated/numpy.dtype.html#numpy.dtype)[\_ScalarT]], [ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)[[tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[Any](https://docs.python.org/3/library/typing.html#typing.Any), ...], [dtype](https://numpy.org/doc/stable/reference/generated/numpy.dtype.html#numpy.dtype)[\_ScalarT]]]]

#### compute_ged(chemical1: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, chemical2: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, return_assignment: [bool](https://docs.python.org/3/library/functions.html#bool)) → [float](https://docs.python.org/3/library/functions.html#float) | [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[float](https://docs.python.org/3/library/functions.html#float), [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)[[tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[Any](https://docs.python.org/3/library/typing.html#typing.Any), ...], [dtype](https://numpy.org/doc/stable/reference/generated/numpy.dtype.html#numpy.dtype)[\_ScalarT]], [ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)[[tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[Any](https://docs.python.org/3/library/typing.html#typing.Any), ...], [dtype](https://numpy.org/doc/stable/reference/generated/numpy.dtype.html#numpy.dtype)[\_ScalarT]]]]

Compute the approximate graph edit distance between two chemicals

Will convert the chemicals to rdkit.Mol objects if they are not already,
and then covert them into NetworkX Graph objects. See mol_to_nx for more details.

NOTE: it is inefficient to call this function multiple times with the same chemicals,
as the chemicals will be converted to NetworkX Graph objects each time. If you have
a set of chemcials that you want to get a pairwise distance for, use the pdist\`
or cdist functions instead.

* **Parameters:**
  * **chemical1** (*Molable* *(*[*str*](https://docs.python.org/3/library/stdtypes.html#str) *or* *rdkit.Mol* *)*) – the first chemical to compare, can be a SMILES string or rdkit.Mol object
  * **chemical2** (*Molable* *(*[*str*](https://docs.python.org/3/library/stdtypes.html#str) *or* *rdkit.Mol* *)*) – the second chemical to compare, can be a SMILES string or rdkit.Mol object
  * **return_assignment** ([*bool*](https://docs.python.org/3/library/functions.html#bool) *,* *default=False*) – whether to return the assignment of nodes between the two graphs.
    If True, will return a tuple of two numpy arrays defining the assignment
    between the nodes of the two graphs. If False, will only return the distance.
* **Returns:**
  **distance, assignment** – ‘distance’ is the approximate graph edit distance between the two chemicals,
  ‘assignment’ is a tuple of two numpy arrays defining the assignment
  between the nodes of the two graphs if return_assignment is True.
* **Return type:**
  [float](https://docs.python.org/3/library/functions.html#float), [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[[float](https://docs.python.org/3/library/functions.html#float), [tuple](https://docs.python.org/3/library/stdtypes.html#tuple)[npt.ndarray, npt.ndarray]]

#### pdist(chemicals, use_tqdm=False)

Given a list of chemicals, get the approximate graph edit distance between chemicals

### Notes

This will return distances in vector-form distance vector.
Yu can use scipy.spatial.distance.squareform to convert this to a square distance matrix.

* **Parameters:**
  * **chemicals** (*Sequence* *[**Molable* *]*) – a sequence of chemicals to compute the pairwise distances for.
    Each chemical can be a SMILES string or rdkit.Mol object.
  * **use_tqdm** ([*bool*](https://docs.python.org/3/library/functions.html#bool) *,* *default=False*) – enable a tqdm progress bar for the pairwise distance calculation.
* **Returns:**
  a condensed distance vector containing the pairwise distances between the chemicals.
  The length of the vector will be n \* (n - 1) / 2, where n is the number of chemicals.
* **Return type:**
  np.ndarray

#### cdist(chemicals1, chemicals2, use_tqdm=False)

Given two sequences of chemicals, compute the approximate graph edit distance between them

* **Parameters:**
  * **chemicals1** (*Sequence* *[**Molable* *]*) – a sequence of chemicals to compute the pairwise distances for.
    Each chemical can be a SMILES string or rdkit.Mol object.
  * **chemicals2** (*Sequence* *[**Molable* *]*) – a second sequence of chemicals to compute the pairwise distances for.
    Each chemical can be a SMILES string or rdkit.Mol object.
  * **use_tqdm** ([*bool*](https://docs.python.org/3/library/functions.html#bool) *,* *default=False*) – enable a tqdm progress bar for the pairwise distance calculation.
* **Returns:**
  a condensed distance vector containing the pairwise distances between the chemicals.
  The length of the vector will be n \* m, where n is the number of chemicals in
  chemicals1 and m is the number of chemicals in chemicals2.
* **Return type:**
  np.ndarray

## ChemicalGEDCostMatrix

### *class* src.chemged.ChemicalGEDCostMatrix

Bases: [`ABC`](https://docs.python.org/3/library/abc.html#abc.ABC)

Abstract base class for chemical graph edit distance cost matrix

These Matrices are used to determine the cost of any edit operation.

The costs of node substitution, insertion and deletion costs
need to be defined. These should return a cost matrix (for substitution)
or a cost vector (for insertion and deletion) of the nodes.
This is done by the functions
- get_node_substitution_costs
- get_node_insertion_costs
- get_node_deletion_costs

Likewise, the cost functions for edge substitution, insertion and deletion
are needed. These are a bit different. Rather than operating on the whole graph,
they operate locally on the nodes. They should return a cost matrix (substitution)
or a cost vector (insertion and deletion) of the edges *for the two given nodes*
only. So if we have two nodes n1 (from graph1) and n2 (from graph2), and n1 has
a degree of 3 (3 bonds) and n2 has a degree of 2 (2 bonds), then the substitution
cost matrix should be of size 3x2, where the element at position (i, j) is the
substitution cost of the i-th bond of n1 with the j-th bond of n2. Likewise,
the deletion/insertion cost vector should be the same size as the respective node’s degree.

- get_edge_substitution_costs
- get_edge_insertion_costs
- get_edge_deletion_costs

#### *abstractmethod* get_node_substitution_costs(g1, g2)

Get the node substitution costs as a matrix between two ordered graphs.

This method should return a cost matrix where the element at position (i, j)
represents the cost of substituting node i in n1 with node j in n2.

The node order in these graphs *MUST* stay static over the object lifetime
(at least during GED calculation),
otherwise the generated cost matrix may become invalid during calculation.

* **Parameters:**
  * **g1** (*Graph*) – The first chemical graph.
  * **g2** (*Graph*) – The second chemical graph.
* **Returns:**
  A 2D cost matrix for node substitutions.
  shape should be (len(n1.nodes), len(n2.nodes))
* **Return type:**
  np.ndarray

#### *abstractmethod* get_edge_substitution_costs(n1, n2)

Get the edge substitution costs as a matrix between two nodes.

This method should return a cost matrix where the element at position (i, j)
represents the cost of substituting edge i in n1 with edge j in n2.

The edge order in these graphs *MUST* stay static over the object lifetime
(at least during GED calculation),
otherwise the generated cost matrix may become invalid during calculation.

### Notes

You can get the adjacency list of a node in a graph from network x using
graph.adj[n] OR using g[n] where n is the node key/index. These are called
AtlasViews in NetworkX and can be treated as dictionaries for the most part.

* **Parameters:**
  * **n1** (*AtlasView*) – The adjacency list of the first chemical graph node.
  * **n2** (*AtlasView*) – The adjacency list of the first chemical graph node.
* **Returns:**
  A 2D cost matrix for edge substitutions.
  shape should be (degree(n1), degree(n2))
* **Return type:**
  np.ndarray

#### get_node_insertion_costs(g)

Get the node insertion costs as a vector for a graph.

This method should return a cost vector where the element at position i
represents the cost of inserting node i in g.

* **Parameters:**
  **g** (*Graph*) – The chemical graph.
* **Returns:**
  A 1D cost vector for node insertions.
  shape should be (len(g.nodes),)
* **Return type:**
  np.ndarray

#### get_node_deletion_costs(g)

Get the node deletion costs as a vector for a graph.

This method should return a cost vector where the element at position i
represents the cost of deleting node i in g.

* **Parameters:**
  **g** (*Graph*) – The chemical graph.
* **Returns:**
  A 1D cost vector for node deletions.
  shape should be (len(g.nodes),)
* **Return type:**
  np.ndarray

#### get_edge_insertion_costs(n)

Get the edge insertion costs as a vector for a node in a graph.

This method should return a cost vector where the element at position i
represents the cost of inserting edge i in the node n.

* **Parameters:**
  **n** (*AtlasView*) – The adjacency list of the chemical graph node.
* **Returns:**
  A 1D cost vector for edge insertions.
  shape should be (degree(n),)
* **Return type:**
  np.ndarray

#### get_edge_deletion_costs(n)

Get the edge deletion costs as a vector for a node in a graph.

This method should return a cost vector where the element at position i
represents the cost of deleting edge i in the node n.

* **Parameters:**
  **n** (*AtlasView*) – The adjacency list of the chemical graph node.
* **Returns:**
  A 1D cost vector for edge deletions.
  shape should be (degree(n),)
* **Return type:**
  np.ndarray

## UniformElementCostMatrix

### *class* src.chemged.UniformElementCostMatrix(node_sub_cost=1.0, node_ins_cost=1.0, node_del_cost=1.0, edge_sub_cost=1.0, edge_ins_cost=1.0, edge_del_cost=1.0)

Bases: [`ChemicalGEDCostMatrix`](#src.chemged.ChemicalGEDCostMatrix)

A uniform cost matrix for chemical graph edit distance.

This cost matrix assumes all substitutions, insertions, and deletions of atoms
are worth a cost of 1, not matter which type the atom is *or* what type the
atom was swapped into. The same goes for bonds, where all bond substitutions,
insertions, and deletions are worth a cost of 1, regardless of the bond type.

This is good for if you want to measure GED in a more “pure” sense, where
we are just asking how much the graph representing a chemical has changed.
If you want to account for chemical properties, you should write a more
advanced cost matrix that takes into account the atom and bond types.
For example, minimize cost for O to N substitutions if they are both
Hydrogen bond donors, but increase the cost for O to C substitutions.

* **Parameters:**
  * **node_sub_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of substituting a node (atom).
  * **node_ins_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of inserting a node (atom).
  * **node_del_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of deleting a node (atom).
  * **edge_sub_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of substituting an edge (bond).
  * **edge_ins_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of inserting an edge (bond).
  * **edge_del_cost** ([*float*](https://docs.python.org/3/library/functions.html#float) *,* *default=1.0*) – The uniform cost of deleting an edge (bond).

#### get_node_substitution_costs(g1, g2)

Get the node substitution costs as a matrix between two ordered graphs.

This method returns a cost matrix where the element at position (i, j)
represents the cost of substituting node i in n1 with node j in n2.

It uses only the element type to determine if two nodes are the same,
if they are the cost is 0, otherwise it is self.node_sub_cost.

* **Parameters:**
  * **g1** (*Graph*) – The first chemical graph.
  * **g2** (*Graph*) – The second chemical graph.
* **Returns:**
  A 2D cost matrix for node substitutions.
  shape should be (len(n1.nodes), len(n2.nodes))
* **Return type:**
  np.ndarray

#### get_node_insertion_costs(g)

Get the node insertion costs as a vector for a graph.

Will return a vector of the same length as the number of nodes in the graph,
filled with the value in 

```
`
```

self.node_ins_cost.

* **Parameters:**
  **g** (*Graph*) – the chemical graph to get the insertion costs for
* **Returns:**
  A 1D cost vector for node insertions.
  shape should be (len(g.nodes),)
* **Return type:**
  np.ndarray

#### get_node_deletion_costs(g)

Get the node deletion costs as a vector for a graph.

Will return a vector of the same length as the number of nodes in the graph,
filled with the value in 

```
`
```

self.node_del_cost.

* **Parameters:**
  **g** (*Graph*) – the chemical graph to get the deletion costs for
* **Returns:**
  A 1D cost vector for node deletions.
  shape should be (len(g.nodes),)
* **Return type:**
  np.ndarray

#### get_edge_substitution_costs(n1, n2)

Get the edge substitution costs as a matrix between two nodes.

This method returns a cost matrix where the element at position (i, j)
represents the cost of substituting edge i in n1 with edge j in n2.

It uses only the bond type to determine if two edges are the same,
if they are the cost is 0, otherwise it is self.edge_sub_cost.

* **Parameters:**
  * **n1** (*AtlasView*) – The adjacency list of the first chemical graph node.
  * **n2** (*AtlasView*) – The adjacency list of the second chemical graph node.
* **Returns:**
  A 2D cost matrix for edge substitutions.
  shape should be (degree(n1), degree(n2))
* **Return type:**
  np.ndarray

#### get_edge_insertion_costs(n)

Get the edge insertion costs as a vector for a node in a graph.

Will return a vector of the same length as the number of edges in the node,
filled with the value in self.edge_ins_cost.

* **Parameters:**
  **n** (*AtlasView*) – The adjacency list of the chemical graph node.
* **Returns:**
  A 1D cost vector for edge insertions.
  shape should be (degree(n),)
* **Return type:**
  np.ndarray

#### get_edge_deletion_costs(n)

Get the edge deletion costs as a vector for a node in a graph.

Will return a vector of the same length as the number of edges in the node,
filled with the value in self.edge_del_cost.

* **Parameters:**
  **n** (*AtlasView*) – The adjacency list of the chemical graph node.
* **Returns:**
  A 1D cost vector for edge deletions.
  shape should be (degree(n),)
* **Return type:**
  np.ndarray

### Chemical Utilities

Utilities for converting between RDKit Mol objects and NetworkX Graphs.

### src.chemged.chem_utils.to_mol(smi: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, fail_on_error: [Literal](https://docs.python.org/3/library/typing.html#typing.Literal)[False]) → Mol

### src.chemged.chem_utils.to_mol(smi: [str](https://docs.python.org/3/library/stdtypes.html#str) | Mol, fail_on_error: [Literal](https://docs.python.org/3/library/typing.html#typing.Literal)[True]) → Mol | [None](https://docs.python.org/3/library/constants.html#None)

Given an object, attempt to convert it to a Chem.Mol object

### Notes

Can only covert valid SMILES str and rdkit.Mol objects.
If a rdkit.Mol object is passed, the same object will be returned.

* **Parameters:**
  * **smi** (*Any*) – object to convert to a Chem.Mol
  * **fail_on_error** ([*bool*](https://docs.python.org/3/library/functions.html#bool)) – whether to raise an exception when converting fails.
    if True, will return None when a conversion fails
* **Returns:**
  Will return a Chem.Mol object if conversion is successful,
  if fail_on_error is True and conversion fails, will return None.
* **Return type:**
  Chem.Mol | None
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/library/exceptions.html#ValueError) – if the SMILES cannot be parsed by rdkit
  * [**TypeError**](https://docs.python.org/3/library/exceptions.html#TypeError) – if the passed object is not a type that can be converted to a Chem.Mol

### src.chemged.chem_utils.mol_to_nx(mol)

Coverts an RDKit Mol object to a NetworkX Graph.

Will store the following attributes for each node (atom):
- atomic_num: Atomic number of the atom
- hybridization: Hybridization state of the atom
- is_aromatic: Whether the atom is aromatic
- is_in_ring: Whether the atom is part of a ring
- hydrogen: Total number of hydrogen atoms attached to the atom
- degree: Degree of the atom (number of bonds)

Will save only the bond type for each edge (bond)

See the RDKit documentation for more details on the attributes,
all of them are functionally Enums and can be treated as integers.

* **Parameters:**
  **mol** (*Chem.Mol*)
* **Return type:**
  nx.Graph

### src.chemged.chem_utils.nx_to_mol(graph)

Give a NetworkX Graph, convert it to a Chem.Mol object.

NOTE: This is only stable for converting graphs that were created from
the mol_to_nx function in this package.
It is also lossy, so some information may be lost in the conversion for
Mol -> Graph -> Mol.

* **Parameters:**
  **graph** (*nx.Graph*) – the NetworkX Graph to convert to a Chem.Mol object
* **Return type:**
  Chem.Mol

### Plotting Utilities
