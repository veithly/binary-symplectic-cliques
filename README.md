# Binary symplectic cliques

A dependency-free Python 3.10+ module for the binary symplectic form. It evaluates
the form on packed vectors, applies transvections, constructs a reference clique,
and exactly searches a supplied set for a clique of size `2*d + 1`.

A vector is a nonnegative integer below `2**(2*d)`; its low and high `d` bits
encode the two coordinate blocks. Two different vertices are adjacent when their
symplectic pairing is one.

```pycon
>>> from symplectic_cliques import pairing, reference_clique, transvection, find_maximal
>>> pairing(2, 0b0001, 0b0100)
1
>>> reference_clique(1)
(1, 3, 2)
>>> transvection(2, 0b0001, 0b0100)
5
>>> find_maximal(1, [2, 0, 1, 3])
(1, 2, 3)
>>> find_maximal(1, [0, 1, 2]) is None
True

```

The off-diagonal entries of a clique's Gram matrix are one, and the diagonal
entries are zero. If a linear combination of the clique is zero, pairing it
with each vertex shows every coefficient must equal the sum of all coefficients.
Deleting one vertex therefore yields an independent family, which proves the
upper bound `2*d + 1`. If the clique reaches that bound, the remaining
`2*d` vertices form a basis, so the full family has zero XOR. The search uses
this fact to force its last vertex. It uses bitset intersections for common
neighbors and exact backtracking, with exponential worst-case cost. It searches
for a clique meeting the dimension bound, not an arbitrary inclusion-maximal
clique.

Run the tests with `python -B -m unittest` and the README examples with
`python -B -m doctest README.md`.

MIT licensed.
