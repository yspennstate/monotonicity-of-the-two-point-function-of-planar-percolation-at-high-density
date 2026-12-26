# Monotonicity of the two-point function of planar percolation at high density

Zenodo: [doi:10.5281/zenodo.25569151](https://doi.org/10.5281/zenodo.25569151) (all versions).

Yitzchak Shmalo

In Bernoulli bond percolation on the square lattice let tau_n be the probability that the origin is connected to
(n,0), and let p be the density of open edges, q = 1-p. It is an open question of van den Berg whether tau_n
decreases in n for every p.

The paper proves the following.

- tau_n > tau_{n+1} for all n >= 1 when q <= 10^-8. The same holds for the probability that the two points lie in
  the same finite cluster.
- An explicit condition gives the inequality for a range of n at each q < 1/4; for example for n <= 180 when
  q <= 0.01.
- For fixed n, tau_n - tau_{n+1} = 2q^{2n+4} - n q^{2n+5} + (2n^2+5n+6) q^{2n+6} + O(q^{2n+7}).
- For every p in (0,1) the connection probability is not monotone in the graph distance from the origin.

Monotonicity for every p and every n remains open.

## Contents

- `paper.tex`, [`paper.pdf`](paper.pdf): the paper.
- `code/check_identity.py`: exact test of the identity of Proposition 5 on small graphs.
- `code/check_expansion.py`: the series for tau_1 and tau_2 and the count N_n. With argument 2 it also computes tau_2
  and tau_3, modulo q^11.
- `code/check_contraction.py`: random test of the column removal.
- `code/check_reversal.py`: exact bounds for the comparison at p = 1/10.
- `code/thresholds.py`: the table of ranges and the constants in the proof of the main theorem.
- `code/*.txt`: the output of each program.

## Running the programs

Python 3 with the standard library only.

```
cd code
python check_identity.py
python check_expansion.py
python check_contraction.py 3000
python check_reversal.py
python thresholds.py
```
