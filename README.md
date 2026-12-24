
# The Interleaving Graph and the Two-Page Crossing Number of Complete Graphs

This project grew out of my fascination with graph theory and the connections between geometry, combinatorics and computation.

I was introduced to crossing numbers, the Harary–Hill conjecture and the maximum-cut problem by my mentor, Dr Dimitrina Stavrova. I became particularly interested in how a geometric problem could be reformulated as a graph optimisation problem, and whether optimal page assignments follow any underlying mathematical patterns.

## Research paper

[Read the full research paper](paper/research_paper.pdf)

[View the computational results](results/computational_results.txt)

## The mathematical investigation

The central idea is to construct an interleaving graph Iₙ, where each active edge of the complete graph Kₙ becomes a vertex, and two vertices are adjacent if their corresponding edges interleave.

Minimising crossings in a two-page drawing is then equivalent to maximising the cut of the interleaving graph.

$$
\nu_2(K_n)=\binom{n}{4}-\operatorname{MaxCut}(I_n)
$$

The MaxCut reformulation and the exact two-page crossing number are established results. My investigation focuses on understanding these results through mathematical derivations and exploring the structure of the optimal colourings.

In particular, I investigated:

- A bijection between four-element subsets of vertices and interleaving pairs of edges.
- Exhaustive enumeration of optimal page assignments.
- Classification of optimal colourings under dihedral symmetry and page interchange.
- Patterns in chord-length distributions.
- The limitations of simple page-assignment rules.
- Spectral lower bounds using adjacency and Laplacian matrices.

I particularly enjoyed seeing how the bijective proof could be used directly to construct the interleaving graph, rather than testing every pair of edges.

## Reproducing the results

The program is written in Python and requires NumPy.

Install the dependency:

```bash
pip install -r requirements.txt
```

Run the computations for n = 5, 6, 7 and 8:

```bash
python interleaving.py
```

To include n = 9:

```bash
python interleaving.py --n9
```

The program uses exhaustive search in blocks to reduce memory usage and records all optimal colourings, along with their symmetry classes and chord-length profiles.

## Further questions

I would like to explore whether patterns in the optimal colourings persist for larger graphs, whether symmetry can be used to reduce the search space, and whether stronger spectral bounds can be obtained.

## Acknowledgements

I am incredibly grateful to Dr Dimitrina Stavrova for introducing me to graph theory and for inspiring me to explore new areas of mathematics. Her patience, kindness and enthusiasm have made learning mathematics with her a wonderful experience.
