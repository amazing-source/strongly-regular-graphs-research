# Supplement to "Eight strongly regular graphs with parameters (243,22,1,2)"

Author: Dilan Djematene (dilandjematene@gmail.com, ORCID 0009-0009-2947-7746).

## Contents

| path | content |
|---|---|
| `graphs/*.edges` | the eight graphs; vertices 0..242, one edge `a b` per line, 2673 lines |
| `f3coords/*.F3coords` | for each graph, line i+1 gives the point of F_3^5 assigned to vertex i (an affine embedding: every triangle of the graph is an affine line) |
| `gamma3_cover_labels.txt` | for the graph Gamma_3: the fibre x in F_3^4 and the level s of each vertex, in the gauge of the voltage table of the paper |
| `bvls243_hoffman_coclique.txt` | a coclique of size 45 of the Berlekamp-van Lint-Seidel graph |
| `verify_eight.py` | the verifier (Python 3, standard library only) |
| `hexagons.c` | counts induced hexagons (C99) |
| `induced_cycles.c` | counts induced cycles of length 5, 6 and 7 and compares them with Reimbayev's formulas (C99) |

Names of the graphs in the paper:

| paper | file | order of Aut (nauty, bliss) |
|---|---|---:|
| Gamma_1 (BvLS) | `bvls243` | 3,849,120 |
| Gamma_2 | `twin243` | 4,320 |
| Gamma_3 | `gamma3_aut864` | 864 |
| Gamma_4 | `gamma4_aut3888` | 3,888 |
| Gamma_5 | `new243_tricayley_Z3x4_grids25` | 2,916 |
| Gamma_6 | `new243_trade_aut108` | 108 |
| Gamma_7 | `new243_trade_aut162` | 162 |
| Gamma_8 | `new243_trade_aut108_b` | 108 |

## Running the verifier

    python3 verify_eight.py              # a few seconds
    python3 verify_eight.py --hexagons   # also counts the induced hexagons, about half a minute

It stops with an error at the first failed check and prints `ALL CHECKS PASSED` otherwise. It checks:

1. each edge list is a strongly regular graph (243,22,1,2), on all 29,403 pairs of vertices;
2. the invariants of Table 2 of the paper (lines parallel to a line, flat lines, prisms, pairs of lines joined by
   two edges, induced 3x3 grids per vertex and in total, rank of A - I over F_3, dimension of the space K);
   the pairs (grids, prisms) are pairwise distinct, so the eight graphs are pairwise non-isomorphic;
3. the constructions of Section 4 of the paper give exactly the edge lists: the four cyclic covers of the
   Brouwer-Haemers graph from their voltages, Gamma_5 from its connection sets, Gamma_6, Gamma_7, Gamma_8 from the
   coset-dependent sets; BvLS as a Cayley graph on F_3^5;
4. conditions (T) and (L) for the four voltage assignments;
5. the automorphism sigma of Gamma_5 and the translations;
6. the affine embeddings (bijective, all 891 lines affine) and the numbers of distinct direction sets;
7. the Hoffman coclique of BvLS;
8. the finite facts used in the proposition on induced folded Hamming graphs;
9. with `--hexagons`: the numbers of induced hexagons;
10. the tests of published conjectures (Section 5 of the paper): no induced 3x3 grid minus an edge (two different
    counts); the number of grids on every line (every line lies in a grid); a shattered set of three vertices around
    every vertex (VC-dimension 3); the failure of the 6-vertex condition in the seven graphs other than BvLS (the
    number of prisms on an edge is not constant); and the arithmetic that relates the numbers of induced 7-cycles
    to Reimbayev's formula p7 = P7 - 10 n3 - h11 with 2 n3 <= h11 <= 4 n3.
    The numbers of induced 7-cycles are NOT recomputed by the verifier; they are the output of `induced_cycles.c`.

It does not compute automorphism groups. The orders and orbit sizes quoted in the paper were computed with nauty
and with bliss. The classification statements quoted in Section 9 of the paper ("further results from the research
record") are not checked here, and the programs that produced them are not part of this supplement.

## Hexagons with the C program

    cc -O3 -std=c99 hexagons.c -o hexagons
    ./hexagons graphs/bvls243.edges 243 22

Expected values of H - 4980690 for the eight graphs, in the order of the table above:
0, 19440, 14256, 9720, 13122, 17010, 17172, 15228.

## Induced cycles of length 5, 6, 7 with the C program

    cc -O3 -std=c99 induced_cycles.c -o induced_cycles
    ./induced_cycles graphs/bvls243.edges 243 22        # about 5 seconds per graph

Expected output for the eight graphs, in the order of the table above: p5 = 384912 for all;
p6 - 4980690 = 0, 19440, 14256, 9720, 13122, 17010, 17172, 15228;
p7 = 60623640, 60351480, 60424056, 60487560, 60439932, 60386364, 60383232, 60411312
(that is, 60623640 - p7 = 0, 272160, 199584, 136080, 183708, 237276, 240408, 212328).

## Checksums (SHA-256, first 16 hexadecimal digits) of the edge lists

    504041ee503bd740  bvls243.edges
    90b231b772f789e2  twin243.edges
    9aa0c8afd71419e6  gamma3_aut864.edges
    53891ea71e212a31  gamma4_aut3888.edges
    f6324d8ce87fa14e  new243_tricayley_Z3x4_grids25.edges
    b9d938a53d62b74a  new243_trade_aut108.edges
    0c6a5a1517e38d75  new243_trade_aut162.edges
    1be03cc47d566714  new243_trade_aut108_b.edges
