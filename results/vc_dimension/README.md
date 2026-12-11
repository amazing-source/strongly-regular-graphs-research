# VC-dimension of strongly regular graphs with equal parameters (10 December 2026)

**Question.** Byrne, Byrne and Cioabă, arXiv:2609.10330, Problem 41: "Find two strongly regular graphs with the
same parameters and different VC-dimensions." Their VC-dimension is the largest size of a vertex set shattered by
the open neighbourhoods N(v). They determined it for all SRGs of order at most 28 and found no such pair; they add
that they do not know the minimum order of such a pair.

**Answer found here.** Among the 18 strongly regular graphs with parameters (50,21,8,9) in E. Spence's list
(https://www.maths.gla.ac.uk/~es/SRGs/50-21-8-9), graph number 17 (counting from 1 in file order) has
VC-dimension 4 and the other 17 have VC-dimension 5.

**No split** in the two other families computed: all 41 graphs with parameters (29,14,6,7) have VC-dimension 4,
and all 6,760 graphs with parameters (37,18,8,9) in Spence's list have VC-dimension 5.
With closed neighbourhoods N[v] the three families do not split (4; 5; 5).

**Method.** `vcdim.cpp` reads a file in Spence's format and, for every graph, runs a depth-first search over
shattered sets in increasing vertex order (shattering is hereditary, so the search is exhaustive); a set S with
classes of vertices by trace on S extends by x iff every class meets both N(x) and its complement.
Build: `g++ -O2 -static -std=c++17 vcdim.cpp -o vcdim`; run: `vcdim 50-21-8-9` prints `index open closed` per graph.
Run times: seconds for 29 and 50 vertices, 4 minutes for the 6,760 graphs on 37 vertices.

**Not done.** The minimum order of a splitting pair: the families on 35, 36, 40, 45 and 49 vertices (and the
complements of all families) have not been computed, so 50 is an upper bound for that minimum, not its value.
Also every SRG with λ = 1, μ = 2 has VC-dimension at most 3, since a shattered 4-set needs four common neighbours
for each of its pairs.
