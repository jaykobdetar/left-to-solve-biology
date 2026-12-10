# HSPR diameters: eight leaves give 9; nine leaves give 11

**The proposed formula is false.** On nine leaves it predicts floor(3(9−2)/2) = 10, but the explicit pair below is at HSPR distance 11. The nine-leaf diameter is exactly 11, by the upper bound below. The exact eight-leaf diameter is 9 (the independent smaller-target submission is [#31](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/31)). This says nothing about the RSPR diameter, where rank swaps are also legal.

The verifier regenerates the graph and the search; it uses only Python and NumPy, no precomputed sets of graph vertices, paths, or distances. The final interval is the nine-leaf diameter (also the exact distance of the displayed pair).

## Model and move generation

A ranked tree is encoded by the parent of each labelled leaf and each nonroot internal node. Parent ranks increase along internal edges. To enumerate all trees, begin with the singleton leaf branches and repeatedly choose an unordered pair of active branches to merge at the next rank. This produces a valid tree; its sequence of ranked internal vertices recovers the unique history.

For rank node i, keep one child attached while promoting the other to i's former parent, then insert i into a target edge whose lower endpoint is strictly below i and whose upper endpoint is strictly above i. The resulting change to exactly three parent pointers is the edge-set characterization of HSPR in Theorem 2 of Collienne, Whidden and Gavryushkin, *Ranked Subtree Prune and Regraft*, Bulletin of Mathematical Biology 86, 24 (2024), https://doi.org/10.1007/s11538-023-01244-2. An above-root move at the largest rank can only restore the original root and its two children, so it adds no distance-changing edges. The verifier does not permit rank swaps.

## Eight leaves: exact diameter 9

All 1,587,600 labelled trees and all 66,679,200 directed moves are regenerated. Leaf relabelling is an automorphism. Two trees are equivalent under relabelling exactly if internal parent arrays coincide and the lists of parent ranks over the leaves agree as multisets. Sorting just the leaf parent ranks therefore gives one representative of each of the 272 source orbits. Each BFS keeps every labelled vertex separately. The maximum of the 272 eccentricities equals the labelled graph diameter and is 9. Controls n=2..7 recover diameters 0,1,3,4,6,7.

## Nine leaves: a pair at exact distance 11

Using leaves 1 through 9, the two sequences of internal clusters by increasing rank are specified below by bitsets in hexadecimal (bit j−1 is leaf j):

- Source: 003 00c 030 0c0 103 03c 1c3 1ff.
- Target: 0c0 101 00c 030 0f0 103 10f 1ff.

Their packed parent-rank keys are 0x8877665544332211 and 0x8785765211443362 respectively. The rightmost nibble is leaf 1's parent rank, followed by those of leaves 2 through 9 and then the nonroot ranked internal nodes.

The source has four disjoint cherries, (1,2), (3,4), (5,6), (7,8). Each of the four swaps of these labelled leaf pairs fixes that source. Let H be the 16-element group they generate. From this source, distance to a given target equals distance to the target orbit in the quotient graph by H: one direction projects a labelled path; for the other, each quotient edge lifts from any representative by applying a group element to an edge realizing it. This lifts an orbit path from the source to a representative of the target orbit; a last global relabelling fixes the source and maps the endpoint to the target itself.

Canonicalize an orbit by sorting each switched pair of leaf parents. The verifier generates exactly these canonical trees by pruning a history that attaches a pair's larger label while leaving its smaller label still active. The canonical count, 4,960,824, is separately checked by Burnside's lemma. A tree fixed by a chosen subset of swaps must have each of those swapped pairs as a cherry, since ranks are fixed and the pair must have a common parent. The count of histories with f unconstrained active branches and p required cherry pairs follows the recurrence
B(f,p) = binom(f,2) B(f−1,p) + p B(f+1,p−1).
The two choices are merging two unconstrained branches or forming one required cherry. The input trees and the quotient BFS are then regenerated. It does not reach the target through depth 10 and first reaches it at depth 11. An independent cluster-based bidirectional search (a different adjacency representation) found disjoint radius-5 balls and reconstructed an explicit legal 11-move labelled path.

## Nine leaves: upper bound 11

For arbitrary source and target on nine leaves, make their rank-1 cherries equal. If the cherries intersect in one leaf, a single rank-1 move keeps that leaf and replaces its sibling by the required leaf. A leaf not belonging to the current rank-1 cherry has parent rank at least 2, so its pendant edge spans rank 1 and is a legal destination. If the cherries are disjoint, use a bridge cherry containing one leaf of each; this takes two moves. The already-equal case takes none.

With a common rank-1 cherry, contract it to one leaf in both trees, and decrease all other internal ranks by one. Every HSPR move on the smaller ranked trees lifts to the originals with that cherry still intact: replace the contracted leaf by the fixed cherry, raise internal ranks by one, and use the same cut and reattachment edges. Their strict rank conditions persist, including at the contracted leaf. Hence Δ(n) ≤ 2 + Δ(n−1). The complete eight-leaf computation gives the upper bound Δ(9) ≤ 11, and the explicit pair gives the matching lower bound.

## Independent checks

The complete n=8 result was reproduced by an independently written C++ BFS. A separate ranked-cluster move generator following Theorem 3 of the same paper matched all 66,679,200 directed n=8 moves. The authors' own pinned treeOclock HSPR move routine matched every directed move for n=3..7 (1,757,274 in total). Neither of these supplemental implementations is required for replay of this submission.
