# Exact HSPR diameter for eight leaves

This verifies **Δ_HSPR(8) = 9** for rooted binary trees with leaves labelled 1 through 8 and internal ranks 1 through 7. It is the eight-leaf case only, not a proof of the all-size conjecture, an HSPR result for nine leaves, or an RSPR diameter.

## Verification

The full labelled graph is regenerated. Start from the eight singleton branches. At each internal rank choose an unordered pair of active branches and replace them with their parent of that rank. Every terminal history produces a ranked tree, and reading its internal nodes in increasing rank recovers the history uniquely. This gives 1,587,600 labelled trees: eight leaves and seven ranked internal nodes.

We use parent arrays (zero-based leaves, followed by internal nodes in increasing rank). The HSPR move follows the edge-set characterization in Theorem 2 of Lena Collienne, Chris Whidden and Alex Gavryushkin, *Ranked Subtree Prune and Regraft*, Bulletin of Mathematical Biology 86, 24 (2024), https://doi.org/10.1007/s11538-023-01244-2. For rank node i, keep one child attached, promote the other to i's original parent, and insert i onto a target edge with lower endpoint rank strictly below i and upper endpoint rank strictly above i. These change exactly three parent pointers. The catalogue's additional above-root case can only restore the original root and reconnect its original two children, leaving the tree unchanged. It cannot affect distances. No rank swaps are used.

Leaf permutations act by graph automorphisms. Two ranked trees differ only by relabelling exactly when they have the same parent pointers for internal nodes and the same multiset of parent pointers for leaves. Thus sorting just the leaf portion gives one representative of each of 272 source orbits, without identifying any targets inside a breadth-first search. BFS from each source uses every labelled vertex and every legal move, with each new frontier being exactly the previously unseen neighbours of the preceding frontier. The maximum of the 272 eccentricities is therefore the labelled graph diameter.

The program replays n=2 through 7 as a control, reproducing 0, 1, 3, 4, 6, 7. A separate C++ implementation produced the same diameter at n=8 (266 source representatives had eccentricity 9, six had eccentricity 8). An independent audit re-derived all 66,679,200 directed moves from ranked leaf clusters, using Theorem 3 of the same paper, and matched them exactly against the three-parent-pointer move generator.

A diameter witness printed by this verifier has packed parent keys 0xedcba9edcba988 and 0xeeddcb898a9cba, where the rightmost hexadecimal nibble is leaf 1's parent and internal indices 8 through 14 stand for ranks 1 through 7. The program generates the graph without reading either witness or any pregenerated data; witness keys are outputs, not inputs. It uses only Python and NumPy. The final line is the exact integer interval required by the contract.
