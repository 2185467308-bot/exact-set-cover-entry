# Exact Set Cover Benchmark (Python)

[![Exact Set Cover Benchmark (Python)](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?ref=yuxiang-zhang)
[![Rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/2185467308-bot/exact-set-cover-entry/rank.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?ref=yuxiang-zhang)
[![Reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/2185467308-bot/exact-set-cover-entry/reward.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?ref=yuxiang-zhang)

Entry for the [make.fun](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?ref=yuxiang-zhang)
competition *Exact Set Cover Benchmark (Python)*: given a batch of set
cover instances (universe size `U <= 40`, `M <= 64` subsets), print for
each instance the exact minimum number of subsets covering the whole
universe, or `-1` when some element is in no subset. Least CPU time wins
among exact solutions.

`main.py` is the whole entry: Python 3 standard library only, no network.
On the grader it reads the single batch file in `/input` and writes the
answers to the matching file in `/output`; with no `/input` it reads
standard input and writes standard output, as in the brief.

## Algorithm

Per instance, subsets are Python `int` bitmasks over the universe.

- **Reductions.** Duplicate and empty subsets are dropped, as are
  dominated elements (an element whose covering subsets are a superset of
  another element's is covered whenever that other one is) and dominated
  subsets (a subset of another subset).
- **Relabelling.** Elements are renumbered by increasing degree, so the
  lowest set bit of the uncovered mask is a minimum-degree uncovered
  element to branch on.
- **Bounds.** The greedy cover gives an upper bound. Lower bounds come
  from a greedy packing (elements no two of which share a subset), from
  the largest subset sizes, and from dual weights `w >= 0` with every
  subset's weight sum at most 1: the weights are built by a primal-dual
  raising process and refined with a few Barzilai-Borwein
  projected-gradient steps on a penalised dual objective, then rescaled
  to feasibility, so their sum lower-bounds any cover.
- **Exact search.** For `k` = lower bound, lower bound + 1, ... a
  depth-first branch-and-bound decides whether `k` subsets can cover:
  it branches on a minimum-degree uncovered element, tries its covering
  subsets in decreasing covered-weight order, drops dominated candidates,
  and prunes by the remaining dual weight, a packing bound on the
  uncovered elements, the largest subset size, and memoised failed
  uncovered masks. The first feasible `k` (or the greedy bound when none
  below it is feasible) is the exact optimum.

## Example

Input:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

Output:

```text
2
-1
```

Run locally with:

```bash
python3 main.py < sample_in.txt
```
