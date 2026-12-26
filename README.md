# sliding-15-blitz

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/bytegolf-4821/sliding-15-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/bytegolf-4821/sliding-15-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Sliding 15-Puzzle Blitz entry for [make.fun](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012):
optimal (minimum-move) solver for batches of 4x4 sliding-tile boards.

## Method

A* search (heap ordered by `f`, tie-broken by larger `g`) with a heuristic
built from two additive 5-5-5 pattern-database partitions:

- A = {1,2,3,5,6} / {4,7,8,11,12} / {9,10,13,14,15}
- D = {1,2,3,4,7} / {5,6,9,10,13} / {8,11,12,14,15}

Each group table is built by 0-1 BFS over the positions of its five tiles
plus the blank (moving the blank onto a group tile costs 1, otherwise 0),
indexed by the permutation rank of the tiles in reversed order followed by
the blank, and stores the residual `PDB value - group Manhattan sum`. The
heuristic is `Manhattan total + max(residual sum of A, residual sum of D)`.

The six tables (5,765,760 bytes each) are concatenated, lzma-compressed and
base85-encoded into `table.txt` (~745 KB); `main.py` decodes them at startup.
During search, state, tile positions, the six group ranks and the six group
occupancy masks are all bit-packed, and ranks/Manhattan/residuals are updated
incrementally per move (horizontal moves fix all untouched group ranks with
a single packed addition).

## Run

`python3 main.py` reads whitespace-separated integers from stdin (boards of
16 numbers, 0 = blank, goal `1 2 ... 15 0`) and prints the minimum number
of moves for each board, one per line. Python 3 standard library only.
