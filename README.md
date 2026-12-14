# 64-Maze Blitz: Fastest Python Solver Wins

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/meviusorg5799/maze-blitz-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/meviusorg5799/maze-blitz-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Reads a batch of grid mazes from the input file and writes, for each
maze, the minimum number of 4-directional steps from `S` to `E`, or
`-1` if `E` is unreachable.

## Algorithm

Hybrid, chosen per maze by the fraction of junction cells
(degree >= 3), computed from bitboard neighbour masks:

- **Open / random / room mazes** — bidirectional BFS on a bitboard:
  the grid is one Python int (one bit per cell, row stride `C+1` so
  the newline byte is a guard column against row wrap). Each BFS
  layer is four shifts plus AND/OR on that int, all in C. The two
  frontiers meet with an exact distance check, and a walled-in
  pocket side exhausts quickly instead of exploring the open side.
- **Corridor mazes** (serpentine, spiral, perfect/braided) — a
  forced-path walk that jumps along straight runs with
  `bytes.find` (memchr), detecting side branches from the
  neighbouring row/column slices, so a 7,000-step serpentine is
  answered in about a hundred jumps. If a branch is met, it falls
  back to a bidirectional per-cell BFS on a flat padded grid,
  expanding the smaller frontier.

## Benchmark

Locally (shared VM, Python 3.12): the 40-maze practice example
(~212k cells) solves in roughly 10 ms end to end; a 117x120
serpentine (answer 7137) in ~0.2 ms via run jumps; a 119x119
perfect maze (answer 1364) in ~1 ms via per-cell BFS; a fully open
120x120 grid in ~1.3 ms via bitboard BFS.

## License

MIT. See [LICENSE](LICENSE).
