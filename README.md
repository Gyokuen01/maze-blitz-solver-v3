# 64-Maze Blitz — Fastest Python Solver (v3)

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.13](https://img.shields.io/badge/Python-3.13-blue.svg)](main.py)
[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Gyokuen01/maze-blitz-solver-v3/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Gyokuen01/maze-blitz-solver-v3/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the make.fun bounty
**"64-Maze Blitz: Fastest Python Solver Wins"**
(`u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142`).

`main.py` reads a batch of 2D grid mazes and writes the minimum number of
4-directional steps from `S` to `E` per maze, or `-1` if unreachable.
Revision of the v2 entry: same exact answers, a hybrid search that is
about 2.06x faster in total over the local benchmark suite
(2.41x vs v1): corridor-jump walk for forced paths, probe BFS plus
Dial-bucket A* under 0.35 wall density, lockstep bidirectional BFS
above it.

## Usage

```sh
python3 main.py < sample.txt | python3 check_sample.py
```

In grading, the program reads `/input/<id>.in` and writes
`/output/<id>.out`, one answer per maze.

## How it works

- No walls: Manhattan distance, O(1). S or E isolated: `-1`.
- Corridor-jump walk: when `S` has exactly one open neighbour the
  forced path out of `S` is the unique simple path, so following
  forced moves (jumping straight runs with C-level `bytes.find`)
  and reaching `E` proves the shortest distance. Any junction or
  dead end falls through to a full search.
- Wall density below 0.35: probe BFS from `E` (at most 64 cells,
  answers at once when `E` sits in a small pocket or `S` is near),
  else Dial-bucket A* with Manhattan heuristic and incremental `h`.
- Wall density 0.35 and above: lockstep bidirectional BFS with a
  single marker bytearray (5 = `S` side, 10 = `E` side, no distance
  arrays: layers expand 1, 2, 3, ... so the first meeting is at the
  exact shortest length).
- Parsing is C-speed: `data.split()` plus `b'##'.join` into a
  wall-padded grid, so no bounds checks are needed in the inner loops.
