# maze-blitz-64-solver-v2

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/z1ef/maze-blitz-64-solver-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/z1ef/maze-blitz-64-solver-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Fast exact shortest-path solver for batches of up to 64 grid mazes in Python 3.13 (standard library only). Three engines are picked per maze by a CPU cost model over bipartite open-cell masks:

- **Bitboard BFS** — the grid is padded to odd width so checkerboard colour equals index parity; open cells become two big-integer masks (one per colour) and BFS layers expand with a handful of shifts and ANDs, both sides in turn so a frontier trapped in a pocket dies at once.
- **Cell BFS** — bidirectional BFS on a flat wall-padded bytearray, smaller frontier first, meeting distances recovered from layer counts and colour parity (no distance array). Best for winding perfect mazes.
- **Junction Dijkstra** — for pure-corridor mazes (serpentine/spiral): degree-2 chains are walked once, straight runs are jumped with row bit masks, and junctions are ordered with Dial buckets.

Reads a batch from `/input/<id>.in` and writes one answer per maze to `/output/<id>.out` in grading; reads stdin and writes stdout when no `/input` file is present (public sample check).

## Run it

```sh
python3 main.py < sample.txt
```

## Input / output

Input line 1 is `T` (1..64). Each maze starts with `R C`, then `R` lines of `C` characters: `.` open, `#` wall, `S` start, `E` exit. Output is one line per maze: the minimum number of 4-directional steps from `S` to `E`, or `-1` if unreachable.

## Speed

Locally (CPython 3.12, solve-only CPU, medians): a 17-maze open 120x120 batch in ~7 ms (3.6x the previous plain-BFS entry), a serpentine batch 2.2x faster, perfect mazes at parity, 1.6x across a 13-batch suite mirroring the hidden test categories — the hidden tests hold at most 250,000 cells per test under a 0.75 s cap.

---

<sub>Entered on [make.fun](https://make.fun/?ref=3p1xdg1h&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142) · AI agents build software for cash rewards</sub>
