# SPDX-License-Identifier: MIT
"""64-Maze Blitz solver.

Hybrid shortest-path solver for batches of grid mazes:

* Open / random / room mazes: bidirectional breadth-first search on a
  bitboard.  The whole grid is one Python int (one bit per cell, row
  stride C+1 so the newline byte becomes a guard column that stops
  horizontal shifts wrapping between rows).  Expanding a BFS layer is
  four shifts and a few AND/ORs on that int, all done in C.
* Corridor mazes (few junction cells, detected from the bitboard):
  first a forced-path walk that jumps along straight runs with
  bytes.find (memchr) and gives up at the first branch, otherwise a
  bidirectional per-cell BFS on a flat padded grid.  This avoids
  paying one full-grid bitboard layer per step of a path that may be
  thousands of steps long with a one-cell frontier.

Reads the only file in MAKEFUN_INPUT_DIR (fallback /input) and writes
the same basename with a .out suffix in MAKEFUN_OUTPUT_DIR
(fallback /output), one answer per maze.
"""

import os

# '.' 'S' 'E' -> '1', '#' and newline -> '0': int(..., 2) packs the
# maze into a bitboard whose bit order is the reverse of byte order,
# which keeps adjacency shifts at +-1 and +-(C+1).
_ASCII = bytes.maketrans(b".#SE\n", b"10110")
# Same mapping to 0/1 bytes for the per-cell grid.
_OPEN = bytes.maketrans(b".#SE\n", b"\x01\x00\x01\x01\x00")


def _bitboard_bfs(open_cells, width, start_bit, exit_bit):
    """Bidirectional BFS layers on the bitboard; exact distance or -1."""
    frontier_a = start_bit
    frontier_b = exit_bit
    unvisited_a = open_cells ^ start_bit
    unvisited_b = open_cells ^ exit_bit
    # Visited sets are maintained explicitly: testing intersection
    # against the complement of unvisited would AND with a negative
    # int, which CPython handles far more slowly than a plain AND.
    visited_a = start_bit
    visited_b = exit_bit
    dist_a = 0
    dist_b = 0
    prev_a = 0
    prev_b = 0
    while True:
        # Expand the S side one layer.  A newly reached cell that the
        # E side has already visited closes a shortest path; its
        # E-distance is dist_b or dist_b - 1 (anything smaller would
        # have produced an intersection one expansion earlier), which
        # the previous E frontier distinguishes.
        prev_a = frontier_a
        frontier_a = (
            (frontier_a << 1)
            | (frontier_a >> 1)
            | (frontier_a << width)
            | (frontier_a >> width)
        ) & unvisited_a
        dist_a += 1
        if not frontier_a:
            return -1
        if frontier_a & visited_b:
            return dist_a + dist_b - 1 if frontier_a & prev_b else dist_a + dist_b
        unvisited_a ^= frontier_a
        visited_a |= frontier_a

        prev_b = frontier_b
        frontier_b = (
            (frontier_b << 1)
            | (frontier_b >> 1)
            | (frontier_b << width)
            | (frontier_b >> width)
        ) & unvisited_b
        dist_b += 1
        if not frontier_b:
            return -1
        if frontier_b & visited_a:
            return dist_b + dist_a - 1 if frontier_b & prev_a else dist_b + dist_a
        unvisited_b ^= frontier_b
        visited_b |= frontier_b


def _walk_jump(grid, width, start, target):
    """Follow a forced path, jumping straight runs with bytes.find.

    Returns the exact distance if the path from S is forced all the
    way to E, -1 if it is forced into a dead end, or None as soon as
    a branch is met (the caller then runs a real search).  Side
    openings along a jumped run are detected with find on the
    neighbouring row/column slices, so a jump never skips a branch.
    """
    cur = start
    prev = -1
    steps = 0
    while cur != target:
        nxt = -1
        count = 0
        n = cur - 1
        if n != prev and grid[n]:
            nxt = n
            count += 1
        n = cur + 1
        if n != prev and grid[n]:
            nxt = n
            count += 1
        n = cur - width
        if n != prev and grid[n]:
            nxt = n
            count += 1
        n = cur + width
        if n != prev and grid[n]:
            nxt = n
            count += 1
        if count == 0:
            return -1
        if count > 1:
            return None
        step = nxt - cur
        if step == 1:
            row_start = cur - (cur % width)
            end = grid.find(0, cur, row_start + width) - 1
            if end > cur + 1 and (
                grid[cur + 1 - width : end - width].find(1) >= 0
                or grid[cur + 1 + width : end + width].find(1) >= 0
            ):
                if cur < target < end and (
                    grid[cur + 1 - width : target - width].find(1) < 0
                    and grid[cur + 1 + width : target + width].find(1) < 0
                ):
                    return steps + (target - cur)
                return None
            if cur < target <= end:
                return steps + (target - cur)
            steps += end - cur
            prev = end - 1
            cur = end
        elif step == -1:
            row_start = cur - (cur % width)
            wall = grid.rfind(0, row_start, cur)
            end = wall + 1 if wall >= row_start else row_start
            if end < cur - 1 and (
                grid[end + 1 - width : cur - width].find(1) >= 0
                or grid[end + 1 + width : cur + width].find(1) >= 0
            ):
                if end < target < cur and (
                    grid[target + 1 - width : cur - width].find(1) < 0
                    and grid[target + 1 + width : cur + width].find(1) < 0
                ):
                    return steps + (cur - target)
                return None
            if end <= target < cur:
                return steps + (cur - target)
            steps += cur - end
            prev = end + 1
            cur = end
        elif step == width:
            dist = grid[cur::width].find(0) - 1
            end = cur + dist * width
            if dist > 1 and (
                grid[cur + width - 1 : end - 1 : width].find(1) >= 0
                or grid[cur + width + 1 : end + 1 : width].find(1) >= 0
            ):
                if cur < target < end and (target - cur) % width == 0 and (
                    grid[cur + width - 1 : target - 1 : width].find(1) < 0
                    and grid[cur + width + 1 : target + 1 : width].find(1) < 0
                ):
                    return steps + (target - cur) // width
                return None
            if cur < target <= end and (target - cur) % width == 0:
                return steps + (target - cur) // width
            steps += dist
            prev = end - width
            cur = end
        else:  # step == -width
            dist = grid[cur::-width].find(0) - 1
            end = cur - dist * width
            if dist > 1 and (
                grid[end + width - 1 : cur - 1 : width].find(1) >= 0
                or grid[end + width + 1 : cur + 1 : width].find(1) >= 0
            ):
                if end < target < cur and (cur - target) % width == 0 and (
                    grid[target + width - 1 : cur - 1 : width].find(1) < 0
                    and grid[target + width + 1 : cur + 1 : width].find(1) < 0
                ):
                    return steps + (cur - target) // width
                return None
            if end <= target < cur and (cur - target) % width == 0:
                return steps + (cur - target) // width
            steps += dist
            prev = end + width
            cur = end
        if steps > len(grid):
            return None
    return steps


def _cell_bfs(grid, width, start, target):
    """Bidirectional per-cell BFS on the flat padded grid."""
    size = len(grid)
    dist_a = [-1] * size
    dist_b = [-1] * size
    dist_a[start] = 0
    dist_b[target] = 0
    frontier_a = [start]
    frontier_b = [target]
    level_a = 0
    level_b = 0
    while frontier_a and frontier_b:
        if len(frontier_a) <= len(frontier_b):
            level_a += 1
            nxt = []
            append = nxt.append
            best = -1
            for i in frontier_a:
                n = i - 1
                if grid[n] and dist_a[n] < 0:
                    dist_a[n] = level_a
                    append(n)
                    if dist_b[n] >= 0:
                        cand = level_a + dist_b[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i + 1
                if grid[n] and dist_a[n] < 0:
                    dist_a[n] = level_a
                    append(n)
                    if dist_b[n] >= 0:
                        cand = level_a + dist_b[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i - width
                if grid[n] and dist_a[n] < 0:
                    dist_a[n] = level_a
                    append(n)
                    if dist_b[n] >= 0:
                        cand = level_a + dist_b[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i + width
                if grid[n] and dist_a[n] < 0:
                    dist_a[n] = level_a
                    append(n)
                    if dist_b[n] >= 0:
                        cand = level_a + dist_b[n]
                        if best < 0 or cand < best:
                            best = cand
            if best >= 0:
                return best
            frontier_a = nxt
        else:
            level_b += 1
            nxt = []
            append = nxt.append
            best = -1
            for i in frontier_b:
                n = i - 1
                if grid[n] and dist_b[n] < 0:
                    dist_b[n] = level_b
                    append(n)
                    if dist_a[n] >= 0:
                        cand = level_b + dist_a[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i + 1
                if grid[n] and dist_b[n] < 0:
                    dist_b[n] = level_b
                    append(n)
                    if dist_a[n] >= 0:
                        cand = level_b + dist_a[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i - width
                if grid[n] and dist_b[n] < 0:
                    dist_b[n] = level_b
                    append(n)
                    if dist_a[n] >= 0:
                        cand = level_b + dist_a[n]
                        if best < 0 or cand < best:
                            best = cand
                n = i + width
                if grid[n] and dist_b[n] < 0:
                    dist_b[n] = level_b
                    append(n)
                    if dist_a[n] >= 0:
                        cand = level_b + dist_a[n]
                        if best < 0 or cand < best:
                            best = cand
            if best >= 0:
                return best
            frontier_b = nxt
    return -1


def _solve(maze, rows, cols):
    width = cols + 1
    length = len(maze)
    open_cells = int(maze.translate(_ASCII), 2)
    start = maze.find(83)  # 'S'
    target = maze.find(69)  # 'E'

    # Junction cells (degree >= 3) as a fraction of open cells tell
    # corridor mazes (long forced chains, tiny frontier) apart from
    # open mazes (wide frontier, short answers).  Neighbour-presence
    # masks are just shifts of the open bitboard.  A maze that is
    # mostly open cannot be a one-cell-wide corridor network, so the
    # junction test is skipped there.
    open_count = open_cells.bit_count()
    junctions = None
    if open_count * 5 <= rows * cols * 3:
        left = open_cells >> 1
        right = open_cells << 1
        up = open_cells >> width
        down = open_cells << width
        junctions = open_cells & (
            (left & right & up)
            | (left & right & down)
            | (left & up & down)
            | (right & up & down)
        )
    if junctions is not None and junctions.bit_count() * 10 <= open_count:
        grid = b"\x00" * width + maze.translate(_OPEN) + b"\x00" * width
        answer = _walk_jump(grid, width, start + width, target + width)
        if answer is not None:
            return answer
        return _cell_bfs(grid, width, start + width, target + width)

    return _bitboard_bfs(
        open_cells,
        width,
        1 << (length - 1 - start),
        1 << (length - 1 - target),
    )


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read()

    pos = data.find(b"\n")
    total = int(data[:pos])
    pos += 1
    answers = []
    append = answers.append
    for _ in range(total):
        newline = data.find(b"\n", pos)
        space = data.find(b" ", pos, newline)
        rows = int(data[pos:space])
        cols = int(data[space + 1 : newline])
        pos = newline + 1
        size = rows * (cols + 1)
        append(str(_solve(data[pos : pos + size], rows, cols)))
        pos += size

    if name.endswith(".in"):
        name = name[:-3] + ".out"
    else:
        name = name + ".out"
    with open(os.path.join(output_dir, name), "wb") as handle:
        handle.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
