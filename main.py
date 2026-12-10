"""64-Maze Blitz solver: exact shortest path (4-dir) per maze.

Hybrid per maze, fastest-first:
  - no walls -> Manhattan distance, O(1)
  - S or E isolated -> -1
  - corridor-jump walk: S has exactly one open neighbour, so the forced
    path out of S is the unique simple path; following forced moves
    (jumping straight runs with C-level bytes.find) and reaching E
    proves the shortest distance. Any junction or dead end falls
    through to a full search.
  - wall density < 0.35: probe BFS from E (at most 64 cells, answers
    at once when E sits in a small pocket or S is near), else
    Dial-bucket A* with Manhattan heuristic and incremental h.
  - wall density >= 0.35: lockstep bidirectional BFS with a single
    marker bytearray (5 = S side, 10 = E side, no distance arrays:
    expansions go 1, 2, 3, ... so the first meeting is at the exact
    shortest length).

Input: T, then per maze R C plus R rows of . # S E.
File mode: /input/<id>.in -> /output/<id>.out.
Stdin mode: read stdin, print the answers (sample check).
"""

import os
import sys
from array import array
from heapq import heappush, heappop

WALL = 35  # ord('#')

_TMAP = bytes(bytearray([1 if i == WALL else 0 for i in range(256)]))


def solve(data):
    toks = data.split()
    if not toks:
        return b''
    t = int(toks[0])
    i = 1
    out = []
    for _ in range(t):
        r = int(toks[i])
        c = int(toks[i + 1])
        i += 2
        rows = toks[i:i + r]
        i += r
        out.append(str(_one(rows, r, c)))
    return ('\n'.join(out) + '\n').encode()


def _one(rows, R, C):
    W = C + 2
    g = b'#' * W + b'##'.join(rows) + b'#' * W
    s = g.find(b'S')
    e = g.find(b'E')
    walls = g.count(WALL) - (2 * R + 2 * C + 2)
    if walls == 0:
        sr, sc = divmod(s - W, W)
        er, ec = divmod(e - W, W)
        return abs(sr - er) + abs(sc - ec)
    if g[s - 1] == WALL and g[s + 1] == WALL and g[s - W] == WALL and g[s + W] == WALL:
        return -1
    if g[e - 1] == WALL and g[e + 1] == WALL and g[e - W] == WALL and g[e + W] == WALL:
        return -1
    d = _walk(g, W, R, s, e, R * C)
    if d is not None:
        return d
    if walls * 20 < R * C * 7:
        d = _probe(g, W, s, e)
        if d is not None:
            return d
        return _astar(g, W, s, e)
    return _fbfs(g, W, s, e)


def _walk(g, W, R, s, e, ncells):
    """Follow forced moves from S; return the distance on reaching E,
    else None. Only runs when S has exactly one open neighbour, so the
    forced path is the unique simple path out of S and reaching E
    proves it is the shortest one. Runs are jumped with C-level find
    (rows directly, columns via strided slices)."""
    d0 = 0
    nopen = 0
    for d in (1, -1, W, -W):
        if g[s + d] != WALL:
            nopen += 1
            d0 = d
    if nopen != 1:
        return None
    if s + d0 == e:
        return 1
    p = s
    d = d0
    dist = 0
    back = -1
    er, ec = divmod(e - W, W)
    guard = 0
    while True:
        guard += 1
        if guard > 3000 or dist > ncells:
            return None
        if p == e:
            return dist
        if d == 1:
            w = g.find(WALL, p)
            na = (w - 1 - p) - g[p - W:w - 1 - W].count(WALL)
            nb = (w - 1 - p) - g[p + W:w - 1 + W].count(WALL)
            if back == p - W:
                na -= 1
            elif back == p + W:
                nb -= 1
            if na + nb == 0:
                if p <= e < w:
                    return dist + (e - p)
            elif na + nb == 1 and (p <= e + W < w - 1 or p <= e - W < w - 1):
                x = e + W if p <= e + W < w - 1 else e - W
                return dist + (x - p) + 1
            else:
                return None
            q = w - 1
            dist += q - p
            p = q
            back = q - 1
            if p == e:
                return dist
            if e == p - 1 or e == p + 1 or e == p - W or e == p + W:
                return dist + 1
            up = g[p - W] != WALL
            dn = g[p + W] != WALL
            if up and dn:
                return None
            if up:
                d = -W
            elif dn:
                d = W
            else:
                return None
        elif d == -1:
            w = g.rfind(WALL, 0, p)
            na = (p - w - 1) - g[w + 2 - W:p + 1 - W].count(WALL)
            nb = (p - w - 1) - g[w + 2 + W:p + 1 + W].count(WALL)
            if back == p - W:
                na -= 1
            elif back == p + W:
                nb -= 1
            if na + nb == 0:
                if w < e <= p:
                    return dist + (p - e)
            elif na + nb == 1 and (w + 1 < e + W <= p or w + 1 < e - W <= p):
                x = e + W if w + 1 < e + W <= p else e - W
                return dist + (p - x) + 1
            else:
                return None
            q = w + 1
            dist += p - q
            p = q
            back = q + 1
            if p == e:
                return dist
            if e == p - 1 or e == p + 1 or e == p - W or e == p + W:
                return dist + 1
            up = g[p - W] != WALL
            dn = g[p + W] != WALL
            if up and dn:
                return None
            if up:
                d = -W
            elif dn:
                d = W
            else:
                return None
        elif d == W:
            q = p + W
            if g[q] == WALL:
                return None
            if q == e:
                return dist + 1
            if g[q + W] == WALL:
                dist += 1
                p = q
                back = q - W
            else:
                r, c = divmod(p - W, W)
                col = g[W + c:W + c + R * W:W]
                wr = col.find(WALL, r)
                if wr < 0:
                    wr = R
                lcol = g[W + c - 1:W + c - 1 + R * W:W]
                rcol = g[W + c + 1:W + c + 1 + R * W:W]
                na = (wr - 1 - r) - lcol[r:wr - 1].count(WALL)
                nb = (wr - 1 - r) - rcol[r:wr - 1].count(WALL)
                if back == p - 1:
                    na -= 1
                elif back == p + 1:
                    nb -= 1
                if na + nb == 0:
                    if ec == c and r <= er < wr:
                        return dist + (er - r)
                elif na + nb == 1 and (ec == c - 1 and r <= er < wr - 1 or ec == c + 1 and r <= er < wr - 1):
                    return dist + (er - r) + 1
                else:
                    return None
                qq = W + (wr - 1) * W + c
                dist += wr - 1 - r
                p = qq
                back = qq - W
            if p == e:
                return dist
            if e == p - 1 or e == p + 1 or e == p - W or e == p + W:
                return dist + 1
            lf = g[p - 1] != WALL
            rt = g[p + 1] != WALL
            if lf and rt:
                return None
            if lf:
                d = -1
            elif rt:
                d = 1
            else:
                return None
        else:
            q = p - W
            if g[q] == WALL:
                return None
            if q == e:
                return dist + 1
            if g[q - W] == WALL:
                dist += 1
                p = q
                back = q + W
            else:
                r, c = divmod(p - W, W)
                col = g[W + c:W + c + R * W:W]
                wr = col.rfind(WALL, 0, r)
                lcol = g[W + c - 1:W + c - 1 + R * W:W]
                rcol = g[W + c + 1:W + c + 1 + R * W:W]
                na = (r - wr - 1) - lcol[wr + 2:r + 1].count(WALL)
                nb = (r - wr - 1) - rcol[wr + 2:r + 1].count(WALL)
                if back == p - 1:
                    na -= 1
                elif back == p + 1:
                    nb -= 1
                if na + nb == 0:
                    if ec == c and wr < er <= r:
                        return dist + (r - er)
                elif na + nb == 1 and (ec == c - 1 and wr + 1 < er <= r or ec == c + 1 and wr + 1 < er <= r):
                    return dist + (r - er) + 1
                else:
                    return None
                qq = W + (wr + 1) * W + c
                dist += r - (wr + 1)
                p = qq
                back = qq + W
            if p == e:
                return dist
            if e == p - 1 or e == p + 1 or e == p - W or e == p + W:
                return dist + 1
            lf = g[p - 1] != WALL
            rt = g[p + 1] != WALL
            if lf and rt:
                return None
            if lf:
                d = -1
            elif rt:
                d = 1
            else:
                return None


def _probe(g, W, s, e):
    """BFS from E, at most 64 cells. Answers at once when E sits in a
    small pocket (component exhausted -> -1) or S is near; else None."""
    seen = bytearray(len(g))
    seen[e] = 1
    frontier = [e]
    level = 0
    count = 1
    offs = (1, -1, W, -W)
    while frontier:
        nxt = []
        for p in frontier:
            for dd in offs:
                q = p + dd
                if q == s:
                    return level + 1
                if g[q] != WALL and not seen[q]:
                    seen[q] = 1
                    count += 1
                    if count > 64:
                        return None
                    nxt.append(q)
        if not nxt:
            return -1
        frontier = nxt
        level += 1
    return -1


def _astar(g, W, s, e):
    """Dial-bucket A* (dict f -> stack, heap of live f), Manhattan
    heuristic, deepest-first inside a bucket, h incremental
    (one divmod per pop)."""
    er, ec = divmod(e - W, W)
    n = len(g)
    dist = array('i', [-1]) * n
    closed = bytearray(n)
    dist[s] = 0
    sr, sc = divmod(s - W, W)
    h0 = abs(sr - er) + abs(sc - ec)
    buckets = {h0: [s]}
    live = [h0]
    while live:
        f = heappop(live)
        b = buckets.get(f)
        if not b:
            continue
        p = b.pop()
        if b:
            heappush(live, f)
        else:
            del buckets[f]
        if closed[p]:
            continue
        if p == e:
            return dist[p]
        closed[p] = 1
        r, c = divmod(p - W, W)
        h = abs(r - er) + abs(c - ec)
        dg = dist[p] + 1
        q = p + 1
        if g[q] != WALL and (dist[q] == -1 or dg < dist[q]):
            dist[q] = dg
            nf = dg + h + (1 if c >= ec else -1)
            bb = buckets.get(nf)
            if bb is None:
                buckets[nf] = [q]
                heappush(live, nf)
            else:
                bb.append(q)
        q = p - 1
        if g[q] != WALL and (dist[q] == -1 or dg < dist[q]):
            dist[q] = dg
            nf = dg + h + (1 if c <= ec else -1)
            bb = buckets.get(nf)
            if bb is None:
                buckets[nf] = [q]
                heappush(live, nf)
            else:
                bb.append(q)
        q = p + W
        if g[q] != WALL and (dist[q] == -1 or dg < dist[q]):
            dist[q] = dg
            nf = dg + h + (1 if r >= er else -1)
            bb = buckets.get(nf)
            if bb is None:
                buckets[nf] = [q]
                heappush(live, nf)
            else:
                bb.append(q)
        q = p - W
        if g[q] != WALL and (dist[q] == -1 or dg < dist[q]):
            dist[q] = dg
            nf = dg + h + (1 if r <= er else -1)
            bb = buckets.get(nf)
            if bb is None:
                buckets[nf] = [q]
                heappush(live, nf)
            else:
                bb.append(q)
    return -1


def _fbfs(g, W, s, e):
    """Lockstep bidirectional BFS with one marker bytearray
    (1 = wall, 5 = S side, 10 = E side, 0 = unvisited open; no
    distance arrays). Layers expand 1, 2, 3, ... on alternating
    sides, so the first meeting is at the exact shortest length."""
    n = len(g)
    mark = bytearray(g.translate(_TMAP))
    mark[s] = 5
    mark[e] = 10
    fa = [s]
    fb = [e]
    da = 0
    db = 0
    offs = (1, -1, W, -W)
    while fa or fb:
        if fa:
            na = []
            for p in fa:
                for dd in offs:
                    q = p + dd
                    m = mark[q]
                    if m == 10:
                        return da + 1 + db
                    if m == 0:
                        mark[q] = 5
                        na.append(q)
            fa = na
            da += 1
        if fb:
            nb = []
            for p in fb:
                for dd in offs:
                    q = p + dd
                    m = mark[q]
                    if m == 5:
                        return da + db + 1
                    if m == 0:
                        mark[q] = 10
                        nb.append(q)
            fb = nb
            db += 1
    return -1


def main():
    if os.path.isdir('/input'):
        try:
            names = [nm for nm in os.listdir('/input') if nm.endswith('.in')]
        except OSError:
            names = []
        if names:
            os.makedirs('/output', exist_ok=True)
            for nm in names:
                with open('/input/' + nm, 'rb') as fh:
                    data = fh.read()
                with open('/output/' + nm[:-3] + '.out', 'wb') as fh:
                    fh.write(solve(data))
            return
    sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == '__main__':
    main()
