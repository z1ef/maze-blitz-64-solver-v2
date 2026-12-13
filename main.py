"""64-Maze Blitz solver: bitboard BFS, cell BFS and junction
Dijkstra engines picked per maze by a CPU cost model. Reads
/input/<id>.in, writes /output/<id>.out (stdin/stdout fallback)."""

import os
import sys

_TABLE = bytes(49 if c in (46, 83, 69) else 48 for c in range(256))


def _build_masks(rows, joined, r, c, ps, pe):
    """Padded bipartite open-cell masks: (open_b, open_w, si, ei, h)."""
    w = c + 1 if c % 2 == 0 else c + 2  # odd width: colour == index parity
    h = (w - 1) >> 1
    pad = b"0" * (w - c - 1)
    border = b"0" * w
    tj = joined.translate(_TABLE)
    bits = border + b"".join(b"0" + tj[i * c:(i + 1) * c] + pad for i in range(r)) + border
    open_b = int(bits[0::2][::-1], 2)
    open_w = int(bits[1::2][::-1], 2)
    si = (ps // c + 1) * w + (ps % c + 1)
    ei = (pe // c + 1) * w + (pe % c + 1)
    return open_b, open_w, si, ei, h


def _junction_count(open_b, open_w, h):
    """Open cells whose degree is not 2 (junctions and dead ends)."""
    def deg2(n1, n2, n3, n4):
        p = n1 ^ n2
        q = n3 ^ n4
        ab = n1 & n2
        cd = n3 & n4
        return (ab | cd | (p & q)) & ~(p ^ q) & ~(ab & cd)
    db = deg2(open_w, open_w << 1, open_w >> h, open_w << (h + 1))
    dw = deg2(open_b, open_b >> 1, open_b >> (h + 1), open_b << h)
    return (open_b & ~db).bit_count() + (open_w & ~dw).bit_count()


def _bit_run(open_b, open_w, si, ei, h, layer_limit):
    """Bidirectional bitboard BFS over bipartite colour masks
    (compressed index of padded cell i is i >> 1), sides expanded
    in turn. Returns distance, -1, or None past the layer limit."""
    usb = open_b
    usw = open_w
    ueb = open_b
    uew = open_w
    sc = si & 1
    ec = ei & 1
    fs = 1 << (si >> 1)
    fe = 1 << (ei >> 1)
    if sc:
        usw ^= fs
    else:
        usb ^= fs
    if ec:
        uew ^= fe
    else:
        ueb ^= fe
    h1 = h + 1

    def expand(f, color, u):
        if color:
            return (f | (f << 1) | (f << h1) | (f >> h)) & u
        return (f | (f >> 1) | (f << h) | (f >> h1)) & u

    ds = de = 0
    layers = 0
    while fs and fe:
        layers += 1
        if layers > layer_limit:
            return None
        cand = expand(fs, sc, usb if sc else usw)
        if cand & (~ueb if sc else ~uew):
            return ds + de + 1 if ec == (sc ^ 1) else ds + de
        if sc:
            usb ^= cand
        else:
            usw ^= cand
        fs = cand
        sc ^= 1
        ds += 1
        if not fs:
            break
        layers += 1
        if layers > layer_limit:
            return None
        cand = expand(fe, ec, ueb if ec else uew)
        if cand & (~usb if ec else ~usw):
            return ds + de + 1 if sc == (ec ^ 1) else ds + de
        if ec:
            ueb ^= cand
        else:
            uew ^= cand
        fe = cand
        ec ^= 1
        de += 1
    return -1


def _bfs_solve(rows, r, c):
    """Bidirectional BFS on a flat padded grid, smaller frontier
    first; meeting distances from layer counts and colour parity."""
    w = c + 2
    wall_row = b"#" * w
    g = bytearray(wall_row + b"".join(b"#" + row + b"#" for row in rows) + wall_row)
    start = g.find(83)
    goal = g.find(69)
    g[start] = 37
    g[goal] = 36
    goal_color = ((goal // w) + (goal % w)) & 1
    start_color = ((start // w) + (start % w)) & 1

    ans = -1

    def expand(frontier, mark, other, d, other_d, other_color):
        nonlocal ans
        nxt = []
        ap = nxt.append
        for u in frontier:
            v = u - 1
            cv = g[v]
            if cv == 46:
                g[v] = mark
                ap(v)
            elif cv == other:
                ans = d + other_d - ((other_d ^ (v // w) ^ (v % w) ^ other_color) & 1)
                return nxt
            v = u + 1
            cv = g[v]
            if cv == 46:
                g[v] = mark
                ap(v)
            elif cv == other:
                ans = d + other_d - ((other_d ^ (v // w) ^ (v % w) ^ other_color) & 1)
                return nxt
            v = u - w
            cv = g[v]
            if cv == 46:
                g[v] = mark
                ap(v)
            elif cv == other:
                ans = d + other_d - ((other_d ^ (v // w) ^ (v % w) ^ other_color) & 1)
                return nxt
            v = u + w
            cv = g[v]
            if cv == 46:
                g[v] = mark
                ap(v)
            elif cv == other:
                ans = d + other_d - ((other_d ^ (v // w) ^ (v % w) ^ other_color) & 1)
                return nxt
        return nxt

    fs = [start]
    fe = [goal]
    ds = de = 0
    while fs and fe:
        if len(fs) <= len(fe):
            ds += 1
            fs = expand(fs, 37, 36, ds, de, goal_color)
        else:
            de += 1
            fe = expand(fe, 36, 37, de, ds, start_color)
        if ans >= 0:
            return ans
    return -1


def _junction_solve(rows, r, c):
    """One-sided Dijkstra over junctions for pure-corridor mazes:
    degree-2 chains walked once, straight runs jumped via row
    masks, junctions ordered by Dial buckets."""
    w = c + 2
    wall_row = b"#" * w
    g = bytearray(wall_row + b"".join(b"#" + row + b"#" for row in rows) + wall_row)
    start = g.find(83)
    goal = g.find(69)
    g[start] = 1
    dist = [-1] * len(g)
    dist[start] = 0
    open_rows = [0] * (r + 2)  # bit C-1-cc for real column cc
    for i, row in enumerate(rows):
        open_rows[i + 1] = int(row.translate(_TABLE), 2)
    v_rows = [0] * (r + 2)
    sr, sc0 = divmod(start, w)
    gr, gc0 = divmod(goal, w)
    sr -= 1
    gr -= 1
    sc0 -= 1
    gc0 -= 1
    v_rows[sr + 1] = 1 << (c - 1 - sc0)
    maxd = r * c + 1
    buckets = [None] * (maxd + 1)
    buckets[0] = [start]
    full_mask = (1 << c) - 1
    ones = b"\x01" * 128
    offs = (-1, 1, -w, w)
    found = -1

    def bpush(d, cell):
        b = buckets[d]
        if b is None:
            buckets[d] = [cell]
        else:
            b.append(cell)

    def jump(cur, rr, cc, d, ndir):
        nonlocal found
        push_j = False
        if ndir == 1 or ndir == -1:  # horizontal run
            east = ndir == 1
            pr = rr + 1
            row_open = open_rows[pr]
            if east:
                walls = (~row_open) & ((1 << (c - 1 - cc)) - 1)
                seg_end = (c - 1 - (walls.bit_length() - 1)) - 1 if walls else c - 1
                rng = ((1 << (seg_end - cc)) - 1) << (c - 1 - seg_end)
                first = lambda bits: c - 1 - (bits.bit_length() - 1)
            else:
                walls = (~row_open) & (full_mask ^ ((1 << (c - cc)) - 1))
                seg_end = (c - 1 - ((walls & -walls).bit_length() - 1)) + 1 if walls else 0
                rng = ((1 << (cc - seg_end)) - 1) << (c - cc)
                first = lambda bits: c - 1 - ((bits & -bits).bit_length() - 1)
            b = (open_rows[pr - 1] | open_rows[pr + 1]) & rng
            if b:
                seg_end = first(b)
                push_j = True
                rng = ((1 << abs(seg_end - cc)) - 1) << (c - 1 - seg_end if east else c - cc)
            if rr == gr and rng >> (c - 1 - gc0) & 1:
                cand = d + abs(gc0 - cc)
                if found < 0 or cand < found:
                    found = cand
                return
            s = v_rows[pr] & rng
            if s:
                ocol = first(s)
                idx_o = pr * w + ocol + 1
                ours_o = d + abs(ocol - cc)
                if ours_o < dist[idx_o]:
                    dist[idx_o] = ours_o
                    bpush(ours_o, idx_o)
                seg_end = ocol - 1 if east else ocol + 1
                push_j = False
            length = abs(seg_end - cc)
            if length <= 0:
                return
            b_idx = pr * w + seg_end + 1
            a = cur + 1 if east else b_idx
            step_i = 1
            dists = range(d + 1, d + 1 + length) if east else range(d + length, d, -1)
            v_rows[pr] |= ((1 << length) - 1) << (c - 1 - seg_end if east else c - cc)
        else:  # vertical run
            step = 1 if ndir == w else -1
            col_bit = 1 << (c - 1 - cc)
            side = (1 << (c - 2 - cc) if cc + 1 < c else 0) | (1 << (c - cc) if cc > 0 else 0)
            seg_end = r - 1 if step > 0 else 0
            r2 = rr + step
            while 0 <= r2 < r:
                pr2 = r2 + 1
                idx = pr2 * w + cc + 1
                if g[idx] == 35:
                    seg_end = r2 - step
                    break
                if idx == goal:
                    cand = d + abs(r2 - rr)
                    if found < 0 or cand < found:
                        found = cand
                    return
                own_here = v_rows[pr2] & col_bit
                if open_rows[pr2] & side:  # branch cell: junction
                    if own_here and d + abs(r2 - rr) >= dist[idx]:
                        seg_end = r2 - step
                    else:
                        seg_end = r2
                        push_j = True
                    break
                if own_here:
                    ours = d + abs(r2 - rr)
                    if ours < dist[idx]:
                        dist[idx] = ours
                        bpush(ours, idx)
                    seg_end = r2 - step
                    break
                r2 += step
            length = abs(seg_end - rr)
            if length <= 0:
                return
            b_idx = cur + step * length * w
            a = cur + w if step > 0 else b_idx
            step_i = w
            dists = range(d + 1, d + 1 + length) if step > 0 else range(d + length, d, -1)
            for r2 in (range(rr + 1, seg_end + 1) if step > 0 else range(seg_end, rr)):
                v_rows[r2 + 1] |= col_bit
        if length == 1:
            g[b_idx] = 1
            dist[b_idx] = d + 1
        else:
            g[a:a + length * step_i:step_i] = ones[:length]
            dist[a:a + length * step_i:step_i] = dists
        if push_j:
            bpush(d + length, b_idx)

    def walk(v, rr, cc, dv, prev):
        nonlocal found
        cur = v
        d = dv
        p = prev
        pdir = 0
        while True:
            if 0 <= found <= d:
                return
            if g[cur] == 1:
                if dist[cur] <= d:
                    return
                dist[cur] = d
                bpush(d, cur)
                return
            g[cur] = 1
            dist[cur] = d
            v_rows[rr + 1] |= 1 << (c - 1 - cc)
            nxt = -1
            ndir = 0
            nexit = 0
            junction = False
            for nd in offs:
                nb = cur + nd
                if nb == p:
                    continue
                cv = g[nb]
                if cv == 35:
                    continue
                if cv == 69:
                    if found < 0 or d + 1 < found:
                        found = d + 1
                    return
                if cv == 1:
                    if dist[nb] > d + 1:
                        dist[nb] = d + 1
                        bpush(d + 1, nb)
                    junction = True
                else:
                    nxt = nb
                    ndir = nd
                    nexit += 1
            if junction or nexit >= 2:
                bpush(d, cur)
                return
            if nexit == 0:
                return
            if ndir == pdir:
                jump(cur, rr, cc, d, ndir)
                return
            pdir = ndir
            p = cur
            cur = nxt
            d += 1
            cc += (ndir == 1) - (ndir == -1)
            rr += (ndir == w) - (ndir == -w)

    ptr = 0
    while ptr <= maxd and (found < 0 or ptr < found):
        b = buckets[ptr]
        if b:
            while b and dist[b[-1]] != ptr:
                b.pop()
            if b:
                u = b.pop()
                ur, uc = divmod(u, w)
                ur -= 1
                uc -= 1
                for nd in offs:
                    v = u + nd
                    cv = g[v]
                    if cv == 35:
                        continue
                    if cv == 69:
                        return ptr + 1
                    if cv == 1:
                        if dist[v] > ptr + 1:
                            dist[v] = ptr + 1
                            bpush(ptr + 1, v)
                    else:
                        walk(v, ur + (nd == w) - (nd == -w), uc + (nd == 1) - (nd == -1), ptr + 1, u)
                continue
        ptr += 1
    return found


def _solve_maze(rows, r, c):
    joined = b"".join(rows)
    ps = joined.find(b"S")
    pe = joined.find(b"E")
    manh0 = abs(ps // c - pe // c) + abs(ps % c - pe % c)
    walls = joined.count(b"#")
    # Tiny mazes, nearby endpoints and wall-dense mazes: plain BFS
    # beats paying mask setup.
    if r * c <= 400 or walls * 5 > r * c * 3 or (manh0 <= 55 and walls * 20 < r * c * 7):
        return _bfs_solve(rows, r, c)
    open_b, open_w, si, ei, h = _build_masks(rows, joined, r, c, ps, pe)
    # Cheapest engine by a rough CPU cost model (microseconds). The
    # corridor fraction cf (degree-2 share) drives the winding estimate
    # for the true distance over the Manhattan lower bound.
    oc = open_b.bit_count() + open_w.bit_count()
    jc = _junction_count(open_b, open_w, h)
    cf = (oc - jc) / oc
    w = c + 1 if c % 2 == 0 else c + 2
    manh = abs(si // w - ei // w) + abs(si % w - ei % w)
    dist_est = max(manh * (1.0 + 30.0 * cf * cf * cf * cf), oc * cf * cf * 0.22) + 4.0
    chain = oc / (jc + 2)
    bit_cost = 120.0 + dist_est * (r * c) * 0.00009
    bfs_cost = 25.0 + min(oc, dist_est * dist_est * 0.35) * 0.2
    junc_cost = 250.0 + oc * (0.15 + 4.0 / chain) + jc * 0.7
    if junc_cost <= bit_cost and junc_cost <= bfs_cost:
        return _junction_solve(rows, r, c)
    if bfs_cost <= bit_cost:
        return _bfs_solve(rows, r, c)
    ans = _bit_run(open_b, open_w, si, ei, h, int(dist_est * 3) + 300)
    if ans is None:
        return _bfs_solve(rows, r, c)
    return ans


def solve(data):
    """Solve one whole batch; data is the raw input bytes. Returns bytes."""
    toks = data.split()
    if not toks:
        return b""
    t = int(toks[0])
    out = []
    ap = out.append
    i = 1
    for _ in range(t):
        r = int(toks[i])
        c = int(toks[i + 1])
        i += 2
        rows = toks[i:i + r]
        i += r
        ap(str(_solve_maze(rows, r, c)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_path = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = os.path.join("/input", name)
            out_path = os.path.join("/output", name[:-3] + ".out")
            break
    if in_path is None:
        try:
            data = sys.stdin.buffer.read() if sys.stdin is not None else b""
        except (OSError, ValueError):
            data = b""
        sys.stdout.buffer.write(solve(data))
        return
    with open(in_path, "rb") as f:
        data = f.read()
    result = solve(data)
    os.makedirs("/output", exist_ok=True)
    with open(out_path, "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()
