"""Futoshiki Blitz solver.

Each cell carries a bitmask domain of the values it can still take.
Propagation is queue-driven: only cells whose domain just shrank are
processed.  A singleton cell removes its value from every row/column
peer, and an inequality a < b trims a to values below max(b) and b to
values above min(a), so bounds travel through still-empty cells.
When the queue drains, rows/columns touched since the last scan are
checked for hidden singles (a value that fits in exactly one cell of
the unit) with a seen-once / seen-twice mask trick, and any forced
cell feeds back into the queue.  Search branches on the cell with the
fewest remaining values (MRV), breaking ties toward the cell involved
in the most inequalities, trying values largest first (measured
faster than smallest-first on every local test set: a large value
satisfies the "greater" side of its inequality clues immediately and
prunes the smaller neighbours harder).
"""

import os
import sys

# Per-size structure cache: peers, units (rows then columns), and the
# row/column unit index of every cell.  Built once per N per batch.
_STRUCT = {}

# Inequality keep-masks per domain mask (domains are < 256 for N <= 8):
# _KEEP_UP[m] keeps values above min(m), _KEEP_DOWN[m] below max(m).
_KEEP_UP = tuple(~((1 << ((m & -m).bit_length())) - 1) if m else ~0
                 for m in range(256))
_KEEP_DOWN = tuple((1 << (m.bit_length() - 1)) - 1 if m else 0
                   for m in range(256))


def _structure(n):
    st = _STRUCT.get(n)
    if st is None:
        nn = n * n
        peers = []
        for i in range(nn):
            r, c = divmod(i, n)
            ps = [r * n + k for k in range(n) if k != c]
            ps += [k * n + c for k in range(n) if k != r]
            peers.append(tuple(ps))
        units = [tuple(r * n + k for k in range(n)) for r in range(n)]
        units += [tuple(k * n + c for k in range(n)) for c in range(n)]
        cell_row = [i // n for i in range(nn)]
        cell_col = [n + (i % n) for i in range(nn)]
        st = (tuple(peers), tuple(units), cell_row, cell_col)
        _STRUCT[n] = st
    return st


def _propagate(dom, queue, inq, dirty, dirty_list, peers, units,
               cell_row, cell_col, up, down, full):
    """Drive domains to a fixpoint.  Return False on contradiction.

    up[x]   = cells y with x < y   (x shrinking raises y's floor)
    down[x] = cells y with y < x   (x shrinking lowers y's ceiling)
    dirty   = row/column units that may have gained a hidden single
    """
    while True:
        while queue:
            x = queue.pop()
            inq[x] = 0
            mx = dom[x]
            if mx == 0:
                return False
            if mx & (mx - 1) == 0:
                # Singleton: its value leaves every peer.
                not_mx = ~mx
                for p in peers[x]:
                    mp = dom[p]
                    if mp & mx:
                        mp &= not_mx
                        if mp == 0:
                            return False
                        dom[p] = mp
                        if not inq[p]:
                            inq[p] = 1
                            queue.append(p)
                        u = cell_row[p]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
                        u = cell_col[p]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
            # Inequality bounds from x's current extremes.
            if up[x]:
                keep = _KEEP_UP[mx]        # values > min(mx)
                for y in up[x]:
                    my = dom[y]
                    ny = my & keep
                    if ny != my:
                        if ny == 0:
                            return False
                        dom[y] = ny
                        if not inq[y]:
                            inq[y] = 1
                            queue.append(y)
                        u = cell_row[y]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
                        u = cell_col[y]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
            if down[x]:
                keep = _KEEP_DOWN[mx]      # values < max(mx)
                for y in down[x]:
                    my = dom[y]
                    ny = my & keep
                    if ny != my:
                        if ny == 0:
                            return False
                        dom[y] = ny
                        if not inq[y]:
                            inq[y] = 1
                            queue.append(y)
                        u = cell_row[y]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
                        u = cell_col[y]
                        if not dirty[u]:
                            dirty[u] = 1
                            dirty_list.append(u)
        if not dirty_list:
            return True
        # Hidden singles in the units touched since the last scan.
        scan = dirty_list[:]
        del dirty_list[:]
        for u in scan:
            dirty[u] = 0
        for u in scan:
            seen1 = 0
            seen2 = 0
            for cell in units[u]:
                m = dom[cell]
                seen2 |= seen1 & m
                seen1 |= m
            if seen1 != full:
                return False  # some value fits nowhere in this unit
            singles = seen1 & ~seen2
            if singles:
                for cell in units[u]:
                    m = dom[cell]
                    if m & (m - 1):
                        forced = m & singles
                        if forced:
                            if forced & (forced - 1):
                                return False
                            dom[cell] = forced
                            if not inq[cell]:
                                inq[cell] = 1
                                queue.append(cell)
                            uu = cell_row[cell]
                            if not dirty[uu]:
                                dirty[uu] = 1
                                dirty_list.append(uu)
                            uu = cell_col[cell]
                            if not dirty[uu]:
                                dirty[uu] = 1
                                dirty_list.append(uu)


def _search(dom, peers, units, cell_row, cell_col, up, down, full,
            degree, nn):
    """Return a solved domain list, or None if this branch is dead."""
    # MRV: fewest candidates > 1, tie-break on inequality degree.
    best = -1
    best_count = 99
    best_degree = -1
    for i in range(nn):
        m = dom[i]
        if m & (m - 1):
            cnt = m.bit_count()
            if cnt < best_count or (cnt == best_count
                                    and degree[i] > best_degree):
                best = i
                best_count = cnt
                best_degree = degree[i]
                if cnt == 2 and degree[i] == 4:
                    break
    if best < 0:
        return dom
    m = dom[best]
    while m:
        bit = 1 << (m.bit_length() - 1)  # largest value first
        m -= bit
        child = dom[:]
        child[best] = bit
        queue = [best]
        inq = bytearray(nn)
        inq[best] = 1
        dirty = bytearray(len(units))
        dirty_list = []
        if _propagate(child, queue, inq, dirty, dirty_list, peers,
                      units, cell_row, cell_col, up, down, full):
            solved = _search(child, peers, units, cell_row, cell_col,
                             up, down, full, degree, nn)
            if solved is not None:
                return solved
    return None


def solve_batch(nums):
    """Solve every puzzle in the flat int list; return output text."""
    pos = 0
    total = len(nums)
    if total == 0:
        return ""
    t = nums[0]
    pos = 1
    lines = []
    digits = ("0", "1", "2", "3", "4", "5", "6", "7", "8")
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        full = (1 << n) - 1
        dom = [full] * nn
        for i in range(nn):
            v = nums[pos + i]
            if v:
                dom[i] = 1 << (v - 1)
        pos += nn
        up = [[] for _ in range(nn)]
        down = [[] for _ in range(nn)]
        degree = [0] * nn
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            up[a].append(b)
            down[b].append(a)
            degree[a] += 1
            degree[b] += 1
        peers, units, cell_row, cell_col = _structure(n)
        queue = list(range(nn))
        inq = bytearray(b"\x01") * nn
        dirty = bytearray(b"\x01") * (2 * n)
        dirty_list = list(range(2 * n))
        ok = _propagate(dom, queue, inq, dirty, dirty_list, peers,
                        units, cell_row, cell_col, up, down, full)
        solved = None
        if ok:
            solved = _search(dom, peers, units, cell_row, cell_col,
                             up, down, full, degree, nn)
        if solved is None:
            # The puzzle guarantees a unique solution; this is only a
            # defensive fallback so output shape stays correct.
            solved = dom
        for r in range(n):
            base = r * n
            lines.append(" ".join(
                digits[solved[base + c].bit_length()] for c in range(n)))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = sorted(f for f in os.listdir(in_dir)
                       if f.endswith(".in"))
    except OSError:
        names = []
    if not names:
        data = sys.stdin.buffer.read()
        if data:
            out = solve_batch(list(map(int, data.split())))
            sys.stdout.write(out)
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out = solve_batch(list(map(int, data.split())))
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(out)


if __name__ == "__main__":
    main()
