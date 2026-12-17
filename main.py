"""Futoshiki solver.

Each cell keeps a bitmask domain (bit v-1 set means value v is still
possible).  Propagation combines three rules until a fixed point:

* a settled (singleton) cell removes its value from row/column peers;
* an inequality a < b keeps only values of a below the largest value
  left in b and only values of b above the smallest value left in a
  (iterating this along chains yields the usual chain bounds);
* a value that fits in exactly one cell of a row/column (a hidden
  single) is placed there.

Search branches on a cell with near-minimal domain, preferring cells
with high "activity": activity starts at the cell's inequality degree
and is bumped (by a growing increment, VSIDS-style) whenever a cell is
involved in a contradiction, so the search focuses on the cells that
keep causing trouble.  A puzzle that needs more than 600 search nodes
is restarted with shuffled value order (fixed seed, so output stays
deterministic), keeping the learned activity; after two bounded
restarts a final unbounded deterministic search runs.
"""

import os
import sys

_STRUCTURES = {}

# Singleton mask -> digit text, for table-driven output rendering.
_MASK_DIGIT = [""] * 256
for _v in range(1, 9):
    _MASK_DIGIT[1 << (_v - 1)] = str(_v)
del _v


class _Restart(Exception):
    pass


def _structures(n):
    """Peers, row/column units and per-cell unit masks, cached per size."""
    got = _STRUCTURES.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            ps = [r * n + cc for cc in range(n) if cc != c]
            ps += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(ps))
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    unit_mask = tuple(
        (1 << (i // n)) | (1 << (n + i % n)) for i in range(n * n)
    )
    got = (tuple(peers), tuple(units), unit_mask)
    _STRUCTURES[n] = got
    return got


def solve(n, givens, edges):
    """Return the solved domain list (every entry a singleton mask)."""
    peers, units, unit_mask = _structures(n)
    m = n * n
    full = (1 << n) - 1
    dom = [full] * m
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << (g - 1)
    greater = [[] for _ in range(m)]  # greater[a]: cells b with a < b
    smaller = [[] for _ in range(m)]  # smaller[b]: cells a with a < b
    activity = [0.0] * m
    for a, b in edges:
        greater[a].append(b)
        smaller[b].append(a)
        activity[a] += 1.0
        activity[b] += 1.0
    greater = [tuple(x) for x in greater]
    smaller = [tuple(x) for x in smaller]
    bump_inc = [1.0]
    nodes = [0]
    # Fixed-seed LCG state for restart shuffles (deterministic output).
    rng_state = [0x9E3779B97F4A7C15 ^ (m * 1000003 + len(edges) * 131
                                         + sum(givens) * 97)]

    def bump(cell):
        activity[cell] += bump_inc[0]
        bump_inc[0] *= 1.05
        if bump_inc[0] > 1e50:  # rescale to avoid float overflow
            for i in range(m):
                activity[i] *= 1e-50
            bump_inc[0] *= 1e-50

    def propagate(dom, stack, dirty):
        """Apply the propagation rules in place; False on contradiction.

        ``stack`` holds cells whose domain just changed (initially every
        cell, or just the branched cell).  ``dirty`` is a bitmask of
        rows/columns needing a hidden-single rescan; a unit is marked
        whenever one of its cells changes, which is the only way a new
        hidden single can appear in it.
        """
        in_stack = bytearray(m)
        for i in stack:
            in_stack[i] = 1
        prs = peers
        grt = greater
        sml = smaller
        um = unit_mask
        un = units
        while True:
            while stack:
                i = stack.pop()
                in_stack[i] = 0
                d = dom[i]
                if not d:
                    bump(i)
                    return False
                if d & (d - 1) == 0:
                    for p in prs[i]:
                        dp = dom[p]
                        if dp & d:
                            nd = dp ^ d
                            if not nd:
                                bump(p)
                                return False
                            dom[p] = nd
                            dirty |= um[p]
                            if not in_stack[p]:
                                in_stack[p] = 1
                                stack.append(p)
                if grt[i]:
                    # i < b, so b must exceed the smallest value in i.
                    keep = full ^ (((d & -d) << 1) - 1)
                    for b in grt[i]:
                        nb = dom[b] & keep
                        if nb != dom[b]:
                            if not nb:
                                bump(b)
                                return False
                            dom[b] = nb
                            dirty |= um[b]
                            if not in_stack[b]:
                                in_stack[b] = 1
                                stack.append(b)
                if sml[i]:
                    # a < i, so a must stay below the largest value in i.
                    keep = (1 << (d.bit_length() - 1)) - 1
                    for a in sml[i]:
                        na = dom[a] & keep
                        if na != dom[a]:
                            if not na:
                                bump(a)
                                return False
                            dom[a] = na
                            dirty |= um[a]
                            if not in_stack[a]:
                                in_stack[a] = 1
                                stack.append(a)

            forced = None
            while dirty:
                low = dirty & -dirty
                dirty ^= low
                u = low.bit_length() - 1
                once = 0
                twice = 0
                settled = 0
                for i in un[u]:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        settled |= d
                if once != full:
                    return False
                hidden = once & ~twice & ~settled
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in un[u]:
                        if dom[i] & bit:
                            if forced is None:
                                forced = {i: bit}
                            elif forced.get(i, bit) != bit:
                                bump(i)
                                return False
                            else:
                                forced[i] = bit
                            break
            if not forced:
                return True
            for i, bit in forced.items():
                if dom[i] != bit:
                    if not dom[i] & bit:
                        bump(i)
                        return False
                    dom[i] = bit
                    dirty |= um[i]
                    if not in_stack[i]:
                        in_stack[i] = 1
                        stack.append(i)

    def search(dom, limit, shuffled):
        nodes[0] += 1
        if limit is not None and nodes[0] > limit:
            raise _Restart
        # One pass over the domains: collect the unsolved cells (in
        # index order, so tie-breaking below is unchanged) and the
        # smallest domain size among them.
        unsolved = []
        min_c = n + 1
        for i, d in enumerate(dom):
            c = d.bit_count()
            if c > 1:
                unsolved.append((c, i))
                if c < min_c:
                    min_c = c
        if min_c > n:
            return dom
        # Among cells with domain size min_c or min_c+1, pick the one
        # minimizing size / (1 + activity).
        best = -1
        best_key = None
        limit_c = min_c + 1
        for c, i in unsolved:
            if c <= limit_c:
                key = (c / (1.0 + activity[i]), c)
                if best_key is None or key < best_key:
                    best_key = key
                    best = i
        bits = []
        rest = dom[best]
        while rest:
            bit = rest & -rest
            rest ^= bit
            bits.append(bit)
        if shuffled:
            state = rng_state[0]
            for j in range(len(bits) - 1, 0, -1):
                state = (state * 6364136223846793005
                         + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                k = (state >> 33) % (j + 1)
                bits[j], bits[k] = bits[k], bits[j]
            rng_state[0] = state
        for bit in bits:
            child = dom[:]
            child[best] = bit
            if propagate(child, [best], unit_mask[best]):
                solved = search(child, limit, shuffled)
                if solved is not None:
                    return solved
            activity[best] += bump_inc[0]
        return None

    if not propagate(dom, list(range(m)), (1 << (2 * n)) - 1):
        return None
    # Bounded attempts first (deterministic, then shuffled restarts);
    # activity carries over between attempts.  The final attempt is
    # unbounded, so a solution is always found if one exists.
    for budget, shuffled in ((600, False), (600, True), (1200, True)):
        try:
            return search(dom[:], nodes[0] + budget, shuffled)
        except _Restart:
            continue
    return search(dom, None, False)


def render(data):
    """Solve every puzzle in the input bytes; return output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        edges = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, edges)
        digit = _MASK_DIGIT.__getitem__
        for r in range(n):
            base = r * n
            out_lines.append(" ".join(map(digit, dom[base:base + n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        names = sorted(
            f for f in os.listdir(in_dir)
            if os.path.isfile(os.path.join(in_dir, f))
        )
    except OSError:
        names = []
    if names:
        name = names[0]
    if name is None:
        sys.stdout.write(render(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        text = render(fh.read())
    stem = name.rsplit(".", 1)[0] if "." in name else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
