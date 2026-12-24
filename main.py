"""Exact minimum set cover, least CPU wins (Set Cover Blitz).

Method: drop dominated subsets, bound below (size-prefix bound +
packing bound), bound above (greedy), then prove optimality by
iterative-deepening DFS on the decision problem "cover the uncovered
elements with at most k subsets".  The DFS branches on the uncovered
element with the fewest covering subsets; branch i takes candidate i
and bans the earlier candidates, so no cover is explored twice.
Node bounds: the k largest restricted subset sizes must reach the
uncovered count (which also forces each branch candidate to cover
enough new elements), and a packing of pairwise incompatible
elements must fit in k.  Restricted sizes for all subsets at once
are computed SWAR-style: one byte per subset packed into a big int,
summed from per-block tables over the uncovered elements.
Input is a batch: T, then per case "U M" and M subsets "k e1 ...".
The graders hand the batch in /input/<id>.in and expect the answers
in /output/<id>.out; with no /input file the batch is read from
standard input and answers go to standard output.
"""
import os
import sys

sys.setrecursionlimit(10000)


def solve_one(universe, masks):
    if universe <= 0:
        return 0
    full = (1 << universe) - 1
    masks = sorted({m & full for m in masks if m & full},
                   key=lambda m: (m.bit_count(), m), reverse=True)
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    keep = []
    for m in masks:
        if not any(not m & ~k for k in keep):
            keep.append(m)
    masks = keep
    nmask = len(masks)

    candmask = [0] * universe  # subsets covering each element, as bits
    for i, m in enumerate(masks):
        mm = m
        while mm:
            low = mm & -mm
            candmask[low.bit_length() - 1] |= 1 << i
            mm ^= low
    conflict = []  # elements sharing a subset with each element
    for e in range(universe):
        u = 0
        cm = candmask[e]
        while cm:
            low = cm & -cm
            u |= masks[low.bit_length() - 1]
            cm ^= low
        conflict.append(u)
    order = sorted(range(universe), key=lambda e: candmask[e].bit_count())
    prefix = [0]
    for m in masks:  # masks are already largest first
        prefix.append(prefix[-1] + m.bit_count())

    # Greedy upper bound.
    uncovered = full
    ub = 0
    while uncovered:
        best = max(masks, key=lambda m: (m & uncovered).bit_count())
        uncovered &= ~best
        ub += 1

    # Lower bound: size prefix, and a packing of incompatible elements.
    lb = 1
    while prefix[lb] < universe:
        lb += 1
    cnt = 0
    u = full
    for e in order:
        if u >> e & 1:
            cnt += 1
            u &= ~conflict[e]
            if not u:
                break
    if cnt > lb:
        lb = cnt
    if lb >= ub:
        return ub

    # SWAR tables: for each block of 8 elements, the packed restricted
    # subset sizes (one byte per subset) for every subset of the block.
    blocks = []
    for base in range(0, universe, 8):
        per_elem = []
        for e in range(base, min(base + 8, universe)):
            v = 0
            cm = candmask[e]
            while cm:
                low = cm & -cm
                v += 1 << (8 * (low.bit_length() - 1))
                cm ^= low
            per_elem.append(v)
        table = [0] * 256
        for x in range(1, 256):
            low = x & -x
            j = low.bit_length() - 1
            table[x] = table[x ^ low] + (per_elem[j] if j < len(per_elem) else 0)
        blocks.append(table)

    fail = {}  # uncovered -> [(k, banned)] proven impossible

    def dfs(uncovered, k, banned, banned_packed):
        if not uncovered:
            return True
        if k == 1:
            e = (uncovered & -uncovered).bit_length() - 1
            cm = candmask[e] & ~banned
            while cm:
                low = cm & -cm
                if not uncovered & ~masks[low.bit_length() - 1]:
                    return True
                cm ^= low
            return False
        ent = fail.get(uncovered)
        if ent is not None:
            for fk, fb in ent:
                if fk >= k and not fb & ~banned:
                    return False
        pc = uncovered.bit_count()
        if prefix[k] < pc:
            return False
        packed = 0
        uu = uncovered
        for table in blocks:
            packed += table[uu & 255]
            uu >>= 8
        sizes = (packed & ~banned_packed).to_bytes(nmask, "little")
        # Sums of the k and k-1 largest restricted subset sizes.
        need = k
        total = 0
        total_km1 = 0
        maxsz = 0
        s = pc
        while need and s:
            c = sizes.count(s)
            if c:
                if not maxsz:
                    maxsz = s
                take = c if c < need else need
                total += take * s
                total_km1 += min(take, max(0, (k - 1) - (k - need))) * s
                need -= take
            s -= 1
        if maxsz == pc:
            return True
        if total < pc:
            fail.setdefault(uncovered, []).append((k, banned))
            return False
        # Packing bound: pairwise incompatible uncovered elements.
        cnt = 0
        u = uncovered
        while u:
            cnt += 1
            if cnt > k:
                fail.setdefault(uncovered, []).append((k, banned))
                return False
            u &= ~conflict[(u & -u).bit_length() - 1]
        # Branch on the uncovered element with fewest covering subsets.
        e_best = -1
        n_best = 10 ** 9
        u = uncovered
        while u:
            low = u & -u
            e = low.bit_length() - 1
            n = (candmask[e] & ~banned).bit_count()
            if n < n_best:
                n_best = n
                e_best = e
                if n <= 1:
                    break
            u ^= low
        if n_best == 0:
            fail.setdefault(uncovered, []).append((k, banned))
            return False
        cm = candmask[e_best] & ~banned
        parts = []
        while cm:
            low = cm & -cm
            i = low.bit_length() - 1
            parts.append((sizes[i], i))
            cm ^= low
        parts.sort(reverse=True)
        # A candidate covering less than this leaves too much for k-1.
        min_part = pc - total_km1
        tried = []
        banned_so_far = banned
        banned_packed_so_far = banned_packed
        for psz, i in parts:
            if psz < min_part:
                break
            part = masks[i] & uncovered
            if not any(not part & ~t for t in tried):
                tried.append(part)
                if dfs(uncovered & ~masks[i], k - 1,
                       banned_so_far, banned_packed_so_far):
                    return True
            banned_so_far |= 1 << i
            banned_packed_so_far |= 255 << (8 * i)
        fail.setdefault(uncovered, []).append((k, banned))
        return False

    for k in range(lb, ub):
        if dfs(full, k, 0, 0):
            return k
    return ub


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    append = out.append
    for _ in range(nums[0]):
        universe, count = nums[pos], nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(count):
            k = nums[pos]
            pos += 1
            m = 0
            for e in nums[pos:pos + k]:
                if 0 <= e < universe:
                    m |= 1 << e
            pos += k
            masks.append(m)
        append(str(solve_one(universe, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        stem = name.rsplit(".", 1)[0]
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "wb") as fh:
            fh.write(run(data))
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
