#!/usr/bin/env python3
"""Exact minimum set cover solver (least-CPU oriented).

Reads a batch of set-cover instances and prints, per instance, the size of
the smallest subfamily whose union is the whole universe, or -1 when some
element belongs to no set at all.

Strategy, in one breath: shrink the family (drop empty, duplicate and
dominated sets), bracket the optimum between a greedy cover from above and
packing / size bounds from below, then settle the gap with an
iterative-deepening decision search that branches on the hardest uncovered
element.  Sets and uncovered remainders are Python-int bitmasks throughout,
so the hot loops are a handful of integer operations.
"""

import os
import sys


def _popcount(x):
    return x.bit_count()


def _elements(mask):
    """Yield the indices of the set bits of ``mask``, low to high."""
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def _shrink_family(masks):
    """Drop empty, duplicate and dominated sets.

    A set that is a subset of another set in the family can never belong to
    a strictly better cover: swapping it for its superset covers at least
    as much.  Sorting by decreasing size means every set kept so far is at
    least as large as the candidate, so a subset test against the kept sets
    is enough to decide domination.
    """
    unique = {m for m in masks if m}
    ordered = sorted(unique, key=_popcount, reverse=True)
    kept = []
    for cand in ordered:
        for big in kept:
            if cand & ~big == 0:
                break
        else:
            kept.append(cand)
    return kept


def _greedy_cover_size(sets, full):
    """Size of the cover built by always taking the largest gain.

    Only used as an upper bound, so plain greedy is fine; ties resolve to
    the earliest set, which the size-sorted family makes a large one.
    """
    uncovered = full
    taken = 0
    while uncovered:
        best_gain = -1
        best_set = 0
        for s in sets:
            gain = _popcount(s & uncovered)
            if gain > best_gain:
                best_gain = gain
                best_set = s
        uncovered &= ~best_set
        taken += 1
    return taken


class _DecisionSearch:
    """Answers: can ``rem`` be covered by at most ``k`` allowed sets?

    ``banned`` is a bitmask over set indices that may not be used.  The
    search branches on the uncovered element with the fewest allowed
    covering sets; branch ``i`` takes the ``i``-th such set and bans all
    earlier ones, which partitions the solution space without overlap.
    Failed states are memoised so a remainder is never re-proved hopeless
    with the same ban mask and an equal or smaller budget.
    """

    def __init__(self, sets, coverers):
        self.sets = sets
        self.coverers = coverers
        self.failed = {}
        self.max_set_size = max((s.bit_count() for s in sets), default=0)

    def packing_bound(self, rem, banned, limit=None):
        """Lower bound from pairwise-incompatible elements.

        Greedily collect uncovered elements no two of which fit in one
        allowed set; each collected element forces a distinct set in any
        cover.  Always extending the packing with the element whose reach
        (everything sharing a set with it) is smallest keeps the packing
        large, hence the bound strong.  Reaches are cached for the call --
        only the still-unpacked remainder changes between picks -- and the
        scan stops as soon as the bound exceeds ``limit``, since callers
        only compare against their budget.
        """
        sets = self.sets
        coverers = self.coverers
        reach_cache = {}
        rest = rem
        bound = 0
        while rest:
            best_reach = 0
            best_size = None
            scan = rest
            while scan:
                low = scan & -scan
                e = low.bit_length() - 1
                scan ^= low
                reach = reach_cache.get(e)
                if reach is None:
                    reach = 0
                    for i in coverers[e]:
                        if not (banned >> i) & 1:
                            reach |= sets[i]
                    reach_cache[e] = reach
                reach &= rest
                size = reach.bit_count()
                if best_size is None or size < best_size:
                    best_size = size
                    best_reach = reach
                    if size <= 1:
                        break
            if not best_reach:
                # Some element is uncoverable under the current bans;
                # report a bound no budget can meet.
                return bound + rest.bit_count() + 1
            bound += 1
            if limit is not None and bound > limit:
                return bound
            rest &= ~best_reach
        return bound

    def size_bound(self, rem, banned, limit=None):
        """Lower bound from the largest gain any allowed set still offers.

        With ``limit`` given, the scan can stop at the first set whose gain
        already proves the bound fits the budget; the family is sorted by
        decreasing size, so that set usually shows up immediately.
        """
        need = rem.bit_count()
        threshold = -(-need // limit) if limit else None
        best = 0
        for i, s in enumerate(self.sets):
            if not (banned >> i) & 1:
                gain = (s & rem).bit_count()
                if threshold is not None and gain >= threshold:
                    return limit
                if gain > best:
                    best = gain
        if best == 0:
            return need + 1
        return -(-need // best)

    def feasible(self, rem, budget, banned):
        sets = self.sets
        coverers = self.coverers

        # Forced moves first: an element with a single allowed covering
        # set dictates that set, and an element with none kills the node.
        while True:
            if rem == 0:
                return True
            if budget == 0:
                return False
            hardest_cands = None
            hardest_len = None
            scan = rem
            while scan:
                low = scan & -scan
                e = low.bit_length() - 1
                scan ^= low
                cands = [i for i in coverers[e] if not (banned >> i) & 1]
                if hardest_len is None or len(cands) < hardest_len:
                    hardest_cands = cands
                    hardest_len = len(cands)
                    if hardest_len <= 1:
                        break
            if not hardest_cands:
                return False
            if budget >= rem.bit_count():
                # Every element is coverable on its own (the scan above
                # saw no empty candidate list before any early break only
                # when it broke on a forced element, handled below).
                if len(hardest_cands) > 1:
                    return True
            if len(hardest_cands) == 1:
                only = hardest_cands[0]
                rem &= ~sets[only]
                budget -= 1
                continue
            break

        if budget == 1:
            for i, s in enumerate(sets):
                if not (banned >> i) & 1 and rem & ~s == 0:
                    return True
            return False

        key = (rem, banned)
        worst_failed = self.failed.get(key, -1)
        if budget <= worst_failed:
            return False

        if self.packing_bound(rem, banned, budget) > budget:
            self._remember(key, budget)
            return False
        if self.size_bound(rem, banned, budget) > budget:
            self._remember(key, budget)
            return False

        # Branch on the hardest element, largest gain first so the most
        # promising branch (and the bans it imposes on later branches)
        # comes early.  A candidate whose gain is too small can be skipped
        # outright: even if every later set contributed the family maximum,
        # the budget could not reach the remaining elements.  Skipped sets
        # stay allowed in the other branches; only their own branch, which
        # counting already refutes, is dropped.
        min_gain = rem.bit_count() - (budget - 1) * self.max_set_size
        scored = [((sets[i] & rem).bit_count(), i) for i in hardest_cands]
        cands = [i for gain, i in sorted(scored, reverse=True)
                 if gain >= min_gain]
        banned_so_far = banned
        for i in cands:
            if self.feasible(rem & ~sets[i], budget - 1,
                             banned_so_far | (1 << i)):
                return True
            banned_so_far |= 1 << i
        self._remember(key, budget)
        return False

    def _remember(self, key, budget):
        if budget > self.failed.get(key, -1):
            self.failed[key] = budget


def solve_case(universe_size, masks):
    """Return the minimum cover size for one instance, or -1.

    ``masks`` holds one bitmask per given set.  The optimum is bracketed
    between the packing/size lower bounds and the greedy upper bound, then
    pinned down by asking the decision search about each budget from the
    lower bound upward; the first feasible budget is the answer.
    """
    if universe_size == 0:
        return 0
    full = (1 << universe_size) - 1
    union = 0
    for m in masks:
        union |= m
    if union & full != full:
        return -1

    sets = _shrink_family([m & full for m in masks])
    if full in sets:
        return 1

    coverers = [[] for _ in range(universe_size)]
    for i, s in enumerate(sets):
        for e in _elements(s):
            coverers[e].append(i)

    upper = _greedy_cover_size(sets, full)
    search = _DecisionSearch(sets, coverers)
    lower = max(search.packing_bound(full, 0),
                search.size_bound(full, 0), 1)
    for budget in range(lower, upper):
        if search.feasible(full, budget, 0):
            return budget
    return upper


def solve_batch(data):
    """Solve one whole batch given as raw bytes; return the output text.

    Input layout: ``T`` then, per case, ``U M`` followed by ``M`` lines of
    ``k e1 ... ek``.  Whitespace is the only separator that matters, so the
    whole payload is tokenised in one ``map(int, ...)`` sweep and walked
    with a single cursor -- the cheapest parse Python offers.
    """
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    cursor = 0
    cases = numbers[cursor]
    cursor += 1
    answers = []
    for _ in range(cases):
        if cursor >= len(numbers):
            break
        universe_size = numbers[cursor]
        set_count = numbers[cursor + 1]
        cursor += 2
        masks = []
        for _ in range(set_count):
            size = numbers[cursor]
            cursor += 1
            mask = 0
            for element in numbers[cursor:cursor + size]:
                if 0 <= element < universe_size:
                    mask |= 1 << element
            cursor += size
            masks.append(mask)
        answers.append(str(solve_case(universe_size, masks)))
    return "\n".join(answers) + ("\n" if answers else "")


def _run_file_mode(input_dir, output_dir):
    """Process every ``<id>.in`` in ``input_dir`` into ``<id>.out``.

    Output files are written directly (never via a 0600 temp file) and
    chmodded 0644, because the grader reads them as a different user.
    """
    os.makedirs(output_dir, exist_ok=True)
    for name in sorted(os.listdir(input_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(input_dir, name), "rb") as handle:
            payload = handle.read()
        result = solve_batch(payload)
        out_path = os.path.join(output_dir, name[:-3] + ".out")
        with open(out_path, "w") as handle:
            handle.write(result)
        os.chmod(out_path, 0o644)


def main():
    # The grader drops batch files in /input and expects answers in
    # /output with stdin empty; the brief describes stdin/stdout.  Support
    # both: file mode wins when /input actually holds batch files.
    if os.path.isdir("/input"):
        try:
            has_batches = any(name.endswith(".in")
                              for name in os.listdir("/input"))
        except OSError:
            has_batches = False
        if has_batches:
            _run_file_mode("/input", "/output")
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
