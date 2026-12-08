#!/usr/bin/env python3
"""0/1 Knapsack Blitz -- exact solver, Python 3.13 stdlib only.

Reads one batch of cases from /input/<id>.in (the only file in /input) and
writes one answer line per case to /output/<id>.out. When /input does not
exist (local testing), input and output paths come from argv[1], argv[2].

Input format: first integer T, then per case N and W, then N lines of
weight value. Every answer is the exact optimal total value.

Method, picked per case (all arithmetic is exact integer arithmetic):
  * drop items heavier than W and items of value 0 (they never help);
  * if every usable item fits, the answer is their total value;
  * else a SWAR-packed dynamic program over capacities (fields of a big
    int hold the DP row; one transition is ~12 C-level big-int ops), or
    the same trick over values (min weight per value), whichever is
    cheaper; meet-in-the-middle for n <= 32 (after a capped
    Pareto-frontier attempt, which is faster on most instances and
    bails out early when the frontier explodes); a Pareto-frontier DP
    as a safety net for anything else.
"""

import os
import sys
from bisect import bisect_right

# ---------------------------------------------------------------- I/O

def _paths():
    if os.path.isdir("/input"):
        names = os.listdir("/input")
        name = names[0]
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        return "/input/" + name, "/output/" + out_name
    return sys.argv[1], sys.argv[2]


# ---------------------------------------------------------------- SWAR helpers

# Cache of (repunit, high-bit mask, full mask, ones) per (field width, fields).
_swar_cache = {}


def _swar_params(bits, nfields):
    key = (bits, nfields)
    ent = _swar_cache.get(key)
    if ent is None:
        # Bound the cache: a pack with many distinct (bits, W) pairs
        # must not accumulate unbounded big ints.
        if len(_swar_cache) > 64:
            _swar_cache.clear()
        rep = ((1 << (bits * nfields)) - 1) // ((1 << bits) - 1)
        ent = (rep, rep << (bits - 1), (1 << (bits * nfields)) - 1,
               (1 << bits) - 1)
        _swar_cache[key] = ent
    return ent


def _swar_max(a, b, high, ones, bm1):
    """Per-field max of packed a and b (both fields < 2**bm1)."""
    ge = ((a | high) - b) & high
    m = ((ge >> bm1) * ones)
    return b ^ ((a ^ b) & m)


def _swar_min(a, b, high, ones, bm1):
    """Per-field min of packed a and b (both fields < 2**bm1)."""
    ge = ((a | high) - b) & high
    m = ((ge >> bm1) * ones)
    return a ^ ((a ^ b) & m)


# ---------------------------------------------------------------- solvers

def _dp_capacity(items, W, total_v, max_v):
    """Max value for each capacity 0..W, packed SWAR. items: (w, v)."""
    bits = (total_v + max_v).bit_length() + 1
    rep, high, mask, ones = _swar_params(bits, W + 1)
    bm1 = bits - 1
    dp = 0
    for w, v in items:
        # add v first, then shift: fields below w stay 0 (item cannot
        # contribute there), fields >= w hold dp[c-w] + v.
        cand = ((dp + v * rep) << (w * bits)) & mask
        dp = _swar_max(dp, cand, high, ones, bm1)
    return (dp >> (W * bits)) & ones


def _dp_value(items, W, total_w, max_w):
    """Min weight for each value 0..sum_v, packed SWAR; answer = largest
    value whose min weight is <= W."""
    total_v = 0
    for _, v in items:
        total_v += v
    k = total_w.bit_length()
    inf = (1 << k) - 1
    bits = (inf + max_w).bit_length() + 1
    rep, high, mask, ones = _swar_params(bits, total_v + 1)
    bm1 = bits - 1
    dp = (inf * rep) & ~ones  # field 0 = 0 (weight 0 for value 0)
    for w, v in items:
        # add w first, then shift: fields below v are refilled with INF
        # (this item cannot achieve those values), fields >= v hold
        # dp[u-v] + w.
        cand = ((dp + w * rep) << (v * bits)) & mask
        cand |= inf * (rep & ((1 << (v * bits)) - 1))
        dp = _swar_min(dp, cand, high, ones, bm1)
    # good[v] = 1 iff dp[v] <= W.  dp[v] > W  <=>  dp[v] >= W+1.
    ge = ((dp | high) - (W + 1) * rep) & high
    bad = ((ge >> bm1) * ones)
    good = (mask ^ bad) & rep
    return (good.bit_length() - 1) // bits


def _meet_in_middle(items, W):
    """Exact MITM for n <= 32. Both halves pruned to Pareto-optimal lists."""
    n = len(items)
    half = n // 2
    left = items[:half]
    right = items[half:]

    sums = [(0, 0)]
    for w, v in left:
        sums += [(sw + w, sv + v) for sw, sv in sums if sw + w <= W]
    sums.sort()
    lw = []
    lv = []
    best = -1
    for sw, sv in sums:
        if sv > best:
            best = sv
            lw.append(sw)
            lv.append(sv)

    ans = lv[-1] if lv else 0
    sums = [(0, 0)]
    for w, v in right:
        sums += [(sw + w, sv + v) for sw, sv in sums if sw + w <= W]
    for sw, sv in sums:
        i = bisect_right(lw, W - sw) - 1
        if i >= 0:
            tot = sv + lv[i]
            if tot > ans:
                ans = tot
    return ans


def _frontier(items, W, cap=1 << 62):
    """Sparse Pareto-frontier DP (exact). Returns (answer, True), or
    (None, False) as soon as the frontier would exceed cap items."""
    pts = [(0, 0)]
    for w, v in items:
        new = [(pw + w, pv + v) for pw, pv in pts if pw + w <= W]
        merged = []
        i = j = 0
        lp, ln = len(pts), len(new)
        while i < lp and j < ln:
            if pts[i][0] <= new[j][0]:
                merged.append(pts[i])
                i += 1
            else:
                merged.append(new[j])
                j += 1
        merged.extend(pts[i:])
        merged.extend(new[j:])
        pts = []
        best = -1
        for pw, pv in merged:
            if pv > best:
                best = pv
                pts.append((pw, pv))
        if len(pts) > cap:
            return None, False
    return (pts[-1][1] if pts else 0), True


def _solve_case(items, W, sum_w, sum_v, max_v, max_w):
    """items: usable (w <= W, v > 0) pairs. Returns exact optimum."""
    n = len(items)
    if n == 0:
        return 0
    if sum_w <= W:
        return sum_v
    if n == 1:
        return items[0][1]
    if n == 2:
        (w1, v1), (w2, v2) = items
        if w1 + w2 <= W:
            return v1 + v2
        return v1 if v1 >= v2 else v2
    cap_cost = n * (W + 1)
    val_cost = n * (sum_v + 1)
    # MITM cost in the same rough units: one subset ~ 300 word-ops.
    mitm_cost = (1 << (n // 2)) * 300 if n <= 32 else 1 << 62
    cap_ok = cap_cost <= 2500000
    val_ok = val_cost <= 2500000
    if cap_ok and (not val_ok or cap_cost <= val_cost) and cap_cost <= mitm_cost:
        return _dp_capacity(items, W, sum_v, max_v)
    if val_ok and val_cost <= mitm_cost:
        return _dp_value(items, W, sum_w, max_w)
    if n <= 32:
        # A small Pareto frontier beats meet-in-the-middle on most
        # instances; if it explodes (near-correlated values) bail out
        # early and fall back to MITM. Both are exact.
        ans, ok = _frontier(items, W, cap=1024)
        if ok:
            return ans
        return _meet_in_middle(items, W)
    if cap_ok:
        return _dp_capacity(items, W, sum_v, max_v)
    if val_ok:
        return _dp_value(items, W, sum_w, max_w)
    return _frontier(items, W)[0]


# ---------------------------------------------------------------- main

def main():
    in_path, out_path = _paths()
    with open(in_path, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    i = 0
    t = nums[0]
    i = 1
    out = []
    append = out.append
    for _ in range(t):
        n_in = nums[i]
        W = nums[i + 1]
        i += 2
        items = []
        sum_w = 0
        sum_v = 0
        max_v = 0
        max_w = 0
        for _ in range(n_in):
            w = nums[i]
            v = nums[i + 1]
            i += 2
            if w <= W and v:
                items.append((w, v))
                sum_w += w
                sum_v += v
                if v > max_v:
                    max_v = v
                if w > max_w:
                    max_w = w
        append(str(_solve_case(items, W, sum_w, sum_v, max_v, max_w)))
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("\n".join(out))
        fh.write("\n")


if __name__ == "__main__":
    main()
