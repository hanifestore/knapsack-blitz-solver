"""0/1 Knapsack Blitz -- exact solver, Python 3.13 stdlib only.

Reads one batch of cases from <input>/<id>.in -- the only file in the
input directory -- and writes one answer line per case to
<output>/<id>.out.  The input/output directories are the mounts /input
and /output in a container; the harness also names them through the
MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR environment variables (which
the process driver sets to the mounts' host directories), so those are
read first and /input, /output are the fallback.  Standard input is
closed and standard output is not read, so the program works purely on
those two files.

Method, per case (n = usable items, W = capacity, tv = total value of the
usable items, tw = their total weight):

  * nothing usable                      -> 0
  * every usable item fits (tw <= W)    -> tv (one pass, no DP)
  * n <= 30                             -> meet in the middle, with the
                                           subset lists pruned to their
                                           Pareto frontier as they grow
  * n * W small                         -> SWAR packed DP over capacities
  * n * tv small                        -> SWAR packed DP over values
  * otherwise                           -> Pareto-frontier DP (safety net)

The SWAR DP packs the whole DP row into one Python int, B bits per cell
(B - 1 value bits plus one guard bit), so one item costs a handful of
big-int ops instead of a Python-level loop over W cells.  The elementwise
max/min of two packed rows uses the guard-bit trick:

    t = (a | H) - b        # guard bit of field i stays set iff a_i >= b_i,
                           # and its value bits then hold a_i - b_i
    g = t & H
    m = g - (g >> (B - 1)) # value bits set exactly where a_i >= b_i
    max = b + ((t & MASKVAL) & m)   # min: a - ((t & MASKVAL) & m)

Everything is deterministic: no randomness, no clock reads, no time-based
cutoff.  Two runs over the same input write byte-identical output.
"""

import os
import sys

# --------------------------------------------------------------------------
# SWAR packed DP over capacities: dp[c] = best value with weight at most c.
# --------------------------------------------------------------------------

def swar_weight(items, W, tv):
    B = tv.bit_length() + 1
    bm1 = B - 1
    fields = W + 1
    mask = (1 << (fields * B)) - 1
    ones = mask // ((1 << B) - 1)
    guard = ones << bm1
    maskval = ones * ((1 << bm1) - 1)
    dp = 0
    himask = {}
    for wt, vv in items:
        s = wt * B
        hm = himask.get(wt)
        if hm is None:
            hm = mask ^ ((1 << s) - 1)
            himask[wt] = hm
        cand = ((dp << s) + vv * ones) & hm
        # Elementwise max: t's guard bit is set exactly where dp >= cand,
        # and its value bits there hold dp - cand; elsewhere the mask m is
        # zero, so cand + ((t & maskval) & m) picks dp or cand per field.
        t = (dp | guard) - cand
        g = t & guard
        m = g - (g >> bm1)
        dp = cand + ((t & maskval) & m)
    return (dp >> (W * B)) & ((1 << bm1) - 1)


# --------------------------------------------------------------------------
# SWAR packed DP over values: dp[v] = least weight reaching value >= v.
# dp is non-decreasing in v, so the answer is found by binary search.
# --------------------------------------------------------------------------

def swar_value(items, W, tv, tw):
    B = tw.bit_length() + 2
    bm1 = B - 1
    fields = tv + 1
    mask = (1 << (fields * B)) - 1
    ones = mask // ((1 << B) - 1)
    guard = ones << bm1
    maskval = ones * ((1 << bm1) - 1)
    wmax = 0
    for wt, _ in items:
        if wt > wmax:
            wmax = wt
    inf = (1 << bm1) - 1 - wmax
    dp = (inf * ones) & ~((1 << bm1) - 1)  # field 0 = 0, the rest INF
    for wt, vv in items:
        s = vv * B
        cand = ((dp << s) + wt * ones) & mask
        # Elementwise min, same guard-bit trick as swar_weight: t's guard
        # bit is set exactly where dp >= cand, and its value bits there
        # hold dp - cand, so dp - ((t & maskval) & m) picks cand or dp.
        t = (dp | guard) - cand
        g = t & guard
        m = g - (g >> bm1)
        dp = dp - ((t & maskval) & m)
    field = (1 << bm1) - 1
    lo, hi = 0, tv
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if ((dp >> (mid * B)) & field) <= W:
            lo = mid
        else:
            hi = mid - 1
    return lo


# --------------------------------------------------------------------------
# Pareto-frontier DP: frontier of (weight, value) pairs, both lists sorted
# by weight with strictly increasing values.  One item = merge the frontier
# with its shifted copy, dropping dominated pairs.
# Returns the frontier as two parallel lists; the answer is its last value.
# --------------------------------------------------------------------------

def frontier(items, W, cap):
    fw = [0]
    fv = [0]
    for wt, vv in items:
        nw = []
        nv = []
        for w, v in zip(fw, fv):
            w2 = w + wt
            if w2 <= W:
                nw.append(w2)
                nv.append(v + vv)
        if not nw:
            continue
        mw = []
        mv = []
        i = 0
        j = 0
        nf = len(fw)
        nn = len(nw)
        best = -1
        while i < nf or j < nn:
            if j >= nn or (i < nf and fw[i] <= nw[j]):
                w = fw[i]
                v = fv[i]
                i += 1
            else:
                w = nw[j]
                v = nv[j]
                j += 1
            if v > best:
                best = v
                mw.append(w)
                mv.append(v)
        if len(mw) > cap:
            return None
        fw = mw
        fv = mv
    return fv[-1] if fv else 0


# --------------------------------------------------------------------------
# Meet in the middle (n <= 30): split in half, grow each half's Pareto
# frontier item by item, then sweep the two frontiers against each other.
# --------------------------------------------------------------------------

def mitm(items, W):
    h = len(items) // 2
    left = items[:h]
    right = items[h:]

    def half_frontier(half):
        fw = [0]
        fv = [0]
        for wt, vv in half:
            nw = []
            nv = []
            for w, v in zip(fw, fv):
                w2 = w + wt
                if w2 <= W:
                    nw.append(w2)
                    nv.append(v + vv)
            if not nw:
                continue
            mw = []
            mv = []
            i = 0
            j = 0
            nf = len(fw)
            nn = len(nw)
            best = -1
            while i < nf or j < nn:
                if j >= nn or (i < nf and fw[i] <= nw[j]):
                    w = fw[i]
                    v = fv[i]
                    i += 1
                else:
                    w = nw[j]
                    v = nv[j]
                    j += 1
                if v > best:
                    best = v
                    mw.append(w)
                    mv.append(v)
            if len(mw) > 8000:
                return None
            fw = mw
            fv = mv
        return fw, fv

    got = half_frontier(left)
    if got is None:
        return None
    aw, av = got
    got = half_frontier(right)
    if got is None:
        return None
    bw, bv = got
    # Sweep right frontier by decreasing weight: as w_b falls, the room
    # left for the left half only grows, so the pointer into the left
    # frontier only moves forward.
    order = sorted(range(len(bw)), key=bw.__getitem__, reverse=True)
    best = 0
    p = 0
    na = len(aw)
    for j in order:
        wb = bw[j]
        if wb > W:
            continue
        lim = W - wb
        while p < na and aw[p] <= lim:
            p += 1
        tot = bv[j] + (av[p - 1] if p else 0)
        if tot > best:
            best = tot
    return best


# --------------------------------------------------------------------------
# Classic subset-enumeration meet in the middle (fallback when a frontier
# grows too large to be cheap).
# --------------------------------------------------------------------------

def mitm_classic(items, W):
    h = len(items) // 2
    left = items[:h]
    right = items[h:]

    def gen(half):
        ws = [0]
        vs = [0]
        for wt, vv in half:
            ws += [x + wt for x in ws]
            vs += [y + vv for y in vs]
        return ws, vs

    aws, avs = gen(left)
    pairs = sorted(zip(aws, avs))
    aw = []
    av = []
    best = -1
    for w, v in pairs:
        if w <= W and v > best:
            best = v
            aw.append(w)
            av.append(v)
    bws, bvs = gen(right)
    order = sorted(range(len(bws)), key=bws.__getitem__, reverse=True)
    best = 0
    p = 0
    na = len(aw)
    for j in order:
        wb = bws[j]
        if wb > W:
            continue
        lim = W - wb
        while p < na and aw[p] <= lim:
            p += 1
        tot = bvs[j] + (av[p - 1] if p else 0)
        if tot > best:
            best = tot
    return best


# --------------------------------------------------------------------------
# Pearson correlation of (weight, value) over the items, single pass in
# exact integer arithmetic (floats only for the final ratio).  Used as a
# gate: when value tracks weight closely, the Pareto frontier explodes
# and the SWAR DP is the right engine; when they are unrelated, the
# frontier stays small and is usually faster for large capacities.
# --------------------------------------------------------------------------

def pearson(items):
    n = len(items)
    sw = sv = sww = svv = swv = 0
    for w, v in items:
        sw += w
        sv += v
        sww += w * w
        svv += v * v
        swv += w * v
    a = n * sww - sw * sw
    b = n * svv - sv * sv
    if a <= 0 or b <= 0:
        return 0.0
    return (n * swv - sw * sv) / (a * b) ** 0.5


# --------------------------------------------------------------------------
# Per-case dispatch.
# --------------------------------------------------------------------------

def solve_case(ws, vs, W, n, tw, tv):
    if n == 0:
        return 0
    if tw <= W:
        return tv
    items = list(zip(ws, vs))
    if n <= 30:
        # Half-frontier meet in the middle: each half's Pareto frontier
        # stays small on every shape the rules describe (random or
        # near-correlated), and the sweep is linear.  If a half frontier
        # ever grows past the cap, fall back to subset enumeration.
        ans = mitm(items, W)
        if ans is not None:
            return ans
        return mitm_classic(items, W)
    # Group by weight when there are far more items than distinct weights
    # could be: for weight w, at most W // w items of that weight can ever
    # fit, so keeping the W // w highest-value items of each weight is
    # exact (an exchange argument: any solution using a dropped item can
    # swap it for an unused kept item of the same weight worth at least
    # as much).  Never drop a same-weight item by "dominance" alone: an
    # optimal solution can take both a dominating item and the dominated
    # one, so single-item dominance pruning is wrong for 0/1 knapsack.
    if n >= 100 and (n > 2 * W or n >= 1000):
        by_w = {}
        for wt, vv in items:
            lst = by_w.get(wt)
            if lst is None:
                by_w[wt] = [vv]
            else:
                lst.append(vv)
        items = []
        for wt, vals in by_w.items():
            k = W // wt
            if len(vals) > k:
                vals.sort(reverse=True)
                vals = vals[:k]
            items.extend((wt, v) for v in vals)
        n = len(items)
        ws = [w for w, _ in items]
        vs = [v for _, v in items]
        tw = sum(ws)
        tv = sum(vs)
        if tw <= W:
            return tv
    nw = n * W
    nv = n * tv
    if nw <= 2000000 and (nv > 2000000 or nw <= nv):
        # Weight DP.  When the packed int is large (many limbs) the SWAR
        # step is dear, and a Pareto frontier is cheaper -- but only when
        # value does not track weight, else the frontier explodes.  Try
        # the frontier first under a break-even cap; fall back to SWAR.
        limbs = ((W + 1) * (tv.bit_length() + 1) + 63) // 64
        if limbs > 1000:
            r = pearson(items)
            if -0.5 < r < 0.5:
                cap = int(18 + limbs * 0.132)
                if cap > 2000:
                    cap = 2000
                ans = frontier(items, W, cap)
                if ans is not None:
                    return ans
        return swar_weight(items, W, tv)
    if nv <= 2000000:
        return swar_value(items, W, tv, tw)
    ans = frontier(items, W, 100000)
    if ans is not None:
        return ans
    # Last resort: whichever SWAR dimension is smaller.
    if nw <= nv:
        return swar_weight(items, W, tv)
    return swar_value(items, W, tv, tw)


# --------------------------------------------------------------------------
# Whole batch.
# --------------------------------------------------------------------------

def solve_all(nums):
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n_in = nums[i]
        W = nums[i + 1]
        i += 2
        end = i + 2 * n_in
        ws = []
        vs = []
        tw = 0
        tv = 0
        j = i
        while j < end:
            w = nums[j]
            v = nums[j + 1]
            j += 2
            if w <= W and v:
                ws.append(w)
                vs.append(v)
                tw += w
                tv += v
        i = end
        out.append(str(solve_case(ws, vs, W, len(ws), tw, tv)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_path = None
    case_id = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = in_dir + "/" + name
            case_id = name[:-3]
            break
    if in_path is None:
        # Local-testing fallback: read the batch from stdin, write to stdout.
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_all(list(map(int, data.split()))))
        return
    with open(in_path, "rb") as f:
        data = f.read()
    result = solve_all(list(map(int, data.split())))
    out_path = out_dir + "/" + case_id + ".out"
    try:
        with open(out_path, "wb") as f:
            f.write(result.encode())
    except OSError:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(result.encode())


if __name__ == "__main__":
    main()
