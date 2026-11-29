"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one UTF-8 JSON line per
case to MAKEFUN_OUTPUT_DIR (default /output) with the same stem:
{"label": <one of the five labels>, "onset_time": <number or null>}.

Method (all in log10 space, standard library only):
  * Low inactive-floor readings are separated from the active baseline by
    the largest log-gap in the value distribution, accepted only with
    supporting evidence (interleaving with active readings, or a huge
    ratio) and vetoed when the low cluster persists after the high one.
  * Isolated sensor glitches are dropped from the trend (they still count
    as active readings for the insufficient-data rules).
  * A change is found by scanning split points: the 85th percentile of the
    20 readings before vs the 8 after must rise by >= 0.06 dex with a
    robust score >= 2.5. The 85th percentile tracks the upper operating
    level, so daily/weekly cycles and recurring levels do not fake a rise.
  * Onset is the first crossing of a smoothed (trailing 2nd-highest of 5)
    level past 35% of the way from the pre level to the early post level,
    walked back to the first reading of the elevated run.
  * Confirmation follows the brief: >= 6 readings strictly before onset
    spanning >= 10 days and >= 7 at/after onset spanning >= 14 days.
    A clear departure only at the very end with 2-5 elevated readings
    and < 7 days from the bracketing midpoint is rule C insufficient_data;
    brief transients and returns to an earlier high regime are no_change.
  * Shape: a peak well above a mostly-recovered late level is a spike;
    a late level still clearly rising is a sustained rise; otherwise a
    step to a persistent plateau.
"""

import json
import math
import os
from bisect import bisect_left, bisect_right

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def median(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def quantile(a, q):
    s = sorted(a)
    if not s:
        return 0.0
    i = (len(s) - 1) * q
    lo = int(i)
    hi = min(lo + 1, len(s) - 1)
    f = i - lo
    return s[lo] * (1 - f) + s[hi] * f


def level85(a):
    return quantile(a, 0.85)


def scale_up(a):
    """Robust scale of the upper half of a window (noise of the level)."""
    if not a:
        return 0.015
    med = median(a)
    hi = [x for x in a if x >= med]
    if len(hi) < 2:
        return 0.015
    m = median(hi)
    return max(1.4826 * median([abs(x - m) for x in hi]), 0.015)


def floor_mask(v):
    """Detect low inactive-floor readings via a large log-gap.

    The floor cluster sits far below the active baseline. A genuine
    pre-step baseline must not be mistaken for floor, so the split is
    accepted only with supporting evidence (interleaving with active
    readings, or a huge ratio) and vetoed when the low cluster persists
    after the high cluster ends (a continuing baseline, e.g. after a
    spike). A split whose lower part spans a wide range is refined to
    its largest internal gap so a floor cluster plus a low baseline are
    not lumped together.
    """
    n = len(v)
    lv = sorted(math.log10(x) for x in v)

    def best_gap(lo_i, hi_i):
        best = None
        for i in range(lo_i, hi_i):
            if i + 1 > 0.6 * n:
                continue
            g = lv[i + 1] - lv[i]
            if g >= 0.3 and (best is None or g > best[0]):
                best = (g, i)
        return best

    b = best_gap(0, n - 1)
    if b is None:
        return [False] * n
    _, si = b
    for _ in range(2):
        if lv[si] - lv[0] > 0.5:
            inner = None
            for i in range(0, si):
                g = lv[i + 1] - lv[i]
                if g >= 0.3 and (inner is None or g > inner[0]):
                    inner = (g, i)
            if inner is None:
                break
            si = inner[1]
        else:
            break
    thr = 10 ** (0.5 * (lv[si] + lv[si + 1]))
    is_floor = [x < thr for x in v]
    low = [i for i in range(n) if is_floor[i]]
    high = [i for i in range(n) if not is_floor[i]]
    if not low or not high:
        return [False] * n
    # veto: low cluster persists well after the high cluster ends
    if sum(1 for i in low if i > max(high)) >= 3:
        return [False] * n
    first_high = min(high)
    interleave = any(i >= first_high for i in low)
    med_low = median([v[i] for i in low])
    med_high = median([v[i] for i in high])
    huge = (med_high / med_low) >= 10 ** 1.4 if med_low > 0 else False
    if not (interleave or huge):
        return [False] * n
    return is_floor


def classify(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]
    fl = floor_mask(v)
    active = [i for i in range(n) if not fl[i]]
    if len(active) < 15:
        return ("insufficient_data", None)
    if t[active[-1]] - t[active[0]] < 14.0:
        return ("insufficient_data", None)
    at = [t[i] for i in active]
    ay = [y[i] for i in active]
    m = len(active)
    # ---- glitches: deviate from BOTH sides (wide window, cycle-aware) ----
    glitch = [False] * m
    for k in range(m):
        def side(idxs):
            return median([ay[j] for j in idxs]) if len(idxs) >= 3 else None

        before = [j for j in range(max(0, k - 6), k) if at[k] - at[j] <= 5.0]
        after = [j for j in range(k + 1, min(m, k + 7)) if at[j] - at[k] <= 5.0]
        if len(before) < 3:
            before = list(range(max(0, k - 3), k))
        if len(after) < 3:
            after = list(range(k + 1, min(m, k + 4)))
        mb = side(before)
        ma = side(after)
        deviant = False
        if mb is not None and ma is not None:
            deviant = abs(ay[k] - mb) > 0.6 and abs(ay[k] - ma) > 0.6
        elif mb is not None:
            deviant = abs(ay[k] - mb) > 0.6
        elif ma is not None:
            deviant = abs(ay[k] - ma) > 0.6
        if deviant:
            # recurring level? >= 2 similar readings within +-5 days:
            # then it is a real level, not an isolated glitch
            lo = bisect_left(at, at[k] - 5.0)
            hi = bisect_right(at, at[k] + 5.0)
            near = sum(1 for j in range(lo, hi)
                       if j != k and abs(ay[j] - ay[k]) <= 0.3)
            if near < 2:
                glitch[k] = True
    ti = [at[k] for k in range(m) if not glitch[k]]
    yi = [ay[k] for k in range(m) if not glitch[k]]
    mt = len(ti)
    if mt < 15:
        return ("insufficient_data", None)
    # trailing 5-reading 85th percentile (upper-envelope smoother)
    sm = []
    for j in range(mt):
        w = sorted(yi[max(0, j - 4):j + 1])
        sm.append(w[-2] if len(w) >= 2 else w[-1])
    # suffix maximum of the rolling 5-reading level85 (for the spike peak)
    roll = []
    for s in range(mt):
        w = yi[s:min(mt, s + 5)]
        roll.append(level85(w) if len(w) >= 3 else -1e18)
    suf_peak = [0.0] * (mt + 1)
    suf_peak[mt] = -1e18
    for s in range(mt - 1, -1, -1):
        suf_peak[s] = roll[s] if roll[s] > suf_peak[s + 1] else suf_peak[s + 1]
    # ---- change scan: long pre window, short post window, level85 ----
    PRE, POST = 20, 8
    cands = []
    for k in range(PRE, mt - POST + 1):
        pre_w = yi[k - PRE:k]
        post_w = yi[k:k + POST]
        pre = level85(pre_w)
        post = level85(post_w)
        elev = post - pre
        if elev < 0.06:
            continue
        s = max(scale_up(pre_w), scale_up(post_w), 0.015)
        if elev / s < 2.5:
            continue
        cands.append(k)
    ci = 0
    while ci < len(cands):
        k = cands[ci]
        res = verify(at, ti, yi, sm, suf_peak, k)
        if res is not None:
            return res
        ci += 1
        # skip past the same (transient) departure instead of re-testing
        # every neighbouring split point
        while ci < len(cands) and cands[ci] < k + 8:
            ci += 1
    return ("no_change", None)


def verify(at, ti, yi, sm, suf_peak, k):
    mt = len(ti)
    Lpre = level85(yi[max(0, k - 12):k])
    Lpost6 = level85(yi[k:min(mt, k + 6)])
    thr = Lpre + 0.35 * (Lpost6 - Lpre)
    # first index whose trailing smoothed level crosses thr and stays above
    j = None
    for jj in range(max(0, k - 12), min(mt, k + 9)):
        if sm[jj] > thr:
            nxt = sm[jj + 1:jj + 3]
            if len(nxt) == 0 or all(x > thr for x in nxt):
                j = jj
                break
            if len(nxt) >= 1 and sum(1 for x in nxt if x > thr) >= 1 \
                    and jj >= mt - 2:
                j = jj
                break
    if j is None:
        j = k
    # walk back to the first reading of this elevated run (helps after gaps)
    while j > 0 and yi[j - 1] > thr and ti[j] - ti[j - 1] < 7.0:
        j -= 1
    o = (ti[j - 1] + ti[j]) / 2.0 if j > 0 else ti[0]
    pre_a = [x for x in at if x < o]
    post_a = [x for x in at if x >= o]
    n_pre = len(pre_a)
    n_post = len(post_a)
    span_pre = (pre_a[-1] - pre_a[0]) if n_pre >= 2 else 0.0
    span_post = (post_a[-1] - post_a[0]) if n_post >= 2 else 0.0
    if n_pre >= 6 and span_pre >= 10.0 and n_post >= 7 and span_post >= 14.0:
        return shape(ti, yi, suf_peak, j, o)
    # ---- tail / unconfirmed ----
    tail = yi[j:]
    n_tail = len(tail)
    Lpre2 = level85(yi[max(0, j - 12):j])
    tail_med = level85(tail) if tail else Lpre2
    tail_elev = tail_med - Lpre2
    transient = False
    if tail:
        if tail[-1] - Lpre2 < 0.06:
            transient = True
        elif len(tail) >= 3 and tail[0] - tail[-1] > 0.18:
            transient = True
    if transient:
        return None  # keep scanning
    early_level = level85(yi[:15])
    if tail and abs(tail_med - early_level) <= 0.15 and Lpre2 < tail_med - 0.15:
        return ("no_change", None)
    if 2 <= n_tail <= 5 and tail_elev >= 0.06:
        aj = bisect_left(at, ti[j])
        t_first = at[aj]
        t_last_pre = at[aj - 1] if aj > 0 else at[0]
        t_last = at[-1]
        if t_last - 0.5 * (t_last_pre + t_first) < 7.0:
            return ("insufficient_data", None)
    if n_pre < 6 or span_pre < 10.0:
        return ("insufficient_data", None)
    return ("insufficient_data", None)


def shape(ti, yi, suf_peak, j, o):
    mt = len(ti)
    Lpre = level85(yi[max(0, j - 12):j])
    Llate = level85(yi[-7:])
    Lpeak = max(Llate, suf_peak[j])
    early = [yi[i] for i in range(j, mt) if o + 3.0 <= ti[i] <= o + 10.0]
    if len(early) >= 3:
        Learly = level85(early)
    elif mt - j > 3:
        Learly = level85(yi[j + 3:min(mt, j + 8)])
    else:
        Learly = level85(yi[j:])
    # spike: peak well above a mostly-recovered late level
    if Lpeak - Llate >= 0.12 and Llate - Lpre <= 0.15 and Lpeak - Lpre >= 0.15:
        return ("spike_recovery", o)
    post_t = ti[j:]
    post_y = yi[j:]
    span = post_t[-1] - post_t[0]
    slope = None
    if span > 0:
        cut = post_t[-1] - 0.4 * span
        idx = [i for i in range(len(post_t)) if post_t[i] >= cut]
        if len(idx) >= 6:
            half = len(idx) // 2
            a = [post_y[i] for i in idx[:half]]
            b = [post_y[i] for i in idx[half:]]
            ta = median([post_t[i] for i in idx[:half]])
            tb = median([post_t[i] for i in idx[half:]])
            if tb > ta:
                slope = (level85(b) - level85(a)) / (tb - ta)
    if slope is not None:
        if slope >= 0.0015 and Llate - Learly >= 0.06 \
                and slope * max(span, 1.0) >= 0.06:
            return ("sustained_rise", o)
        if Llate - Learly >= 0.15:
            return ("sustained_rise", o)
    elif Llate - Learly >= 0.10:
        return ("sustained_rise", o)
    return ("step_stable", o)


def process(indir, outdir):
    names = sorted(f for f in os.listdir(indir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(indir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset = classify(t, v)
        out = {"label": label,
               "onset_time": (None if onset is None else round(onset, 4))}
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    process(indir, outdir)


if __name__ == "__main__":
    main()
