"""Vibration trend classification and onset estimation.

Reads an irregular vibration series (JSON line with timestamps/values),
classifies its baseline trend and estimates the onset of any change.
Stdlib only. Works in log-amplitude space: ratios matter, not absolutes.
"""
import bisect
import json
import math
import os
import statistics

med = statistics.median


def _floor_threshold(t, y):
    """Split off low inactive floor readings, if a floor cluster exists.

    Uses the best two-class split of log values, then requires time or
    level evidence that the low cluster is a sensor floor and not a
    genuine low plateau / operating level: heavily interleaved in time,
    bracketed in the middle by active readings, or very low in absolute
    terms. Returns the log threshold, or None when there is no floor.
    """
    n = len(y)
    if n < 4:
        return None
    s = sorted(y)
    tot = sum(s)
    cands = []
    csum = 0.0
    for k in range(1, n):
        csum += s[k - 1]
        if k < 2 or k > int(0.8 * n):
            continue
        m0 = csum / k
        m1 = (tot - csum) / (n - k)
        cands.append((k * (n - k) / n * (m0 - m1) ** 2, k))
    cands.sort(reverse=True)
    for _, k in cands[:5]:
        gap = s[k] - s[k - 1]
        m0 = sum(s[:k]) / k
        m1 = sum(s[k:]) / (n - k)
        if gap < 0.30 or m1 - m0 < 1.0 or s[k - 1] - s[0] > 2.0:
            continue
        thr = (s[k - 1] + s[k]) / 2.0
        lab = [0 if v <= thr else 1 for v in y]
        trans = sum(1 for a, b in zip(lab, lab[1:]) if a != b)
        tlo = [ti for ti, v in zip(t, y) if v <= thr]
        thi = [ti for ti, v in zip(t, y) if v > thr]
        bracketed = bool(thi) and min(thi) < min(tlo) and max(thi) > max(tlo)
        if (trans >= 6 and m0 <= -1.0) or (bracketed and m0 <= -1.0) or m0 <= -2.0:
            return thr
    return None


def _deglitch(y):
    """Drop isolated readings wildly out of line with both neighbours.

    A genuine multi-reading elevation agrees with at least one side,
    so it survives; a lone spike disagrees with both. Returns a keep mask.
    """
    n = len(y)
    keep = [True] * n
    for i in range(n):
        left = y[max(0, i - 3):i]
        right = y[i + 1:min(n, i + 4)]
        if left and right:
            ml, mr = med(left), med(right)
            if abs(y[i] - ml) > 1.0 and abs(y[i] - mr) > 1.0 and abs(ml - mr) < 0.5:
                keep[i] = False
        elif left or right:
            m = med(left or right)
            if abs(y[i] - m) > 1.2:
                keep[i] = False
    return keep


def _smooth(y):
    """Five-point rolling median (kills cycles and heavy-tailed noise)."""
    n = len(y)
    return [med(y[max(0, i - 2):min(n, i + 3)]) for i in range(n)]


def _blocks(t, y):
    """Seven-day block medians of the active series (cycles average out)."""
    t0 = t[0]
    buckets = {}
    for ti, yi in zip(t, y):
        buckets.setdefault(int((ti - t0) // 7), []).append((ti, yi))
    out = []
    for k in sorted(buckets):
        pts = buckets[k]
        out.append((med([p[0] for p in pts]), med([p[1] for p in pts]), len(pts)))
    return out


def _kink_onset(t, ys, lo_time, hi_time, anchor):
    """Onset as the kink between a flat pre-level and a post trend.

    Searches splits in a time window around the first departed block and
    picks the split minimising (flat-before + line-after) squared error.
    The window is widened so at least three readings sit on each side of
    the anchor: a change inside a sampling gap is otherwise forced late.
    The line is fitted only over the ~14 days after the kink, so a slow
    or accelerating rise is not dragged late by one line over the whole
    departure.
    """
    n = len(t)
    lo = next((i for i, ti in enumerate(t) if ti >= lo_time), 0)
    hi = next((i for i, ti in enumerate(t) if ti > hi_time), n)
    lo = max(0, min(lo, anchor - 4))
    hi = min(n, max(hi, anchor + 5))
    if hi - lo < 8:
        i = min(max(lo, 1), n - 1)
        return (t[i - 1] + t[i]) / 2.0
    # Prefix sums in window-centred coordinates (u = t - t[lo]): the
    # flat-before SSE from sums of z and z^2, the line-after SSE from
    # the usual regression sums. A quadratic after the kink was tried:
    # it smears a subtle step's onset, so the line stays.
    w = hi - lo
    u0 = t[lo]
    pz = [0.0] * (w + 1)
    pzz = [0.0] * (w + 1)
    pu = [0.0] * (w + 1)
    puu = [0.0] * (w + 1)
    puz = [0.0] * (w + 1)
    for j in range(w):
        z = ys[lo + j]
        u = t[lo + j] - u0
        pz[j + 1] = pz[j] + z
        pzz[j + 1] = pzz[j] + z * z
        pu[j + 1] = pu[j] + u
        puu[j + 1] = puu[j] + u * u
        puz[j + 1] = puz[j] + u * z

    def _sse_after(a, b):
        # SSE of ys[a:b] around the best flat / line fit.
        cnt = b - a
        if cnt <= 0:
            return 0.0
        ra, rb = a - lo, b - lo
        sz = pz[rb] - pz[ra]
        szz = pzz[rb] - pzz[ra]
        if cnt < 4:
            mz = sz / cnt
            return szz - 2.0 * mz * sz + cnt * mz * mz
        su = pu[rb] - pu[ra]
        suu = puu[rb] - puu[ra]
        suz = puz[rb] - puz[ra]
        den = cnt * suu - su * su
        if den <= 0:
            mz = sz / cnt
            return szz - 2.0 * mz * sz + cnt * mz * mz
        slope = (cnt * suz - su * sz) / den
        icept = (sz - slope * su) / cnt
        return szz - 2.0 * icept * sz - 2.0 * slope * suz \
            + cnt * icept * icept + 2.0 * icept * slope * su \
            + slope * slope * suu

    # Global fit: flat before the kink over the whole window, one line
    # after it over the whole window. A fully local window proved too
    # noise-driven; the flat-before term over the full window is what
    # anchors the kink.
    best = None
    pre_sorted = sorted(ys[lo:lo + 3])
    stride = 1 if w <= 600 else w // 300
    for s in range(lo + 3, hi - 2, stride):
        while len(pre_sorted) < s - lo:
            bisect.insort(pre_sorted, ys[lo + len(pre_sorted)])
        m = len(pre_sorted)
        pre = pre_sorted[m // 2] if m % 2 else (pre_sorted[m // 2 - 1] + pre_sorted[m // 2]) / 2.0
        a = s - lo
        err = (pzz[a] - 2.0 * pre * pz[a] + a * pre * pre)
        err += _sse_after(s, hi)
        if best is None or err < best[0]:
            best = (err, s)
    s = best[1]
    return (t[s - 1] + t[s]) / 2.0


def classify(t, v):
    """Return (label, onset_time or None)."""
    y = [math.log(x) for x in v]
    thr = _floor_threshold(t, y)
    # Full active series (glitches included): rules A and B count them.
    fa_t = [ti for ti, yi in zip(t, y) if thr is None or yi > thr]
    fa_y = [yi for yi in y if thr is None or yi > thr]
    if len(fa_t) < 15 or (fa_t and fa_t[-1] - fa_t[0] < 14.0):
        return "insufficient_data", None
    keep = _deglitch(fa_y)
    at = [ti for ti, k in zip(fa_t, keep) if k]
    ay = [yi for yi, k in zip(fa_y, keep) if k]
    if len(at) < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    ys = _smooth(ay)
    bl = _blocks(at, ay)
    # Baseline from the first few blocks; drop a transient first block.
    first = bl[:4]
    b0 = med([b[1] for b in first])
    if len(first) >= 3:
        rest = med([b[1] for b in first[1:]])
        if first[0][1] - rest > 0.5:
            b0 = rest
    # Block-scale noise from the quietest end (cycles inflate raw noise).
    diffs = [abs(bl[j + 1][1] - bl[j][1]) for j in range(len(bl) - 1)]
    sigs = []
    for win in (diffs[:max(2, len(diffs) // 3)], diffs[-max(2, len(diffs) // 3):]):
        if len(win) >= 2:
            sigs.append(1.4826 * med(win) / math.sqrt(2.0))
    sigma = max(0.03, min(sigs)) if sigs else 0.05
    dep = max(0.12, 2.5 * sigma)
    # First sustained block departure from baseline.
    j0 = None
    for j in range(len(bl)):
        if bl[j][1] - b0 <= dep:
            continue
        nxt = [b[1] for b in bl[j + 1:j + 3]]
        if nxt and med(nxt) > b0 + dep * 0.5:
            j0 = j
            break
        if not nxt:
            j0 = j
            break
    if j0 is not None:
        # Anchor the kink search on the departed block's time, never on a
        # raw threshold crossing: noise can cross half-threshold early.
        jc = bl[j0][0]
        anchor = next((i for i, ti in enumerate(at) if ti >= jc), len(at) - 1)
        onset = _kink_onset(at, ys, jc - 21.0, jc + 21.0, anchor)
        onset = min(max(onset, t[0]), t[-1])
        pre = [ti for ti in at if ti < onset]
        post = [ti for ti in at if ti >= onset]
        if len(post) <= 1:
            pass  # lone glitch: fall through to no-change handling
        elif len(pre) < 6 or pre[-1] - pre[0] < 10.0 or len(post) < 7 \
                or post[-1] - post[0] < 14.0:
            return "insufficient_data", None
        else:
            post_bl = [b for b in bl if b[0] >= bl[j0][0] - 3.5]
            pm = [b[1] for b in post_bl]
            peak = max(pm)
            end_level = med(pm[-2:])
            # Elevated-run length (spike must be multi-day, not a blip).
            run = 0
            run_days = 0.0
            i = next((j for j, ti in enumerate(at) if ti >= onset), 0)
            r0 = i
            while i < len(ys) and ys[i] > b0 + dep * 0.5:
                run += 1
                i += 1
            if run:
                run_days = at[i - 1] - at[r0]
            recovered = end_level - b0 < max(dep * 0.8, 0.4 * (peak - b0))
            if recovered and peak - b0 > dep and run >= 3 and run_days >= 3.0:
                return "spike_recovery", round(onset, 4)
            if recovered and peak - b0 > dep:
                # Brief bump that recovers: a restart transient, not a spike.
                return "no_change", None
            # Rise iff the last half of the post-onset blocks is still
            # climbing: a finite ramp settles flat, a rise does not.
            tail = post_bl[max(0, len(post_bl) // 2):]
            slope2 = 0.0
            span2 = 0.0
            if len(tail) >= 2:
                xs = [b[0] for b in tail]
                zs = [b[1] for b in tail]
                m = len(xs)
                mx = sum(xs) / m
                mz = sum(zs) / m
                den = sum((x - mx) ** 2 for x in xs)
                if den > 0:
                    slope2 = sum((x - mx) * (z - mz) for x, z in zip(xs, zs)) / den
                span2 = xs[-1] - xs[0]
            if slope2 * span2 > max(0.10, 0.25 * (end_level - b0)):
                return "sustained_rise", round(onset, 4)
            return "step_stable", round(onset, 4)
    # No confirmed change: rule C late-only departure, else no change.
    k = 0
    while k < len(ys) and ys[-1 - k] > b0 + dep:
        k += 1
    if 2 <= k <= 5:
        first_tail = len(ys) - k
        t_first = at[first_tail]
        prev_full = [ti for ti in fa_t if ti < t_first]
        t_pre = prev_full[-1] if prev_full else fa_t[0]
        dur = fa_t[-1] - (t_pre + t_first) / 2.0
        tail_level = med(ys[first_tail:])
        decaying = ys[-1] <= ys[first_tail] - 0.10
        gap_before = t_first - (prev_full[-1] if prev_full else t_first)
        earlier_high = any(b[1] - b0 > dep and abs(b[1] - tail_level) < 0.15
                           for b in bl if b[0] < t_first - 7)
        if decaying or earlier_high or (gap_before > 14.0 and k <= 3):
            return "no_change", None
        if dur < 7.0:
            return "insufficient_data", None
        return "insufficient_data", None
    if k >= 6:
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        # One malformed input must not lose the whole run: answer it
        # as insufficient_data and keep processing the other cases.
        try:
            with open(os.path.join(in_dir, name), encoding="utf-8") as f:
                data = json.loads(f.readline())
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "insufficient_data", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
