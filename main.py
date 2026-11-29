#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads an irregularly sampled vibration series (timestamps in elapsed days,
positive amplitudes) and classifies its underlying trend, estimating the
start of any lasting or temporary change.

Method (stdlib only, deterministic):
  * Split off low "floor" readings logged during inactive periods (a large
    log-gap in the value distribution, with runs of >= 3 consecutive low
    readings treated as floor; 1-2 low readings are treated as glitches).
    A low cluster that is cleanly time-separated *before* the upper cluster
    is a genuine level shift, not floor.
  * Rules A/B (insufficient data) on the active set, counting glitch
    timestamps as active.
  * Remove isolated sensor glitches (a reading far from both neighbours).
  * Robust binned levels (75th percentile of log values) detect the first
    clear departure from the pre-departure baseline; restart transients
    (brief elevation that decays) are masked and detection re-runs.
  * Onset: a median-of-5 trigger plus a 4-of-5 sustained refine, so
    recurring operating levels and cycles do not pull the onset early.
  * Classification from 85th-percentile segment levels (pre / early /
    late / peak), a Theil-Sen post-onset slope, and spike shape checks.
  * A sustained rise gets its onset refined by fitting raw-linear and
    log-linear rises to the post-onset bin levels and re-scanning with a
    tight band from the better model's crossing with the baseline.
  * Confirmation (pre/post active counts and spans) and rule C (a short
    elevated tail at the very end) decide between a change and
    insufficient_data.
  * If no binned departure is found, a sliding-window spike scan looks for
    a short elevation that recovers.

I/O: reads one UTF-8 JSON line per .in file in MAKEFUN_INPUT_DIR
(default /input), writes one UTF-8 JSON line per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). All output goes to
MAKEFUN_OUTPUT_DIR when set, never to the (read-only) script directory.
"""

import bisect
import json
import math
import os
import sys

LN35 = math.log(3.5)
NO_CHANGE = "no_change"
INSUFFICIENT = "insufficient_data"


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def quantile(xs, q):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    pos = q * (n - 1)
    lo = int(pos)
    hi = min(lo + 1, n - 1)
    f = pos - lo
    return s[lo] * (1.0 - f) + s[hi] * f


def mad_sigma(xs):
    if len(xs) < 2:
        return 0.0
    m = median(xs)
    return 1.4826 * median([abs(x - m) for x in xs])


def clamp(x, lo, hi):
    return lo if x < lo else hi if x > hi else x


# ---------------------------------------------------------------- floor split

def split_floor(times, logs):
    """Return (is_active, is_masked).

    is_active[i] is False for floor readings (excluded from the active
    set). is_masked[i] is True for readings whose values are excluded
    from trend fitting but whose timestamps still count as active
    (1-2 low readings in a row: glitch-like).
    """
    n = len(times)
    active = [True] * n
    masked = [False] * n
    if n < 6:
        return active, masked
    order = sorted(range(n), key=lambda i: logs[i])
    sl = [logs[i] for i in order]
    # Candidate gaps in the sorted log values, largest first.
    gaps = []
    for k in range(n - 1):
        g = sl[k + 1] - sl[k]
        if g > 0.6:
            gaps.append((g, k))
    gaps.sort(reverse=True)
    for _g, k in gaps:
        lo_set = set(order[: k + 1])
        hi_idx = [i for i in range(n) if i not in lo_set]
        # The low cluster must be a real cluster, not a few outliers.
        if len(lo_set) < max(3, int(0.05 * n)) or len(hi_idx) < 3:
            continue
        if len(hi_idx) < 0.2 * n:
            continue
        lo_t = [times[i] for i in lo_set]
        hi_t = [times[i] for i in hi_idx]
        hi_span = max(hi_t) - min(hi_t)
        # Level shift: the low cluster sits cleanly before the high one.
        shift = (
            len(hi_idx) >= 7
            and hi_span >= 14.0
            and median(lo_t) < median(hi_t)
            and max(lo_t) <= min(hi_t) + 2.0
        )
        if shift:
            return active, masked
        # Otherwise: runs of >= 3 consecutive low readings are floor;
        # runs of 1-2 are glitch-like (active timestamps, values out).
        i = 0
        while i < n:
            if i in lo_set:
                j = i
                while j < n and j in lo_set:
                    j += 1
                if j - i >= 3:
                    for m in range(i, j):
                        active[m] = False
                else:
                    for m in range(i, j):
                        masked[m] = True
                i = j
            else:
                i += 1
        return active, masked
    return active, masked


# ---------------------------------------------------------------- glitches

def glitch_mask(times, logs, keep):
    """Mark isolated glitches among the value-bearing readings.

    keep[i] is True for readings whose values are used. A reading is a
    glitch if it deviates by more than ln(3.5) from BOTH the median of
    the previous <= 8 and the median of the next <= 8 value-bearing
    readings, in the same direction. At the very ends (first/last 3)
    one side is enough.
    """
    idx = [i for i in range(len(times)) if keep[i]]
    out = [False] * len(times)
    m = len(idx)
    for p, i in enumerate(idx):
        prev = [logs[idx[q]] for q in range(max(0, p - 8), p)]
        nxt = [logs[idx[q]] for q in range(p + 1, min(m, p + 9))]
        pm = median(prev) if prev else None
        nm = median(nxt) if nxt else None
        v = logs[i]
        if pm is not None and nm is not None:
            if v - pm > LN35 and v - nm > LN35:
                out[i] = True
            elif pm - v > LN35 and nm - v > LN35:
                out[i] = True
        elif p < 3 and nm is not None:
            if abs(v - nm) > LN35:
                out[i] = True
        elif p >= m - 3 and pm is not None:
            if abs(v - pm) > LN35:
                out[i] = True
    return out


# ---------------------------------------------------------------- bins

def make_bins(ct, cl, width):
    """Bins over clean readings. Returns list of dicts.

    Each bin: center (mean time), level (q75 of log values), q85,
    start, end, n. Single pass over the readings.
    """
    if not ct:
        return []
    t0 = ct[0]
    span = ct[-1] - t0
    nb = max(1, int(span / width) + 1)
    buckets = [[] for _ in range(nb)]
    tbuckets = [[] for _ in range(nb)]
    for t, v in zip(ct, cl):
        k = int((t - t0) / width)
        if k >= nb:
            k = nb - 1
        buckets[k].append(v)
        tbuckets[k].append(t)
    bins = []
    for k in range(nb):
        vals = buckets[k]
        if len(vals) >= 3:
            level = quantile(vals, 0.75)
            # A bin spanning two operating levels has an unstable q75
            # (it lands between the levels). Use the upper envelope.
            if max(vals) - min(vals) > 0.6:
                level = quantile(vals, 0.90)
            ts = tbuckets[k]
            bins.append(
                {
                    "center": sum(ts) / len(ts),
                    "level": level,
                    "q85": quantile(vals, 0.85),
                    "start": t0 + k * width,
                    "end": t0 + (k + 1) * width,
                    "n": len(vals),
                }
            )
    return bins


def detect_departure(bins):
    """First bin whose level clearly departs from the preceding bins.

    Returns (j, B0, D) or None. Starts at j == 1 so a change in the
    second bin is not missed; with a single preceding bin the bar is
    higher (0.25 log).
    """
    for j in range(1, len(bins)):
        pre = bins[max(0, j - 3) : j]
        pre_levels = [b["level"] for b in pre]
        b0 = median(pre_levels)
        s = mad_sigma(pre_levels)
        d = max(0.20, min(0.30, 3.0 * s))
        if len(pre) == 1:
            d = max(d, 0.25)
        if bins[j]["level"] - b0 > d and bins[j]["level"] - max(pre_levels) > 0.12:
            return (j, b0, d)
    return None


def spike_scan(ct, cl, active_times):
    """Sliding-window fallback: a short elevation that recovers.

    Returns (fe_t, baseline_log) or None.
    """
    if not ct:
        return None
    t0, t1 = ct[0], ct[-1]
    w = t0
    while w + 4.0 <= t1:
        i0 = bisect.bisect_left(ct, w)
        i1 = bisect.bisect_left(ct, w + 4.0)
        win = cl[i0:i1]
        if len(win) >= 4:
            b0 = bisect.bisect_left(ct, w - 25.0)
            b1 = bisect.bisect_left(ct, w)
            b2 = bisect.bisect_left(ct, w + 4.0)
            b3 = bisect.bisect_left(ct, w + 25.0)
            base_vals = cl[b0:b1] + cl[b2:b3]
            if len(base_vals) >= 4:
                base = quantile(base_vals, 0.70)
                if quantile(win, 0.70) - base > 0.30:
                    # Skip windows right after a long inactive gap: the
                    # gap that straddles the window start (a restart
                    # transient, not a genuine spike).
                    gap_before = False
                    pa = bisect.bisect_left(active_times, w)
                    if 0 < pa < len(active_times) and active_times[pa] - active_times[pa - 1] > 4.0:
                        gap_before = True
                    r0 = bisect.bisect_left(ct, w + 4.0)
                    r1 = bisect.bisect_left(ct, w + 18.0)
                    rec = cl[r0:r1]
                    if not gap_before and rec and abs(median(rec) - base) < 0.15:
                        return (ct[i0], base)
        w += 2.0
    return None


# ---------------------------------------------------------------- onset

def find_onset(ct, cl, band, scan_from, fe_t):
    """Median-of-5 trigger plus 4-of-5 sustained refine.

    Returns an onset time, or None if nothing fires.
    """
    n = len(ct)
    for m in range(n):
        if ct[m] < scan_from:
            continue
        if m + 5 > n:
            break
        if median(cl[m : m + 5]) > band:
            # Refine: first index in the next 6 days with >= 4 of the
            # next 5 readings above the band.
            for j in range(m, n):
                if ct[j] > ct[m] + 6.0:
                    break
                if j + 5 > n:
                    break
                if sum(1 for x in cl[j : j + 5] if x > band) >= 4:
                    if j == 0:
                        return ct[j]
                    return 0.5 * (ct[j - 1] + ct[j])
            if m == 0:
                return ct[m]
            return 0.5 * (ct[m - 1] + ct[m])
    return None


def anchor_onset(ct, cl, pre_l, band, fe_t):
    """Fallback: first 7-day window whose median clears the baseline,
    then walk back to the last below-band reading."""
    thr = pre_l + 0.12
    for a in range(len(ct)):
        if ct[a] < fe_t - 28.0:
            continue
        i0 = a
        i1 = bisect.bisect_left(ct, ct[a] + 7.0, a)
        win = cl[i0:i1]
        if len(win) >= 3 and median(win) > thr:
            j = a
            while j > 0 and cl[j - 1] > band:
                j -= 1
            if j == 0:
                return ct[0]
            return 0.5 * (ct[j - 1] + ct[j])
    return fe_t


def rise_crossing(bins, t5, pre_l, width):
    """Bin-level model selection for a sustained rise.

    Fits a raw-linear rise and a log-linear rise to the post-onset bin
    levels. Returns (better_cross, later_cross): the better-fitting
    model's crossing (used to start the tight re-scan) and the later of
    the two crossings (the safer fallback when the re-scan finds
    nothing). Both are clamped to [t5 - 25, t5]; t5 if no model fits.
    """
    post = [(b["center"], b["level"]) for b in bins if b["center"] >= t5 - width]
    if len(post) < 3:
        return (t5, t5)
    xs = [c for c, _l in post]
    mx = sum(xs) / len(xs)
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0:
        return (t5, t5)
    pre_raw = math.exp(pre_l)
    best = None
    crosses = []
    # Model A: raw-linear level = a + b*t.
    raw = [math.exp(l) for _c, l in post]
    my = sum(raw) / len(raw)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, raw)) / den
    a = my - b * mx
    if b > 0:
        ok = True
        res = []
        for x, y in zip(xs, raw):
            pred = a + b * x
            if pred <= 0:
                ok = False
                break
            res.append(abs(math.log(y) - math.log(pred)))
        if ok:
            best = (sum(res) / len(res), (pre_raw - a) / b)
            crosses.append((pre_raw - a) / b)
    # Model B: log-linear ln level = a + b*t.
    lys = [l for _c, l in post]
    my2 = sum(lys) / len(lys)
    b2 = sum((x - mx) * (y - my2) for x, y in zip(xs, lys)) / den
    a2 = my2 - b2 * mx
    if b2 > 0:
        res2 = [abs(y - (a2 + b2 * x)) for x, y in zip(xs, lys)]
        m2 = sum(res2) / len(res2)
        crosses.append((pre_l - a2) / b2)
        if best is None or m2 < best[0]:
            best = (m2, (pre_l - a2) / b2)
    if best is None or not math.isfinite(best[1]):
        return (t5, t5)
    better = clamp(best[1], t5 - 25.0, t5)
    later = clamp(max(crosses), t5 - 25.0, t5) if crosses else better
    return (better, later)


def refine_rise_onset(ct, cl, bins, t5, pre_l, width):
    """Tight-band re-scan from the model crossing; only moves earlier.

    If the tight scan finds nothing before t5, fall back to the crossing
    itself (converted to a bracketing midpoint) when it is 1-15 days
    before t5; the crossing is the bin-level estimate and is the better
    guess for a slow rise whose readings are too mixed for the scan.
    """
    cross, later_cross = rise_crossing(bins, t5, pre_l, width)
    if cross >= t5 - 1.0:
        return t5
    tight = pre_l + 0.05
    for m in range(len(ct)):
        if ct[m] < cross or ct[m] > t5 + 2.0:
            continue
        if m + 5 > len(ct):
            break
        if sum(1 for x in cl[m : m + 5] if x > tight) < 4:
            continue
        i1 = bisect.bisect_left(ct, ct[m] + 10.0, m)
        win = cl[m:i1]
        if len(win) >= 3 and median(win) > pre_l + 0.10:
            if m == 0:
                return ct[m]
            cand = 0.5 * (ct[m - 1] + ct[m])
            if cand < t5:
                return cand
            break
    if later_cross >= t5 - 25.0:
        prev = [t for t in ct if t < later_cross]
        nxt = [t for t in ct if t >= later_cross]
        if prev and nxt:
            return 0.5 * (prev[-1] + nxt[0])
        return later_cross
    return t5


# ---------------------------------------------------------------- classify

def classify(ts, vs, debug=False):
    n = len(ts)
    if n < 4:
        return (INSUFFICIENT, None)
    pairs = sorted(zip(ts, vs))
    times = [p[0] for p in pairs]
    logs = [math.log(p[1]) for p in pairs]
    t0, t1 = times[0], times[-1]

    active, masked = split_floor(times, logs)
    active_times = [times[i] for i in range(n) if active[i]]
    if debug:
        print(f"  floor {n - len(active_times)} active {len(active_times)}")
    # Rules A / B on the active set (glitch timestamps count).
    if len(active_times) < 15:
        return (INSUFFICIENT, None)
    if active_times[-1] - active_times[0] < 14.0:
        return (INSUFFICIENT, None)

    keep = [active[i] and not masked[i] for i in range(n)]
    gl = glitch_mask(times, logs, keep)
    clean_idx = [i for i in range(n) if keep[i] and not gl[i]]
    ct = [times[i] for i in clean_idx]
    cl = [logs[i] for i in clean_idx]
    if debug:
        print(f"  glitch {sum(gl)} clean {len(ct)} span {ct[-1] - ct[0]:.1f}")
    if len(ct) < 15:
        return (INSUFFICIENT, None)

    span = ct[-1] - ct[0]
    width = clamp(span / 9.0, 7.0, 12.0)

    # ---- detection, with transient masking retries.
    masked_set = set()
    dep = None
    bins = []
    fe_t = None
    pre_l = None
    d_post = 0.0
    dep_start = None
    scan_from = None
    for _attempt in range(4):
        use_ct = [ct[i] for i in range(len(ct)) if i not in masked_set]
        use_cl = [cl[i] for i in range(len(ct)) if i not in masked_set]
        bins = make_bins(use_ct, use_cl, width)
        dep = detect_departure(bins)
        if dep is None:
            break
        j, b0, _d = dep
        dep_bin = bins[j]
        dep_start = dep_bin["start"]
        pre_levels = [b["level"] for b in bins if b["center"] < dep_bin["center"]]
        # Drop low outlier pre bins (a low operating block before the
        # departure must not drag the baseline down).
        if pre_levels:
            mx = max(pre_levels)
            kept = [x for x in pre_levels if x > mx - 0.30]
            pre_l = median(kept) if kept else median(pre_levels)
        else:
            pre_l = b0
        peak_l = max(b["level"] for b in bins)
        d_post = peak_l - pre_l
        # First elevated reading at/after one bin before the departure.
        fe_t = None
        for i in range(len(use_ct)):
            if use_ct[i] >= dep_start - width and use_cl[i] > b0 + 0.10:
                fe_t = use_ct[i]
                break
        if fe_t is None:
            fe_t = dep_bin["center"]
        if debug:
            print(
                f"  dep fe_t {fe_t:.2f} pre_L {math.exp(pre_l):.3g} "
                f"d_post {d_post:.3f}"
            )
        # Transient check: brief elevation that decays.
        floor_times = [times[i] for i in range(n) if not active[i]]
        prev_active = [a for a in active_times if a < fe_t]
        gap = fe_t - prev_active[-1] if prev_active else 0.0
        restart = False
        if prev_active:
            restart = gap > 4.0 or any(
                prev_active[-1] < f < fe_t for f in floor_times
            )
        elev = [
            (use_ct[i], use_cl[i])
            for i in range(len(use_ct))
            if fe_t <= use_ct[i] < fe_t + 7.0 and use_cl[i] > pre_l + 0.10
        ]
        elev_n = len(elev)
        elev_span = (max(t for t, _v in elev) - min(t for t, _v in elev)) if elev_n >= 2 else 0.0
        decay_vals = [use_cl[i] for i in range(len(use_ct)) if fe_t + 3.0 <= use_ct[i] < fe_t + 10.0]
        decay = quantile(decay_vals, 0.75) if decay_vals else None
        if debug:
            print(
                f"  restart {restart} gap {gap:.1f} decay "
                f"{'%.3g' % math.exp(decay) if decay is not None else None} "
                f"elev n/span {elev_n} {elev_span:.1f}"
            )
        transient = False
        if elev_n > 0 and decay is not None and decay - pre_l < 0.15:
            if restart and (elev_span < 2.0 or (elev_span < 3.0 and elev_n < 5)):
                transient = True
            elif not restart and elev_span < 1.5 and elev_n <= 3:
                transient = True
        if not transient:
            break
        if debug:
            print(f"  -> transient, masking {elev_n}")
        elev_times = set(t for t, _v in elev)
        new_mask = set(i for i in range(len(ct)) if ct[i] in elev_times)
        if not new_mask or new_mask <= masked_set:
            break
        masked_set |= new_mask
        dep = None
        fe_t = None

    if dep is None:
        found = spike_scan(ct, cl, active_times)
        if found is None:
            # Rule C tail: the last 2-5 clean readings are all clearly
            # elevated above the series level, with no restart context
            # just before them (a restart transient does not trigger C).
            if len(ct) >= 10:
                tail_bins = make_bins(ct, cl, width)
                l0 = median([b["level"] for b in tail_bins]) if tail_bins else median(cl)
                for k in range(5, 1, -1):
                    tail = cl[-k:]
                    if len(tail) < k:
                        continue
                    if all(v > l0 + 0.18 for v in tail):
                        first_t = ct[-k]
                        prev_act = [a for a in active_times if a < first_t]
                        gap = first_t - prev_act[-1] if prev_act else 0.0
                        floor_before = any(
                            prev_act[-1] < times[i] < first_t
                            for i in range(n)
                            if not active[i]
                        ) if prev_act else False
                        if gap <= 4.0 and not floor_before:
                            return (INSUFFICIENT, None)
            return (NO_CHANGE, None)
        fe_t, base = found
        pre_l = base
        d_post = 0.35
        dep_start = fe_t
        scan_from = fe_t - 2.0
        bins = make_bins(ct, cl, width)
        if debug:
            print(f"  spike-scan fe_t {fe_t:.2f} base {math.exp(base):.3g}")
    else:
        scan_from = dep_start - width

    # ---- onset.
    band_margin = clamp(0.4 * d_post, 0.08, 0.15)
    band = pre_l + band_margin
    onset = find_onset(ct, cl, band, scan_from, fe_t)
    if onset is None:
        onset = anchor_onset(ct, cl, pre_l, band, fe_t)
    onset = clamp(onset, t0, t1)
    if debug:
        print(f"  onset {onset:.4f}")

    # ---- classification from q85 segment levels.
    def q_range(a, b, q):
        vals = [cl[i] for i in range(len(ct)) if a <= ct[i] < b]
        return quantile(vals, q) if vals else None

    pre85 = q_range(onset - 28.0, onset, 0.85)
    if pre85 is None:
        pre_vals = [cl[i] for i in range(len(ct)) if ct[i] < onset]
        pre85 = quantile(pre_vals, 0.85) if pre_vals else pre_l
    early85 = q_range(onset + 3.0, onset + 21.0, 0.85)
    if early85 is None:
        early85 = q_range(onset, onset + 10.0, 0.85)
    if early85 is None:
        post5 = [cl[i] for i in range(len(ct)) if ct[i] >= onset][:5]
        early85 = quantile(post5, 0.85) if post5 else pre85
    late85 = q_range(max(onset + 10.0, t1 - 28.0), t1 + 1e-9, 0.85)
    if late85 is None:
        late85 = q_range(onset + 10.0, t1 + 1e-9, 0.85)
    if late85 is None:
        late85 = early85
    post_bins = [b for b in bins if b["center"] >= onset - width]
    peak85 = max([b["q85"] for b in post_bins]) if post_bins else max(early85, late85)
    d_early = early85 - pre85
    d_late = late85 - pre85
    d_peak = peak85 - pre85
    in30 = [(ct[i], cl[i]) for i in range(len(ct)) if onset <= ct[i] < onset + 30.0]
    elev_n = sum(1 for _t, v in in30 if v > pre85 + 0.10)
    above_late = [t for t, v in in30 if v > late85 + 0.15]
    peak_dur = (max(above_late) - min(above_late)) if len(above_late) >= 2 else 0.0
    slope = 0.0
    if len(post_bins) >= 3:
        sl = []
        for a in range(len(post_bins)):
            for b in range(a + 1, len(post_bins)):
                if post_bins[b]["center"] > post_bins[a]["center"]:
                    sl.append(
                        (post_bins[b]["level"] - post_bins[a]["level"])
                        / (post_bins[b]["center"] - post_bins[a]["center"])
                    )
        if sl:
            slope = median(sl)
    if debug:
        print(
            f"  d_early {d_early:.3f} d_late {d_late:.3f} d_peak {d_peak:.3f} "
            f"peak_dur {peak_dur:.1f} elev_n {elev_n} slope {slope:.4f}"
        )

    label = None
    if (
        peak85 - late85 > 0.30
        and d_late < 0.35
        and d_peak > 0.30
        and peak_dur >= 1.5
        and elev_n >= 3
    ):
        label = "spike_recovery"
    elif d_late - d_early > 0.15 and (slope > 0.005 or d_late - d_early > 0.30):
        label = "sustained_rise"
    elif d_peak < 0.15 and d_late < 0.12:
        label = NO_CHANGE
    elif d_early >= 0.12 or d_late >= 0.12:
        label = "step_stable"
    else:
        label = NO_CHANGE

    if label == "sustained_rise":
        onset = refine_rise_onset(ct, cl, bins, onset, pre_l, width)
        onset = clamp(onset, t0, t1)
        if debug:
            print(f"  onset(refined) {onset:.4f}")

    if label == NO_CHANGE:
        return (NO_CHANGE, None)

    # ---- confirmation and rule C.
    pre_act = [a for a in active_times if a < onset]
    post_act = [a for a in active_times if a >= onset]
    pre_n = len(pre_act)
    post_n = len(post_act)
    pre_span = (pre_act[-1] - pre_act[0]) if pre_n >= 2 else 0.0
    post_span = (post_act[-1] - post_act[0]) if post_n >= 2 else 0.0
    if debug:
        print(f"  label {label} pre {pre_n} {pre_span:.1f} post {post_n} {post_span:.1f}")
    if pre_n >= 6 and pre_span >= 10.0 and post_n >= 7 and post_span >= 14.0:
        return (label, round(onset, 4))
    tail = [ct[i] for i in range(len(ct)) if ct[i] >= onset and cl[i] > pre_l + 0.10]
    if 2 <= len(tail) <= 5 and active_times:
        last_pre = [a for a in active_times if a < tail[0]]
        if last_pre:
            mid = 0.5 * (last_pre[-1] + tail[0])
            if active_times[-1] - mid < 7.0:
                return (INSUFFICIENT, None)
    if pre_n < 6 or pre_span < 10.0:
        return (INSUFFICIENT, None)
    if post_n >= 6 and post_span >= 7.0:
        return (label, round(onset, 4))
    return (INSUFFICIENT, None)


# ---------------------------------------------------------------- I/O

def process_file(in_path, out_path):
    try:
        with open(in_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ts = data["timestamps"]
        vs = data["values"]
        label, onset = classify(ts, vs)
    except Exception:
        label, onset = INSUFFICIENT, None
    out = {"label": label, "onset_time": onset}
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, sort_keys=True) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[: -len(".in")]
        process_file(
            os.path.join(in_dir, name), os.path.join(out_dir, stem + ".out")
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
