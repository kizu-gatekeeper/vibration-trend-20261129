import bisect
import json
import math
import os
import statistics
import sys


def med(a):
    return statistics.median(a)


def pct(a, q):
    s = sorted(a)
    if not s:
        return 0.0
    i = q * (len(s) - 1)
    lo = int(i)
    hi = min(lo + 1, len(s) - 1)
    f = i - lo
    return s[lo] * (1 - f) + s[hi] * f


def classify(t, v, debug=False):
    n = len(t)
    y = [math.log10(x) for x in v]
    # --- active split: largest log-gap below the median, >= 0.40 dex.
    # A gap is a floor split only if the lower cluster is time-interleaved
    # with the upper cluster (floor readings recur among active ones) or the
    # lower cluster is far below the upper one (ratio < 0.22, e.g. a leading
    # floor block). A step's gap fails both (time-separated clusters, ratio
    # ~1/step); a spike's gap fails the ratio test (lower cluster is the
    # baseline itself). Try gaps largest-first; else no split.
    ys = sorted(y)
    m = med(y)
    cands = []
    for j in range(n - 1):
        g = ys[j + 1] - ys[j]
        if ys[j + 1] < m and g >= 0.40:
            cands.append((g, j))
    cands.sort(reverse=True)
    thr = None
    for g, j in cands:
        lo_t = [t[k] for k in range(n) if y[k] <= ys[j]]
        hi_t = [t[k] for k in range(n) if y[k] >= ys[j + 1]]
        overlap = min(max(lo_t), max(hi_t)) - max(min(lo_t), min(hi_t))
        ratio = (10 ** ys[j]) / (10 ** ys[j + 1])
        if overlap > 0 or ratio < 0.22:
            thr = ys[j + 1]
            break
    act = [(tj, yj) for tj, yj in zip(t, y) if thr is None or yj >= thr]
    ta = [a[0] for a in act]
    ya = [a[1] for a in act]
    na = len(ta)
    if debug:
        print(f"  active: n={na} span={ta[-1] - ta[0]:.1f} thr={thr}")
    if na < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    # --- deglitch (stats only): far from the median of 10 nearest
    # neighbours (5 each side). Steps/spikes survive: neighbours on one
    # side share the new level, so the median stays near the reading.
    keep = []
    for k in range(na):
        nb = [ya[j] for j in range(max(0, k - 5), min(na, k + 6)) if j != k]
        keep.append(abs(ya[k] - med(nb)) <= 0.6)
    tg = [a for a, k in zip(ta, keep) if k]
    yg = [a for a, k in zip(ya, keep) if k]
    ng = len(tg)
    if ng < 15:
        return "insufficient_data", None
    # --- smoothed series: s = trailing 7-median; u = centered 75th-pct
    # envelope (tracks the high operating level); ut = trailing envelope
    s = [med(yg[max(0, k - 6):k + 1]) for k in range(ng)]
    u = [pct(yg[max(0, k - 4):min(ng, k + 5)], 0.75) for k in range(ng)]
    ut = [pct(yg[max(0, k - 8):k + 1], 0.75) for k in range(ng)]
    # --- baseline anchor L0: the lower of the envelope's 20th percentile
    # over the whole series and its 75th percentile over the first readings.
    # Upward-only changes make the baseline the lowest sustained level; the
    # whole-series value is right when the change is late, the first-readings
    # value when it is early (a rise covering most of the series would push
    # the whole-series percentile up to mid-rise). The 75th pct of the first
    # readings resists low-operating-level dips; the min() resists a brief
    # early transient inflating that percentile.
    M0 = min(24, max(10, ng // 3))
    L0 = min(pct(u, 0.20), pct(u[:M0], 0.75))
    late = med(u[int(0.8 * ng):])
    peak = pct(u, 0.90)
    diffs = [abs(u[k + 1] - u[k]) for k in range(ng - 1)]
    sig_u = 1.4826 * med(diffs) if diffs else 0.0
    T = max(0.07, 5 * sig_u)
    tail3 = med(yg[-3:])
    if debug:
        print(f"  L0={10 ** L0:.3g} late={10 ** late:.3g} peak={10 ** peak:.3g} "
              f"late-L0={late - L0:.3f} peak-L0={peak - L0:.3f} T={T:.3f} "
              f"sig_u={sig_u:.4f} tail3-L0={tail3 - L0:.3f}")
    sustained = (late - L0) > T
    spiky = (peak - L0) > T
    tail_up = (tail3 - L0) > T and yg[-1] > L0 + T / 2 and yg[-2] > L0 + T / 2
    if not sustained and not spiky and not tail_up:
        return "no_change", None

    def pre_group_ok(k):
        # a confirmed onset needs >=6 readings strictly before it spanning
        # >=10d; tg is strictly increasing, so the pre group is indices < k
        return k >= 6 and (tg[k - 1] - tg[0]) >= 10.0

    def window_vals(series, tlo, thi):
        # values of `series` whose times lie in [tlo, thi] (bisect, O(log n))
        a = bisect.bisect_left(tg, tlo)
        b = bisect.bisect_right(tg, thi)
        return series[a:b]

    def level_jump(k):
        # A real departure moves the HIGH level (80th pct of the envelope);
        # a change in the mix of operating levels does not. Compare the
        # 15 days before vs 10 days after the candidate onset (a short
        # post window keeps the test local: it must not reach into a later
        # real departure and validate an early artefact)
        pre = window_vals(u, tg[k] - 15, tg[k] - 1e-9)
        post = window_vals(u, tg[k], tg[k] + 10)
        if len(pre) < 3 or len(post) < 3:
            return None
        return pct(post, 0.80) - pct(pre, 0.80)

    # --- rough onset: sustained scan. A real step/rise is still elevated
    # 4-14 days later (envelope median); a restart transient is not.
    # Stride the scan on dense series (a sustained departure persists, so
    # testing every reading is wasteful); the refinement steps search days
    # around the rough onset, so a coarse rough onset is enough.
    stride = max(1, ng // 2000)
    rough = None
    for k in range(0, ng, stride):
        if not pre_group_ok(k):
            continue
        if s[k] > L0 + T:
            nxt = s[k:k + 4]
            if len(nxt) < 2 or med(nxt) <= L0 + T / 2:
                continue
            win = window_vals(u, tg[k] + 4, tg[k] + 14)
            if len(win) < 2:
                win = window_vals(u, tg[k] + 2, tg[k] + 21)
            if len(win) >= 2 and med(win) > L0 + 0.85 * T:
                lj = level_jump(k)
                if lj is None or lj > 0.8 * T:
                    rough = k
                    break
    # --- spike scan (only if no sustained departure): a genuine spike is a
    # multi-reading, multi-day elevation WITH recovery afterwards.
    spike_rough = None
    if rough is None and spiky:
        mid_thr = L0 + 0.5 * (peak - L0)
        k = 0
        while k < ng:
            if not pre_group_ok(k):
                k += 1
                continue
            if s[k] > L0 + T:
                nxt = s[k:k + 4]
                if len(nxt) >= 2 and med(nxt) > L0 + T / 2:
                    j = k
                    while j < ng and s[j] > mid_thr:
                        j += 1
                    cnt = j - k
                    span = tg[j - 1] - tg[k] if cnt >= 2 else 0.0
                    after = [yg[q] for q in range(j, ng)]
                    rec = len(after) >= 3 and med(after[:6]) < mid_thr
                    lj = level_jump(k)
                    if cnt >= 6 and span >= 3.0 and rec and (lj is None or lj > 0.8 * T):
                        spike_rough = k
                        break
                    k = j if j > k else k + 1
                    continue
            k += 1
    if rough is None:
        rough = spike_rough
    if rough is None:
        # tail-only departure (rule C territory): onset at the start of the
        # trailing elevated stretch. A decaying stretch right after a long
        # gap is a restart transient, not a departure.
        j = ng - 1
        while j >= 0 and yg[j] > L0 + T:
            j -= 1
        tail_start = j + 1
        if tail_start < ng and ng - tail_start >= 2:
            gap_before = (tg[tail_start] - tg[tail_start - 1]) if tail_start > 0 else 0.0
            first2 = med(yg[tail_start:tail_start + 2])
            last2 = med(yg[-2:])
            decaying = gap_before > 3.0 and (first2 - last2) > 0.25
            if not decaying:
                rough = tail_start
    if rough is None:
        rough = ng - 1
    rough_t = tg[rough]
    if debug:
        print(f"  rough onset idx={rough} t={rough_t:.2f}")
    # pre-change level from readings well before rough onset (a window
    # ending 12d before it, so a slow rise cannot contaminate the estimate)
    pre_idx = [k for k in range(ng) if rough_t - 40 <= tg[k] <= rough_t - 12]
    if len(pre_idx) < 8:
        pre_idx = [k for k in range(ng) if tg[k] < rough_t - 2]
    if len(pre_idx) >= 8:
        L_pre = pct([u[k] for k in pre_idx[-20:]], 0.70)
    elif pre_idx:
        L_pre = pct([u[k] for k in pre_idx], 0.70)
    else:
        L_pre = L0
    post_y = [yg[k] for k in range(ng) if tg[k] >= rough_t]
    L_late = med(u[int(0.8 * ng):])
    L_peak = pct([u[k] for k in range(ng) if tg[k] >= rough_t - 2], 0.90) if post_y else peak
    if debug:
        print(f"  L_pre={10 ** L_pre:.3g} L_late={10 ** L_late:.3g} L_peak={10 ** L_peak:.3g}")
    # --- shape: spike needs a real drop from peak toward baseline
    is_spike = spike_rough is not None
    if (L_peak - L_pre) > T and (L_peak - L_late) > 0.12 \
            and (L_late - L_pre) < 0.5 * (L_peak - L_pre):
        is_spike = True
    # post thirds (envelope) for rise vs step
    t_end = tg[-1]
    t0 = rough_t
    span_post = t_end - t0
    if span_post > 0:
        b = []
        for q in range(3):
            seg = [u[k] for k in range(ng)
                   if t0 + q * span_post / 3 <= tg[k] < t0 + (q + 1) * span_post / 3]
            b.append(med(seg) if seg else None)
    else:
        b = [None, None, None]
    if debug:
        print(f"  thirds={['%.3g' % (10 ** x) if x is not None else None for x in b]} spike={is_spike}")
    # --- onset refinement
    onset = rough_t
    if is_spike:
        mid = L_pre + 0.5 * (L_peak - L_pre)
        for k in range(ng):
            if tg[k] >= rough_t - 2 and u[k] > mid:
                onset = tg[k]
                break
        label = "spike_recovery"
    else:
        # step-fit grid search (mean SSE in log space, prefix sums)
        cands = [tg[k] for k in range(ng) if abs(tg[k] - rough_t) <= 10]
        if not cands:
            cands = [rough_t]
        ps = [0.0]
        ps2 = [0.0]
        for val in yg:
            ps.append(ps[-1] + val)
            ps2.append(ps2[-1] + val * val)

        def sse_range(a, bb):
            cnt = bb - a
            if cnt <= 0:
                return 0.0
            ssum = ps[bb] - ps[a]
            ssq = ps2[bb] - ps2[a]
            return ssq - ssum * ssum / cnt

        best = None
        for c in cands:
            ia = bisect.bisect_left(tg, c - 25)
            ib = bisect.bisect_left(tg, c)
            ic = bisect.bisect_left(tg, c + 25)
            if ib - ia < 3 or ic - ib < 3:
                continue
            tot = sse_range(ia, ib) + sse_range(ib, ic)
            if best is None or tot < best[0]:
                best = (tot, c)
        if best is not None:
            onset = best[1]
        if b[1] is not None and b[2] is not None and (
                (b[2] - b[1]) > 0.08
                or ((b[2] - b[0]) > 0.06 and (b[2] - b[1]) > 0.03)):
            label = "sustained_rise"
        else:
            label = "step_stable"
        # for rise, prefer first sustained crossing of the TRAILING envelope
        # ut above L_pre+delta (no lookahead, so it fires at the departure,
        # not days early; tracks the high operating level)
        if label == "sustained_rise":
            pre_u = [u[k] for k in range(ng) if tg[k] < rough_t - 2]
            udiffs = [abs(pre_u[k + 1] - pre_u[k]) for k in range(len(pre_u) - 1)]
            sig_u_pre = 1.4826 * med(udiffs) if udiffs else 0.0
            delta = max(0.04, min(3 * sig_u_pre, 0.08))
            for k in range(ng):
                if tg[k] > rough_t - 15 and ut[k] > L_pre + delta:
                    nxt = ut[k:k + 4]
                    if len(nxt) >= 2 and med(nxt) > L_pre + delta:
                        onset = tg[k]
                        if debug:
                            print(f"  rise crossing at t={onset:.2f} delta={delta:.3f}")
                        break
    if debug:
        print(f"  -> {label} onset={onset}")
    # regime return: for a step, the post level may already have appeared
    # as a sustained earlier plateau (raw readings); then it is a return
    # to an earlier high regime, not a new change.
    if label == "step_stable":
        run = 0
        run_start = None
        for k in range(ng):
            if tg[k] >= rough_t:
                break
            if abs(yg[k] - L_late) < 0.05:
                if run == 0:
                    run_start = tg[k]
                run += 1
                if run >= 6 and tg[k] - run_start >= 5.0:
                    if debug:
                        print("  regime return -> no_change")
                    return "no_change", None
            else:
                run = 0
                run_start = None
    # --- drift check: a steady climb from the very start is drift, not a
    # departure. A genuine change has a flat baseline before its onset, so
    # compare the climb rate before the onset with the climb rate after
    # it: if the pre-onset rate already runs at most of the post-onset
    # rate and the pre-onset climb over the whole pre window exceeds the
    # detection threshold, the series never had a baseline to depart from.
    # Rates come from a least-squares fit over the raw log values
    # before and after the onset: the operating-level mix only pushes
    # readings up, and with the mix placed randomly in time it adds
    # variance but no slope bias, so the plain fit is the most efficient
    # rate estimate on a short pre window (bin medians and pairwise
    # slopes both proved too noisy there). No jump guard is needed: a
    # genuine step or rise has a flat baseline, so its pre-onset rate is
    # ~0 and the ratio test below already leaves it alone. The check also
    # requires the post-onset window to climb by more than the threshold:
    # a step's post window is a flat plateau, so a ratio of two near-zero
    # rates must not count as drift.
    if not is_spike:
        pre_pts = [(tg[k], yg[k]) for k in range(ng) if tg[k] < onset]
        post_pts = [(tg[k], yg[k]) for k in range(ng) if tg[k] >= onset]
        if len(pre_pts) >= 10 and len(post_pts) >= 7:
            pre_span = pre_pts[-1][0] - pre_pts[0][0]
            post_span = post_pts[-1][0] - post_pts[0][0]
            if pre_span >= 15:

                def _lsq_slope(pts):
                    n = len(pts)
                    mx = sum(p[0] for p in pts) / n
                    my = sum(p[1] for p in pts) / n
                    den = sum((p[0] - mx) ** 2 for p in pts)
                    if den <= 0:
                        return None
                    return sum((p[0] - mx) * (p[1] - my) for p in pts) / den

                pre_slope = _lsq_slope(pre_pts)
                post_slope = _lsq_slope(post_pts)
                if debug:
                    print(f"  drift check: pre_slope={pre_slope} "
                          f"post_slope={post_slope} pre_span={pre_span:.1f} "
                          f"post_span={post_span:.1f} T={T:.3f}")
                if pre_slope is not None and post_slope is not None \
                        and pre_slope > 0 and post_slope > 0 \
                        and pre_slope > 0.5 * post_slope \
                        and pre_slope * pre_span > T \
                        and post_slope * post_span > T:
                    if debug:
                        print(f"  drift: pre_slope={pre_slope:.4f} "
                              f"post_slope={post_slope:.4f} -> no_change")
                    return "no_change", None
    # --- confirmation counts (rules A/B/C)
    post = [k for k in range(ng) if tg[k] >= onset]
    pre = [k for k in range(ng) if tg[k] < onset]
    post_span = (ta[-1] - onset) if post else 0
    pre_span = (tg[pre[-1]] - tg[pre[0]]) if len(pre) >= 2 else 0
    if debug:
        print(f"  confirm: post_n={len(post)} post_span={post_span:.1f} pre_n={len(pre)} pre_span={pre_span:.1f}")
    if len(post) < 7 or post_span < 14 or len(pre) < 6 or pre_span < 10:
        return "insufficient_data", None
    return label, onset


# ---------------------------------------------------------------------------
# File interface (make.fun entry point)
# ---------------------------------------------------------------------------

def _solve_case(case):
    """Classify one parsed case dict; never raises (falls back safely)."""
    try:
        ts = case.get("timestamps")
        vs = case.get("values")
        if not isinstance(ts, list) or not isinstance(vs, list):
            raise ValueError("bad case")
        if len(ts) != len(vs) or len(ts) < 1:
            raise ValueError("bad case")
        # Defensive: keep only finite, positive readings, in time order.
        pairs = [(float(t), float(v)) for t, v in zip(ts, vs)
                 if isinstance(t, (int, float)) and isinstance(v, (int, float))
                 and math.isfinite(t) and math.isfinite(v) and v > 0]
        if len(pairs) < 4:
            return {"label": "insufficient_data", "onset_time": None}
        pairs.sort(key=lambda p: p[0])
        t_sorted = [p[0] for p in pairs]
        v_sorted = [p[1] for p in pairs]
        label, onset = classify(t_sorted, v_sorted)
        if label in ("sustained_rise", "step_stable", "spike_recovery"):
            if onset is None or not math.isfinite(onset):
                return {"label": "insufficient_data", "onset_time": None}
            # Onset must lie inside the inclusive input time range.
            onset = min(max(onset, t_sorted[0]), t_sorted[-1])
            return {"label": label, "onset_time": onset}
        return {"label": label, "onset_time": None}
    except Exception:
        return {"label": "insufficient_data", "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as fh:
                case = json.load(fh)
        except Exception:
            case = {}
        result = _solve_case(case)
        try:
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(result, separators=(",", ":")) + "\n")
        except OSError:
            pass


if __name__ == "__main__":
    main()
