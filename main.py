"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file in
MAKEFUN_INPUT_DIR and writes one JSON line {"label": ..., "onset_time": ...}
to the matching .out file in MAKEFUN_OUTPUT_DIR.

Method (all robust medians, no randomness, fully deterministic):
  1. Split off low inactive floor readings via the largest multiplicative gap
     in the sorted values (a floor is a tight low cluster far below the
     active level; a moderate gap only counts when the low values are
     interleaved in time with the active ones, so a plain step is not
     mistaken for a floor).
  2. Drop isolated single-point glitches (a reading far from both agreeing
     neighbours).
  3. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  4. Scan for the first sustained upward departure: the median of the next
     8 readings exceeds 1.15x the median of the previous 25, and the
     elevated episode lasts at least 6 readings over 2.5 days (a brief
     restart transient that decays back fails this).  A candidate is also
     rejected as a mere alternation between recurring operating levels
     when the level returns to the old baseline for a sustained stretch
     and then rises again.  Onset is the bracket around the first
     genuinely elevated reading.
  5. A departure only counts when confirmed (>=6 readings before it
     spanning >=10 days, >=7 at/after it spanning >=14 days).  Classify by
     comparing the pre level with the early-post level (measured 2-10 days
     after onset, so a finite ramp has finished) and the late-post median:
     recovery toward baseline -> spike_recovery, still rising ->
     sustained_rise, flat at the new level -> step_stable.
  6. With no confirmed change, rule C: a clear upward departure only at
     the very end with 2-5 elevated readings and under 7 days from its
     midpoint to the last reading is insufficient_data (guarded against
     restart transients and returns to an earlier high regime).
  7. Otherwise no_change.
"""
import json
import math
import os
import statistics


def med(xs):
    return statistics.median(xs)


def floor_split(ts, vs):
    """Return the floor threshold, or None when there is no floor cluster.

    The floor is the low cluster separated from the active values by the
    largest multiplicative gap in the sorted values.
    """
    n = len(vs)
    sv = sorted(vs)
    best_r, best_i = 1.0, -1
    for i in range(n - 1):
        if sv[i] <= 0:
            continue
        r = sv[i + 1] / sv[i]
        if r > best_r:
            best_r, best_i = r, i
    if best_i < 0 or best_r < 1.5:
        return None
    a, b = sv[best_i], sv[best_i + 1]
    k = best_i + 1
    if k > 0.75 * n:
        return None
    if a > 0.45 * sv[n // 2]:
        return None
    # Interleaving: how many separate time blocks hold below-gap readings.
    below = [v <= a for v in vs]
    runs = 0
    prev = False
    for flag in below:
        if flag and not prev:
            runs += 1
        prev = flag
    interleaved = runs >= 3
    if best_r >= 5.0 or interleaved:
        return (a + b) / 2.0
    return None


def glitch_flags(vs):
    """Mark isolated single-point outliers (both neighbours agree, the
    reading itself is far from both)."""
    n = len(vs)
    bad = [False] * n
    for i in range(1, n - 1):
        lo = min(vs[i - 1], vs[i + 1])
        hi = max(vs[i - 1], vs[i + 1])
        if hi <= 1.3 * lo:
            if vs[i] > 2.0 * hi or vs[i] < 0.5 * lo:
                bad[i] = True
    return bad


def window_med(ct, cv, t0, t1, fallback):
    """Median of readings with t in [t0, t1); fallback list when too few."""
    xs = [v for t, v in zip(ct, cv) if t0 <= t < t1]
    if len(xs) >= 4:
        return med(xs)
    return med(fallback) if fallback else None


def classify(ts, vs):
    thr = floor_split(ts, vs)
    act = [(t, v) for t, v in zip(ts, vs) if thr is None or v > thr]
    if not act:
        return "insufficient_data", None
    at = [p[0] for p in act]
    av = [p[1] for p in act]
    # Rule A / B (glitches count as active readings and timestamps).
    if len(act) < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    bad = glitch_flags(av)
    ct = [t for t, g in zip(at, bad) if not g]
    cv = [v for v, g in zip(av, bad) if not g]
    n = len(ct)
    if n < 15:
        return "insufficient_data", None

    # --- first sustained upward departure --------------------------------
    onset_idx = None
    base = None
    for i in range(6, n):
        # at least 6 active readings strictly before, spanning >= 10 days
        if ct[i] - ct[0] < 10.0:
            continue
        pre = cv[max(0, i - 25):i]
        if len(pre) < 6:
            continue
        b = med(pre)
        if b <= 0:
            continue
        nxt = cv[i:i + 8]
        if len(nxt) < 5:
            continue
        if med(nxt) <= 1.15 * b:
            continue
        if sum(1 for x in nxt if x > 1.10 * b) < 6:
            continue
        # persistence: elevated episode (>=6 readings, >=2.5 days),
        # allowing one consecutive dip below the line.
        ep = []
        dips = 0
        for j in range(i, n):
            if cv[j] > 1.10 * b:
                ep.append(j)
                dips = 0
            else:
                dips += 1
                if dips >= 2:
                    break
        if len(ep) < 6 or ct[ep[-1]] - ct[ep[0]] < 2.5:
            continue
        # restart transient guard: the episode decays most of the way back
        # to baseline within itself, stays short, and the readings right
        # after it are back at baseline.
        pk = med(cv[ep[0]:ep[0] + 3])
        tl = med(cv[ep[-3]:])
        if (tl - b) < 0.5 * (pk - b) and ct[ep[-1]] - ct[ep[0]] < 6.0:
            after = [cv[j] for j in range(ep[-1] + 1, min(n, ep[-1] + 6))
                     if ct[j] - ct[ep[-1]] <= 3.0]
            if after and med(after) < 1.15 * b:
                continue
        # alternation guard: the level returns to the old baseline for a
        # sustained stretch and then rises again -> recurring operating
        # levels, not a change.  A spike returns and stays down, so it is
        # kept.
        if ep[-1] + 1 < n:
            e_t = ct[ep[-1]]
            ret = window_med(ct, cv, e_t, e_t + 10.0,
                             cv[ep[-1] + 1:ep[-1] + 5])
            if ret is not None and ret <= 1.15 * b:
                later = window_med(ct, cv, e_t + 10.0, e_t + 24.0,
                                   cv[ep[-1] + 5:ep[-1] + 15])
                if later is not None and later > 1.25 * ret:
                    continue
        onset_idx = i
        base = b
        break
    if onset_idx is not None:
        # onset: first genuinely elevated reading at/after the candidate
        k = onset_idx
        while k < n:
            if cv[k] > 1.15 * base and med(cv[k:k + 5]) > 1.15 * base:
                break
            k += 1
        if k >= n:
            k = onset_idx
        o_time = (ct[k - 1] + ct[k]) / 2.0 if k > 0 else ct[k]
        # confirmation: >=7 readings at/after onset spanning >=14 days
        post_idx = [j for j in range(n) if ct[j] >= ct[k]]
        if len(post_idx) >= 7 and ct[post_idx[-1]] - ct[post_idx[0]] >= 14.0:
            pre_med = base
            post = cv[k:]
            early = window_med(ct, cv, o_time + 2.0, o_time + 10.0,
                               post[5:15] or post[:10])
            late = med(post[-10:])
            if early is None:
                early = med(post[:10])
            er = early / pre_med
            lr = late / pre_med
            if er >= 1.3 and late < early and (
                    (lr > 1.0 and math.log(lr) <= 0.6 * math.log(er))
                    or lr <= 1.25):
                return "spike_recovery", round(o_time, 4)
            if late >= 1.25 * early:
                return "sustained_rise", round(o_time, 4)
            if lr >= 1.2:
                return "step_stable", round(o_time, 4)
            if late < 0.85 * early and lr <= 1.35:
                return "spike_recovery", round(o_time, 4)
            # a confirmed departure that fits no change shape: treat the
            # late level as the new level when it is clearly above baseline
            if lr >= 1.15:
                return "step_stable", round(o_time, 4)
            return "no_change", None
    # --- rule C: clear upward departure only at the very end -------------
    split = int(0.6 * n)
    b0 = med(cv[:split]) if split >= 6 else med(cv)
    if b0 > 0:
        # trailing run of elevated readings (de-glitched)
        j = n - 1
        while j >= 0 and cv[j] > 1.2 * b0:
            j -= 1
        tail = n - 1 - j
        if 2 <= tail <= 5:
            first_el = j + 1
            # guards: restart transient / return to an earlier high regime
            gap_before = ct[first_el] - ct[first_el - 1] if first_el > 0 else 0.0
            floor_before = thr is not None and first_el > 0 and any(
                v <= thr for t, v in zip(ts, vs)
                if ct[first_el - 1] - 3.0 <= t < ct[first_el])
            earlier_high = max(med(cv[k:k + 5]) for k in range(0, max(1, first_el - 4)))
            tail_med = med(cv[first_el:])
            if gap_before <= 7.0 and not floor_before and tail_med > 1.2 * earlier_high:
                mid = (ct[first_el - 1] + ct[first_el]) / 2.0 if first_el > 0 else ct[0]
                if at[-1] - mid < 7.0:
                    return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
