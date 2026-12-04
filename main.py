import json, math, os
\
\
def med(a):
    s = sorted(a)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])
def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return {"label": "insufficient_data", "onset_time": None}
    lv = [math.log(v) for v in vs]
    \
    order = sorted(range(n), key=lambda i: lv[i])
    slv = [lv[i] for i in order]
    pref = [0.0]
    for v in slv:
        pref.append(pref[-1] + v)
    tot = pref[n]
    cands = []
    for k in range(2, n - 1):
        m1 = pref[k] / k
        m2 = (tot - pref[k]) / (n - k)
        cands.append((k * (n - k) / n * (m1 - m2) ** 2, k))
    cands.sort(reverse=True)
    floor = [False] * n
    for _, k in cands:
        if n - k < 4:
            continue
        if slv[k] - slv[k - 1] < 0.35:
            continue
        lvals = slv[:k]
        if lvals[(3 * k) // 4] - lvals[k // 4] > 1.3:
            continue
        jump = med(slv[k:]) - med(lvals)
        low_med_raw = math.exp(med(lvals))
        lt = sorted(ts[j] for j in order[:k])
        ht = sorted(ts[j] for j in order[k:])
        \
\
        is_prefix = lt[int(0.85 * (len(lt) - 1))] < ht[int(0.15 * (len(ht) - 1))]
        if is_prefix:
            if jump < math.log(10) and low_med_raw >= 0.2:
                continue
        else:
            if jump < 1.5 and low_med_raw >= 0.2:
                continue
            if max(ht) - min(ht) < 10 and jump < 1.5:
                continue
        for j in order[:k]:
            floor[j] = True
        break
    ta = [ts[i] for i in range(n) if not floor[i]]
    la = [lv[i] for i in range(n) if not floor[i]]
    m = len(ta)
    if m < 15 or (m >= 2 and ta[-1] - ta[0] < 14):
        return {"label": "insufficient_data", "onset_time": None}
    diffs = sorted(abs(la[i + 1] - la[i]) for i in range(m - 1))
    sig = max(diffs[len(diffs) // 2] / 0.954, 0.01) if diffs else 0.05
    \
    step = 1 if m <= 400 else (m + 399) // 400
    idxs = list(range(0, m, step))
    if idxs[-1] != m - 1:
        idxs.append(m - 1)
    sta = [ta[i] for i in idxs]
    sla = [la[i] for i in idxs]
    cands2 = _search_all(sta, sla)
    if step > 1 and m <= 1000 and cands2:
        bk = idxs[cands2[0][1]]
        for k in range(max(6, bk - 2 * step), min(m - 6, bk + 2 * step) + 1):
            r = _eval_k(ta, la, k)
            if r is not None:
                cands2.append(r)
    if cands2:
        min_loss = min(r[0] for r in cands2)
        loss0 = sum(abs(v - med(la)) for v in la) / m
        \
\
\
\
        scored = []
        for (loss, k, kind) in cands2:
            if loss > 1.20 * min_loss:
                continue
            pre_med = med(la[:k])
            s = [med(la[max(0, i - 1):min(m, i + 2)]) for i in range(k, m)]
            peak = max(s) if s else pre_med
            shift = peak - pre_med
            z = shift / (sig * math.sqrt(1.0 / k + 1.0 / (m - k))) if sig > 0 else 0.0
            impr = (loss0 - loss / m) / loss0 if loss0 > 0 else 0.0
            if (impr > 0.20 and shift > 0.10 and z > 4) or (shift > max(6 * sig, 0.30) and z > 6):
                scored.append((shift, loss, k, kind))
        if scored:
            max_shift = max(r[0] for r in scored)
            scored.sort(key=lambda r: (0 if r[0] >= 0.9 * max_shift else 1, r[1], r[2]))
        for (shift, bloss, bk, bkind) in scored[:6]:
            pre_med = med(la[:bk])
            if bkind == 1:
                onset = _rise_onset(ta, la, sig, bk)
            else:
                onset = 0.5 * (ta[bk - 1] + ta[bk])
            res = _finish(ta, la, sig, pre_med, onset, bk)
            if res is not None:
                return res
    return _tail_check(ta, la, sig)
def _eval_k(ta, la, k):
    m = len(ta)
    if k < 6 or m - k < 6:
        return None
    pre = la[:k]
    post = la[k:]
    pre_med = med(pre)
    pre_loss = sum(abs(v - pre_med) for v in pre)
    post_med = med(post)
    loss_ff = pre_loss + sum(abs(v - post_med) for v in post)
    best = (loss_ff, k, 0)
    post_start = med(post[:5])
    end_med = med(post[-min(10, len(post)):])
    span = ta[-1] - ta[k]
    if span > 0:
        slope = (end_med - post_start) / span
        if slope > 0:
            line_loss = sum(abs(v - (post_start + slope * (t - ta[k]))) for v, t in zip(post, ta[k:]))
            loss_fl = pre_loss + line_loss
            if loss_fl < best[0]:
                best = (loss_fl, k, 1)
    return best
def _search_all(ta, la):
    m = len(ta)
    out = []
    for k in range(6, m - 5):
        if m - k < 6:
            break
        r = _eval_k(ta, la, k)
        if r is not None:
            out.append(r)
    return out
def _rise_onset(ta, la, sig, bk):
    \
\
\
\
    import statistics
    m = len(ta)
    W = min(21, max(7, m // 3))
    lag = min(10, max(3, m // 8))
    s = [med(la[max(0, i - W // 2):min(m, i + W // 2 + 1)]) for i in range(m)]
    pre = med(s[:15]) if m >= 15 else med(s)
    _clean = [x for x in s[:15] if x > pre - 0.5] if m >= 15 else list(s)
    mad = statistics.median([abs(x - pre) for x in _clean]) if len(_clean) >= 8 else 0.05
    thr = pre + max(4 * mad, 0.12)
    ci = None
    for i in range(m):
        if s[i] > thr:
            \
\
            j = i + lag
            if j < m:
                if s[j] > thr and s[j] > s[i]:
                    ci = i
                    break
            else:
                if s[-1] > thr:
                    ci = i
                    break
    if ci is not None and bk - 20 <= ci <= bk + 35:
        if ci > 0 and ta[ci] - ta[ci - 1] > 7:
            return ta[ci - 1]
        return 0.5 * (ta[ci - 1] + ta[ci]) if ci > 0 else ta[0]
    thr2 = pre + max(2.5 * mad, 0.10)
    s2 = [med(la[max(0, i - 3):min(m, i + 4)]) for i in range(m)]
    i = bk
    while i > 0 and s2[i - 1] > thr2:
        i -= 1
    if i == 0:
        return ta[0]
    return 0.5 * (ta[i - 1] + ta[i])
def _finish(ta, la, sig, pre_med, onset, bk):
    m = len(ta)
    onset = min(max(onset, ta[0]), ta[-1])
    pre_idx = [i for i in range(m) if ta[i] < onset]
    post_idx = [i for i in range(m) if ta[i] >= onset]
    if len(pre_idx) < 6 or len(post_idx) < 7:
        return None
    if ta[pre_idx[-1]] - ta[pre_idx[0]] < 10:
        return None
    if ta[post_idx[-1]] - ta[post_idx[0]] < 14:
        return None
    post = [la[i] for i in post_idx]
    \
\
    if len(post) > 5:
        thr_e = pre_med + max(2 * sig, 0.10)
        n_elev = sum(1 for v in post[:-5] if v > thr_e)
        if n_elev < 2 and med(post[:-5]) - pre_med < max(2 * sig, 0.10):
            return None
    pt = [ta[i] for i in post_idx]
    k = len(post)
    third = max(1, k // 3)
    late = med(post[-third:])
    s = []
    for i in post_idx:
        lo = max(0, i - 1)
        hi = min(m, i + 2)
        s.append(med(la[lo:hi]))
    peak = max(s) if s else late
    tail_med = med(post[-min(5, k):])
    if peak - pre_med > max(3 * sig, 0.15) and peak - late > 0.5 * (peak - pre_med) and tail_med - pre_med < max(3 * sig, 0.20):
        \
\
\
        thr = pre_med + 0.3 * (peak - pre_med)
        \
        p = s.index(peak) if peak in s else len(s) - 1
        while p > 0 and s[p - 1] > thr:
            p -= 1
        j = post_idx[p]
        onset = 0.5 * (ta[j - 1] + ta[j]) if j > 0 else ta[0]
        return {"label": "spike_recovery", "onset_time": round(onset, 4)}
    pmed = med(post)
    flat_loss = sum(abs(v - pmed) for v in post)
    rising = False
    if pt[-1] > pt[0] and k >= 7:
        ps = med(post[:5])
        pe = med(post[-min(10, k):])
        sl = (pe - ps) / (pt[-1] - pt[0])
        if sl > 0:
            line_loss = sum(abs(v - (ps + sl * (t - pt[0]))) for v, t in zip(post, pt))
            if line_loss < 0.90 * flat_loss or sl * (pt[-1] - pt[0]) > max(4 * sig, 0.25):
                rising = True
    if rising:
        return {"label": "sustained_rise", "onset_time": round(onset, 4)}
    return {"label": "step_stable", "onset_time": round(onset, 4)}
def _unconfirmed(ta, la, pre_med, sig, onset, pre_idx, post_idx):
    if len(post_idx) <= 1:
        return {"label": "no_change", "onset_time": None}
    if 2 <= len(post_idx) <= 5 and post_idx:
        t_last_pre = ta[pre_idx[-1]] if pre_idx else ta[0]
        t_first_tail = ta[post_idx[0]]
        if ta[-1] - 0.5 * (t_last_pre + t_first_tail) < 7:
            return {"label": "insufficient_data", "onset_time": None}
    return {"label": "no_change", "onset_time": None}
def _tail_check(ta, la, sig):
    m = len(ta)
    for tlen in range(2, 6):
        if m - tlen < 10:
            continue
        tail = la[m - tlen:]
        before = la[m - tlen - 10:m - tlen] or la[:m - tlen]
        early = la[:10]
        if med(tail) - med(before) > max(4 * sig, 0.25) and abs(med(tail) - med(early)) > max(2 * sig, 0.10):
            if tail[-1] > med(before) + max(2 * sig, 0.10):
                t_last_pre = ta[m - tlen - 1]
                t_first_tail = ta[m - tlen]
                if ta[-1] - 0.5 * (t_last_pre + t_first_tail) < 7:
                    return {"label": "insufficient_data", "onset_time": None}
    return {"label": "no_change", "onset_time": None}
def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out, exist_ok=True)
    for f in sorted(os.listdir(inp)):
        if not f.endswith(".in"):
            continue
        with open(os.path.join(inp, f)) as fh:
            d = json.load(fh)
        r = classify(d["timestamps"], d["values"])
        with open(os.path.join(out, f[:-3] + ".out"), "w") as fh:
            fh.write(json.dumps(r) + "\n")
if __name__ == "__main__":
    main()
