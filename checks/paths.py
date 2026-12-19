"""Short finite histories for the two changes of law. Exact rational arithmetic."""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations

Z = F(0)
O = F(1)


def need(truth, msg):
    if not truth:
        raise ArithmeticError(msg)


def mass(values):
    return sum(values, Z)


def events(live, weights, rows, flip):
    loads = {v: mass(w for w, f in zip(weights, rows) if v in f) for v in live}
    probs = [w/max(loads[v] for v in f) if w else Z for w, f in zip(weights, rows)]
    acts = [(f, p, i) for i, (f, p) in enumerate(zip(rows, probs)) if p]
    for v in sorted(live):
        slack = O-mass(p for f, p, _ in acts if v in f)
        need(slack >= 0, "negative rate")
        if slack:
            acts.append((frozenset([v]), slack, -1))
    if flip == "discard":
        acts = [a for a in acts if a[-1] != -1]
    st = {v: mass(p for f, p, _ in acts if v in f) for v in live}
    need(all(p == 1 for p in st.values()), "vertex rate")
    return acts, loads


def histories(raw, k, depth, flip=None):
    rows = tuple(frozenset(f) for f, _ in raw)
    y = tuple(F(x) for _, x in raw)
    vertices = frozenset().union(*rows)
    h = F(1, max(k, len(vertices))+3)
    r = (O-k*h)/(O-h)
    delta = O-r
    events0 = rows+tuple(frozenset([v]) for v in vertices)
    ell = {v: mass(w for f, w in zip(rows, y) if v in f) for v in vertices}
    need(all(0 < x <= 1 for x in ell.values()), "infeasible")
    need(all(0 < len(e) <= k for e in rows), "rank")
    B = {v: max((mass(w for f, w in zip(rows, y) if v in f and f & g)
                for g in events0 if v not in g), default=Z) for v in vertices}
    if flip == "jump":
        B = {v: Z for v in vertices}
    b, D = {}, {}
    for v in vertices:
        codeg = {u: mass(w for f, w in zip(rows, y) if v in f and u in f)
                 for u in vertices if u != v}
        D[v] = mass(t*t for t in codeg.values())
        b[v] = max((sum(codeg[u] > 0 for u in g)
                    for g in events0 if v not in g), default=0)

    counts = Counter()
    inds = range(len(rows))
    table = {i: {v: O for v in f} for i, f in enumerate(rows)}
    # history probability, stepwise edge-conditioned probabilities,
    # live vertices, weights, comparison processes
    layer = [(O, [O for _ in rows], vertices, y, table)]
    for j in range(depth+1):
        s = r**j
        need(mass(p for p, *_ in layer) == O, "path probability")
        for i in inds:
            need(mass(item[1][i] for item in layer) == O, "edge law")
            e = rows[i]
            B0 = max(B[v] for v in e)
            t = (B0+2*delta)*(1/s-1)/r
            mu = B0+(1-B0)*s
            for v in e:
                avg = sq = Z
                for _, q, _, _, aux in layer:
                    if q[i]:
                        x = aux[i][v]
                        avg += q[i]*x
                        sq += q[i]*(x-mu)**2
                need(avg == mu, "comparison mean")
                need(sq <= s*s*((1-B0)*t+t*t/8), "comparison variance")
            for v, u in combinations(sorted(e), 2):
                cv = mass(q[i]*(aux[i][v]-mu)*(aux[i][u]-mu)
                          for _, q, _, _, aux in layer if q[i])
                need(cv >= -delta, "comparison covariance")
        for v in vertices:
            prob = avg = sq = Z
            for p, _, live, ws, _ in layer:
                if v in live:
                    x = mass(w for f, w in zip(rows, ws) if v in f)
                    prob += p
                    avg += p*x
                    sq += p*(x-ell[v])**2
            need(prob == (1-h)**j, "vertex law")
            need(avg == prob*ell[v], "vertex mean")
            need(sq <= prob*b[v]*D[v]*(1/s-1)/((k-1)*r), "vertex variance")
        new = []
        for prob, q, live, weights, aux in layer:
            counts["states"] += 1
            acts, loads = events(live, weights, rows, flip)
            for i, (f, w) in enumerate(zip(rows, weights)):
                need(0 <= s*w <= y[i], "deterministic cap")
                need(prob*w == q[i]*(1-h)**j*y[i], "path tilt")
                need(bool(w) == (f <= live), "live support")
            if j == depth:
                continue
            live_i = [i for i in inds if weights[i]]
            d = {i: mass(p for g, p, _ in acts if g & rows[i]) for i in live_i}
            rr = {i: (1-h*d[i])/(1-h) for i in live_i}
            need(all(r <= x <= 1 for x in rr.values()), "relative survival")
            if flip == "denominator":
                rr = {i: (1-h*d[i]) for i in live_i}
            choices = [(g, h*p, tag) for g, p, tag in acts]
            choices.append((frozenset(), O-mass(p for _, p, _ in choices), -2))
            profits = tuple(F((i*3+j)%7) for i in inds)
            for t in (O, F(11, 10), F(3, 2)):
                lhs = t*mass(profits[tag]*p for _, p, tag in acts if tag >= 0)
                rhs = mass(profits[i]*weights[i] for i in live_i)
                rhs -= mass(max((profits[i] for i in live_i if v in rows[i]), default=Z)
                            *max(loads[v]-t, Z) for v in live)
                need(lhs >= rhs, "excess charge")
            successors = []
            for g, p, tag in choices:
                keep = [i for i in live_i if not rows[i] & g]
                weights1 = tuple((w if tag == -2 and flip == "null" else w/rr[i])
                                 if i in keep else Z for i, w in enumerate(weights))
                q1 = [q[i]*p/(1-h*d[i]) if i in keep else Z for i in inds]
                if flip == "tilt":
                    q1 = [q[i]*p if i in keep else Z for i in inds]
                aux1 = {i: {} for i in keep}
                successors.append((g, p, weights1, aux1))
                new.append((prob*p, q1, live-g, weights1, aux1))
                counts["transitions"] += 1
            for i in live_i:
                e = rows[i]
                B0 = max(B[v] for v in e)
                for v in e:
                    # Each incident edge is a martingale under the single-vertex law.
                    nxt = mass(p*ws[i] for g, p, ws, _ in successors if v not in g)
                    need(nxt == (1-h)*weights[i], "martingale")
                    Y = aux[i][v]
                    Z0 = s*loads[v]
                    need(Z0 <= Y <= 1, "domination")
                    losses = []
                    for g, p, ws, ax in successors:
                        if e & g:
                            continue
                        x = s*r*mass(ws[z] for z in live_i if v in rows[z])
                        loss = Z0-x
                        need(0 <= loss <= B0+delta, "jump")
                        losses.append((p/(1-h*d[i]), loss, ax))
                    loss_avg = mass(p*x for p, x, _ in losses)
                    need(Z0-loss_avg <= r*Z0+delta*B0, "drift")
                    goal = delta*(Y-B0)
                    diff = Y-Z0
                    theta = max(Z, goal-diff)/loss_avg if loss_avg else Z
                    need(Z <= theta <= O, "interpolation")
                    for _, loss, ax in losses:
                        drop = goal if Y <= B0 else min(goal, diff)+theta*loss
                        ax[i][v] = Y-drop
                        counts["compared"] += 1
        layer = new
    return counts


CASES = (
    ([(("a",), "1")], 2, 4),
    ([(("a",), "1/3"), (("a",), "2/3"), (("b",), "1/6")], 2, 3),
    ([(("a", "b"), "1/4"), (("a", "c"), "1/3"),
      (("b", "c"), "1/2"), (("a", "b"), "1/4")], 2, 3),
    ([(("a", "b", "c"), "1/5"), (("a", "b"), "2/5"),
      (("b", "d", "e"), "1/3"), (("e",), "1/2"),
      (("a", "c", "d"), "1/4")], 3, 3),
    ([(tuple(c), "1/3") for c in combinations("abcd", 3)], 3, 3),
    ([(tuple(c), "1/4") for c in combinations("abcde", 4)], 4, 3),
    ([(tuple(combinations(c, 3)), "1/2") for c in combinations("abcde", 4)], 4, 2),
    ([(("a", "b"), "1/9"), (("c", "d", "e"), "1/7"),
      (("b", "c"), "1/6"), (("a", "e"), "1/3")], 4, 3),
)


def verify():
    counts = Counter()
    for example in CASES:
        counts.update(histories(*example))
    print("Exact short histories:", len(CASES), "inputs,", sorted(counts.items()))
    failed = []
    for mode in ("discard", "denominator", "null", "tilt", "jump"):
        try:
            histories(*CASES[3], mode)
        except ArithmeticError as err:
            failed.append((mode, str(err)))
        else:
            raise RuntimeError(f"surviving alteration {mode}")
    print("Rejected process alterations:", failed)
