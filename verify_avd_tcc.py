#!/usr/bin/env python3
"""Exact certificates and finite replays for paper/avd_total_every_degree.tex."""

import os

os.environ["OMP_NUM_THREADS"] = "1"

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from random import Random


def edge(u, v):
    return (u, v) if u < v else (v, u)


def neighbors(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        assert 0 <= u < v < n
        adj[u].add(v)
        adj[v].add(u)
    return adj


def inspect(labels, colors, K):
    palettes = [{f} for f in labels]
    assert all(0 <= f < K for f in labels)
    for (u, v), c in colors.items():
        assert 0 <= u < v < len(labels) and labels[u] != labels[v] and 0 <= c < K
        assert c not in palettes[u] and c not in palettes[v]
        palettes[u].add(c)
        palettes[v].add(c)
    return {e for e in colors if palettes[e[0]] == palettes[e[1]]}


def cleanup(labels, colors, K):
    f = labels.copy()
    adj = neighbors(len(f), colors)
    used = [{colors[edge(v, w)] for w in row} for v, row in enumerate(adj)]
    for v, row in enumerate(adj):
        if 2 * len(row) >= K:
            continue
        for c in range(K):
            if c in used[v] or any(f[w] == c for w in row):
                continue
            if all(used[v] | {c} != used[w] | {f[w]} for w in row):
                f[v] = c
                break
        else:
            raise AssertionError("cleanup count")
    assert not inspect(f, colors, K)
    return f


# Each profile starts at degree a+16 and is independent of the optional bridge.
# mode, number of draws, 100*y, slope numerator (denominator 4).
PROFILES = {
    6: [
        (0, "S", 4, 129, 2),
        (38, "S", 3, 177, 4),
        (46, "S", 3, 159, 4),
        (66, "S", 3, 141, 2),
        (106, "S", 3, 126, 2),
        (160, "O", 3, 132, 1),
    ],
    5: [
        (0, "S", 4, 135, 2),
        (35, "S", 4, 120, 2),
        (39, "S", 3, 168, 4),
        (53, "S", 3, 153, 2),
        (77, "S", 3, 132, 2),
        (129, "O", 3, 132, 1),
    ],
    4: [
        (0, "S", 4, 135, 2),
        (34, "S", 4, 120, 2),
        (36, "O", 4, 135, 0),
        (40, "S", 3, 165, 4),
        (52, "S", 3, 153, 2),
        (72, "S", 3, 135, 2),
        (114, "S", 3, 123, 2),
        (152, "O", 3, 129, 1),
    ],
}


def load_ratio(D, q, rate):
    if D <= q:
        return F(0)
    # f(r+1)/f(r) is nondecreasing. r=0 is a legitimate reset of u alone.
    value = F(1)
    for j in range(q):
        step = rate * (D - 1 - j) / (q - j)
        if step >= 1:
            break
        value *= step
    return value


def finite_ratio(d, a, mode, t, Y, slope):
    c = a + 16
    h = (d + c + 1) // 2
    q = 16 - t
    assert 4 * t <= 16 and h >= t and 0 <= slope <= (4 if mode == "S" else 2)
    y = F(Y, 100)

    def tilt(i):
        return y * (1 + F(slope * (i - h), 4 * h))

    def remote(j):
        if mode == "S":
            return (j - 1) * tilt(j) / comb(j, t)
        return (j - 1) * factorial(t) * (tilt(j) / j) ** t

    def base(i):
        if mode == "S":
            return 1 / tilt(i) + F(i, comb(i, t))
        return 1 / tilt(i) + F(t - 1, i) + factorial(t) * (tilt(i) / i) ** (t - 1)

    breaks = sorted({h + j * (d - h) // 8 for j in range(9)})
    spans = list(zip(breaks, breaks[1:])) or [(h, h)]
    upper = [(remote(lo), (t if mode == "S" else 1) * load_ratio(hi, q, t * y / h)) for lo, hi in spans]
    return max(base(i) + max(i * rem + load for rem, load in upper) for i in (h, d))


# q, simultaneous list size, 100*y, number of additional owners erased.
BANK = [
    (13, 1, 132, 8),
    (12, 1, 130, 7),
    (11, 1, 127, 6),
    (10, 1, 123, 6),
    (9, 2, 118, 9),
    (8, 3, 111, 11),
    (7, 7, 108, 19),
    (6, 20, 106, 36),
    (5, 105, 103, 93),
]


def bank_threshold(q, k, Y, r):
    y = F(Y, 100)
    leading = 1 / y + k * (4 * k * y) ** r / prod(range(q * k - r + 1, q * k + 1))
    error = 1024 * k**4 * y**3 + 192 * k**3 * y**2
    assert leading < 1 and q + 2 >= 6 and r <= q * k
    root = error / (1 - leading)
    n = root.numerator // root.denominator + 1
    assert leading + error / n < 1 <= leading + error / (n - 1)
    assert n // 8 >= k and (n + 1) // 2 > q * k and comb(n // 8, k) > y > 1
    return n


def certificates():
    # log(128) < 7*(7/10), with the last bound certified by sparse_certificate.
    d0 = 128
    log_upper = 7 * F(7, 10)
    assert 8 * log_upper < d0 and 6 * (d0**2 + 1) < d0**4
    assert F(1, 4) <= F(d0, 32) / log_upper
    for a in (6, 5, 4):
        c = a + 16
        start = (3 * c - 8) // 2 + 1
        assert 5 * (start - 1) + 8 <= 3 * ((start - 1) + c) and 5 * start + 8 > 3 * (start + c)
        worst = (F(0), 0)
        for d in range(c, 2000):
            _, mode, t, Y, slope = next(row for row in reversed(PROFILES[a]) if row[0] <= d)
            v = finite_ratio(d, a, mode, t, Y, slope)
            assert v < 1, (d, a, v)
            worst = max(worst, (v, d))
        print(f"seed +{a}, degrees {c}..1999: max {float(worst[0]):.8f} at {worst[1]}")
    y = F(121, 100)
    q, r = 13, 6
    n = 2000
    tail = 1 / y + (6 * y) ** r / prod(range(q - r + 1, q + 1)) + (4 + 48 * y**3) / n + 24 * y**2 / n**2
    assert tail < 1
    print("ordered-slot tail at 2000", float(tail))
    y = F(1197, 1000)
    leading = 1 / y + (6 * y) ** r / prod(range(q - r + 1, q + 1))

    def sharper(n):
        return leading + (4 + 24 * y**3) / n + 24 * y**2 / n**2

    assert sharper(845) < 1 <= sharper(844)
    print("seed-independent ordered-slot tail at 845", float(sharper(845)))
    reservoir = [(q + 2, bank_threshold(q, k, Y, r)) for q, k, Y, r in BANK]
    assert reservoir == [
        (15, 11_655), (14, 12_557), (13, 14_958), (12, 23_567), (11, 341_626),
        (10, 4_191_050), (9, 96_775_830), (8, 6_474_525_340), (7, 6_880_606_970_309),
    ]
    print("two-edge reservoir (extra colors over seed, first certified degree)", reservoir)
    sparse_certificate()
    jl_certificate()


def sparse_certificate():
    # On a dyadic block T is constant, while every inverse-degree error decreases.
    assert sum(F(7, 10) ** i / factorial(i) for i in range(5)) > 2
    # The last two rows restrict the degrees at endpoints of tested pairs.
    rows = [
        (5, 57, 576, F(2183, 10000), F(1, 2)),
        (6, 50, 190, F(1941, 10000), F(1, 2)),
        (4, 57, 576, F(28, 100), F(2, 3)),
        (3, 50, 190, F(39, 100), F(19, 20)),
    ]
    for L, n, K, b, min_degree_ratio in rows:
        d = 2**n
        T = K * n
        low, hi = min_degree_ratio / 2 - F(1, 65536), F(1, 2) + F(1, 65536)
        top = L * b / 2
        assert 0 < b < low and top > hi
        exponent = min((low - b) ** 2 / (2 * low), (top - hi) ** 2 / (hi + top))
        S = F(101, 100) * (3 * F(T**3, d) + 2 * F(T**4, d))
        cost = F(101, 100) * (F(1, 4) + S)
        assert T * exponent >= F(7, 10) * (n + 5) + cost
        assert K * exponent >= F(7, 10)
        assert 2 * F(d, 65536**2) >= F(7, 10) * (3 * n + 8)
        assert F(2, 1) / (b * T) <= 1 and T < d and F(n + 1, n) ** 4 < 2
        assert max(F(1, 4 * d), F(101, 100) * F(T, d) ** 3) <= F(1, 101)
        assert 4 * (F(2, 4 * d) + S / d) <= F(1, 101)
        print(
            f"{L}-color bipartite reservoir at 2^{n}, tested degree >= {min_degree_ratio} of maximum, "
            f"vertex log cost {float(cost):.8f}"
        )


def jl_certificate():
    a = F(35, 4)
    lead = 1 / a + a**13 / (2**15 * factorial(13))
    err = 10 + 16 * a**2 + 256 * a**3 + 64 * a**4
    slack = F(1, 8) - lead
    root = err / slack
    m = root.numerator // root.denominator + 1
    assert lead + err / m < F(1, 8) <= lead + err / (m - 1)
    cutoff = m // 2 - 1
    assert m == 263_782_528
    assert comb(cutoff - 13, 2) > 3 * cutoff and m + cutoff // 2 <= 3 * cutoff
    assert 0 < a / m**2 < 1
    print("JL sufficient augmented degree with type 2 absent", m)


def total_seed(n, seed, labels, d, reserve=False, *, augmentation_lengths=None):
    """Apply Lemma 2 to a supplied edge coloring."""
    assert all(0 <= f <= d for f in labels)
    assert max(map(len, neighbors(n, seed)), default=0) <= d
    used = [set() for _ in labels]
    out, colored = {}, {}
    for (u, v), c in seed.items():
        assert labels[u] != labels[v] and int(reserve) <= c <= d
        assert c not in used[u] and c not in used[v]
        used[u].add(c)
        used[v].add(c)
        if c in (labels[u], labels[v]):
            tail, head = (u, v) if labels[u] == c else (v, u)
            out[tail] = head
        else:
            colored[u, v] = c

    def indexed():
        incoming = [[] for _ in labels]
        mates = [{} for _ in labels]
        for u, v in out.items():
            incoming[v].append(u)
        for (u, v), c in colored.items():
            mates[u][c] = v
            mates[v][c] = u
        return incoming, mates

    kicks = 0
    while True:
        inc, mates = indexed()
        root = next((v for v in range(n) if len(inc[v]) > 4), None)
        if root is None:
            break
        excess = sum(max(0, len(row) - 4) for row in inc)
        c = next(c for c in range(int(reserve), d + 1) if c != labels[root] and c not in mates[root])
        parent = {root: None}
        visited = {root}
        queue = deque([root])
        terminal = None
        while queue and terminal is None:
            v = queue.popleft()
            same = [] if v == root else [u for u in inc[v] if labels[u] == labels[parent[v][1]]]
            if v != root and len(inc[v]) < 4 and len(same) < 2:
                terminal = (v, [])
                break
            for u in same if len(same) == 2 else inc[v]:
                if u in visited or labels[u] == c:
                    continue
                w = mates[u].get(c)
                if w is None:
                    terminal = (v, [(v, u, None)])
                    break
                assert w not in visited
                visited.update((u, w))
                parent[w] = (v, u)
                queue.append(w)
        assert terminal is not None
        v, suffix = terminal
        path = []
        while v != root:
            h, u = parent[v]
            path.append((h, u, v))
            v = h
        if augmentation_lengths is not None:
            augmentation_lengths.append(len(path) + len(suffix))
        for h, u, w in list(reversed(path)) + suffix:
            assert out.pop(u) == h
            if w is not None:
                assert colored.pop(edge(u, w)) == c
                out[u] = w
            colored[edge(u, h)] = c
            kicks += 1
        inc, _ = indexed()
        assert sum(max(0, len(row) - 4) for row in inc) == excess - 1
        assert all(max(Counter(labels[u] for u in row).values(), default=0) <= 2 for row in inc)
    inc, _ = indexed()
    fresh = list(range(d + 1, d + 6 - int(reserve)))
    if reserve:
        fresh = [0] + fresh
    done = set()
    for v in range(n):
        if v in done:
            continue
        path = {}
        while v in out and v not in path:
            path[v] = len(path)
            v = out[v]
        cycle = list(path)[path[v] :] if v in path else []
        roots = cycle or [v]
        for i, w in enumerate(cycle):
            j = 2 if len(cycle) % 2 and i == len(cycle) - 1 else i % 2
            colored[edge(w, out[w])] = fresh[j]
        queue = deque(roots)
        done.update(roots)
        while queue:
            h = queue.popleft()
            occupied = {colored[edge(h, w)] for w in inc[h] if edge(h, w) in colored}
            if h in out:
                occupied.add(colored[edge(h, out[h])])
            for u in inc[h]:
                if u in done:
                    continue
                c = next(c for c in fresh if c not in occupied and c not in (labels[h], labels[u]))
                colored[edge(u, h)] = c
                occupied.add(c)
                done.add(u)
                queue.append(u)
    assert set(colored) == set(seed)
    inspect(labels, colored, d + 6 - int(reserve))
    return colored, kicks


def two_pivot_tree():
    labels = [6] + list(range(1, 6)) + [6] * 5
    seed = {}
    for pivot in range(1, 6):
        head = pivot + 5
        seed[0, pivot] = pivot
        seed[pivot, head] = 0
        for color, label in enumerate((1, 2, 3, 4, 0), start=1):
            seed[head, len(labels)] = color
            labels.append(label)
    assert len(labels) == 36 and len(seed) == 35
    assert max(map(len, neighbors(36, seed))) == 6
    lengths = []
    colored, kicks = total_seed(36, seed, labels, 6, augmentation_lengths=lengths)
    assert lengths == [2] and kicks == 2
    assert colored.keys() == seed.keys()
    inspect(labels, colored, 12)


class Repair:
    """The two parity selection algorithms. Entries hold only charged information."""

    def __init__(self, labels, colors, high, t, q, mode):
        self.colors = colors
        self.labels = labels
        self.adj = neighbors(len(labels), colors)
        self.high = set(high)
        self.t, self.q, self.mode = t, q, mode
        self.owners = {v: tuple((v, i) for i in range(1 if mode == "S" else t)) for v in high}
        self.variables = tuple(sorted(w for group in self.owners.values() for w in group))
        self.pool = {u: tuple(sorted(self.adj[u])) for u in high}
        self.deps = [
            {var for w in ({v} | row) & self.high for var in self.owners[w]} for v, row in enumerate(self.adj)
        ]
        self.tested = [
            (u, v)
            for u, v in colors
            if u in self.high and v in self.high and len(self.adj[u]) == len(self.adj[v])
        ]

    def first(self, domain):
        return next(w for w in self.variables if w not in domain)

    def chosen(self, u, v, state):
        return any(v in state.get(var, ()) for var in self.owners.get(u, ()))

    def selected(self, u, v, state):
        return self.chosen(u, v, state) != self.chosen(v, u, state)

    def palette(self, u, state):
        return {self.labels[u]} | {
            self.colors[edge(u, v)] for v in self.adj[u] if not self.selected(u, v, state)
        }

    def perm(self, u, state):
        if self.mode == "S":
            return ()
        order = [state[w][0] for w in self.owners[u]]
        return tuple(sorted(order).index(v) for v in order)

    def attempt(self, state, rng, r, prescribed=None):
        var = self.first(state)
        u = var[0]
        size = self.t if self.mode == "S" else 1
        draw = rng.sample(self.pool[u], size) if prescribed is None else prescribed
        assert len(set(draw)) == len(draw) == size and set(draw) <= set(self.pool[u])
        value = tuple(sorted(draw))
        state[var] = value
        if self.mode == "O":
            for w in self.owners[u]:
                if w != var and state.get(w) == value:
                    del state[var]
                    return value, ("duplicate", w)
        for z in value:
            others = sorted(w for w, X in state.items() if w != var and z in X)
            if len(others) >= self.q:
                assert len(others) == self.q
                reset_size = r(len(self.adj[z])) if callable(r) else r
                erased = tuple(sorted(rng.sample(others, reset_size)))
                others_and_u = (var,) + erased
                rest = tuple(tuple(x for x in state.pop(w) if x != z) for w in others_and_u)
                return value, ("load", z, erased, rest)
        ready = {v for v in {a for e in self.tested for a in e} if self.deps[v] <= state.keys()}
        palettes = {v: self.palette(v, state) for v in ready}
        bad = [(v, w) for v, w in self.tested if v in ready and w in ready and palettes[v] == palettes[w]]
        incident = next((e for e in bad if u in e), None)
        if incident:
            v = next(v for v in incident if v != u)
            log = ("incident", v, self.perm(u, state))
            for w in self.owners[u]:
                del state[w]
        elif bad:
            z, v = bad[0]
            if z not in self.adj[u]:
                z, v = v, z
            assert z in self.adj[u] and u not in (z, v)
            log = ("remote", z, v, value, self.perm(v, state))
            del state[var]
            for w in self.owners[v]:
                del state[w]
        else:
            log = ("accept",)
        return value, log

    def erased(self, var, entry):
        kind = entry[0]
        if kind == "accept":
            return ()
        if kind == "duplicate":
            return (var,)
        if kind == "load":
            return (var,) + entry[2]
        if kind == "incident":
            return self.owners[var[0]]
        return (var,) + self.owners[entry[2]]

    def restore_endpoint(self, v, w, state, permutation):
        target = self.palette(w, state)
        X = []
        for z in self.pool[v]:
            if z == w:
                continue
            missing = self.colors[edge(v, z)] not in target
            if missing != self.chosen(z, v, state):
                X.append(z)
        if len(X) == self.t - 1:
            X.append(w)
        assert len(X) == self.t
        X.sort()
        if self.mode == "S":
            state[self.owners[v][0]] = tuple(X)
        else:
            assert sorted(permutation) == list(range(self.t))
            for a, i in zip(self.owners[v], permutation):
                state[a] = (X[i],)

    def decode(self, entries, terminal):
        dom = set()
        timeline = []
        for e in entries:
            var = self.first(dom)
            timeline.append(var)
            dom.add(var)
            for w in self.erased(var, e):
                dom.remove(w)
        assert dom == terminal.keys()
        state = terminal.copy()
        tape = []
        for var, e in reversed(list(zip(timeline, entries))):
            kind = e[0]
            if kind == "duplicate":
                state[var] = state[e[1]]
            elif kind == "load":
                for w, rest in zip((var,) + e[2], e[3]):
                    state[w] = tuple(sorted((e[1],) + rest))
                owners = {w for w, X in state.items() if w != var and e[1] in X}
                assert len(owners) == self.q and set(e[2]) <= owners
            elif kind == "incident":
                self.restore_endpoint(var[0], e[1], state, e[2])
            elif kind == "remote":
                state[var] = e[3]
                self.restore_endpoint(e[2], e[1], state, e[4])
            tape.append(state.pop(var))
        assert not state
        return list(reversed(tape)), timeline

    def run(self, rng, r, limit, prefix=()):
        state, entries, tape, variables = {}, [], [], []
        for _ in range(limit):
            if len(state) == len(self.variables):
                break
            variables.append(self.first(state))
            step = len(entries)
            val, entry = self.attempt(state, rng, r, prefix[step] if step < len(prefix) else None)
            tape.append(val)
            entries.append(entry)
        assert self.decode(entries, state) == (tape, variables)
        return state, Counter(e[0] for e in entries)


def fresh_edges(layer, n, L):
    """Finite search for a proper edge coloring of the actual selected graph."""
    used = [set() for _ in range(n)]
    colors = {}
    pending = sorted(layer)
    names = set(range(L))
    for u, v in pending:
        free = names - used[u] - used[v]
        if not free:
            break
        c = min(free)
        colors[u, v] = c
        used[u].add(c)
        used[v].add(c)
    else:
        return colors
    used = [set() for _ in range(n)]
    colors = {}

    def search():
        if len(colors) == len(layer):
            return True
        e = min((e for e in pending if e not in colors), key=lambda e: len(names - used[e[0]] - used[e[1]]))
        u, v = e
        for c in sorted(names - used[u] - used[v]):
            colors[e] = c
            used[u].add(c)
            used[v].add(c)
            if search():
                return True
            used[u].remove(c)
            used[v].remove(c)
            del colors[e]
        return False

    assert search()
    return colors


def cyclic_clique(n, sheets=1, seed=0):
    rng = Random(seed)
    labels = [2 * i % n for i in range(n) for _ in range(sheets)]
    colors = {}
    for i, j in combinations(range(n), 2):
        perm = list(range(sheets))
        rng.shuffle(perm)
        for a, b in enumerate(perm):
            colors[i * sheets + a, j * sheets + b] = (i + j) % n
    return labels, colors


def end_to_end():
    suites = []
    for n, sheets in [(3, 1), (31, 1), (35, 1), (41, 1), (35, 2)]:
        labels, colors = cyclic_clique(n, sheets, 113)
        suites.append((labels, colors, False))
    for m in (7, 30, 38):
        colors = {(i, m + j): 1 + (j - i) % m for i in range(m) for j in range(m)}
        suites.append(([0] * m + list(range(1, m + 1)), colors, True))
    # Dense core with a pendant path, an isolated edge and isolated vertices.
    labels, colors = cyclic_clique(37)
    labels.extend([1, 0, 1, 0, 1, 0])
    colors.update({(0, 37): 37, (37, 38): 2, (39, 40): 3})
    suites.append((labels, colors, False))
    suites.extend(
        [
            ([0, 0], {}, False),
            ([0, 1], {(0, 1): 1}, False),
            ([0, 1, 2], {(0, 1): 0, (1, 2): 1, (0, 2): 2}, False),
        ]
    )
    # Planted root overload in a class-one seed, including low vertices.
    m = 39
    labels = [0] + list(range(1, m + 1))
    suites.append((labels, {(0, i): i for i in range(1, m + 1)}, True))
    counts = Counter()
    lengths = []
    rng = Random(401)
    for labels, seed, reserve in suites:
        n = len(labels)
        adj = neighbors(n, seed)
        d = max(map(len, adj), default=0)
        base = d + 6 - int(reserve)
        colors, kicks = total_seed(n, seed, labels, d, reserve, augmentation_lengths=lengths)
        counts["kicks"] += kicks
        K = base + 16
        high = [v for v in range(n) if 2 * len(adj[v]) >= K]
        for mode in ("S", "O"):
            repair = Repair(labels, colors, high, 3, 13, mode)
            state, records = repair.run(rng, 5, 25000)
            assert len(state) == len(repair.variables)
            layer = {e for e in colors if repair.selected(*e, state)}
            assert all(repair.palette(u, state) != repair.palette(v, state) for u, v in repair.tested)
            new = colors.copy()
            new.update({e: base + c for e, c in fresh_edges(layer, n, 16).items()})
            inspect(labels, new, K)
            cleanup(labels, new, K)
            counts.update(records)
            counts["full"] += 1
    assert counts["kicks"] and counts["full"] == 2 * len(suites)
    # Force failures in completed theorem-budget runs, using only legal primary draws.
    n = 35
    f, old = cyclic_clique(n)
    colors, _ = total_seed(n, old, f, n - 1, augmentation_lengths=lengths)
    outside = list(range(2, n))
    target = next(
        X for X in combinations(range(n), 3) if all((col - u) % n in outside for u in (0, 1) for col in X)
    )
    equal = [tuple((col - u) % n for col in target) for u in (0, 1)]
    equal += [tuple(outside[(i + j) % len(outside)] for j in (1, 2, 3)) for i in range(len(outside))]
    loaded = [(n - 1, (u + 1) % (n - 1), (u + 2) % (n - 1)) for u in range(14)]
    for prefix, required in [(equal, "collision"), (loaded, "load")]:
        repair = Repair(f, colors, range(n), 3, 13, "S")
        state, events = repair.run(Random(2027), 5, 25000, prefix)
        assert len(state) == n and (
            events["remote"] + events["incident"] if required == "collision" else events["load"]
        )
        H = {e for e in colors if repair.selected(*e, state)}
        base = n - 1 + 6
        new = {**colors, **{e: base + c for e, c in fresh_edges(H, n, 16).items()}}
        cleanup(f, new, base + 16)
        counts.update(events)
        counts["full"] += 1
    # Run the tabulated witness parameters as well, including the exact minimum
    # over reset sizes at the overloaded head. All alphabets are verified first.
    for d, a in ((30, 6), (30, 5), (36, 4)):
        if a == 5:
            f = [0] * d + list(range(1, d + 1))
            seed = {(i, d + j): 1 + (j - i) % d for i in range(d) for j in range(d)}
        else:
            f, seed = cyclic_clique(d + 1)
        colors, kicks = total_seed(len(f), seed, f, d, a == 5, augmentation_lengths=lengths)
        base = d + a
        inspect(f, colors, base)
        _, mode, t, Y, slope = next(row for row in reversed(PROFILES[a]) if row[0] <= d)
        assert finite_ratio(d, a, mode, t, Y, slope) < 1
        q = 16 - t
        h = (base + 17) // 2
        rate = F(t * Y, 100 * h)

        def resets(j):
            return min(range(q + 1), key=lambda r: F(comb(j - 1, r), comb(q, r)) * rate**r)

        repair = Repair(f, colors, list(range(len(f))), t, q, mode)
        prefix = []
        if a == 6:
            for v in range(q + 1):
                prefix.append([d] + [u for u in range(d) if u != v][: t - 1])
        state, events = repair.run(Random(1977 + a), resets, 25000, prefix)
        assert len(state) == len(repair.variables) and (a != 6 or events["load"])
        H = {e for e in colors if repair.selected(*e, state)}
        new = {**colors, **{e: base + c for e, c in fresh_edges(H, len(f), 16).items()}}
        cleanup(f, new, base + 16)
        counts.update(events)
        counts["kicks"] += kicks
        counts["full"] += 1
    assert set(lengths) == {1}
    return counts


def replay_stress():
    counts = Counter()
    for n in (7, 9, 11):
        labels, colors = cyclic_clique(n)
        for mode, t, q, r in (("S", 1, 2, 1), ("S", 2, 3, 2), ("O", 2, 2, 1), ("O", 2, 3, 0)):
            for trial in range(12):
                repair = Repair(labels, colors, list(range(n)), t, q, mode)
                state, events = repair.run(Random(6000 * n + trial), r, 220)
                counts.update(events)
                if len(state) == len(repair.variables):
                    assert all(repair.palette(u, state) != repair.palette(v, state) for u, v in colors)
    assert all(counts[k] for k in ("accept", "load", "incident", "remote", "duplicate"))
    return counts


def forbidden_patterns(labels, colors, tested):
    """Each returned tuple is the required set of distinct physical edges."""
    occurrence = [{f: None} for f in labels]
    for e, c in colors.items():
        for v in e:
            assert c not in occurrence[v]
            occurrence[v][c] = e
    result = set()
    for u, v in tested:
        A, B = occurrence[u], occurrence[v]
        left, right = sorted(A.keys() - B.keys()), sorted(B.keys() - A.keys())
        assert len(left) == len(right)
        a = min(2, len(left))
        forced = [A[c] for c in left[:a]] + [B[c] for c in right[:a]]
        for common in combinations(sorted(A.keys() & B.keys()), 2 - a):
            witnesses = forced + [row[c] for c in common for row in (A, B)]
            if None not in witnesses:
                P = tuple(sorted(set(witnesses)))
                assert len(P) in (3, 4)
                result.add(P)
    return sorted(result)


def bank_replay(n, k, q, r, seed, mixed=False):
    f, c = cyclic_clique(n)
    if mixed:
        f = [label if v < 5 else n + v for v, label in enumerate(f)]
    pools = {}
    for v in range(n):
        out = [(v + i) % n for i in range(1, 1 + n // 2)]
        M = len(out) // 2
        for j in range(2):
            pools[v, j] = tuple(edge(v, w) for w in out[j * M : (j + 1) * M])
    owner = {e: v for v, p in pools.items() for e in p}
    pats = [
        p
        for p in forbidden_patterns(f, c, c)
        if all(e in owner for e in p) and len({owner[e] for e in p}) == len(p)
    ]
    heads = {e: (e[1] if owner[e][0] == e[0] else e[0]) for e in owner}
    index = {e: [] for e in owner}
    for p in pats:
        for e in p:
            index[e].append(p)
    rng = Random(seed)
    records, tape, steps = [], [], []
    state = {}
    for _ in range(320):
        if len(state) == len(pools):
            break
        u = next(v for v in pools if v not in state)
        val = tuple(sorted(rng.sample(pools[u], k)))
        state[u] = val
        steps.append(u)
        tape.append(val)
        active = {e for X in state.values() for e in X}
        loads = Counter(heads[e] for e in active)
        z = next((heads[e] for e in val if loads[heads[e]] > q * k), None)
        if z is not None:
            others = sorted(e for e in active if heads[e] == z and owner[e] != u)
            assert len(others) == q * k
            P = (next(e for e in val if heads[e] == z),) + tuple(sorted(rng.sample(others, r)))
            kind = "bank-load"
        else:
            P = next((p for e in val for p in index[e] if set(p) <= active), ())
            kind = "pattern" + str(len(P)) if P else "accept"
        rest = tuple(tuple(x for x in state.pop(owner[e]) if x != e) for e in P)
        records.append((kind, P, rest))
    # No variable IDs or input values from the actual forward trajectory enter either decoder.
    domain = set()
    decoded_steps = []
    for kind, P, rest in records:
        u = next(v for v in pools if v not in domain)
        decoded_steps.append(u)
        domain.add(u)
        for e in P:
            domain.remove(owner[e])
    assert domain == state.keys() and decoded_steps == steps
    before = state.copy()
    decoded = []
    for u, (kind, P, rest) in reversed(list(zip(decoded_steps, records))):
        for e, other in zip(P, rest):
            before[owner[e]] = tuple(sorted((e,) + other))
        if kind == "bank-load":
            z = heads[P[0]]
            incoming = {e for block, X in before.items() if block != u for e in X if heads[e] == z}
            assert len(incoming) == q * k and set(P[1:]) <= incoming
        decoded.append(before.pop(u))
    assert not before and decoded[::-1] == tape
    if len(state) == len(pools):
        # Capacitated Hall matching; find a distinct head copy for every block.
        match = {}

        def augment(block, visited):
            for e in state[block]:
                for i in range(q):
                    dest = (heads[e], i)
                    if dest in visited:
                        continue
                    visited.add(dest)
                    if dest not in match or augment(match[dest][0], visited):
                        match[dest] = (block, e)
                        return True
            return False

        assert all(augment(block, set()) for block in pools)
        layer = {e for _, e in match.values()}
        assert len(layer) == len(pools) and all(not set(p) <= layer for p in pats)
        seen = [{f[v]} | {co for e, co in c.items() if v in e and e not in layer} for v in range(n)]
        assert all(seen[u] != seen[v] for u, v in c)
        L = max(q + 2, 6)
        base = max([*f, *c.values()]) + 1
        new = {**c, **{e: base + v for e, v in fresh_edges(layer, n, L).items()}}
        assert not inspect(f, new, base + L)
    counts = Counter(kind for kind, _, _ in records)
    counts["completed"] += int(len(state) == len(pools))
    return counts


def strict_trap(d, C):
    f = [0, 1]
    c = {(0, 1): 2}
    fresh = set(range(d + 1, d + C))
    for root in (0, 1):
        for i, col in enumerate(sorted(set(range(d + 1)) - {root, 2})):
            v = len(f)
            marker = d + 1 + min(i, C - 2)
            f.append(marker)
            c[root, v] = col
            for j in sorted(fresh - {marker}):
                c[v, len(f)] = j
                f.append(0)
    K = d + C
    assert inspect(f, c, K) == {(0, 1)}
    adj = neighbors(len(f), c)
    for v in (0, 1):
        old = {c[edge(v, w)] for w in adj[v]}
        assert set(range(K)) - old - {f[w] for w in adj[v]} == {f[v]}
        for w in adj[v] - {1 - v}:
            assert old | {c[edge(w, z)] for z in adj[w]} | {f[v], f[w]} == set(range(K))
    # Check every new common-edge color. Other nonroot moves leave the bad edge in place.
    for alt in fresh:
        assert (0, 1) in inspect(f, {**c, (0, 1): alt}, K)
    x = next(w for w in adj[0] if f[w] == d + 1)
    comp = adj[x] | {x}
    pair = {0, d + 1}
    assert all(
        f[v] in pair
        and all(c[edge(v, w)] not in pair for w in adj[v])
        and all(f[w] not in pair for w in adj[v] - comp)
        for v in comp
    )
    assert not inspect([d + 1 - a if v in comp else a for v, a in enumerate(f)], c, K)
    f[x] = next(a for a in range(1, d + 1) if a != c[0, x])
    assert inspect(f, c, K) == {(0, 1)}
    f[0] = d + 1
    assert not inspect(f, c, K)


def near_factor(m):
    f = [i % 3 for i in range(6) for _ in range(m)]
    c = {}
    factor = set()
    for i in range(6):
        j = (i + 1) % 6
        for a in range(m):
            for shift in range(m):
                e = edge(i * m + a, j * m + (a + shift) % m)
                if i % 2:
                    c[e] = 3 + m - 1 + shift
                elif shift:
                    c[e] = 3 + shift - 1
                else:
                    c[e] = 3 - i % 3 - j % 3
                    factor.add(e)
    assert set(Counter(z for e in factor for z in e).values()) == {1} and len(factor) == 3 * m
    assert len(inspect(f, c, 2 * m + 4)) == 3 * m * m
    if m % 2 == 0:
        cut = [(i % 2) ^ (j % 2) for i in range(6) for j in range(m)]
        adj = neighbors(len(f), c)
        assert all(sum(cut[v] != cut[w] for w in row) == m for v, row in enumerate(adj))
        assert all(cut[u] != cut[v] for u, v in factor)


def boundary_examples():
    assert inspect([], {}, 0) == set() and cleanup([], {}, 0) == []
    triangle = {(0, 1): 0, (1, 2): 1, (0, 2): 2}
    for budget in (4, 5):
        allowed = [set(range(budget)) - {col for e, col in triangle.items() if v in e} for v in range(3)]
        solutions = [f for f in product(*allowed) if len(set(f)) == 3 and not inspect(f, triangle, budget)]
        assert bool(solutions) == (budget == 5)
    for n in (3, 5, 9):
        labels, colors = cyclic_clique(n)
        matching = [(i, i + 1) for i in range(0, n - 1, 2)]
        changed = {**colors, **{e: n + i for i, e in enumerate(matching)}}
        assert set(matching) <= inspect(labels, changed, n + len(matching))
        path = {**colors, **{(i, i + 1): n + i % 2 for i in range(n - 1)}}
        assert not inspect(labels, path, n + 2)
    # VAL-compatible examples of maximum 2t+1 and maximum average degree at most 2t.
    for t in range(2, 7):
        n = 2 * t + 1
        arcs = {(base + i, base + (i + j) % n) for base in (0, n) for i in range(n) for j in range(1, t + 1)}
        arcs.update((2 * n + i, base + i) for base in (0, n) for i in range(n))
        adj = neighbors(3 * n, {edge(u, v) for u, v in arcs})
        assert max(Counter(u for u, v in arcs).values()) == t
        for u, row in enumerate(adj):
            for v in row:
                assert sum(len(adj[w]) == n for w in row if w != v) >= n - len(adj[v]) + 1


def round_bipartite(weights):
    """Preserve the floor and ceiling of each original vertex sum."""
    x = weights.copy()
    initial = Counter()
    for e, w in x.items():
        for v in e:
            initial[v] += w
    while True:
        adj = {v: [] for v in initial}
        for (u, v), w in x.items():
            if 0 < w < 1:
                adj[u].append(v)
                adj[v].append(u)
        start = next((v for v, row in adj.items() if row), None)
        if start is None:
            break
        parent = {start: None}
        stack = [start]
        cycle = None
        while stack and cycle is None:
            v = stack.pop()
            for w in adj[v]:
                if w == parent[v]:
                    continue
                if w in parent:
                    if parent[w] == v:
                        continue
                    path = [v]
                    while parent[path[-1]] is not None:
                        path.append(parent[path[-1]])
                    other = [w]
                    while other[-1] not in path:
                        other.append(parent[other[-1]])
                    cycle = path[: path.index(other[-1]) + 1] + list(reversed(other[:-1])) + [v]
                    break
                parent[w] = v
                stack.append(w)
        if cycle is None:
            leaves = [v for v in parent if len(adj[v]) == 1]
            u, w = leaves[:2]
            path = [u]
            queue = deque([u])
            prev = {u: None}
            while w not in prev:
                v = queue.popleft()
                for z in adj[v]:
                    if z not in prev:
                        prev[z] = v
                        queue.append(z)
            path = [w]
            while path[-1] != u:
                path.append(prev[path[-1]])
        else:
            path = cycle
            assert (len(path) - 1) % 2 == 0
        es = [edge(u, v) for u, v in zip(path, path[1:])]
        delta = min(1 - x[e] if i % 2 == 0 else x[e] for i, e in enumerate(es))
        for i, e in enumerate(es):
            x[e] += delta if i % 2 == 0 else -delta
    layer = {e for e, w in x.items() if w == 1}
    actual = Counter(v for e in layer for v in e)
    assert all(
        w.numerator // w.denominator <= actual[v] <= -(-w.numerator // w.denominator)
        for v, w in initial.items()
    )
    return layer


def pattern_checks():
    hits = Counter()
    collision_classes = Counter()
    for f, c in [
        cyclic_clique(5),
        ([0, 3, 4, 0], {(0, 1): 1, (1, 2): 2, (2, 3): 1}),
        ([0, 1, 2, 3], {(0, 1): 4, (1, 2): 5, (2, 3): 6, (0, 3): 7}),
    ]:
        inspect(f, c, max([*f, *c.values()]) + 1)
        adj = neighbors(len(f), c)
        tested = [(u, v) for u, v in c if len(adj[u]) == len(adj[v])]
        for u, v in tested:
            if min(len(adj[u]), len(adj[v])) < 2:
                continue
            patterns = forbidden_patterns(f, c, [(u, v)])
            union = sorted(e for e in c if u in e or v in e)
            old = [{f[z]} | {c[e] for e in union if z in e} for z in (u, v)]
            a = len(old[0] - old[1])
            for bits in product((False, True), repeat=len(union)):
                H = {e for e, b in zip(union, bits) if b}
                if min(sum(z in e for e in H) for z in (u, v)) < 2:
                    continue
                A = [{f[z]} | {c[e] for e in union if z in e and e not in H} for z in (u, v)]
                if A[0] == A[1]:
                    assert any(set(p) <= H for p in patterns)
                    collision_classes[a] += 1
                    hits["collisions"] += 1
                hits["subsets"] += 1
    assert hits["subsets"] == 655 and collision_classes == {0: 40}
    rng = Random(219)
    for n in range(2, 12):
        for _ in range(8):
            weights = {
                (u, n + v): F(rng.randrange(1, 11), 11)
                for u in range(n)
                for v in range(n)
                if rng.randrange(3)
            }
            round_bipartite(weights)
    # Double cover of the saturated K9. The lifted Hamilton cycle has two
    # eligible edges per vertex and no pair of centers shares two eligible colors.
    n = 9
    f = [2 * (i % n) % n for i in range(2 * n)]
    c = {(i, n + j): (i + j) % n for i in range(n) for j in range(n) if i != j}
    W = {e: F(1) for e in c if (e[1] - n - e[0]) % n in (1, n - 1)}
    assert all(not set(p) <= W.keys() for p in forbidden_patterns(f, c, c))
    layer = round_bipartite(W)
    new = {**c, **{e: n + j for e, j in fresh_edges(layer, 2 * n, 5).items()}}
    assert not inspect(f, new, n + 5)
    return hits


def double_star_patterns():
    for a, spokes, removed, retained in (
        (1, ((2, 3), (1, 4)), {0, 3, 4}, {1, 2}),
        (2, ((2, 3, 4), (1, 5, 6)), {3, 4, 5, 6}, {0, 1, 2}),
    ):
        labels = [1, 2]
        colors = {(0, 1): 0}
        for center, row in enumerate(spokes):
            for color in row:
                colors[center, len(labels)] = color
                labels.append(9)
        inspect(labels, colors, 10)
        old = [{labels[v], 0, *spokes[v]} for v in (0, 1)]
        assert len(old[0] - old[1]) == len(old[1] - old[0]) == a
        deleted = {e for e, color in colors.items() if color in removed}
        for v in (0, 1):
            assert sum(v in e for e in deleted) >= 2
            assert {labels[v]} | {c for e, c in colors.items() if v in e and e not in deleted} == retained
        patterns = forbidden_patterns(labels, colors, [(0, 1)])
        assert tuple(sorted(deleted)) in patterns


def jl_replay(n, q, r, seed, limit=150, fixture=0, *, both_bits=False):
    """Direct total-palette version, no fragile edges. Use the four surviving reset types."""
    f, c = cyclic_clique(n)
    pools = [tuple(w for w in range(n) if w != v) for v in range(n)]
    # On a clique every tested edge finishes at the same step. This stresses simultaneous events.
    planted = {}
    if both_bits:
        assert fixture == 3 and n == 17
        planted = {0: (5, 9), 1: (3, 8), 4: (0, 1)}
        outside = [v for v in range(n) if v not in planted]
        for i, v in enumerate(outside):
            f[v] = n + v
            first = outside[(i + 1) % len(outside)]
            second = 4 if v == 5 else outside[(i + 2) % len(outside)]
            planted[v] = tuple(sorted((first, second)))
    elif fixture:
        groups = [[0, 1, 2]] if fixture == 3 else [[0, 1], [2, 3]]
        centers = set(v for g in groups for v in g)
        outside = [v for v in range(n) if v not in centers]
        f = [label if i in centers else n + i for i, label in enumerate(f)]
        signatures = []
        for group in groups:
            valid = [col for col in range(n) if all((col - v) % n in outside for v in group)]
            forced = (group[0] + outside[-1]) % n
            sig = next(
                S for S in combinations(valid, 2) if S not in signatures and (fixture == 3 or forced in S)
            )
            signatures.append(sig)
            for v in group:
                planted[v] = tuple(sorted((col - v) % n for col in sig))
        for i, v in enumerate(outside):
            planted[v] = tuple(sorted(outside[(i + j) % len(outside)] for j in (1, 2)))

    def pal(v, A):
        return {f[v]} | {c[edge(v, w)] for w in pools[v] if w not in A.get(v, ()) and v not in A.get(w, ())}

    def pairs(A):
        if len(A) < n:
            return []
        old = [pal(v, A) for v in range(n)]
        return [e for e in c if old[e[0]] == old[e[1]]]

    def choices(u, A):
        result = []
        for X in combinations((v for v in pools[u] if u not in A.get(v, ())), 2):
            if len(A) == n - 1 and any(u in e for e in pairs({**A, u: X})):
                continue
            result.append(X)
        return result

    def event(bad, A):
        for e, g in combinations(bad, 2):
            common = set(e) & set(g)
            if common:
                w = next(iter(common))
                return 3, (next(v for v in e if v != w), w, next(x for x in g if x != w))
        for typ in (4, 5):
            for e, g in combinations(bad, 2):
                for a, b in ((e, g), (g, e)):
                    for w in a:
                        v = next(i for i in a if i != w)
                        for x in b:
                            y = next(i for i in b if i != x)
                            if typ == 4 and x in A[w]:
                                return 4, (v, w, x, y)
                            if typ == 5:
                                common = (set(A[w]) & set(A[x])) - set(a + b)
                                if common:
                                    return 5, (v, w, x, y, min(common))
        return 0, ()

    def reset(u, typ, path):
        if typ == 0:
            return ()
        if typ == 1:
            return (u,) + path[1:]
        if typ == 3:
            return (u, path[0], path[2])
        if typ == 4:
            return (u, path[0], path[1], path[3])
        return (u,) + path[:4]

    def recover(v, w, A):
        target = pal(w, A)
        chosen = [z for z in pools[v] if z != w and v not in A.get(z, ()) and c[edge(v, z)] not in target]
        if len(chosen) == 1:
            chosen.append(w)
        assert len(chosen) == 2 and all(v not in A.get(z, ()) for z in chosen)
        A[v] = tuple(sorted(chosen))

    A = {}
    logs, tape, actual = [], [], []
    rng = Random(seed)
    for _ in range(limit):
        if len(A) == n:
            break
        u = next(v for v in range(n) if v not in A)
        opts = choices(u, A)
        if not opts:  # A short finite prefix still has to decode on tiny fixtures.
            break
        index = opts.index(planted[u]) if fixture else rng.randrange(len(opts))
        X = opts[index]
        A[u] = X
        z = next((z for z in X if sum(z in val for val in A.values()) > q), None)
        if z is not None:
            others = [v for v, Y in A.items() if v != u and z in Y]
            assert len(others) == q
            typ, path = 1, (z,) + tuple(sorted(rng.sample(others, r)))
            extra = tuple(next(w for w in A[i] if w != z) for i in reset(u, typ, path))
        else:
            typ, path = event(pairs(A), A)
            extra = ()
            if typ == 3:
                v, w, x = path
                extra = (X, w in A[x], v in A[x])
            if typ in (4, 5):
                v, w, x, y = path[:4]
                fixed = x if typ == 4 else path[4]
                extra = (X, next(z for z in A[w] if z != fixed), w in A[y], v in A[y])
                if typ == 5:
                    extra += (next(z for z in A[x] if z != fixed),)
        for i in reset(u, typ, path):
            del A[i]
        actual.append(u)
        tape.append(index)
        logs.append((typ, path, extra))
    if fixture:
        assert logs[-1][0] == fixture
    if both_bits:
        assert set(pairs(planted)) == {(0, 1), (0, 4), (1, 4)}
        assert actual[-1] == 16 and logs[-1] == (3, (1, 0, 4), (planted[16], True, True))
    dom = set()
    trace = []
    for typ, path, extra in logs:
        u = next(v for v in range(n) if v not in dom)
        trace.append(u)
        dom.add(u)
        for i in reset(u, typ, path):
            dom.remove(i)
    assert dom == A.keys() and trace == actual
    if len(A) == n:
        bad = pairs(A)
        assert event(bad, A)[0] == 0
        marks = {edge(u, next(z for z in A[u] if z != v)) for u, v in bad}
        ends = [z for e in marks for z in e]
        assert len(ends) == len(set(ends))
        H = {edge(v, z) for v, X in A.items() for z in X}
        palette_size = max(q + 2, 8)
        new = {
            **c,
            **{e: n + j for e, j in fresh_edges(H, n, palette_size).items()},
            **{e: n + palette_size for e in marks},
        }
        assert not inspect(f, new, n + palette_size + 1)
    decoded = []
    for u, (typ, path, extra) in reversed(list(zip(trace, logs))):
        if typ == 1:
            for i, z in zip(reset(u, typ, path), extra):
                A[i] = tuple(sorted((path[0], z)))
            incoming = {v for v, Y in A.items() if v != u and path[0] in Y}
            assert len(incoming) == q and set(path[1:]) <= incoming
        if typ == 3:
            v, w, x = path
            A[u] = extra[0]
            A[x] = tuple(z for z, yes in zip((w, v), extra[1:]) if yes)
            recover(v, w, A)
            del A[x]
            recover(x, w, A)
            if both_bits:
                assert A[v] == (3, 8) and A[x] == (0, 1)
        if typ in (4, 5):
            v, w, x, y = path[:4]
            A[u] = extra[0]
            fixed = x if typ == 4 else path[4]
            A[w] = tuple(sorted((fixed, extra[1])))
            if typ == 5:
                A[x] = tuple(sorted((fixed, extra[4])))
            A[y] = tuple(z for z, yes in zip((w, v), extra[2:4]) if yes)
            recover(v, w, A)
            del A[y]
            recover(y, x, A)
        X = A.pop(u)
        decoded.append(choices(u, A).index(X))
    assert not A and decoded[::-1] == tape
    return Counter(typ for typ, _, _ in logs)


def jl_direct_thresholds():
    result = []
    for q, r, j in (
        (10, 6, 936),
        (11, 7, 958),
        (12, 8, 980),
        (13, 9, 997),
        (14, 9, 1010),
        (15, 10, 1015),
        (16, 11, 1017),
    ):
        a = F(j, 100)
        lead = 1 / a + a**r / (2 ** (r + 2) * prod(range(q - r + 1, q + 1)))
        err = F(q + 3, 2) + a**2 + a**3 + a**4 / 4
        root = err / (F(1, 8) - lead)
        d = root.numerator // root.denominator + 1
        assert lead + err / d < F(1, 8) <= lead + err / (d - 1)
        assert d // 2 > q + 2 and comb(d // 2 - q, 2) > d and 0 < a / d**2 < 1
        result.append((q, d))
    assert result == [
        (10, 3_586_741), (11, 258_716), (12, 178_261), (13, 156_055),
        (14, 148_182), (15, 145_364), (16, 144_400),
    ]
    return result


def fixed_pool_interval(d, t, tight):
    b = ((d + 33) // 2) // 2
    D = (d + 1) // 2
    q = 26 - t - int(4 * t > 26)
    s = comb(b, t)
    A = F(d if tight else 2 * d, s)
    B = F(b * (d - 1 if tight else d), s)
    L = t * comb(D - int(tight), q) * F(t, b) ** q if D > q else F(0)

    def val(y):
        return 1 / y + A + B * y + L * y**q

    def deriv(y):
        return -1 / y**2 + B + q * L * y ** (q - 1)

    if deriv(F(1)) >= 0:
        return val(F(1)), val(F(1000001, 1000000))
    # Float only proposes a bracket. Certify it and a supporting tangent exactly.
    lo, hi = 1.0, min(8.0, s)
    for _ in range(33):
        m = (lo + hi) / 2
        if -1 / m**2 + float(B) + q * float(L) * m ** (q - 1) > 0:
            hi = m
        else:
            lo = m
    lo = max(F(1), F(int(lo * 1000000) - 1, 1000000))
    hi = min(F(s), F(int(hi * 1000000) + 2, 1000000))
    # Monotone decreasing up to the terminal bracket also gives a valid existence witness.
    if deriv(hi) < 0:
        return F(0), val(hi)
    assert deriv(lo) <= 0 <= deriv(hi)
    return val(lo) + deriv(lo) * (hi - lo), min(val(hi), val(lo))


def fixed_pool_comparison():
    results = []
    for tight in (False, True):
        failed = []
        for d in range(32, 2000):
            b = (d + 33) // 4
            lower = []
            for t in (4, 3, 5, 6, 7, 8, 2, 1, *range(9, 25)):
                if t >= b:
                    continue
                lo, hi = fixed_pool_interval(d, t, tight)
                if hi < 1:
                    break
                lower.append(lo)
            else:
                assert lower and min(lower) >= 1
                failed.append(d)
        results.append((len(failed), failed[0], failed[-1], sum(389 <= d <= 430 for d in failed)))
    assert results == [(68, 373, 450, 42), (40, 389, 442, 34)]
    return results


def marker_paths():
    labels, colors = cyclic_clique(21)
    d = 20
    M = d + 4
    b = M // 2 - 1
    centers = []
    for deg in (b - 1, b):
        u = len(labels)
        centers.append(u)
        labels.append(0)
        for j in range(deg):
            colors[u, len(labels)] = j + 1
            labels.append(d + 1)
    labels.extend([0, 1, 0])
    colors[len(labels) - 3, len(labels) - 2] = 2
    inspect(labels, colors, d + 6)
    n = len(labels)
    aug = colors.copy()
    markers = []
    for u, f in enumerate(labels):
        x = n + 3 * u
        aug[u, x] = f
        aug[x, x + 1] = (f + 1) % (d + 6)
        aug[x + 1, x + 2] = f
        markers.append((u, x))
    center = 4 * n
    for j in range(M):
        aug[center, center + 1 + j] = j
    adj = neighbors(center + M + 1, aug)
    assert max(map(len, adj)) == M
    for u, row in enumerate(adj):
        assert len({aug[edge(u, w)] for w in row}) == len(row)
    small = {v for v, row in enumerate(adj) if len(row) < b}
    assert not any(
        len(adj[u] & small) == len(adj[v] & small) == 1 for u, v in aug if u in small and v in small
    )
    left, right = centers
    assert len(adj[left]) == b and len(adj[right]) == b + 1
    H = {edge(i, i + 1) for i in range(20)} | {markers[left]}
    z = fresh_edges(H, len(adj), 15)
    updated = {**aug, **{e: d + 6 + c for e, c in z.items()}}
    updated[0, 1] = d + 6 + 15  # a selected edge in a singleton marked matching
    projected = {e: updated[e] for e in colors}
    for v, row in enumerate(neighbors(n, colors)):
        if len(row) >= b:
            assert markers[v] not in H
            assert {updated[edge(v, w)] for w in adj[v]} == {labels[v]} | {projected[edge(v, w)] for w in row}
    assert markers[left] in H and markers[right] not in H
    assert not inspect(labels, projected, d + 22)


def main():
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled.")
    certificates()
    print("direct marked-matching bounds", jl_direct_thresholds())
    for tightened in (False, True):
        intervals = [fixed_pool_interval(389, t, tightened) for t in range(1, 25)]
        lower = min(a for a, b in intervals)
        upper = min(b for a, b in intervals)
        assert F(1) < lower <= upper
        print(
            "degree 389, C=32, tightened" if tightened else "degree 389, C=32, naive",
            float(lower),
            float(upper),
        )
    print("fixed-pool failure counts, extrema and count in 389..430", fixed_pool_comparison())
    boundary_examples()
    marker_paths()
    print("complete coloring suite", dict(end_to_end()))
    print("parity log stress", dict(replay_stress()))
    bc = Counter()
    for n, k, q, r in [(9, 1, 2, 1), (13, 2, 2, 1), (17, 1, 5, 2), (17, 2, 5, 2)]:
        for j in range(4):
            bc.update(bank_replay(n, k, q, r, 304 + j))
    for j in range(6):
        bc.update(bank_replay(41, 1, 5, 2, 801 + j, mixed=True))
    assert all(bc[k] for k in ("accept", "bank-load", "pattern3", "pattern4", "completed"))
    print("bank log stress and completed matchings", dict(bc))
    jc = Counter()
    for n in (7, 9, 11):
        for j in range(70):
            jc.update(jl_replay(n, 3, 1, 227 * n + j, 55))
    for typ in (3, 5):
        jc.update(jl_replay(17, 17, 2, 151, 17, fixture=typ))
    assert all(jc[i] for i in (0, 1, 3, 4, 5))
    print("direct JL logs", dict(jc))
    for C in (3, 4, 6, 9, 15):
        for d in (C, C + 1, 2 * C):
            strict_trap(d, C)
    for m in (2, 3, 8, 64):
        near_factor(m)
    print("15 strict traps, 4 near-factors, and pattern checks", dict(pattern_checks()))
    two_pivot_tree()
    double_star_patterns()
    assert jl_replay(17, 17, 2, 151, 17, fixture=3, both_bits=True) == {0: 16, 3: 1}
    print("two-pivot tree, double stars at a=1,2, and type-3 replay with both bits set passed")


if __name__ == "__main__":
    main()
