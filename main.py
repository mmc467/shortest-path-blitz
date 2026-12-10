#!/usr/bin/env python3
# Shortest Path Blitz solver: grouped Dijkstra / Dial / bidirectional,
# exact integer distances. Reads /input/<id>.in, writes /output/<id>.out
# (stdin/stdout locally). See README.md for the strategy.
import os
import sys
from heapq import heappop, heappush

INF = 1 << 62


def build_adj(data, base, m, n, reverse):
    adj = [[] for _ in range(n + 1)]
    end = base + 3 * m
    i = base
    if reverse:
        while i < end:
            adj[data[i + 1]].append((data[i], data[i + 2]))
            i += 3
    else:
        while i < end:
            adj[data[i]].append((data[i + 1], data[i + 2]))
            i += 3
    return adj


def dijkstra_multi(adj, n, s, targets, cap=None, state=None):
    if state is None:
        dist = [INF] * (n + 1)
        dist[s] = 0
        pq = [(0, s)]
        found = {}
        is_target = bytearray(n + 1)
        for t in targets:
            is_target[t] = 1
        remaining = len(targets)
    else:
        dist, pq, found, remaining, is_target = state
    push = heappush
    pop = heappop
    if cap is None:
        while pq:
            d, u = pop(pq)
            if d != dist[u]:
                continue
            if is_target[u]:
                is_target[u] = 0
                found[u] = d
                remaining -= 1
                if not remaining:
                    break
            for v, w in adj[u]:
                nd = d + w
                if nd < dist[v]:
                    dist[v] = nd
                    push(pq, (nd, v))
        return found, None, (dist if remaining else None)
    settled = 0
    while pq:
        d, u = pop(pq)
        if d != dist[u]:
            continue
        settled += 1
        if settled > cap and remaining:
            push(pq, (d, u))
            return found, [dist, pq, found, remaining, is_target], None
        if is_target[u]:
            is_target[u] = 0
            found[u] = d
            remaining -= 1
            if not remaining:
                break
        for v, w in adj[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                push(pq, (nd, v))
    return found, None, (dist if remaining else None)


def dijkstra_multi_dict(adj, s, targets, cap):
    dist = {s: 0}
    pq = [(0, s)]
    push = heappush
    pop = heappop
    found = {}
    remaining = set(targets)
    settled = 0
    while pq:
        d, u = pop(pq)
        if d != dist.get(u):
            continue
        settled += 1
        if settled > cap and remaining:
            return None, None
        if u in remaining:
            found[u] = d
            remaining.discard(u)
            if not remaining:
                break
        for v, w in adj[u]:
            nd = d + w
            if nd < dist.get(v, INF):
                dist[v] = nd
                push(pq, (nd, v))
    return found, (set(dist) if remaining else None)


def dial_multi(adj, n, s, targets, max_w):
    dist = [INF] * (n + 1)
    dist[s] = 0
    size = max_w + 1
    buckets = [[] for _ in range(size)]
    buckets[0].append(s)
    queued = 1
    found = {}
    is_target = bytearray(n + 1)
    for t in targets:
        is_target[t] = 1
    remaining = len(targets)
    cur = 0
    settled = 0
    while queued:
        bucket = buckets[cur % size]
        if not bucket:
            cur += 1
            if cur > 4 * settled + 10000 + max_w:
                return None, None
            continue
        u = bucket.pop()
        queued -= 1
        if dist[u] != cur:
            continue
        settled += 1
        if is_target[u]:
            is_target[u] = 0
            found[u] = cur
            remaining -= 1
            if not remaining:
                break
        for v, w in adj[u]:
            nd = cur + w
            if nd < dist[v]:
                dist[v] = nd
                buckets[nd % size].append(v)
                queued += 1
    return found, (dist if remaining else None)


def dijkstra_single(adj, n, s, t, cap, state=None):
    if state is None:
        dist = [INF] * (n + 1)
        dist[s] = 0
        pq = [(0, s)]
    else:
        dist, pq = state
    push = heappush
    pop = heappop
    settled = 0
    while pq:
        d, u = pop(pq)
        if d != dist[u]:
            continue
        if u == t:
            return d, None, None
        settled += 1
        if cap is not None and settled > cap:
            push(pq, (d, u))
            return None, (dist, pq), None
        for v, w in adj[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                push(pq, (nd, v))
    return -1, None, dist


def bidirectional(adj, radj, n, s, t, cap):
    dist_f = [INF] * (n + 1)
    dist_b = [INF] * (n + 1)
    dist_f[s] = 0
    dist_b[t] = 0
    pq_f = [(0, s)]
    pq_b = [(0, t)]
    push = heappush
    pop = heappop
    mu = INF
    expansions = 0
    while pq_f and pq_b:
        while pq_f and pq_f[0][0] != dist_f[pq_f[0][1]]:
            pop(pq_f)
        while pq_b and pq_b[0][0] != dist_b[pq_b[0][1]]:
            pop(pq_b)
        if not pq_f or not pq_b:
            break
        top_f = pq_f[0][0]
        top_b = pq_b[0][0]
        if top_f + top_b >= mu:
            break
        expansions += 1
        if expansions > cap:
            return None, expansions
        if top_f <= top_b:
            d, u = pop(pq_f)
            other = dist_b[u]
            if other != INF and d + other < mu:
                mu = d + other
            for v, w in adj[u]:
                nd = d + w
                if nd < dist_f[v]:
                    dist_f[v] = nd
                    push(pq_f, (nd, v))
                    other = dist_b[v]
                    if other != INF and nd + other < mu:
                        mu = nd + other
        else:
            d, u = pop(pq_b)
            other = dist_f[u]
            if other != INF and d + other < mu:
                mu = d + other
            for v, w in radj[u]:
                nd = d + w
                if nd < dist_b[v]:
                    dist_b[v] = nd
                    push(pq_b, (nd, v))
                    other = dist_f[v]
                    if other != INF and nd + other < mu:
                        mu = nd + other
    return (-1 if mu == INF else mu), expansions


def solve_queries(data, edge_base, n, m, src, tgt):
    q = len(src)
    answers = [-1] * q
    if m == 0:
        return [0 if s == t else -1 for s, t in zip(src, tgt)]

    src_distinct = len(set(src))
    if src_distinct > 6:
        swapped = len(set(tgt)) < src_distinct
    else:
        swapped = (len(set(tgt[:1000])) <= src_distinct
                   and len(set(tgt)) < src_distinct)
    if swapped:
        src, tgt = tgt, src
    groups = {}
    for j, (s, t) in enumerate(zip(src, tgt)):
        if s == t:
            answers[j] = 0
        else:
            grp = groups.get(s)
            if grp is None:
                groups[s] = [(t, j)]
            else:
                grp.append((t, j))
    if not groups:
        return answers

    adj = build_adj(data, edge_base, m, n, swapped)

    max_w = None
    if max(data[edge_base + 2:edge_base + 602:3]) <= 64:
        max_w = max(data[edge_base + 2:edge_base + 3 * m:3])
    if max_w is not None and max_w <= 64:
        reach = None
        dial_ok = True
        for s, grp in groups.items():
            if reach is not None and reach[s] < INF:
                grp = [(t, j) for t, j in grp if reach[t] < INF]
                if not grp:
                    continue
            targets = {t for t, _ in grp}
            if dial_ok:
                found, reach_dist = dial_multi(adj, n, s, targets, max_w)
                if found is None:
                    dial_ok = False
            if not dial_ok:
                found, _, reach_dist = dijkstra_multi(adj, n, s, targets)
            if reach_dist is not None:
                reach = reach_dist
            for t, j in grp:
                answers[j] = found.get(t, -1)
        return answers

    may_bidir = m >= 20000 and m >= n + n // 5
    probe_grouped = may_bidir
    cap = min(65536, max(2048, n // 8))
    radj = None
    bidir_trusted = False
    bidir_cap = 4 * cap + 8192
    bidir_avg = 0.0
    reach = None
    dict_mode = len(groups) > 64 and q < 8 * len(groups)

    def run_bidir(s, t):
        nonlocal radj, bidir_trusted, bidir_cap, bidir_avg
        if radj is None:
            radj = build_adj(data, edge_base, m, n, not swapped)
        ans, expansions = bidirectional(adj, radj, n, s, t, bidir_cap)
        if ans is not None:
            bidir_trusted = True
            bidir_avg = expansions if not bidir_avg else (
                0.7 * bidir_avg + 0.3 * expansions)
            if expansions * 4 > bidir_cap:
                bidir_cap = expansions * 4
        return ans, expansions

    for s, grp in groups.items():
        if reach is not None:
            if type(reach) is list:
                if reach[s] < INF:
                    grp = [(t, j) for t, j in grp if reach[t] < INF]
            elif s in reach:
                grp = [(t, j) for t, j in grp if t in reach]
            if not grp:
                continue
        if dict_mode:
            targets = {t for t, _ in grp}
            found, reach_set = dijkstra_multi_dict(adj, s, targets, 4096)
            if found is None:
                dict_mode = False
            else:
                if reach_set is not None:
                    reach = reach_set
                for t, j in grp:
                    answers[j] = found.get(t, -1)
                continue
        if len(grp) >= 4:
            targets = {t for t, _ in grp}
            if (may_bidir and bidir_trusted
                    and bidir_avg * len(targets) < n // 2):
                found = {}
                for t in targets:
                    ans, _ = run_bidir(s, t)
                    if ans is None:
                        may_bidir = probe_grouped = False
                        bidir_trusted = False
                        break
                    found[t] = ans
                if len(found) < len(targets):
                    rest = targets - found.keys()
                    more, _, reach_dist = dijkstra_multi(adj, n, s, rest)
                    if reach_dist is not None:
                        reach = reach_dist
                    found.update(more)
            elif probe_grouped and len(targets) <= max(64, n // 8):
                found, state, reach_dist = dijkstra_multi(
                    adj, n, s, targets, cap=cap)
                if reach_dist is not None:
                    reach = reach_dist
                if state is not None and state[3] >= 4:
                    done_bidir = 0
                    exp_total = 0
                    for t in [t for t in targets if t not in found]:
                        ans, expansions = run_bidir(s, t)
                        if ans is None:
                            may_bidir = probe_grouped = False
                            bidir_trusted = False
                            break
                        found[t] = ans
                        state[4][t] = 0
                        state[3] -= 1
                        done_bidir += 1
                        exp_total += expansions
                        if state[3] and exp_total * state[3] > n * done_bidir:
                            probe_grouped = False
                            break
                    if state[3]:
                        found, _, reach_dist = dijkstra_multi(
                            adj, n, s, targets, state=state)
                        if reach_dist is not None:
                            reach = reach_dist
                elif state is not None:
                    found, _, reach_dist = dijkstra_multi(
                        adj, n, s, targets, state=state)
                    if reach_dist is not None:
                        reach = reach_dist
            else:
                found, _, reach_dist = dijkstra_multi(adj, n, s, targets)
                if reach_dist is not None:
                    reach = reach_dist
            for t, j in grp:
                answers[j] = found.get(t, -1)
            continue
        if not may_bidir:
            targets = {t for t, _ in grp}
            found, _, reach_dist = dijkstra_multi(adj, n, s, targets)
            if reach_dist is not None:
                reach = reach_dist
            for t, j in grp:
                answers[j] = found.get(t, -1)
            continue
        done = {}
        for t, j in grp:
            if t in done:
                answers[j] = done[t]
                continue
            if bidir_trusted:
                ans, _ = run_bidir(s, t)
                if ans is None:
                    may_bidir = probe_grouped = False
                    bidir_trusted = False
                    ans, _, reach_dist = dijkstra_single(adj, n, s, t, None)
                    if reach_dist is not None:
                        reach = reach_dist
            else:
                ans, state, reach_dist = dijkstra_single(adj, n, s, t, cap)
                if reach_dist is not None:
                    reach = reach_dist
                if ans is None:
                    ans, _ = run_bidir(s, t)
                    if ans is None:
                        may_bidir = probe_grouped = False
                        ans, _, reach_dist = dijkstra_single(
                            adj, n, s, t, None, state)
                        if reach_dist is not None:
                            reach = reach_dist
            done[t] = ans
            answers[j] = ans
    return answers


def solve_case(data):
    n = int(data[0])
    m = int(data[1])
    q = int(data[2])
    edge_base = 3
    query_base = edge_base + 3 * m
    src = data[query_base:query_base + 2 * q:2]
    tgt = data[query_base + 1:query_base + 2 * q:2]
    if q > 2000 and len(set(zip(src[:1000], tgt[:1000]))) <= 800:
        pairs = list(zip(src, tgt))
        unique = dict.fromkeys(pairs)
        if len(unique) * 2 < q:
            usrc, utgt = zip(*unique)
            solved = solve_queries(
                data, edge_base, n, m, list(usrc), list(utgt))
            by_pair = dict(zip(unique, solved))
            return [by_pair[p] for p in pairs]
    return solve_queries(data, edge_base, n, m, src, tgt)


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            raw = f.read()
    else:
        raw = sys.stdin.buffer.read()
    tokens = raw.split()
    answers = solve_case(list(map(int, tokens))) if tokens else []
    out = "\n".join(map(str, answers))
    if out:
        out += "\n"
    if names:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + out_name, "w") as f:
            f.write(out)
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
