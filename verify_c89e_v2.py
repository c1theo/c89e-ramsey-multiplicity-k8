"""Independent Zero-Float Exact Verifier V2 for C_89e ([Col2026-89e]).

Pure Python 3 standard library only (runs cleanly under `python -B -O -I -S`).
Algorithmically distinct from V1 in every core component:
  - NO `fractions` import: all rational arithmetic is raw exact integer `(num, den)` pairs
    using `math.gcd` and `math.lcm` only (zero float literals, zero `/` division, zero `assert`).
  - Distinct z-orbit decomposition: fixes the LAST vertex z[k-1] = 0 with h-majority placed in
    the tail `[k-b..k-1]` and canonicalizes reverse-order tuples under AGL(n_low, 2).
  - Distinct u_low elimination: constructs the explicit ncross x (k * n_low) vertex-variable
    GF(2) incidence matrix A, row-reduces the augmented matrix [A | I] to extract the exact
    left-nullspace parity-check rows directly (instead of edge-space column projection).
  - Distinct t-enumeration: uses explicit permutation-subgroup stabilizer orbits of S_{t_dim}
    acting on Even(F_2^{t_dim}) for cross-fiber orbits, and builds the explicit 2^{t_dim+1}-state
    fiber adjacency matrix for zero-cross-edge single-fiber orbits.
  - Independently runs an UNREDUCED 128-block brute-force K_4 enumeration inside V2 and verifies
    brute_K4 == reduced_K4 == cert_K4, verifies W_0 against [Sha2026-89e], recomputes all 803 red
    and 425 blue K_8 coefficients from scratch, and certifies strict improvement over [Sha2026-89e].
"""

import itertools
import json
import math
import sys
import time
from pathlib import Path


def v2_fail_float(tok):
    raise ValueError("JSON float forbidden: " + str(tok))


def v2_fail_const(tok):
    raise ValueError("JSON non-finite constant forbidden: " + str(tok))


def v2_check(cond, msg):
    if not cond:
        raise ValueError("V2 REJECT: " + msg)


def v2_read_json_strict(filepath):
    return json.loads(
        filepath.read_text(encoding="utf-8"),
        parse_float=v2_fail_float,
        parse_constant=v2_fail_const,
    )


def v2_exact_int(x, tag):
    v2_check(isinstance(x, int) and not isinstance(x, bool), tag + " is not an exact int")
    return x


def v2_rat_reduce(num, den):
    v2_check(den > 0, "rational denominator must be > 0")
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def v2_rat_from_list(pair, tag):
    v2_check(isinstance(pair, list) and len(pair) == 2, tag + " must be [num, den]")
    n = v2_exact_int(pair[0], tag + ".num")
    d = v2_exact_int(pair[1], tag + ".den")
    return v2_rat_reduce(n, d)


def v2_rat_add(a, b):
    return v2_rat_reduce(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def v2_rat_sub(a, b):
    return v2_rat_reduce(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def v2_rat_mul(a, b):
    return v2_rat_reduce(a[0] * b[0], a[1] * b[1])


def v2_rat_lt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def v2_rat_le(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def v2_eval_poly_raw_int(r_rows, b_rows, poly_den, p0, p2, r0, r1):
    """Evaluate F_8 polynomial using one common integer denominator (zero Fraction)."""
    # Find common denominator L for all 4 rates
    common_d = math.lcm(p0[1], p2[1], r0[1], r1[1])
    ip0 = p0[0] * (common_d // p0[1])
    ip2 = p2[0] * (common_d // p2[1])
    ir0 = r0[0] * (common_d // r0[1])
    ir1 = r1[0] * (common_d // r1[1])
    iq0 = common_d - ip0
    iq2 = common_d - ip2
    is0 = common_d - ir0
    is1 = common_d - ir1

    max_deg = 0
    for row in r_rows:
        deg = row[0] + row[1] + row[2] + row[3]
        if deg > max_deg:
            max_deg = deg
    for row in b_rows:
        deg = row[0] + row[1] + row[2] + row[3]
        if deg > max_deg:
            max_deg = deg

    def int_pows(base, hi):
        arr = [1] * (hi + 1)
        for i in range(1, hi + 1):
            arr[i] = arr[i - 1] * base
        return arr

    pw_d = int_pows(common_d, max_deg)
    pw_p0 = int_pows(ip0, max_deg)
    pw_p2 = int_pows(ip2, max_deg)
    pw_s0 = int_pows(is0, max_deg)
    pw_s1 = int_pows(is1, max_deg)
    pw_q0 = int_pows(iq0, max_deg)
    pw_q2 = int_pows(iq2, max_deg)
    pw_r0 = int_pows(ir0, max_deg)
    pw_r1 = int_pows(ir1, max_deg)

    acc_r = 0
    for a, b, e, f, c in r_rows:
        rem = max_deg - (a + b + e + f)
        acc_r += c * pw_p0[a] * pw_p2[b] * pw_s0[e] * pw_s1[f] * pw_d[rem]

    acc_b = 0
    for a, b, e, f, c in b_rows:
        rem = max_deg - (a + b + e + f)
        acc_b += c * pw_q0[a] * pw_q2[b] * pw_r0[e] * pw_r1[f] * pw_d[rem]

    full_den = poly_den * pw_d[max_deg]
    return v2_rat_reduce(acc_r, full_den), v2_rat_reduce(acc_b, full_den)


def v2_brute_k4_128_exact():
    """Completely unreduced brute-force K_4 enumeration on the 128-block (d=2, t_dim=4) graphon."""
    ev4 = [x for x in range(16) if (x.bit_count() & 1) == 0]
    blocks = []
    for ul in range(2):
        for u3 in range(2):
            for zl in range(2):
                for h in range(2):
                    for t in ev4:
                        blocks.append((ul, u3, zl, h, t))
    nb = len(blocks)
    # 0=hard red, 1=hard blue, 2=p0, 3=p2, 4=r0, 5=r1
    adj = [[0] * nb for _ in range(nb)]
    for i in range(nb):
        uli, u3i, zli, hi, ti = blocks[i]
        for j in range(i, nb):
            ulj, u3j, zlj, hj, tj = blocks[j]
            dzl = zli ^ zlj
            dh = hi ^ hj
            du3 = u3i ^ u3j
            wt = (ti ^ tj).bit_count()
            if dzl != 0:
                f = ((uli ^ ulj) & dzl) ^ (du3 & dh) ^ (1 if wt == 2 else 0) ^ 1
                code = 1 if f else 0
            elif dh == 0:
                if wt == 0:
                    code = 0
                elif wt == 2:
                    code = 1
                else:
                    code = 5 if du3 else 4
            else:
                if du3 == 0 and wt == 0:
                    code = 2
                elif du3 == 1 and wt == 2:
                    code = 3
                elif du3 == 0 and wt == 4:
                    code = 1
                else:
                    code = 0
            adj[i][j] = code
            adj[j][i] = code

    rmap = {}
    bmap = {}
    row0 = adj[0]
    for a in range(nb):
        c0a = row0[a]
        r_a = (c0a != 1)
        b_a = (c0a != 0)
        if not r_a and not b_a:
            continue
        rowa = adj[a]
        for b in range(a, nb):
            c0b = row0[b]
            cab = rowa[b]
            r_b = r_a and (c0b != 1) and (cab != 1)
            b_b = b_a and (c0b != 0) and (cab != 0)
            if not r_b and not b_b:
                continue
            rowb = adj[b]
            for c in range(b, nb):
                c0c = row0[c]
                cac = rowa[c]
                cbc = rowb[c]
                mult = 1 if (a == b == c) else (3 if (a == b or b == c) else 6)
                if r_b and c0c != 1 and cac != 1 and cbc != 1:
                    e0 = e1 = e2 = e3 = 0
                    for x in (c0a, c0b, c0c, cab, cac, cbc):
                        if x == 2:
                            e0 += 1
                        elif x == 3:
                            e1 += 1
                        elif x == 4:
                            e2 += 1
                        elif x == 5:
                            e3 += 1
                    pk = (e0 << 15) | (e1 << 10) | (e2 << 5) | e3
                    rmap[pk] = rmap.get(pk, 0) + mult * nb
                if b_b and c0c != 0 and cac != 0 and cbc != 0:
                    e0 = e1 = e2 = e3 = 0
                    for x in (c0a, c0b, c0c, cab, cac, cbc):
                        if x == 2:
                            e0 += 1
                        elif x == 3:
                            e1 += 1
                        elif x == 4:
                            e2 += 1
                        elif x == 5:
                            e3 += 1
                    pk = (e0 << 15) | (e1 << 10) | (e2 << 5) | e3
                    bmap[pk] = bmap.get(pk, 0) + mult * nb
    return rmap, bmap


def v2_build_tail_orbits(k_verts, n_low):
    """Tail-anchored orbit decomposition: z[k-1] = 0, h=0 on tail [k-b..k-1], h=1 on head [0..k-b-1]."""
    nlow_sz = 1 << n_low
    low_mask = nlow_sz - 1

    def canon_tail(seq, h1_cnt):
        # Scan backwards from k_verts - 1 down to 0 so z[k-1] maps to 0!
        mp = [-1] * nlow_sz
        mp[0] = 0
        span_sz = 1
        anchor = seq[k_verts - 1] & low_mask
        res = [0] * k_verts
        for i in range(k_verts - 1, -1, -1):
            val = (seq[i] & low_mask) ^ anchor
            if mp[val] == -1:
                cur_sz = span_sz
                for x in range(nlow_sz):
                    if mp[x] != -1 and mp[x] < cur_sz:
                        mp[x ^ val] = mp[x] + cur_sz
                span_sz <<= 1
            res[i] = mp[val] + (nlow_sz if i < h1_cnt else 0)
        return tuple(res)

    out_orbs = []
    min_b = (k_verts + 1) >> 1
    for b_maj in range(min_b, k_verts + 1):
        h1_cnt = k_verts - b_maj
        # Build canonical candidates backwards from index k_verts - 1 down to 0
        cands = []
        buf = [0] * k_verts

        def fill_back(pos, max_low):
            if pos < 0:
                cands.append(tuple(buf))
                return
            r = max_low.bit_length()
            lim = nlow_sz if ((1 << r) + 1) > nlow_sz else ((1 << r) + 1)
            hi = nlow_sz if pos < h1_cnt else 0
            for x in range(lim):
                buf[pos] = x + hi
                nm = x if x > max_low else max_low
                fill_back(pos - 1, nm)

        buf[k_verts - 1] = 0
        fill_back(k_verts - 2, 0)

        visited = set()
        for rep in cands:
            if rep in visited:
                continue
            q = [rep]
            visited.add(rep)
            idx_q = 0
            while idx_q < len(q):
                cur = q[idx_q]
                idx_q += 1
                # Adjacent swaps inside head [0..h1_cnt-1] and inside tail [h1_cnt..k_verts-1]
                for i in range(1, k_verts):
                    if i == h1_cnt:
                        continue
                    nxt = list(cur)
                    nxt[i - 1], nxt[i] = nxt[i], nxt[i - 1]
                    cn = canon_tail(nxt, h1_cnt)
                    if cn not in visited:
                        visited.add(cn)
                        q.append(cn)
                # Side flip when balanced (2 * h1_cnt == k_verts)
                if (h1_cnt << 1) == k_verts:
                    nxt = [0] * k_verts
                    for i in range(h1_cnt):
                        nxt[i] = (cur[i + h1_cnt] & low_mask) + nlow_sz
                        nxt[i + h1_cnt] = cur[i] & low_mask
                    cn = canon_tail(nxt, h1_cnt)
                    if cn not in visited:
                        visited.add(cn)
                        q.append(cn)
            mx = 0
            for val in rep:
                lv = val & low_mask
                if lv > mx:
                    mx = lv
            r = mx.bit_length()
            side_m = 2 if (b_maj << 1) > k_verts else 1
            wt = len(q) * math.comb(k_verts, b_maj) * side_m * nlow_sz
            for j in range(r):
                wt *= (nlow_sz - (1 << j))
            out_orbs.append((rep, h1_cnt, wt))
    return out_orbs


def v2_vertex_left_nullspace(k_verts, n_low, cross_edges):
    """Build explicit ncross x (k * n_low) GF(2) vertex-variable incidence matrix A and
    row-reduce [A | I] to extract (rank, left_nullspace_circuits)."""
    nc = len(cross_edges)
    if nc == 0:
        return 0, []
    # Each row r has: a_mask (width k*n_low bits) and t_mask (width nc bits, initially 1<<r)
    rows_a = []
    rows_t = []
    for r, (u, v, dzl, _) in enumerate(cross_edges):
        am = (dzl << (u * n_low)) | (dzl << (v * n_low))
        rows_a.append(am)
        rows_t.append(1 << r)

    pivots = {}  # col_bit -> (a_mask, t_mask)
    null_circuits = []
    for r in range(nc):
        am = rows_a[r]
        tm = rows_t[r]
        while am:
            # Highest set bit as pivot column
            col = am.bit_length() - 1
            if col in pivots:
                pa, pt = pivots[col]
                am ^= pa
                tm ^= pt
            else:
                pivots[col] = (am, tm)
                break
        if am == 0:
            # tm is an exact left-nullspace row: sum_{c in tm} A[c] == 0 (mod 2)!
            null_circuits.append(tm)
    return len(pivots), null_circuits


def v2_perm_stabilizer_factory(t_dim):
    """Explicit S_{t_dim} permutation-subgroup stabilizer orbits on Even(F_2^{t_dim})."""
    even_words = [x for x in range(1 << t_dim) if (x.bit_count() & 1) == 0]
    all_perms = list(itertools.permutations(range(t_dim)))
    # Precompute action table: act[perm_idx][word] -> permuted word
    act = []
    for perm in all_perms:
        tbl = {}
        for w in even_words:
            nw = 0
            for src_b in range(t_dim):
                if (w >> src_b) & 1:
                    nw |= (1 << perm[src_b])
            tbl[w] = nw
        act.append(tbl)
    full_group = tuple(range(len(all_perms)))
    cache = {}

    def orbit_steps(group_key):
        if group_key in cache:
            return cache[group_key]
        visited = set()
        steps = []
        for w in even_words:
            if w in visited:
                continue
            orb = set()
            stab = []
            for pidx in group_key:
                img = act[pidx][w]
                orb.add(img)
                if img == w:
                    stab.append(pidx)
            visited.update(orb)
            steps.append((w, len(orb), tuple(stab)))
        cache[group_key] = tuple(steps)
        return cache[group_key]

    return even_words, full_group, orbit_steps


def v2_u3_masks_tail(k_verts):
    """Fix u_3[k-1] = 0 (anchor at LAST vertex, opposite of V1!)."""
    n_u3 = 1 << (k_verts - 1)
    all_m = (1 << n_u3) - 1
    same = [[0] * k_verts for _ in range(k_verts)]
    diff = [[0] * k_verts for _ in range(k_verts)]
    last = k_verts - 1
    for u in range(k_verts):
        for v in range(k_verts):
            ms = 0
            md = 0
            for bits in range(n_u3):
                bu = ((bits >> u) & 1) if u < last else 0
                bv = ((bits >> v) & 1) if v < last else 0
                if bu == bv:
                    ms |= (1 << bits)
                else:
                    md |= (1 << bits)
            same[u][v] = ms
            diff[u][v] = md
    return all_m, same, diff


def v2_single_fiber_exact_64(k_verts, h1_cnt, zo_wt, n_low, even_words, rmap, bmap):
    """Explicit 2^{t_dim+2}-state fiber adjacency enumeration for single-fiber (z_low == 0) orbits.
    Anchors vertex k-1 at state (u_3=0, h=0, t=0) and sums unordered multisets on h=0 and h=1!
    """
    n_t = len(even_words)
    # Build explicit 2*n_t states per h-side: state_id = (u3 * n_t) + t_idx
    # Anchor vertex k-1 has h=0, u3=0, t_idx=0 (factor 2 * n_t for (u3, t) translation; 2^{k*n_low} for u_low).
    base_scale = zo_wt * n_t * 2 * (1 << (k_verts * n_low))
    n_s = 2 * n_t
    # Precompute pairwise codes:
    # same-h: 0=red_hard, 1=blue_hard, 4=r0, 5=r1
    # opp-h:  0=red_hard, 1=blue_hard, 2=p0, 3=p2
    same_h = [[0] * n_s for _ in range(n_s)]
    opp_h = [[0] * n_s for _ in range(n_s)]
    for s1 in range(n_s):
        u1, ti1 = divmod(s1, n_t)
        w1 = even_words[ti1]
        for s2 in range(n_s):
            u2, ti2 = divmod(s2, n_t)
            w2 = even_words[ti2]
            du = u1 ^ u2
            wt = (w1 ^ w2).bit_count()
            if wt == 0:
                same_h[s1][s2] = 0
                opp_h[s1][s2] = 2 if du == 0 else 0
            elif wt == 2:
                same_h[s1][s2] = 1
                opp_h[s1][s2] = 3 if du == 1 else 0
            else:
                same_h[s1][s2] = 5 if du == 1 else 4
                opp_h[s1][s2] = 1 if du == 0 else 0

    b_maj = k_verts - h1_cnt
    fact = [math.factorial(i) for i in range(k_verts + 1)]

    # Helper: enumerate all valid cliques (as sorted state tuples + multinomial counts) on one h-side
    def enum_side_cliques(length, forbid_code, anchor_zero):
        # Returns list of (tuple_of_states, mult_int, e2_r0, e3_r1)
        out = []
        if length == 0:
            return [((), 1, 0, 0)]
        cur = [0] * length

        def rec(pos, lo, mult_denom, run_len, prev_s, c_r0, c_r1):
            if pos == length:
                m = fact[length] // (mult_denom * fact[run_len])
                out.append((tuple(cur), m, c_r0, c_r1))
                return
            for s in range(lo, n_s):
                if anchor_zero and same_h[0][s] == forbid_code:
                    continue
                ok = True
                nr0 = c_r0
                nr1 = c_r1
                if anchor_zero:
                    cd0 = same_h[0][s]
                    if cd0 == 4:
                        nr0 += 1
                    elif cd0 == 5:
                        nr1 += 1
                for j in range(pos):
                    cd = same_h[cur[j]][s]
                    if cd == forbid_code:
                        ok = False
                        break
                    if cd == 4:
                        nr0 += 1
                    elif cd == 5:
                        nr1 += 1
                if not ok:
                    continue
                cur[pos] = s
                if pos == 0:
                    rec(1, s, 1, 1, s, nr0, nr1)
                elif s == prev_s:
                    rec(pos + 1, s, mult_denom, run_len + 1, s, nr0, nr1)
                else:
                    rec(pos + 1, s, mult_denom * fact[run_len], 1, s, nr0, nr1)

        rec(0, 0, 1, 0, -1, 0, 0)
        return out

    # 1) RED (forbid_code = 1): tiny on both sides!
    red_s0 = enum_side_cliques(b_maj - 1, 1, True)
    red_s1 = enum_side_cliques(h1_cnt, 1, False)
    for tup0, m0, r0a, r1a in red_s0:
        full0 = (0,) + tup0
        for tup1, m1, r0b, r1b in red_s1:
            e0 = 0
            e1 = 0
            alive = True
            for sa in full0:
                row = opp_h[sa]
                for sb in tup1:
                    cd = row[sb]
                    if cd == 1:
                        alive = False
                        break
                    if cd == 2:
                        e0 += 1
                    elif cd == 3:
                        e1 += 1
                if not alive:
                    break
            if alive:
                pk = (e0 << 15) | (e1 << 10) | ((r0a + r0b) << 5) | (r1a + r1b)
                rmap[pk] = rmap.get(pk, 0) + base_scale * m0 * m1

    # 2) BLUE (forbid_code = 0): strictly distinct t within each side!
    #    For each Blue-valid state set on h=0, filter states on h=1 compatible with ALL full0 states!
    blue_s0 = enum_side_cliques(b_maj - 1, 0, True)
    for tup0, m0, r0a, r1a in blue_s0:
        full0 = (0,) + tup0
        if h1_cnt == 0:
            pk = (r0a << 5) | r1a
            bmap[pk] = bmap.get(pk, 0) + base_scale * m0
            continue
        # Only h=1 states compatible with ALL sa in full0 (opp_h[sa][sb] != 0)!
        compat = []
        compat_p0 = []
        compat_p2 = []
        for sb in range(n_s):
            ok = True
            cp0 = 0
            cp2 = 0
            for sa in full0:
                cd = opp_h[sa][sb]
                if cd == 0:
                    ok = False
                    break
                if cd == 2:
                    cp0 += 1
                elif cd == 3:
                    cp2 += 1
            if ok:
                compat.append(sb)
                compat_p0.append(cp0)
                compat_p2.append(cp2)
        nc = len(compat)
        if nc < h1_cnt:
            continue
        cur1 = [0] * h1_cnt
        # Notice: in BLUE, same_h[s][s] == 0 (forbid_code!), so ALL states on h=1 are strictly distinct!
        m_b = base_scale * m0 * fact[h1_cnt]

        def dfs_b1(pos, start_idx, e0, e1, e2, e3):
            if pos == h1_cnt:
                pk = (e0 << 15) | (e1 << 10) | (e2 << 5) | e3
                bmap[pk] = bmap.get(pk, 0) + m_b
                return
            rem = h1_cnt - pos
            for ci in range(start_idx, nc - rem + 1):
                sb = compat[ci]
                ok = True
                ne2 = e2
                ne3 = e3
                row = same_h[sb]
                for j in range(pos):
                    cd = row[cur1[j]]
                    if cd == 0:
                        ok = False
                        break
                    if cd == 4:
                        ne2 += 1
                    elif cd == 5:
                        ne3 += 1
                if ok:
                    cur1[pos] = sb
                    dfs_b1(pos + 1, ci + 1, e0 + compat_p0[ci], e1 + compat_p2[ci], ne2, ne3)

        dfs_b1(0, 0, 0, 0, r0a, r1a)


def v2_compute_exact_poly(k_verts, n_low, t_dim):
    even_words, full_group, orbit_steps = v2_perm_stabilizer_factory(t_dim)
    nlow_sz = 1 << n_low
    low_mask = nlow_sz - 1
    edges = [(i, j) for i in range(k_verts) for j in range(i + 1, k_verts)]
    all_u3, same_u3, diff_u3 = v2_u3_masks_tail(k_verts)
    n_u3 = 1 << (k_verts - 1)
    last_v = k_verts - 1
    wt_tbl = [x.bit_count() for x in range(1 << t_dim)]

    orbits = v2_build_tail_orbits(k_verts, n_low)
    tot_w = sum(w for _, _, w in orbits)
    v2_check(tot_w == (1 << ((n_low + 1) * k_verts)), "V2 tail-orbit weight sum mismatch")

    rmap = {}
    bmap = {}

    for z_rep, h1_cnt, zo_wt in orbits:
        all_zero_low = True
        for val in z_rep:
            if (val & low_mask) != 0:
                all_zero_low = False
                break
        if all_zero_low:
            v2_single_fiber_exact_64(k_verts, h1_cnt, zo_wt, n_low, even_words, rmap, bmap)
            continue

        # Identify fixed basis vertices scanning BACKWARDS from k_verts - 1 down to 0
        fixed_verts = [last_v]
        free_verts = []
        max_low = 0
        for i in range(k_verts - 2, -1, -1):
            zi = z_rep[i] & low_mask
            if zi.bit_length() > max_low.bit_length():
                fixed_verts.append(i)
                max_low = zi
            else:
                free_verts.append(i)
        nfree = len(free_verts)

        fe = []
        ce = []
        for i, j in edges:
            dzl = (z_rep[i] ^ z_rep[j]) & low_mask
            dh = ((z_rep[i] ^ z_rep[j]) >> n_low) & 1
            if dzl == 0:
                fe.append((i, j, dh))
            else:
                ce.append((i, j, dzl, dh))

        rank, null_masks = v2_vertex_left_nullspace(k_verts, n_low, ce)
        raw_cirs = []
        for tm in null_masks:
            c_ed = []
            c_vs = set()
            tmp = tm
            while tmp:
                lsb = tmp & -tmp
                cidx = lsb.bit_length() - 1
                tmp ^= lsb
                ci, cj, _, cdh = ce[cidx]
                c_ed.append((ci, cj, cdh))
                c_vs.add(ci)
                c_vs.add(cj)
            raw_cirs.append((c_ed, c_vs))

        # Order free vertices to close fiber edges and left-nullspace circuits early
        placed = set(fixed_verts)
        ord_f = []
        rem_f = list(free_verts)
        while rem_f:
            pick = rem_f[0]
            pick_sc = -1
            for v in rem_f:
                sc = 0
                for u in placed:
                    if z_rep[u] == z_rep[v]:
                        sc += 11
                    elif (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                        sc += 14
                nxt_p = placed | {v}
                for _, cvs in raw_cirs:
                    if v in cvs:
                        left = len(cvs - nxt_p)
                        if left == 0:
                            sc += 37
                        elif left == 1:
                            sc += 4
                if sc > pick_sc:
                    pick_sc = sc
                    pick = v
            ord_f.append(pick)
            placed.add(pick)
            rem_f.remove(pick)

        pos_map = {u: -1 for u in fixed_verts}
        for d, v in enumerate(ord_f):
            pos_map[v] = d

        prev_f = [[] for _ in range(nfree)]
        for d, v in enumerate(ord_f):
            for u in fixed_verts:
                if (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                    prev_f[d].append((u, ((z_rep[u] ^ z_rep[v]) >> n_low) & 1))
            for pd in range(d):
                u = ord_f[pd]
                if (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                    prev_f[d].append((u, ((z_rep[u] ^ z_rep[v]) >> n_low) & 1))

        init_r = all_u3
        init_b = all_u3
        cirs_d = [[] for _ in range(nfree)]
        for c_ed, c_vs in raw_cirs:
            md = max(pos_map[v] for v in c_vs)
            dh1_e = [(i, j) for i, j, dh in c_ed if dh == 1]
            m1 = 0
            for bits in range(n_u3):
                par = 0
                for i, j in dh1_e:
                    bi = ((bits >> i) & 1) if i < last_v else 0
                    bj = ((bits >> j) & 1) if j < last_v else 0
                    par ^= (bi ^ bj)
                if par:
                    m1 |= (1 << bits)
            m0 = all_u3 ^ m1
            odd_l = len(c_ed) & 1
            pairs = tuple((i, j) for i, j, _ in c_ed)
            if md == -1:
                init_b &= m0
                init_r &= (m1 if odd_l else m0)
            else:
                cirs_d[md].append((pairs, odd_l, m0, m1))

        if not init_r and not init_b:
            continue

        base_m = zo_wt * (len(even_words) ** (k_verts - nfree)) * 2 * (1 << (k_verts * n_low - rank))
        fe0 = [(i, j) for i, j, dh in fe if dh == 0]
        fe1 = [(i, j) for i, j, dh in fe if dh == 1]
        t_arr = [0] * k_verts

        def search(depth, grp_key, tw, mr, mb):
            if depth == nfree:
                w = base_m * tw
                if not fe:
                    if mr:
                        rmap[0] = rmap.get(0, 0) + w * mr.bit_count()
                    if mb:
                        bmap[0] = bmap.get(0, 0) + w * mb.bit_count()
                    return
                a_r4 = [(i, j) for i, j in fe0 if wt_tbl[t_arr[i] ^ t_arr[j]] == 4]
                a_p0 = [(i, j) for i, j in fe1 if wt_tbl[t_arr[i] ^ t_arr[j]] == 0]
                a_p2 = [(i, j) for i, j in fe1 if wt_tbl[t_arr[i] ^ t_arr[j]] == 2]
                if not a_r4 and not a_p0 and not a_p2:
                    if mr:
                        rmap[0] = rmap.get(0, 0) + w * mr.bit_count()
                    if mb:
                        bmap[0] = bmap.get(0, 0) + w * mb.bit_count()
                    return
                for mask_cur, target in ((mr, rmap), (mb, bmap)):
                    mm = mask_cur
                    while mm:
                        lsb = mm & -mm
                        bits = lsb.bit_length() - 1
                        mm ^= lsb
                        e0 = 0
                        for i, j in a_p0:
                            bi = ((bits >> i) & 1) if i < last_v else 0
                            bj = ((bits >> j) & 1) if j < last_v else 0
                            if bi == bj:
                                e0 += 1
                        e1 = 0
                        for i, j in a_p2:
                            bi = ((bits >> i) & 1) if i < last_v else 0
                            bj = ((bits >> j) & 1) if j < last_v else 0
                            if bi != bj:
                                e1 += 1
                        e2 = 0
                        e3 = 0
                        for i, j in a_r4:
                            bi = ((bits >> i) & 1) if i < last_v else 0
                            bj = ((bits >> j) & 1) if j < last_v else 0
                            if bi != bj:
                                e3 += 1
                            else:
                                e2 += 1
                        pk = (e0 << 15) | (e1 << 10) | (e2 << 5) | e3
                        target[pk] = target.get(pk, 0) + w
                return

            v = ord_f[depth]
            pf = prev_f[depth]
            cd = cirs_d[depth]
            for word, orb_sz, nxt_grp in orbit_steps(grp_key):
                nr = mr
                nb = mb
                for u, dh in pf:
                    wt = wt_tbl[t_arr[u] ^ word]
                    if dh == 0:
                        if wt == 2:
                            nr = 0
                        elif wt == 0:
                            nb = 0
                    else:
                        if wt == 0:
                            nb &= same_u3[u][v]
                        elif wt == 2:
                            nb &= diff_u3[u][v]
                        else:
                            nb &= same_u3[u][v]
                            nr &= diff_u3[u][v]
                    if not nr and not nb:
                        break
                if not nr and not nb:
                    continue
                t_arr[v] = word
                for pairs, odd_l, m0, m1 in cd:
                    p2 = 0
                    for ci, cj in pairs:
                        if wt_tbl[t_arr[ci] ^ t_arr[cj]] == 2:
                            p2 ^= 1
                    if nb:
                        nb &= (m1 if p2 else m0)
                    if nr:
                        nr &= (m1 if (p2 ^ odd_l) else m0)
                    if not nr and not nb:
                        break
                if not nr and not nb:
                    continue
                search(depth + 1, nxt_grp, tw * orb_sz, nr, nb)

        search(0, full_group, 1, init_r, init_b)

    return rmap, bmap


def v2_unpack_terms(rows, tag):
    v2_check(isinstance(rows, list) and len(rows) > 0, tag + " must be non-empty")
    mp = {}
    for idx, r in enumerate(rows):
        v2_check(isinstance(r, list) and len(r) == 5, tag + " bad row len at " + str(idx))
        e0 = v2_exact_int(r[0], tag + ".e0")
        e1 = v2_exact_int(r[1], tag + ".e1")
        e2 = v2_exact_int(r[2], tag + ".e2")
        e3 = v2_exact_int(r[3], tag + ".e3")
        c = v2_exact_int(r[4], tag + ".c")
        v2_check(e0 >= 0 and e1 >= 0 and e2 >= 0 and e3 >= 0 and (e0 + e1 + e2 + e3) <= 28, tag + " bad exponents")
        v2_check(c > 0, tag + " coeff must be > 0")
        pk = (e0 << 15) | (e1 << 10) | (e2 << 5) | e3
        v2_check(pk not in mp, tag + " duplicate key")
        mp[pk] = c
    return mp


def v2_run_verification(cert_path):
    t0 = time.monotonic_ns()
    doc = v2_read_json_strict(cert_path)
    v2_check(isinstance(doc, dict), "root JSON must be object")
    v2_check(doc.get("schema_version") == "c89e-col2026-v1", "wrong schema_version")
    v2_check(doc.get("constant") == "C_89e", "wrong constant")

    gr = doc.get("graphon")
    v2_check(isinstance(gr, dict), "missing graphon")
    v2_check(v2_exact_int(gr.get("num_blocks"), "num_blocks") == 4096, "num_blocks != 4096")
    v2_check(v2_exact_int(gr.get("d"), "d") == 4, "d != 4")
    v2_check(v2_exact_int(gr.get("n_low"), "n_low") == 3, "n_low != 3")
    v2_check(v2_exact_int(gr.get("t_dim"), "t_dim") == 5, "t_dim != 5")
    v2_check(v2_exact_int(gr.get("t_even_size"), "t_even_size") == 16, "t_even_size != 16")
    v2_check(gr.get("cross_fiber_hard") is True, "cross_fiber_hard must be True")

    rt = gr.get("rates")
    v2_check(isinstance(rt, dict), "missing rates")
    p0 = v2_rat_from_list(rt.get("p0"), "p0")
    p2 = v2_rat_from_list(rt.get("p2"), "p2")
    r0 = v2_rat_from_list(rt.get("r0"), "r0")
    r1 = v2_rat_from_list(rt.get("r1"), "r1")
    zero_r = (0, 1)
    one_r = (1, 1)
    for lbl, rv in (("p0", p0), ("p2", p2), ("r0", r0), ("r1", r1)):
        v2_check(v2_rat_le(zero_r, rv) and v2_rat_le(rv, one_r), lbl + " outside [0, 1]")

    poly = doc.get("polynomial")
    v2_check(isinstance(poly, dict), "missing polynomial")
    dlog2 = v2_exact_int(poly.get("denom_log2"), "denom_log2")
    den = v2_exact_int(poly.get("denom"), "denom")
    v2_check(dlog2 == 37 and den == (1 << 37), "denom must equal 2^37")
    cert_r = v2_unpack_terms(poly.get("red_terms"), "red_terms")
    cert_b = v2_unpack_terms(poly.get("blue_terms"), "blue_terms")
    v2_check(v2_exact_int(poly.get("red_term_count"), "red_term_count") == len(cert_r), "red_term_count mismatch")
    v2_check(v2_exact_int(poly.get("blue_term_count"), "blue_term_count") == len(cert_b), "blue_term_count mismatch")

    # Positive control 1: Independent unreduced 128-block K_4 brute force == V2 reduced K_4 == cert K_4
    pos = doc.get("positive_controls")
    v2_check(isinstance(pos, dict), "missing positive_controls")
    k4 = pos.get("k4_d2_t4_exact_128blocks")
    v2_check(isinstance(k4, dict), "missing k4 control")
    k4_den = v2_exact_int(k4.get("raw_denom"), "k4.raw_denom")
    v2_check(k4_den == (1 << 28), "k4 raw_denom != 2^28")
    k4_cert_r = v2_unpack_terms(k4.get("red_terms"), "k4.red")
    k4_cert_b = v2_unpack_terms(k4.get("blue_terms"), "k4.blue")
    k4_bf_r, k4_bf_b = v2_brute_k4_128_exact()
    v2_check(k4_bf_r == k4_cert_r and k4_bf_b == k4_cert_b, "K_4 brute force != cert")
    k4_red_r, k4_red_b = v2_compute_exact_poly(4, 1, 4)
    v2_check(k4_red_r == k4_bf_r and k4_red_b == k4_bf_b, "K_4 V2 reduced != K_4 brute force")
    k4_ev_r, k4_ev_b = v2_eval_poly_raw_int(k4["red_terms"], k4["blue_terms"], k4_den, p0, p2, r0, r1)
    k4_tot = v2_rat_mul(v2_rat_add(k4_ev_r, k4_ev_b), (32, 1))
    v2_check(k4_tot == v2_rat_from_list(k4.get("eval_scaled_2p5"), "k4.eval"), "K_4 eval mismatch")

    # Positive control 2: W_0 base graphon matches [Sha2026-89e] bit-for-bit
    w0 = pos.get("w0_base_graphon")
    v2_check(isinstance(w0, dict), "missing w0 control")
    w0_r, w0_b = v2_eval_poly_raw_int(poly["red_terms"], poly["blue_terms"], den, zero_r, zero_r, zero_r, zero_r)
    v2_check(w0_r == v2_rat_reduce(644884569, 1 << 31), "W_0 Red != [Sha2026-89e]")
    v2_check(w0_b == v2_rat_reduce(720781425, 1 << 31), "W_0 Blue != [Sha2026-89e]")
    v2_check(w0_r == v2_rat_from_list(w0.get("red_scaled_2p27"), "w0.red"), "w0.red mismatch")
    v2_check(w0_b == v2_rat_from_list(w0.get("blue_scaled_2p27"), "w0.blue"), "w0.blue mismatch")
    v2_check(v2_rat_add(w0_r, w0_b) == v2_rat_from_list(w0.get("total_scaled_2p27"), "w0.total"), "w0.total mismatch")

    # Exact raw-integer evaluation at certified rates
    ev = doc.get("exact_evaluation")
    v2_check(isinstance(ev, dict), "missing exact_evaluation")
    val_r, val_b = v2_eval_poly_raw_int(poly["red_terms"], poly["blue_terms"], den, p0, p2, r0, r1)
    val_tot = v2_rat_add(val_r, val_b)
    v2_check(val_r == v2_rat_from_list(ev.get("red_scaled_2p27"), "ev.red"), "ev.red mismatch")
    v2_check(val_b == v2_rat_from_list(ev.get("blue_scaled_2p27"), "ev.blue"), "ev.blue mismatch")
    v2_check(val_tot == v2_rat_from_list(ev.get("total_scaled_2p27"), "ev.total"), "ev.total mismatch")
    ub = v2_rat_from_list(ev.get("upper_bound_scaled_2p27"), "ev.ub")
    prior = v2_rat_from_list(ev.get("prior_sha2026_upper_bound_scaled_2p27"), "ev.prior")
    v2_check(v2_rat_lt(val_tot, ub), "exact total is not strictly below claimed upper bound")
    v2_check(v2_rat_lt(ub, prior), "claimed upper bound does not strictly beat [Sha2026-89e]")

    # Main independent from-scratch K_8 recomputation
    raw_r, raw_b = v2_compute_exact_poly(8, 3, 5)
    mask32 = (1 << 32) - 1
    comp_r = {}
    for pk, val in raw_r.items():
        v2_check((val & mask32) == 0, "K_8 red coeff not divisible by 2^32")
        comp_r[pk] = val >> 32
    comp_b = {}
    for pk, val in raw_b.items():
        v2_check((val & mask32) == 0, "K_8 blue coeff not divisible by 2^32")
        comp_b[pk] = val >> 32
    v2_check(comp_r == cert_r, "K_8 recomputed RED polynomial != cert")
    v2_check(comp_b == cert_b, "K_8 recomputed BLUE polynomial != cert")

    ms = (time.monotonic_ns() - t0) // 1000000
    dec20 = (val_tot[0] * (10 ** 20)) // val_tot[1]
    print("V2 PASS: C_89e exact certificate verified from scratch (raw int, zero Fraction).")
    print("  K_4 128-block unreduced brute-force == reduced == cert: PASS")
    print("  W_0 [Sha2026-89e] control: PASS (Red=644884569/2^31, Blue=720781425/2^31)")
    print("  K_8 terms verified: R=" + str(len(comp_r)) + ", B=" + str(len(comp_b)))
    print("  Exact F_8 * 2^27 = 0." + str(dec20).zfill(20) + "... < " + str(ub[0]) + "/" + str(ub[1]))
    print("  Elapsed ms: " + str(ms))


def main():
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("cert_c89e_col2026.json")
    v2_run_verification(p)


if __name__ == "__main__":
    main()
