"""Independent Zero-Float Exact Verifier V1 for C_89e ([Col2026-89e]).

Pure Python 3 standard library only (runs cleanly under `python -B -O -I -S`).
Algorithm V1:
  - Uses `fractions.Fraction` (constructed strictly from exact integers; zero float literals,
    zero `/` division operators, zero `assert` statements, strict JSON float/constant rejection).
  - Decomposes z = (z_low, h) in (F_2^3 x F_2)^8 into 559 same-shift AGL(3,2) x (S_b x S_{8-b})
    orbits fixing z[0] = 0 with h-majority b in {4, 5, 6, 7, 8}, verifying sum(weights) == 16^8.
  - Eliminates u_low via GF(2) edge-space column basis and dual parity-check circuits.
  - Enumerates t in Even(F_2^5) via S_5 coordinate-block DFS with incremental 128-bit u_3 mask
    pruning from both in-fiber hard edges and cross-fiber dual parity-check circuits (plus exact
    unordered-multiset enumeration on the 5 zero-cross-edge nfree=7 orbits).
  - Independently recomputes ALL 803 red and 425 blue exact integer polynomial coefficients of
    F_8(W) * 2^27 from scratch, checks exact equality with the certificate, runs both positive
    controls (K_4 128-block brute force and W_0 exact match against [Sha2026-89e]), and certifies
    F_8(W) * 2^27 < 630579272482605 / 10^15 < 630994008288546 / 10^15.
"""

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path


def v1_reject_float(token):
    raise ValueError("Floating-point literal rejected in certificate JSON: " + str(token))


def v1_reject_const(token):
    raise ValueError("Non-finite JSON constant rejected in certificate JSON: " + str(token))


def v1_load_strict_json(path_obj):
    raw_text = path_obj.read_text(encoding="utf-8")
    return json.loads(
        raw_text,
        parse_float=v1_reject_float,
        parse_constant=v1_reject_const,
    )


def v1_require(condition, message):
    if not condition:
        raise ValueError("VERIFICATION FAILED: " + message)


def v1_parse_exact_int(val, label):
    v1_require(isinstance(val, int) and not isinstance(val, bool), label + " must be an exact int")
    return val


def v1_parse_fraction_pair(pair, label):
    v1_require(isinstance(pair, list) and len(pair) == 2, label + " must be a [num, den] list")
    num = v1_parse_exact_int(pair[0], label + "[0]")
    den = v1_parse_exact_int(pair[1], label + "[1]")
    v1_require(den > 0, label + " denominator must be positive")
    return Fraction(num, den)


def v1_build_even_words(dim):
    return [x for x in range(1 << dim) if (x.bit_count() & 1) == 0]


def v1_s5_steps_factory(even_words):
    cache = {}

    def get_steps(blocks):
        if blocks in cache:
            return cache[blocks]
        counts = {}
        for x in even_words:
            code = tuple((x & blk).bit_count() for blk in blocks)
            counts[code] = counts.get(code, 0) + 1
        out = []
        for code, w in counts.items():
            y = 0
            for blk, cnt in zip(blocks, code):
                v = blk
                for _ in range(cnt):
                    lsb = v & -v
                    y |= lsb
                    v ^= lsb
            parts = []
            for blk in blocks:
                a = blk & y
                b = blk ^ a
                if a:
                    parts.append(a)
                if b:
                    parts.append(b)
            out.append((y, w, tuple(parts)))
        cache[blocks] = tuple(out)
        return cache[blocks]

    return get_steps


def v1_build_same_shift_orbits(k_verts, n_low):
    nlow_sz = 1 << n_low
    low_mask = nlow_sz - 1

    def canonicalize(z_seq, b_side):
        tr = [-1] * nlow_sz
        tr[0] = 0
        sz = 1
        base = z_seq[0] & low_mask
        out = [0] * k_verts
        for i in range(k_verts):
            v = (z_seq[i] & low_mask) ^ base
            if tr[v] == -1:
                old_sz = sz
                for a in range(nlow_sz):
                    if tr[a] != -1 and tr[a] < old_sz:
                        tr[a ^ v] = tr[a] + old_sz
                sz <<= 1
            out[i] = tr[v] + (nlow_sz if i >= b_side else 0)
        return tuple(out)

    orbits = []
    start_b = (k_verts + 1) >> 1
    for b_side in range(start_b, k_verts + 1):
        cands = []

        def extend(cur):
            length = len(cur)
            if length == k_verts:
                cands.append(tuple(cur))
                return
            mx = 0
            for val in cur:
                lv = val & low_mask
                if lv > mx:
                    mx = lv
            r = mx.bit_length()
            lim = nlow_sz if ((1 << r) + 1) > nlow_sz else ((1 << r) + 1)
            hi = nlow_sz if length >= b_side else 0
            for x in range(lim):
                cur.append(x + hi)
                extend(cur)
                cur.pop()

        extend([0])
        seen = set()
        for z_rep in cands:
            if z_rep in seen:
                continue
            orb = [z_rep]
            seen.add(z_rep)
            qi = 0
            while qi < len(orb):
                u = orb[qi]
                qi += 1
                for i in range(1, k_verts):
                    if i == b_side:
                        continue
                    y_list = list(u)
                    y_list[i - 1], y_list[i] = y_list[i], y_list[i - 1]
                    yc = canonicalize(y_list, b_side)
                    if yc not in seen:
                        seen.add(yc)
                        orb.append(yc)
                if (b_side << 1) == k_verts:
                    y_list = [0] * k_verts
                    for i in range(b_side):
                        y_list[i] = u[i + b_side] & low_mask
                        y_list[i + b_side] = (u[i] & low_mask) + nlow_sz
                    yc = canonicalize(y_list, b_side)
                    if yc not in seen:
                        seen.add(yc)
                        orb.append(yc)
            mx = 0
            for val in z_rep:
                lv = val & low_mask
                if lv > mx:
                    mx = lv
            r = mx.bit_length()
            side_factor = 2 if (b_side << 1) > k_verts else 1
            w = len(orb) * math.comb(k_verts, b_side) * side_factor * nlow_sz
            for i in range(r):
                w *= (nlow_sz - (1 << i))
            orbits.append((z_rep, b_side, w))
    return orbits


def v1_precompute_u3_pair_masks(k_verts):
    n_u3 = 1 << (k_verts - 1)
    all_mask = (1 << n_u3) - 1
    eq = [[0] * k_verts for _ in range(k_verts)]
    neq = [[0] * k_verts for _ in range(k_verts)]
    for u in range(k_verts):
        for v in range(k_verts):
            meq = 0
            mneq = 0
            for u3b in range(n_u3):
                ui = ((u3b >> (u - 1)) & 1) if u else 0
                uj = ((u3b >> (v - 1)) & 1) if v else 0
                if ui == uj:
                    meq |= (1 << u3b)
                else:
                    mneq |= (1 << u3b)
            eq[u][v] = meq
            neq[u][v] = mneq
    return all_mask, eq, neq


def v1_solve_single_fiber_multiset(k_verts, b_side, zo_weight, n_low, even_words, all_mask, eq_mask, neq_mask, r_poly, b_poly):
    """Exact unordered-multiset enumeration for single-fiber orbits (all z_low == 0, zero cross edges).

    Vertex 0 is fixed at t[0] = 0 (translation in Even(F_2^t_dim), factor |even_words|).
    Vertices 1..b_side-1 all have z = 0 (exchangeable -> non-decreasing t indices with multinomial weight).
    Vertices b_side..k_verts-1 all have z = 2^n_low (exchangeable -> non-decreasing t indices with multinomial weight).
    """
    n_t = len(even_words)
    # Multiplicity factor for u_low (free: 2^{k*n_low}), u_3[0] (2), t[0] (n_t), z-orbit (zo_weight)
    base_mult = zo_weight * n_t * 2 * (1 << (k_verts * n_low))
    wt_tbl = [[(a ^ b).bit_count() for b in even_words] for a in even_words]
    fact = [math.factorial(i) for i in range(k_verts + 1)]

    # Split RED and BLUE cleanly!
    # 1) RED on single fiber: within h=0, wt==2 is forbidden, so t[1..b-1] in {0} U {one single wt-4 word}!
    #    Within h=1, wt==2 is forbidden, so t[b..k-1] can use at most 2 words at distance 4!
    #    Just enumerate non-decreasing index tuples on h=0 and h=1 with wt!=2 check!
    # Precompute all valid non-decreasing Red tuples of length L on a single h-side:
    def gen_red_side(length, fixed_zero):
        out = []
        if length == 0:
            return [((), 1)]
        # A clique in {wt in {0, 4}} has at most 2 distinct vertices (since wt(4)+wt(4)=wt(2)!)
        if fixed_zero:
            # Vertex 0 is fixed at index 0 (word 0). Remaining `length` vertices can be 0 or one fixed wt-4 word w4!
            out.append(((0,) * length, 1))
            wt4_idxs = [idx for idx in range(1, n_t) if wt_tbl[0][idx] == 4]
            for w4 in wt4_idxs:
                for c_w4 in range(1, length + 1):
                    c_0 = length - c_w4
                    tup = (0,) * c_0 + (w4,) * c_w4
                    mult = fact[length] // (fact[c_0] * fact[c_w4])
                    out.append((tup, mult))
        else:
            # Single distinct word repeated `length` times
            for a in range(n_t):
                out.append(((a,) * length, 1))
            # Two distinct words (a < b) with wt_tbl[a][b] == 4
            for a in range(n_t):
                for b in range(a + 1, n_t):
                    if wt_tbl[a][b] == 4:
                        for c_b in range(1, length):
                            c_a = length - c_b
                            tup = (a,) * c_a + (b,) * c_b
                            mult = fact[length] // (fact[c_a] * fact[c_b])
                            out.append((tup, mult))
        return out

    r_side0 = gen_red_side(b_side - 1, True)
    r_side1 = gen_red_side(k_verts - b_side, False)
    fe_dh0 = [(i, j) for i in range(k_verts) for j in range(i + 1, k_verts) if (i < b_side) == (j < b_side)]
    fe_dh1 = [(i, j) for i in range(b_side) for j in range(b_side, k_verts)]

    for t0_tup, m0 in r_side0:
        for t1_tup, m1 in r_side1:
            t_idx = (0,) + t0_tup + t1_tup
            mr = all_mask
            for i, j in fe_dh1:
                if wt_tbl[t_idx[i]][t_idx[j]] == 4:
                    mr &= neq_mask[i][j]
                    if not mr:
                        break
            if not mr:
                continue
            w = base_mult * m0 * m1
            # Precompute active edges for this t_idx
            act_r4 = [(i, j) for i, j in fe_dh0 if wt_tbl[t_idx[i]][t_idx[j]] == 4]
            act_p0 = [(i, j) for i, j in fe_dh1 if wt_tbl[t_idx[i]][t_idx[j]] == 0]
            act_p2 = [(i, j) for i, j in fe_dh1 if wt_tbl[t_idx[i]][t_idx[j]] == 2]
            mask = mr
            while mask:
                lsb = mask & -mask
                u3b = lsb.bit_length() - 1
                mask ^= lsb
                e0 = 0
                for i, j in act_p0:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui == uj:
                        e0 += 1
                e1 = 0
                for i, j in act_p2:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui != uj:
                        e1 += 1
                e2 = 0
                e3 = 0
                for i, j in act_r4:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui != uj:
                        e3 += 1
                    else:
                        e2 += 1
                key = (e0, e1, e2, e3)
                r_poly[key] = r_poly.get(key, 0) + w

    # 2) BLUE on single fiber: within h=0, ALL t values must be STRICTLY DISTINCT (wt != 0)!
    #    Within h=1, ALL t values must be STRICTLY DISTINCT!
    #    Use DFS on strictly increasing indices for side 0 (starting > 0), then side 1 with u3 mask pruning!
    mult_b = fact[b_side - 1] * fact[k_verts - b_side]
    w_blue = base_mult * mult_b
    t_idx = [0] * k_verts

    def dfs_blue_s1(pos, start_i, mb):
        if pos == k_verts:
            act_r4 = [(i, j) for i, j in fe_dh0 if wt_tbl[t_idx[i]][t_idx[j]] == 4]
            act_p0 = [(i, j) for i, j in fe_dh1 if wt_tbl[t_idx[i]][t_idx[j]] == 0]
            act_p2 = [(i, j) for i, j in fe_dh1 if wt_tbl[t_idx[i]][t_idx[j]] == 2]
            mask = mb
            while mask:
                lsb = mask & -mask
                u3b = lsb.bit_length() - 1
                mask ^= lsb
                e0 = 0
                for i, j in act_p0:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui == uj:
                        e0 += 1
                e1 = 0
                for i, j in act_p2:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui != uj:
                        e1 += 1
                e2 = 0
                e3 = 0
                for i, j in act_r4:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    if ui != uj:
                        e3 += 1
                    else:
                        e2 += 1
                key = (e0, e1, e2, e3)
                b_poly[key] = b_poly.get(key, 0) + w_blue
            return
        rem_need = k_verts - pos
        for idx in range(start_i, n_t - rem_need + 1):
            nmb = mb
            row = wt_tbl[idx]
            for i in range(b_side):
                w_ij = row[t_idx[i]]
                if w_ij == 2:
                    nmb &= neq_mask[i][pos]
                else:
                    nmb &= eq_mask[i][pos]
                if not nmb:
                    break
            if nmb:
                t_idx[pos] = idx
                dfs_blue_s1(pos + 1, idx + 1, nmb)

    def dfs_blue_s0(pos, start_i):
        if pos == b_side:
            dfs_blue_s1(b_side, 0, all_mask)
            return
        rem_need = b_side - pos
        for idx in range(start_i, n_t - rem_need + 1):
            t_idx[pos] = idx
            dfs_blue_s0(pos + 1, idx + 1)

    dfs_blue_s0(1, 1)


def v1_compute_exact_polynomial(k_verts, n_low, t_dim):
    even_words = v1_build_even_words(t_dim)
    get_steps = v1_s5_steps_factory(even_words)
    nlow_sz = 1 << n_low
    low_mask = nlow_sz - 1
    m_edges = (k_verts * (k_verts - 1)) >> 1
    edges = [(i, j) for i in range(k_verts) for j in range(i + 1, k_verts)]
    all_mask, eq_mask, neq_mask = v1_precompute_u3_pair_masks(k_verts)
    n_u3 = 1 << (k_verts - 1)

    orbits = v1_build_same_shift_orbits(k_verts, n_low)
    tot_z_w = sum(w for _, _, w in orbits)
    v1_require(tot_z_w == (1 << ((n_low + 1) * k_verts)), "Orbit weight sum mismatch")

    r_poly = {}
    b_poly = {}
    wt_xor = [x.bit_count() for x in range(1 << t_dim)]
    full_t_block = ((1 << t_dim) - 1,)

    for z_rep, b_side, zo_w in orbits:
        # Check if single-fiber (all z_low == 0)
        all_zero_low = True
        for val in z_rep:
            if (val & low_mask) != 0:
                all_zero_low = False
                break
        if all_zero_low:
            v1_solve_single_fiber_multiset(
                k_verts, b_side, zo_w, n_low, even_words, all_mask, eq_mask, neq_mask, r_poly, b_poly
            )
            continue

        # Edge-space GF(2) column basis for u_low
        basis = [0] * m_edges
        rank = 0

        def reduce_vec(vec):
            for bit in range(m_edges - 1, -1, -1):
                if ((vec >> bit) & 1) and basis[bit]:
                    vec ^= basis[bit]
            return vec

        for i in range(k_verts):
            for j_bit in range(n_low):
                v = 0
                for e_idx, (a, c) in enumerate(edges):
                    if (a == i or c == i) and ((((z_rep[a] ^ z_rep[c]) & low_mask) >> j_bit) & 1):
                        v |= (1 << e_idx)
                v = reduce_vec(v)
                if v:
                    basis[v.bit_length() - 1] = v
                    rank += 1

        # Identify free vs fixed t-vertices (S(z_low) basis elimination)
        free_idx = []
        is_free = [False] * k_verts
        for i in range(1, k_verts):
            mx = 0
            for j in range(i):
                lv = z_rep[j] & low_mask
                if lv > mx:
                    mx = lv
            zi = z_rep[i] & low_mask
            if zi.bit_length() <= mx.bit_length():
                free_idx.append(i)
                is_free[i] = True
        nfree = len(free_idx)
        fixed_verts = [i for i in range(k_verts) if not is_free[i]]

        # Separate fiber edges and cross edges with dual reduction masks
        fe = []
        ce = []
        for e_idx, (i, j) in enumerate(edges):
            dzl = (z_rep[i] ^ z_rep[j]) & low_mask
            dh = ((z_rep[i] ^ z_rep[j]) >> n_low) & 1
            if dzl == 0:
                fe.append((i, j, dh))
            else:
                rm = reduce_vec(1 << e_idx)
                ce.append((i, j, dh, rm))

        # Build dual parity-check circuits: each non-pivot bit b_q that appears in ce[*].rm!
        bit_union = 0
        for _, _, _, rm in ce:
            bit_union |= rm
        raw_circuits = []
        tmp_bits = bit_union
        while tmp_bits:
            lsb = tmp_bits & -tmp_bits
            bit_idx = lsb.bit_length() - 1
            tmp_bits ^= lsb
            c_edges = [(i, j, dh) for i, j, dh, rm in ce if (rm >> bit_idx) & 1]
            c_verts = set()
            for i, j, _ in c_edges:
                c_verts.add(i)
                c_verts.add(j)
            raw_circuits.append((c_edges, c_verts))

        # Greedy ordering of free vertices: maximize early fiber edges AND early circuit completions!
        assigned = set(fixed_verts)
        ord_free = []
        rem_free = list(free_idx)
        while rem_free:
            best_v = rem_free[0]
            best_sc = -1
            for v in rem_free:
                sc = 0
                for u in assigned:
                    if z_rep[u] == z_rep[v]:
                        sc += 12
                    elif (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                        sc += 15
                next_ass = assigned | {v}
                for _, cv in raw_circuits:
                    if v in cv:
                        unass = len(cv - next_ass)
                        if unass == 0:
                            sc += 40
                        elif unass == 1:
                            sc += 5
                if sc > best_sc:
                    best_sc = sc
                    best_v = v
            ord_free.append(best_v)
            assigned.add(best_v)
            rem_free.remove(best_v)

        depth_of = {u: -1 for u in fixed_verts}
        for d_idx, v in enumerate(ord_free):
            depth_of[v] = d_idx

        prev_fib = [[] for _ in range(nfree)]
        for d_idx, v in enumerate(ord_free):
            for u in fixed_verts:
                if (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                    prev_fib[d_idx].append((u, ((z_rep[u] ^ z_rep[v]) >> n_low) & 1))
            for prev_d in range(d_idx):
                u = ord_free[prev_d]
                if (z_rep[u] & low_mask) == (z_rep[v] & low_mask):
                    prev_fib[d_idx].append((u, ((z_rep[u] ^ z_rep[v]) >> n_low) & 1))

        # Precompute 128-bit u3 masks for each circuit and attach to max_depth!
        init_mR = all_mask
        init_mB = all_mask
        cir_at_depth = [[] for _ in range(nfree)]
        for c_edges, c_verts in raw_circuits:
            md = max(depth_of[v] for v in c_verts)
            u3_par1 = 0
            dh1_pairs = [(i, j) for i, j, dh in c_edges if dh == 1]
            for u3b in range(n_u3):
                p = 0
                for i, j in dh1_pairs:
                    ui = ((u3b >> (i - 1)) & 1) if i else 0
                    uj = ((u3b >> (j - 1)) & 1) if j else 0
                    p ^= (ui ^ uj)
                if p:
                    u3_par1 |= (1 << u3b)
            u3_par0 = all_mask ^ u3_par1
            len_odd = len(c_edges) & 1
            c_pairs = tuple((i, j) for i, j, _ in c_edges)
            if md == -1:
                # All vertices fixed at t = 0 -> wt == 0 -> par_wt2 == 0
                init_mB &= u3_par0
                init_mR &= (u3_par1 if len_odd else u3_par0)
            else:
                cir_at_depth[md].append((c_pairs, len_odd, u3_par0, u3_par1))

        if not init_mR and not init_mB:
            continue

        # Precompute multiplicity: zo_w * (|E|)^{k - nfree} * 2 * 2^{k*n_low - rank}
        base_mult = zo_w * (len(even_words) ** (k_verts - nfree)) * 2 * (1 << (k_verts * n_low - rank))
        fe_dh0 = [(i, j) for i, j, dh in fe if dh == 0]
        fe_dh1 = [(i, j) for i, j, dh in fe if dh == 1]
        t_val = [0] * k_verts

        def dfs(d_idx, blocks, tw, mR, mB):
            if d_idx == nfree:
                w = base_mult * tw
                if not fe:
                    if mR:
                        cnt = mR.bit_count()
                        r_poly[(0, 0, 0, 0)] = r_poly.get((0, 0, 0, 0), 0) + w * cnt
                    if mB:
                        cnt = mB.bit_count()
                        b_poly[(0, 0, 0, 0)] = b_poly.get((0, 0, 0, 0), 0) + w * cnt
                    return
                act_r4 = [(i, j) for i, j in fe_dh0 if wt_xor[t_val[i] ^ t_val[j]] == 4]
                act_p0 = [(i, j) for i, j in fe_dh1 if wt_xor[t_val[i] ^ t_val[j]] == 0]
                act_p2 = [(i, j) for i, j in fe_dh1 if wt_xor[t_val[i] ^ t_val[j]] == 2]
                if not act_r4 and not act_p0 and not act_p2:
                    if mR:
                        r_poly[(0, 0, 0, 0)] = r_poly.get((0, 0, 0, 0), 0) + w * mR.bit_count()
                    if mB:
                        b_poly[(0, 0, 0, 0)] = b_poly.get((0, 0, 0, 0), 0) + w * mB.bit_count()
                    return
                if mR:
                    mask = mR
                    while mask:
                        lsb = mask & -mask
                        u3b = lsb.bit_length() - 1
                        mask ^= lsb
                        e0 = 0
                        for i, j in act_p0:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui == uj:
                                e0 += 1
                        e1 = 0
                        for i, j in act_p2:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui != uj:
                                e1 += 1
                        e2 = 0
                        e3 = 0
                        for i, j in act_r4:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui != uj:
                                e3 += 1
                            else:
                                e2 += 1
                        key = (e0, e1, e2, e3)
                        r_poly[key] = r_poly.get(key, 0) + w
                if mB:
                    mask = mB
                    while mask:
                        lsb = mask & -mask
                        u3b = lsb.bit_length() - 1
                        mask ^= lsb
                        e0 = 0
                        for i, j in act_p0:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui == uj:
                                e0 += 1
                        e1 = 0
                        for i, j in act_p2:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui != uj:
                                e1 += 1
                        e2 = 0
                        e3 = 0
                        for i, j in act_r4:
                            ui = ((u3b >> (i - 1)) & 1) if i else 0
                            uj = ((u3b >> (j - 1)) & 1) if j else 0
                            if ui != uj:
                                e3 += 1
                            else:
                                e2 += 1
                        key = (e0, e1, e2, e3)
                        b_poly[key] = b_poly.get(key, 0) + w
                return

            v = ord_free[d_idx]
            pf = prev_fib[d_idx]
            cirs = cir_at_depth[d_idx]
            for y, sw, parts in get_steps(blocks):
                nR = mR
                nB = mB
                for u, dh in pf:
                    wt = wt_xor[t_val[u] ^ y]
                    if dh == 0:
                        if wt == 2:
                            nR = 0
                        elif wt == 0:
                            nB = 0
                    else:
                        if wt == 0:
                            nB &= eq_mask[u][v]
                        elif wt == 2:
                            nB &= neq_mask[u][v]
                        else:
                            nB &= eq_mask[u][v]
                            nR &= neq_mask[u][v]
                    if not nR and not nB:
                        break
                if not nR and not nB:
                    continue
                t_val[v] = y
                for c_pairs, len_odd, u3_par0, u3_par1 in cirs:
                    p2 = 0
                    for ci, cj in c_pairs:
                        if wt_xor[t_val[ci] ^ t_val[cj]] == 2:
                            p2 ^= 1
                    if nB:
                        nB &= (u3_par1 if p2 else u3_par0)
                    if nR:
                        nR &= (u3_par1 if (p2 ^ len_odd) else u3_par0)
                    if not nR and not nB:
                        break
                if not nR and not nB:
                    continue
                dfs(d_idx + 1, parts, tw * sw, nR, nB)

        dfs(0, full_t_block, 1, init_mR, init_mB)

    return r_poly, b_poly


def v1_eval_poly_fraction(r_terms, b_terms, denom_int, p0, p2, r0, r1):
    def powers(x):
        out = [Fraction(1, 1)]
        for _ in range(28):
            out.append(out[-1] * x)
        return out

    pp0 = powers(p0)
    pp2 = powers(p2)
    ps0 = powers(Fraction(1, 1) - r0)
    ps1 = powers(Fraction(1, 1) - r1)
    pq0 = powers(Fraction(1, 1) - p0)
    pq2 = powers(Fraction(1, 1) - p2)
    pr0 = powers(r0)
    pr1 = powers(r1)

    tot_r = Fraction(0, 1)
    for a, b, e, f, c in r_terms:
        tot_r += Fraction(c, 1) * pp0[a] * pp2[b] * ps0[e] * ps1[f]
    tot_b = Fraction(0, 1)
    for a, b, e, f, c in b_terms:
        tot_b += Fraction(c, 1) * pq0[a] * pq2[b] * pr0[e] * pr1[f]
    inv_d = Fraction(1, denom_int)
    return tot_r * inv_d, tot_b * inv_d


def v1_validate_term_table(raw_terms, label):
    v1_require(isinstance(raw_terms, list) and len(raw_terms) > 0, label + " must be non-empty list")
    out = {}
    for idx, row in enumerate(raw_terms):
        v1_require(isinstance(row, list) and len(row) == 5, label + " row length != 5 at " + str(idx))
        e0 = v1_parse_exact_int(row[0], label + ".e0")
        e1 = v1_parse_exact_int(row[1], label + ".e1")
        e2 = v1_parse_exact_int(row[2], label + ".e2")
        e3 = v1_parse_exact_int(row[3], label + ".e3")
        coeff = v1_parse_exact_int(row[4], label + ".coeff")
        v1_require(e0 >= 0 and e1 >= 0 and e2 >= 0 and e3 >= 0 and (e0 + e1 + e2 + e3) <= 28, label + " exponent out of range")
        v1_require(coeff > 0, label + " coeff must be positive")
        key = (e0, e1, e2, e3)
        v1_require(key not in out, label + " duplicate monomial key")
        out[key] = coeff
    return out


def v1_verify_certificate(cert_path):
    t_start = time.monotonic_ns()
    cert = v1_load_strict_json(cert_path)
    v1_require(isinstance(cert, dict), "Top-level JSON must be an object")
    v1_require(cert.get("schema_version") == "c89e-col2026-v1", "Unexpected schema_version")
    v1_require(cert.get("constant") == "C_89e", "Unexpected constant")

    graphon = cert.get("graphon")
    v1_require(isinstance(graphon, dict), "Missing graphon section")
    v1_require(v1_parse_exact_int(graphon.get("num_blocks"), "num_blocks") == 4096, "num_blocks must be 4096")
    v1_require(v1_parse_exact_int(graphon.get("d"), "d") == 4, "d must be 4")
    v1_require(v1_parse_exact_int(graphon.get("n_low"), "n_low") == 3, "n_low must be 3")
    v1_require(v1_parse_exact_int(graphon.get("t_dim"), "t_dim") == 5, "t_dim must be 5")
    v1_require(v1_parse_exact_int(graphon.get("t_even_size"), "t_even_size") == 16, "t_even_size must be 16")
    v1_require(graphon.get("cross_fiber_hard") is True, "cross_fiber_hard must be True")

    rates_obj = graphon.get("rates")
    v1_require(isinstance(rates_obj, dict), "Missing rates")
    p0 = v1_parse_fraction_pair(rates_obj.get("p0"), "p0")
    p2 = v1_parse_fraction_pair(rates_obj.get("p2"), "p2")
    r0 = v1_parse_fraction_pair(rates_obj.get("r0"), "r0")
    r1 = v1_parse_fraction_pair(rates_obj.get("r1"), "r1")
    for name, val in (("p0", p0), ("p2", p2), ("r0", r0), ("r1", r1)):
        v1_require(Fraction(0, 1) <= val <= Fraction(1, 1), name + " must lie in [0, 1]")

    poly = cert.get("polynomial")
    v1_require(isinstance(poly, dict), "Missing polynomial section")
    denom_log2 = v1_parse_exact_int(poly.get("denom_log2"), "denom_log2")
    denom = v1_parse_exact_int(poly.get("denom"), "denom")
    v1_require(denom_log2 == 37 and denom == (1 << 37), "denom must be 2^37")
    cert_r_map = v1_validate_term_table(poly.get("red_terms"), "red_terms")
    cert_b_map = v1_validate_term_table(poly.get("blue_terms"), "blue_terms")
    v1_require(v1_parse_exact_int(poly.get("red_term_count"), "red_term_count") == len(cert_r_map), "red_term_count mismatch")
    v1_require(v1_parse_exact_int(poly.get("blue_term_count"), "blue_term_count") == len(cert_b_map), "blue_term_count mismatch")

    # Positive Control 1: K_4 on d=2, n_low=1, t_dim=4 (128 blocks) computed by V1 engine vs certificate brute-force table
    pos = cert.get("positive_controls")
    v1_require(isinstance(pos, dict), "Missing positive_controls")
    k4_ctrl = pos.get("k4_d2_t4_exact_128blocks")
    v1_require(isinstance(k4_ctrl, dict), "Missing k4_d2_t4_exact_128blocks")
    k4_den = v1_parse_exact_int(k4_ctrl.get("raw_denom"), "k4.raw_denom")
    v1_require(k4_den == (1 << 28), "k4 raw_denom must be 2^28")
    k4_cert_r = v1_validate_term_table(k4_ctrl.get("red_terms"), "k4.red_terms")
    k4_cert_b = v1_validate_term_table(k4_ctrl.get("blue_terms"), "k4.blue_terms")
    k4_comp_r, k4_comp_b = v1_compute_exact_polynomial(4, 1, 4)
    v1_require(k4_comp_r == k4_cert_r, "K_4 positive control RED polynomial mismatch")
    v1_require(k4_comp_b == k4_cert_b, "K_4 positive control BLUE polynomial mismatch")
    k4_eval_r, k4_eval_b = v1_eval_poly_fraction(k4_ctrl["red_terms"], k4_ctrl["blue_terms"], k4_den, p0, p2, r0, r1)
    k4_expected = v1_parse_fraction_pair(k4_ctrl.get("eval_scaled_2p5"), "k4.eval_scaled_2p5")
    v1_require((k4_eval_r + k4_eval_b) * 32 == k4_expected, "K_4 positive control eval mismatch")

    # Positive Control 2: W_0 base graphon (p0=p2=r0=r1=0) bit-exact match against [Sha2026-89e]
    w0_ctrl = pos.get("w0_base_graphon")
    v1_require(isinstance(w0_ctrl, dict), "Missing w0_base_graphon")
    w0_r, w0_b = v1_eval_poly_fraction(
        poly["red_terms"], poly["blue_terms"], denom,
        Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1),
    )
    v1_require(w0_r == Fraction(644884569, 1 << 31), "W_0 Red does not match [Sha2026-89e] exact value")
    v1_require(w0_b == Fraction(720781425, 1 << 31), "W_0 Blue does not match [Sha2026-89e] exact value")
    v1_require(w0_r == v1_parse_fraction_pair(w0_ctrl.get("red_scaled_2p27"), "w0.red"), "w0.red cert mismatch")
    v1_require(w0_b == v1_parse_fraction_pair(w0_ctrl.get("blue_scaled_2p27"), "w0.blue"), "w0.blue cert mismatch")
    v1_require((w0_r + w0_b) == v1_parse_fraction_pair(w0_ctrl.get("total_scaled_2p27"), "w0.total"), "w0.total cert mismatch")

    # Exact evaluation at certified rational rates
    ev_sec = cert.get("exact_evaluation")
    v1_require(isinstance(ev_sec, dict), "Missing exact_evaluation section")
    val_r, val_b = v1_eval_poly_fraction(poly["red_terms"], poly["blue_terms"], denom, p0, p2, r0, r1)
    val_tot = val_r + val_b
    exp_r = v1_parse_fraction_pair(ev_sec.get("red_scaled_2p27"), "exact_evaluation.red")
    exp_b = v1_parse_fraction_pair(ev_sec.get("blue_scaled_2p27"), "exact_evaluation.blue")
    exp_tot = v1_parse_fraction_pair(ev_sec.get("total_scaled_2p27"), "exact_evaluation.total")
    ub_claim = v1_parse_fraction_pair(ev_sec.get("upper_bound_scaled_2p27"), "exact_evaluation.upper_bound")
    prior_ub = v1_parse_fraction_pair(ev_sec.get("prior_sha2026_upper_bound_scaled_2p27"), "exact_evaluation.prior_sha2026")

    v1_require(val_r == exp_r, "Exact Red evaluation mismatch")
    v1_require(val_b == exp_b, "Exact Blue evaluation mismatch")
    v1_require(val_tot == exp_tot, "Exact Total evaluation mismatch")
    v1_require(val_tot < ub_claim, "Certified total does not strictly satisfy claimed upper bound")
    v1_require(ub_claim < prior_ub, "Claimed upper bound does not strictly beat [Sha2026-89e]")

    # Main computation: independently recompute ALL K_8 (d=4, n_low=3, t_dim=5) polynomial coefficients!
    raw_r_k8, raw_b_k8 = v1_compute_exact_polynomial(8, 3, 5)
    shift_32 = 32
    mask_32 = (1 << shift_32) - 1
    comp_r_k8 = {}
    for key, val in raw_r_k8.items():
        v1_require((val & mask_32) == 0, "K_8 red coeff not divisible by 2^32")
        comp_r_k8[key] = val >> shift_32
    comp_b_k8 = {}
    for key, val in raw_b_k8.items():
        v1_require((val & mask_32) == 0, "K_8 blue coeff not divisible by 2^32")
        comp_b_k8[key] = val >> shift_32

    v1_require(comp_r_k8 == cert_r_map, "K_8 recomputed RED polynomial does not match certificate")
    v1_require(comp_b_k8 == cert_b_map, "K_8 recomputed BLUE polynomial does not match certificate")

    elapsed_ms = (time.monotonic_ns() - t_start) // 1000000
    dec20 = (val_tot.numerator * (10 ** 20)) // val_tot.denominator
    print("V1 PASS: C_89e exact certificate verified from scratch (zero-float Fraction).")
    print("  K_4 128-block control: PASS (R=" + str(len(comp_r_k8)) + " K_8 terms, B=" + str(len(comp_b_k8)) + " K_8 terms)")
    print("  W_0 [Sha2026-89e] control: PASS (Red=644884569/2^31, Blue=720781425/2^31)")
    print("  Exact F_8 * 2^27 = 0." + str(dec20).zfill(20) + "... < " + str(ub_claim.numerator) + "/" + str(ub_claim.denominator))
    print("  Elapsed ms: " + str(elapsed_ms))


def main():
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("cert_c89e_col2026.json")
    v1_verify_certificate(cert_path)


if __name__ == "__main__":
    main()
