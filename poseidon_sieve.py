#!/usr/bin/env python3
"""
KoalaBear Frobenius Root-Sieve for Reduced-Round Poseidon2 CICO Cryptanalysis
Author: Wesley Nielsen (nilswes.dev@proton.me)
Field: KoalaBear Prime p = 2^31 - 2^24 + 1 = 2,130,706,433 (S-box: x^3 mod p)
"""

import time

# KoalaBear 31-bit prime field used in modern ZK-STARK / Poseidon2 provers
P = (1 << 31) - (1 << 24) + 1  # 2130706433

def poly_strip(a: list[int]) -> list[int]:
    while len(a) > 1 and a[-1] % P == 0:
        a.pop()
    if len(a) == 1 and a[0] % P == 0:
        return [0]
    return [c % P for c in a]

def poly_mul(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                res[i + j] = (res[i + j] + ca * cb) % P
    return poly_strip(res)

def poly_mod(a: list[int], m: list[int]) -> list[int]:
    a = poly_strip(a[:])
    m = poly_strip(m)
    deg_m = len(m) - 1
    inv_lead = pow(m[-1], -1, P)
    while len(a) - 1 >= deg_m and a != [0]:
        shift = (len(a) - 1) - deg_m
        factor = (a[-1] * inv_lead) % P
        for i in range(deg_m + 1):
            a[i + shift] = (a[i + shift] - factor * m[i]) % P
        a = poly_strip(a)
    return a

def poly_gcd(a: list[int], b: list[int]) -> list[int]:
    a, b = poly_strip(a), poly_strip(b)
    while b != [0]:
        a, b = b, poly_mod(a, b)
    if a != [0]:
        inv_lead = pow(a[-1], -1, P)
        a = [(c * inv_lead) % P for c in a]
    return a

def poly_powmod(base: list[int], exp: int, mod_poly: list[int]) -> list[int]:
    res = [1]
    cur = poly_mod(base, mod_poly)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, cur), mod_poly)
        cur = poly_mod(poly_mul(cur, cur), mod_poly)
        exp >>= 1
    return res

def poseidon2_toy_round(state: list[int], rc: list[int]) -> list[int]:
    # Add round constants + cubic S-box x^3 mod P + 2x2 Cauchy MDS matrix [[2, 1], [1, 2]]
    s0 = pow((state[0] + rc[0]) % P, 3, P)
    s1 = pow((state[1] + rc[1]) % P, 3, P)
    return [(2 * s0 + s1) % P, (s0 + 2 * s1) % P]

def solve_cico_frobenius(rounds: int = 3):
    round_constants = [[101, 202], [303, 404], [505, 606], [707, 808]]
    secret_x = 123456789

    # Forward evaluation for CICO input (secret_x, 0)
    st = [secret_x, 0]
    for r in range(rounds):
        st = poseidon2_toy_round(st, round_constants[r])
    target_y0 = st[0]

    print(f"[KoalaBear Sieve] Field p = {P} | Rounds = {rounds} | Target y0 = {target_y0}")
    t0 = time.perf_counter()

    # Construct symbolic polynomial F(x) = H_0(x, 0) - target_y0 over F_p
    p0 = [0, 1]  # symbolic x
    p1 = [0]     # constrained input 0
    for r in range(rounds):
        u0 = [(p0[0] + round_constants[r][0]) % P] + p0[1:]
        u1 = [(p1[0] + round_constants[r][1]) % P] + p1[1:]
        s0 = poly_mul(poly_mul(u0, u0), u0)
        s1 = poly_mul(poly_mul(u1, u1), u1)
        # MDS mix
        len_max = max(len(s0), len(s1))
        s0 += [0] * (len_max - len(s0))
        s1 += [0] * (len_max - len(s1))
        p0 = [(2 * s0[i] + s1[i]) % P for i in range(len_max)]
        p1 = [(s0[i] + 2 * s1[i]) % P for i in range(len_max)]

    F = poly_strip(p0)
    F[0] = (F[0] - target_y0) % P
    print(f"[Algebraic Build] Univariate polynomial degree = {len(F) - 1}")

    # Frobenius field sieve: gcd(F(x), x^p - x) strips all non-F_p roots without memory tables
    x_p = poly_powmod([0, 1], P, F)
    x_p_minus_x = poly_strip([(x_p[0] if len(x_p) > 0 else 0), ((x_p[1] if len(x_p) > 1 else 0) - 1) % P] + x_p[2:])
    g = poly_gcd(F, x_p_minus_x)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    if len(g) == 2:
        recovered_x = (-g[0]) % P
        print(f"[SOLVED] Recovered exact preimage x = {recovered_x} in {elapsed_ms:.2f} ms (Match: {recovered_x == secret_x})")
    else:
        print(f"[RESULT] Reduced factor degree = {len(g) - 1} in {elapsed_ms:.2f} ms")

if __name__ == "__main__":
    solve_cico_frobenius(rounds=3)
