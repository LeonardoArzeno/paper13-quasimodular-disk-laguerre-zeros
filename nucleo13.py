# -*- coding: utf-8 -*-
"""Núcleo numérico das animações do Paper 13 (03/12/2026).

R(τ) = Σ r(n) qⁿ e as peças da decomposição R = f⁶P₆ + f⁴P₄ + f²P₂ + 11/48 (Paper 8 / instruções do disco
hiperbólico), por redução ao domínio fundamental (mesma redução de gibi_da_prova/animar_todos.py, já validada).
Também R_pert (0-instanton: E₂ = E₄ = 1, S₁ = S₂ = 0) e R_1inst (1-instanton: termos até q₀¹).

Rodar no WSL:  NUMBA_CACHE_DIR=/tmp/nbc python3 nucleo13.py --teste
"""
import math
import sys

import numpy as np
from numba import njit

MAXIT = 3000
NT = 14
SIG1 = np.array([sum(d for d in range(1, n + 1) if n % d == 0) for n in range(1, NT + 1)], dtype=np.float64)
SIG3 = np.array([sum(d ** 3 for d in range(1, n + 1) if n % d == 0) for n in range(1, NT + 1)], dtype=np.float64)
SIG5 = np.array([sum(d ** 5 for d in range(1, n + 1) if n % d == 0) for n in range(1, NT + 1)], dtype=np.float64)


@njit(cache=True)
def reduz(x, y):
    """τ0 = γτ ∈ F com γ = [[A,B],[C,D]]; devolve (Re τ0, Im τ0, A, B, C, D, iterações)."""
    tr = x
    ti = y
    A = 1.0
    B = 0.0
    C = 0.0
    D = 1.0
    it = 0
    lim = 1.0 - 1e-13
    while it < MAXIT:
        n = math.floor(tr + 0.5)
        tr -= n
        A -= n * C
        B -= n * D
        m = math.sqrt(tr * tr + ti * ti)
        if m >= lim:
            break
        m2 = m * m
        tr, ti = -tr / m2, ti / m2
        a_ = A
        b_ = B
        A = -C
        B = -D
        C = a_
        D = b_
        it += 1
    return tr, ti, A, B, C, D, it


@njit(cache=True)
def blocos(tr, ti, s1t, s3t, s5t):
    """q₀, E₂, E₄, E₆, S₁ = θE₂, S₂ = θ²E₂ e R direta (série) em τ0."""
    e = math.exp(-2.0 * math.pi * ti)
    ang = 2.0 * math.pi * tr
    q = complex(e * math.cos(ang), e * math.sin(ang))
    qp = q
    a1 = 0j
    a3 = 0j
    a5 = 0j
    b1 = 0j
    b2 = 0j
    rs = 0j
    for n in range(s1t.shape[0]):
        nn = float(n + 1)
        a1 += s1t[n] * qp
        a3 += s3t[n] * qp
        a5 += s5t[n] * qp
        b1 += nn * s1t[n] * qp
        b2 += nn * nn * s1t[n] * qp
        rs += 5.0 * ((nn * nn - nn + 1.0) * s1t[n] - s3t[n]) * qp
        qp = qp * q
    return q, 1.0 - 24.0 * a1, 1.0 + 240.0 * a3, 1.0 - 504.0 * a5, -24.0 * b1, -24.0 * b2, rs


@njit(cache=True)
def pecas(x, y, s1t, s3t, s5t):
    """Para τ = x + iy: (R, f⁶P₆, f⁴P₄, f²P₂, R_pert, R_1inst, A, B, C, D, Im τ0, it)."""
    tr, ti, A, B, C, D, it = reduz(x, y)
    q, E2, E4, E6, S1, S2, rs = blocos(tr, ti, s1t, s3t, s5t)
    t0 = complex(tr, ti)
    f = A - C * t0
    if C == 0.0:
        u = 0j
    else:
        u = complex(0.0, 6.0 * C / math.pi) / f
    f2 = f * f
    f4 = f2 * f2
    f6 = f4 * f2
    p6 = f6 * (-(5.0 / 24.0) * S2 - (5.0 / 48.0) * S1 * u - (5.0 / 576.0) * E2 * u * u - (5.0 / 1728.0) * u * u * u)
    p4 = f4 * ((5.0 / 24.0) * S1 + (5.0 / 144.0) * E2 * u + (5.0 / 288.0) * u * u - E4 / 48.0)
    p2 = f2 * (-(5.0 / 24.0) * (E2 + u))
    if C == 0.0:
        R = rs
    else:
        R = p6 + p4 + p2 + 11.0 / 48.0
    # 0-instanton: q0 -> 0
    Rp = (f6 * (-(5.0 / 576.0) * u * u - (5.0 / 1728.0) * u * u * u)
          + f4 * ((5.0 / 144.0) * u + (5.0 / 288.0) * u * u - 1.0 / 48.0)
          + f2 * (-(5.0 / 24.0) * (1.0 + u)) + 11.0 / 48.0)
    # 1-instanton: E2 = 1 - 24 q0, E4 = 1 + 240 q0, S1 = S2 = -24 q0
    e2 = 1.0 - 24.0 * q
    e4 = 1.0 + 240.0 * q
    s1 = -24.0 * q
    s2 = -24.0 * q
    R1 = (f6 * (-(5.0 / 24.0) * s2 - (5.0 / 48.0) * s1 * u - (5.0 / 576.0) * e2 * u * u - (5.0 / 1728.0) * u * u * u)
          + f4 * ((5.0 / 24.0) * s1 + (5.0 / 144.0) * e2 * u + (5.0 / 288.0) * u * u - e4 / 48.0)
          + f2 * (-(5.0 / 24.0) * (e2 + u)) + 11.0 / 48.0)
    return R, p6, p4, p2, Rp, R1, A, B, C, D, ti, it


@njit(cache=True)
def R_de_w(wr, wi, s1t, s3t, s5t):
    """R em τ = i(1+w)/(1-w)."""
    dr = 1.0 - wr
    di = -wi
    den = dr * dr + di * di
    # i(1+w)/(1-w) = i (1+w)(1-conj w)/|1-w|^2
    nr = (1.0 + wr) * dr + wi * di
    ni = wi * dr - (1.0 + wr) * di
    x = -ni / den
    y = nr / den
    return pecas(x, y, s1t, s3t, s5t)[0]


def tau_de_w(w):
    return 1j * (1 + w) / (1 - w)


# ------------------------------------------------------------------ referência mpmath (independente)
def R_mpmath(tau, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tau = mp.mpc(tau)
    q = mp.exp(2j * mp.pi * tau)
    tol = mp.mpf(10) ** (-dps)
    tot = mp.mpc(0)
    qn = mp.mpc(1)
    n = 0
    while True:
        n += 1
        qn *= q
        s1 = s3 = 0
        d = 1
        while d * d <= n:
            if n % d == 0:
                e = n // d
                s1 += d + (e if e != d else 0)
                s3 += d ** 3 + (e ** 3 if e != d else 0)
            d += 1
        rn = 5 * ((n * n - n + 1) * s1 - s3)
        tot += rn * qn
        if n > 10 and abs(qn) * n ** 4 < tol * max(abs(tot), mp.mpf(10) ** -300):
            break
        if n > 200000:
            break
    return complex(tot)


def teste():
    rng = np.random.default_rng(13)
    ok = True
    # T1 rasos (y 0.08..1)
    e1 = 0.0
    for _ in range(30):
        x, y = rng.uniform(-2.2, 2.2), 10 ** rng.uniform(math.log10(0.08), 0)
        ref = R_mpmath(complex(x, y))
        out = pecas(x, y, SIG1, SIG3, SIG5)
        val = out[0]
        escala = max(abs(ref), abs(out[1]) + abs(out[2]) + abs(out[3]) + 11.0 / 48.0 if out[8] != 0.0 else abs(ref))
        e1 = max(e1, abs(val - ref) / escala)
    print('T1 R contra série mpmath (30 pontos, y 0.08..1): erro relativo à escala das peças %.2e' % e1, flush=True)
    ok &= e1 < 1e-12
    # T2 profundos (y 0.003..0.08), lição de 01/12
    e2 = 0.0
    for _ in range(12):
        x, y = rng.uniform(-1.0, 1.0), 10 ** rng.uniform(math.log10(0.003), math.log10(0.08))
        ref = R_mpmath(complex(x, y), dps=30)
        out = pecas(x, y, SIG1, SIG3, SIG5)
        val = out[0]
        escala = max(abs(ref), abs(out[1]) + abs(out[2]) + abs(out[3]) + 11.0 / 48.0 if out[8] != 0.0 else abs(ref))
        e2 = max(e2, abs(val - ref) / escala)
        e2r = abs(val - ref) / abs(ref)
        e2 = max(e2, 0.0)
        print('   y = %.4f: erro relativo %.2e, relativo à escala %.2e' % (y, e2r, abs(val - ref) / escala), flush=True)
    print('T2 R contra série mpmath (12 pontos PROFUNDOS, y 0.003..0.08): erro relativo à escala máximo %.2e' % e2, flush=True)
    ok &= e2 < 1e-12
    # T3 R_1inst é melhor que R_pert no colar da cúspide de ladrilhos com C != 0
    ganhos = []
    for _ in range(200):
        x, y = rng.uniform(-1.0, 1.0), 10 ** rng.uniform(-3, -1)
        R, p6, p4, p2, Rp, R1, A, B, C, D, ti, it = pecas(x, y, SIG1, SIG3, SIG5)
        if C != 0.0 and 1.2 < ti < 40.0 and abs(Rp - R) > 0:
            ganhos.append(abs(R1 - R) / abs(Rp - R))
    g = float(np.median(ganhos)) if ganhos else float('nan')
    print('T3 mediana de |R_1inst - R| / |R_pert - R| (C != 0, Im τ0 > 1.2, %d pontos): %.2e  (esperado << 1)' % (len(ganhos), g), flush=True)
    ok &= g < 0.05
    # T4 simetria x -> -x: R(-conj τ) = conj R(τ)
    e4 = 0.0
    for _ in range(100):
        x, y = rng.uniform(-1.0, 1.0), 10 ** rng.uniform(-2.5, 0)
        a = pecas(x, y, SIG1, SIG3, SIG5)[0]
        b = pecas(-x, y, SIG1, SIG3, SIG5)[0]
        e4 = max(e4, abs(b - a.conjugate()) / abs(a))
    print('T4 simetria R(-conj τ) = conj R(τ): erro relativo máximo %.2e' % e4, flush=True)
    ok &= e4 < 1e-9
    print('TESTES:', 'OK' if ok else 'FALHARAM', flush=True)
    return ok


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--teste':
        sys.exit(0 if teste() else 1)
