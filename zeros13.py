# -*- coding: utf-8 -*-
"""Zeros de R(τ) na bola hiperbólica B_s(i), s ≤ SMAX (prévia numérica do Bloco IV.2), para a animação.

Método (critérios fixados antes de rodar):
  * grade polar hiperbólica ρ_k = kΔρ, θ_j = 2πj/J, w = tanh(ρ/2) e^{iθ}; fase de R em cada nó;
  * número de enrolamento de cada célula (soma das variações de fase nas 4 arestas, cada uma em (-π, π]);
    só vale se TODAS as arestas tiverem |Δarg| < π/2 (o máximo é registrado);
  * Newton em w a partir do centro de cada célula com enrolamento ≠ 0;
  * conferências: (C1) segunda grade independente (outro Δρ, outro J) dá a mesma contagem N(s) em todos os s;
    (C2) contorno global C_s com subdivisão adaptativa até |Δarg| < π/4 em todo segmento dá a mesma N(s)
    para s ∈ {2.0, 2.5, ..., 5.0}; (C3) o conjunto de zeros é simétrico sob w ↦ w̄ (R(-τ̄) = conj R(τ)).
Conta-se os zeros de H(τ) = R(τ) e^{-8πiτ} (mesmos zeros): na cúspide do infinito H = Σ r(n) q^{n-4} → 90 tem fase lenta,
ao passo que a fase de R = 90 q⁴ + ... gira e^{8πix} rápido demais para qualquer amostragem perto de w = 1.
Grade com meio passo em θ (R é real no eixo w real, onde há zeros reais).

Rodar no WSL:  NUMBA_CACHE_DIR=/tmp/nbc python3 zeros13.py
"""
import json
import math
import os
import sys
import time

import numpy as np
from numba import njit, prange

from nucleo13 import SIG1, SIG3, SIG5, reduz, pecas

AQUI = os.path.dirname(os.path.abspath(__file__))
SMAX = 5.2
R4 = np.array([5.0 * ((n * n - n + 1.0) * SIG1[n - 1] - SIG3[n - 1]) for n in range(1, SIG1.shape[0] + 1)])


@njit(cache=True)
def w_para_tau(wr, wi):
    dr = 1.0 - wr
    di = -wi
    den = dr * dr + di * di
    nr = (1.0 + wr) * dr + wi * di
    ni = wi * dr - (1.0 + wr) * di
    return -ni / den, nr / den


@njit(cache=True)
def fase(wr, wi, s1t, s3t, s5t, r4):
    """Fase de H(τ) = R(τ) e^{-8πiτ} (mesmos zeros de R; H → 90 na cúspide do infinito, fase lenta)."""
    x, y = w_para_tau(wr, wi)
    out = pecas(x, y, s1t, s3t, s5t)
    C = out[8]
    if C == 0.0:
        tr, ti2, A, B, C2, D, it = reduz(x, y)
        e = math.exp(-2.0 * math.pi * ti2)
        ang = 2.0 * math.pi * tr
        q = complex(e * math.cos(ang), e * math.sin(ang))
        s = 0j
        qp = 1.0 + 0j
        for n in range(3, r4.shape[0]):
            s += r4[n] * qp
            qp = qp * q
        return math.atan2(s.imag, s.real)
    R = out[0]
    return (math.atan2(R.imag, R.real) - 8.0 * math.pi * x) % (2.0 * math.pi)


@njit(cache=True)
def dwrap(a, b):
    d = b - a
    while d > math.pi:
        d -= 2.0 * math.pi
    while d <= -math.pi:
        d += 2.0 * math.pi
    return d


@njit(parallel=True, cache=True)
def grade_fase(K, J, drho, s1t, s3t, s5t, r4, out):
    for k in prange(K + 1):
        rho = k * drho
        t = math.tanh(rho / 2.0)
        for j in range(J):
            th = 2.0 * math.pi * (j + 0.5) / J
            out[k, j] = fase(t * math.cos(th), t * math.sin(th), s1t, s3t, s5t, r4)


@njit(parallel=True, cache=True)
def enrolamentos(F, Wc, maxd):
    K1, J = F.shape
    for k in prange(K1 - 1):
        m = 0.0
        for j in range(J):
            j2 = (j + 1) % J
            d1 = dwrap(F[k, j], F[k, j2])
            d2 = dwrap(F[k, j2], F[k + 1, j2])
            d3 = dwrap(F[k + 1, j2], F[k + 1, j])
            d4 = dwrap(F[k + 1, j], F[k, j])
            for d in (d1, d2, d3, d4):
                if abs(d) > m:
                    m = abs(d)
            Wc[k, j] = -int(round((d1 + d2 + d3 + d4) / (2.0 * math.pi)))
        maxd[k] = m


def R_w(w):
    x, y = w_para_tau(w.real, w.imag)
    return pecas(x, y, SIG1, SIG3, SIG5)[0]


def newton(w0, escala):
    w = w0
    for _ in range(60):
        f = R_w(w)
        h = 1e-7 * (1.0 - abs(w))
        df = (R_w(w + h) - R_w(w - h)) / (2 * h)
        if df == 0:
            return None
        dw = f / df
        if abs(dw) > 0.5 * escala:
            dw = dw / abs(dw) * 0.5 * escala
        w = w - dw
        if abs(w) >= 1:
            return None
        if abs(dw) < 1e-14 * (1.0 - abs(w)):
            return w
    return w


def zeros_da_grade(drho, J):
    K = int(round(SMAX / drho))
    F = np.empty((K + 1, J))
    t0 = time.time()
    grade_fase(K, J, drho, SIG1, SIG3, SIG5, R4, F)
    Wc = np.zeros((K, J), dtype=np.int64)
    maxd = np.zeros(K)
    enrolamentos(F, Wc, maxd)
    # disco central ρ < drho: enrolamento do anel 1
    wc0 = int(round(sum(dwrap(F[1, j], F[1, (j + 1) % J]) for j in range(J)) / (2 * math.pi)))
    print('  grade Δρ=%.4f J=%d: %d nós em %.1f s; max|Δarg| numa aresta = %.3f (limite π/2 = 1.571); disco central: %d'
          % (drho, J, (K + 1) * J, time.time() - t0, maxd.max(), wc0), flush=True)
    celulas = np.argwhere(Wc != 0)
    zs = []
    for k, j in celulas:
        rho_c = (k + 0.5) * drho
        th_c = 2 * math.pi * (j + 1.0) / J
        t = math.tanh(rho_c / 2)
        w0 = t * complex(math.cos(th_c), math.sin(th_c))
        escala = (1 - t * t) * max(drho, 2 * math.pi / J * math.sinh(rho_c))
        w = newton(w0, escala)
        zs.append({'k': int(k), 'j': int(j), 'enrol': int(Wc[k, j]), 'w0': w0,
                   'w': w, 'ok': w is not None})
    return F, Wc, maxd, wc0, zs


def N_de_s(Wc, drho, s):
    K = int(math.floor(s / drho + 1e-9))
    return int(Wc[:K].sum())


def contorno_adaptativo(s, J0=16384, maxprof=40):
    """Enrolamento de R sobre C_s com bisseção até |Δarg| < π/4 em todo segmento."""
    t = math.tanh(s / 2)

    def fz(th):
        return fase(t * math.cos(th), t * math.sin(th), SIG1, SIG3, SIG5, R4)

    total = 0.0
    nseg = 0
    pior = 0.0
    ths = np.linspace(0, 2 * math.pi, J0 + 1)
    fs = [fz(th) for th in ths]
    pilha = [(ths[i], ths[i + 1], fs[i], fs[i + 1], 0) for i in range(J0)]
    while pilha:
        a, b, fa, fb, p = pilha.pop()
        d = dwrap(fa, fb)
        if abs(d) < math.pi / 4 or p >= maxprof:
            total += d
            nseg += 1
            pior = max(pior, abs(d))
            continue
        m = 0.5 * (a + b)
        fm = fz(m)
        pilha.append((a, m, fa, fm, p + 1))
        pilha.append((m, b, fm, fb, p + 1))
    return int(round(total / (2 * math.pi))), nseg, pior


def ladrilhos(s):
    """#{γ ∈ PSL2(Z) : a²+b²+c²+d² ≤ 2 cosh s}."""
    L = 2 * math.cosh(s)
    M = int(math.isqrt(int(L))) + 1
    n = 0
    for a in range(-M, M + 1):
        for b in range(-M, M + 1):
            if a * a + b * b > L:
                continue
            for c in range(-M, M + 1):
                if a * a + b * b + c * c > L:
                    continue
                # ad - bc = 1 -> d = (1 + b c)/a
                if a != 0:
                    if (1 + b * c) % a == 0:
                        d = (1 + b * c) // a
                        if a * a + b * b + c * c + d * d <= L:
                            n += 1
                else:
                    # a = 0: -bc = 1 -> b = -c = ±1, d livre
                    if b * c == -1:
                        for d in range(-M, M + 1):
                            if b * b + c * c + d * d <= L:
                                n += 1
    return n // 2


def main():
    print('ZEROS DE R EM B_s(i), s ≤ %.1f' % SMAX, flush=True)
    F1, W1, md1, c1, z1 = zeros_da_grade(0.01, 32768)
    F2, W2, md2, c2, z2 = zeros_da_grade(0.0073, 45056)
    ss = [round(0.05 * i, 2) for i in range(1, int(SMAX / 0.05) + 1)]
    N1 = [N_de_s(W1, 0.01, s) + c1 for s in ss]
    N2 = [N_de_s(W2, 0.0073, s) + c2 for s in ss]
    difs = [(s, a, b) for s, a, b in zip(ss, N1, N2) if a != b]
    print('C1 duas grades: N(s) igual em %d de %d valores de s; diferenças: %s' % (len(ss) - len(difs), len(ss), difs[:8]), flush=True)
    # C2 contorno adaptativo
    c2res = []
    for s in [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]:
        t0 = time.time()
        Nc, nseg, pior = contorno_adaptativo(s)
        Ng = N_de_s(W1, 0.01, s) + c1
        c2res.append({'s': s, 'contorno': Nc, 'grade': Ng, 'segmentos': nseg, 'max_darg': pior})
        print('C2 s = %.1f: contorno adaptativo %d (|Δarg| < π/4, %d segmentos), grade %d  %s  [%.0f s]'
              % (s, Nc, nseg, Ng, 'igual' if Nc == Ng else 'DIFERENTE', time.time() - t0), flush=True)
    # zeros (grade 1), simetria
    ws = [z['w'] for z in z1 if z['ok']]
    falhas = sum(1 for z in z1 if not z['ok'])
    duplos = sum(1 for z in z1 if abs(z['enrol']) != 1)
    arr = np.array(ws)
    sim = 0.0
    for w in ws:
        sim = max(sim, float(np.min(np.abs(arr - np.conj(w))) / (1 - abs(w))))
    print('zeros: %d células com enrolamento ≠ 0 (%d com |enrol| ≠ 1), Newton falhou em %d; '
          'C3 simetria w ↦ conj w: pior distância relativa %.2e' % (len(z1), duplos, falhas, sim), flush=True)
    # ladrilhos
    tab = []
    for s in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]:
        Ng = N_de_s(W1, 0.01, s) + c1
        L = ladrilhos(s)
        tab.append({'s': s, 'N_zeros': Ng, 'ladrilhos': L, 'razao': Ng / L if L else None,
                    'hiperbolico_6(cosh s - 1)': 6 * (math.cosh(s) - 1)})
        print('  s = %.1f: N_zeros = %5d, ladrilhos (a²+b²+c²+d² ≤ 2cosh s) = %5d, razão = %s, 6(cosh s - 1) = %.1f'
              % (s, Ng, L, '%.3f' % (Ng / L) if L else '-', 6 * (math.cosh(s) - 1)), flush=True)
    dados = {
        'SMAX': SMAX,
        'grades': [{'drho': 0.01, 'J': 32768, 'max_darg_aresta': float(md1.max())},
                   {'drho': 0.0073, 'J': 45056, 'max_darg_aresta': float(md2.max())}],
        'C1_N_iguais': len(difs) == 0, 'C1_diferencas': difs,
        'C2_contorno': c2res,
        'C3_simetria_pior': sim,
        'newton_falhas': falhas, 'enrol_diferente_de_1': duplos,
        'tabela': tab,
        's_grade': ss, 'N_s': N1,
        'zeros_w': [[float(w.real), float(w.imag)] for w in ws],
        'zeros_rho': [float(2 * math.atanh(abs(w))) for w in ws],
    }
    with open(os.path.join(AQUI, 'zeros_R_B5.json'), 'w', encoding='utf-8') as f:
        json.dump(dados, f, ensure_ascii=False)
    print('gravado zeros_R_B5.json', flush=True)


if __name__ == '__main__':
    main()
