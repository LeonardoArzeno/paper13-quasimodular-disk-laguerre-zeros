# -*- coding: utf-8 -*-
"""Coeficientes a_m(R) da expansão R(i(1+w)/(1-w)) = Σ a_m w^m, m ≤ MMAX, para a animação de Laguerre.

  m ≤ 60: soma de Laguerre exata em mpmath (a mesma do Bloco II.2, certificada a 7e-59);
  m > 60: FFT de R no círculo |w| = ρ (N = 32768 pontos), com ρ escolhido por faixa de m (ρ ≈ 1 - 6/m).
Conferências (fixadas antes): (L1) FFT × Laguerre exato em m = 30..60 (erro relativo < 1e-6);
(L2) duas faixas vizinhas de ρ concordam nos m da sobreposição (erro relativo < 1e-6).
Rodar no WSL:  NUMBA_CACHE_DIR=/tmp/nbc python3 laguerre13.py
"""
import json
import math
import os

import mpmath as mp
import numpy as np
from numba import njit, prange

from nucleo13 import SIG1, SIG3, SIG5, pecas

AQUI = os.path.dirname(os.path.abspath(__file__))
MMAX = 1500
NFFT = 32768


def r_coef(n):
    s1 = s3 = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            e = n // d
            s1 += d + (e if e != d else 0)
            s3 += d ** 3 + (e ** 3 if e != d else 0)
        d += 1
    return 5 * ((n * n - n + 1) * s1 - s3)


def a_exato(M=60):
    mp.mp.dps = 190
    out = []
    for m in range(M + 1):
        cs = []
        for j in range(m + 1):
            k = m - j
            num = mp.mpf(1)
            for t in range(k):
                num *= (m - 1 - t)
            cs.append((-1) ** j * num / mp.factorial(k) / mp.factorial(j))
        tot = mp.mpf(0)
        for n in range(4, 60 + 6 * m + 1):
            c = r_coef(n)
            if c == 0:
                continue
            x = 4 * mp.pi * n
            p = mp.mpf(0)
            for cc in reversed(cs):
                p = p * x + cc
            tot += c * mp.exp(-2 * mp.pi * n) * p
        out.append(float(tot))
    return np.array(out)


@njit(parallel=True, cache=True)
def amostra_circulo(rho, N, s1t, s3t, s5t, out):
    for k in prange(N):
        th = 2.0 * math.pi * k / N
        wr = rho * math.cos(th)
        wi = rho * math.sin(th)
        dr = 1.0 - wr
        di = -wi
        den = dr * dr + di * di
        nr = (1.0 + wr) * dr + wi * di
        ni = wi * dr - (1.0 + wr) * di
        out[k] = pecas(-ni / den, nr / den, s1t, s3t, s5t)[0]


def a_fft(rho, mmax):
    v = np.empty(NFFT, dtype=np.complex128)
    amostra_circulo(rho, NFFT, SIG1, SIG3, SIG5, v)
    c = np.fft.fft(v) / NFFT
    m = np.arange(mmax + 1)
    return c[:mmax + 1] / rho ** m


def main():
    ex = a_exato(60)
    print('a_m exatos (m ≤ 60): a_0 = %.6e, a_10 = %.6e, a_60 = %.6e' % (ex[0], ex[10], ex[60]), flush=True)
    faixas = [(30, 120, 0.90), (100, 250, 0.96), (220, 500, 0.982), (450, 900, 0.991), (850, MMAX, 0.9955)]
    a = np.zeros(MMAX + 1, dtype=np.complex128)
    a[:61] = ex
    tabs = {}
    for (m1, m2, rho) in faixas:
        tabs[(m1, m2, rho)] = a_fft(rho, MMAX)
    # L1: FFT da primeira faixa contra exato em 30..60
    f1 = tabs[faixas[0]]
    eL1 = max(abs(f1[m] - ex[m]) / abs(ex[m]) for m in range(30, 61))
    print('L1 FFT(ρ=%.3f) × Laguerre exato, m = 30..60: erro relativo máximo %.2e' % (faixas[0][2], eL1), flush=True)
    # L2: faixas vizinhas na sobreposição
    eL2 = 0.0
    for (fa, fb) in zip(faixas[:-1], faixas[1:]):
        A, Bv = tabs[fa], tabs[fb]
        for m in range(fb[0], fa[1] + 1):
            eL2 = max(eL2, abs(A[m] - Bv[m]) / abs(Bv[m]))
    print('L2 faixas vizinhas na sobreposição: erro relativo máximo %.2e' % eL2, flush=True)
    for (m1, m2, rho) in faixas:
        lo = 61 if m1 == faixas[0][0] else m1
        a[lo:m2 + 1] = tabs[(m1, m2, rho)][lo:m2 + 1]
    # coeficientes reais? R(conj w) = conj R(w)  =>  a_m reais
    print('parte imaginária máxima relativa dos a_m: %.2e' % float(np.max(np.abs(a.imag) / np.maximum(np.abs(a), 1e-300))), flush=True)
    print('|a_m|: m=100 %.3e, 500 %.3e, 1000 %.3e, 1500 %.3e' % tuple(abs(a[m]) for m in (100, 500, 1000, MMAX)), flush=True)
    ok = eL1 < 1e-6 and eL2 < 1e-6
    print('LAGUERRE13:', 'PASSA' if ok else 'FALHA', flush=True)
    np.save(os.path.join(AQUI, 'a_m_R.npy'), a.real)
    with open(os.path.join(AQUI, 'a_m_R_conferencias.json'), 'w', encoding='utf-8') as f:
        json.dump({'MMAX': MMAX, 'NFFT': NFFT, 'faixas': faixas, 'L1': float(eL1), 'L2': float(eL2), 'passa': bool(ok)}, f)


if __name__ == '__main__':
    main()
