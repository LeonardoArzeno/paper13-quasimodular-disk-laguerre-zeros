# -*- coding: utf-8 -*-
"""certifica_disco_hiperbolico.py — certificação numérica do Paper 13 (03/12/2026).

Instruções: INSTRUCOES_CLAUDE_QUASIMODULAR_DISCO_HIPERBOLICO.md.

PARTE II.2 (critério fixado ANTES de rodar):
  Para R(τ) = Σ_{n≥4} r(n) qⁿ, r(n) = 5[(n²-n+1)σ₁(n) - σ₃(n)], e G = (1+q²)R, na carta de Cayley
  τ = i(1+w)/(1-w):
    a_m(laguerre) = Σ_{n≥1} c(n) e^{-2πn} L_m^{(-1)}(4πn)          (c = r ou g, g(n) = r(n) + r(n-2))
    a_m(cauchy)   = (1/(N rᵐ)) Σ_{k<N} F(τ(r e^{iθ_k})) e^{-imθ_k},   θ_k = 2πk/N (regra do trapézio)
  PASSA se |a_m(lag) - a_m(cau)| / max(|a_m|, 10⁻⁴⁰) < 10⁻³⁰ para todo m = 0..60, nos dois (R e G),
  com mp.dps = 50 na comparação final.
  Teste do teste: (i) com L_m^{(-1)} trocado por L_m^{(0)} a comparação TEM de falhar;
  (ii) a regra do trapézio com N e com 2N tem de concordar (o erro de aliasing é r^N·a_{m+N}).
"""
import json
import os
import sys
import time

import mpmath as mp

AQUI = os.path.dirname(os.path.abspath(__file__))
SAIDA_JSON = os.path.join(AQUI, 'disco_hiperbolico_certificado.json')
sys.stdout.reconfigure(encoding='utf-8')


# ---------------------------------------------------------------- coeficientes exatos
def sigma(k, n):
    s = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            s += d ** k
            e = n // d
            if e != d:
                s += e ** k
        d += 1
    return s


def r_coef(n):
    if n < 1:
        return 0
    return 5 * ((n * n - n + 1) * sigma(1, n) - sigma(3, n))


def g_coef(n):
    return r_coef(n) + (r_coef(n - 2) if n >= 3 else 0)


# ---------------------------------------------------------------- Laguerre L_m^{(alpha)}
def laguerre_coefs(m, alpha):
    """Coeficientes racionais (mpf exatos como frações) de L_m^{(alpha)}(x) = Σ_j c_j x^j,
    c_j = (-1)^j C(m+alpha, m-j)/j!, com C generalizado (alpha = -1 dá C(m-1, m-j))."""
    cs = []
    for j in range(m + 1):
        top = m + alpha
        k = m - j
        # binomial generalizado C(top, k) com top possivelmente < k
        num = mp.mpf(1)
        for t in range(k):
            num *= (top - t)
        num /= mp.factorial(k)
        cs.append((-1) ** j * num / mp.factorial(j))
    return cs


def poly_eval(cs, x):
    s = mp.mpf(0)
    for c in reversed(cs):
        s = s * x + c
    return s


def a_laguerre(m, coef, alpha=-1, nmax=None):
    cs = laguerre_coefs(m, alpha)
    if nmax is None:
        nmax = 60 + 6 * m
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        c = coef(n)
        if c == 0:
            continue
        tot += c * mp.exp(-2 * mp.pi * n) * poly_eval(cs, 4 * mp.pi * n)
    return tot


# ---------------------------------------------------------------- avaliação de F em τ
def F_q(coef, tau, tol):
    q = mp.exp(2j * mp.pi * tau)
    tot = mp.mpc(0)
    qn = q
    n = 1
    aq = abs(q)
    while True:
        c = coef(n)
        if c:
            tot += c * qn
        if n > 6 and abs(qn) * n ** 4 * 10 < tol:
            break
        qn *= q
        n += 1
    return tot


def a_cauchy(coef, ms, raio, N):
    vals = []
    tol = mp.mpf(10) ** (-(mp.mp.dps + 10))
    for k in range(N):
        th = 2 * mp.pi * k / N
        w = raio * mp.expj(th)
        tau = 1j * (1 + w) / (1 - w)
        vals.append(F_q(coef, tau, tol))
    out = {}
    for m in ms:
        s = mp.mpc(0)
        for k in range(N):
            s += vals[k] * mp.expj(-m * 2 * mp.pi * k / N)
        out[m] = s / (N * raio ** m)
    return out


def parte_II2(M=60, raio=mp.mpf('0.5'), N=256, dps=50):
    mp.mp.dps = dps + 140  # a soma de Laguerre cancela ~ 10^{120} em m = 60
    res = {}
    passa = True
    for nome, coef in (('R', r_coef), ('G', g_coef)):
        t0 = time.time()
        lag = {m: a_laguerre(m, coef) for m in range(M + 1)}
        lag0 = {m: a_laguerre(m, coef, alpha=0) for m in (0, 1, 2, 5, 10)}
        mp.mp.dps = dps + 20
        cau = a_cauchy(coef, range(M + 1), raio, N)
        cau2 = a_cauchy(coef, range(M + 1), raio, 2 * N)
        mp.mp.dps = dps
        piores = []
        for m in range(M + 1):
            den = max(abs(lag[m]), mp.mpf(10) ** -40)
            e1 = abs(lag[m] - cau[m]) / den
            e2 = abs(cau[m] - cau2[m]) / den
            piores.append((m, float(e1), float(e2)))
        emax = max(p[1] for p in piores)
        emax2 = max(p[2] for p in piores)
        # teste do teste: L^{(0)} no lugar de L^{(-1)} tem de falhar
        falha_ctrl = min(float(abs(lag0[m] - cau[m]) / max(abs(cau[m]), mp.mpf(10) ** -40))
                         for m in (1, 2, 5, 10))
        ok = emax < 1e-30 and falha_ctrl > 1e-3
        passa = passa and ok
        res[nome] = {
            'M': M, 'raio': str(raio), 'N': N, 'dps': dps,
            'erro_rel_max_laguerre_vs_cauchy': emax,
            'erro_rel_max_cauchy_N_vs_2N': emax2,
            'controle_L0_erro_rel_min': falha_ctrl,
            'a_m_amostra': {str(m): mp.nstr(lag[m], 25) for m in (0, 1, 2, 3, 4, 5, 10, 20, 40, 60) if m <= M},
            'passa': ok,
            'segundos': round(time.time() - t0, 1),
        }
        mp.mp.dps = dps + 140
        print(f'  {nome}: erro rel máx Laguerre×Cauchy = {emax:.2e}; Cauchy N×2N = {emax2:.2e}; '
              f'controle L^(0) (tem de falhar) = {falha_ctrl:.2e}; {"PASSA" if ok else "FALHA"} '
              f'[{res[nome]["segundos"]} s]', flush=True)
    mp.mp.dps = dps
    return res, passa


def salva(chave, valor):
    dados = {}
    if os.path.exists(SAIDA_JSON):
        with open(SAIDA_JSON, encoding='utf-8') as f:
            dados = json.load(f)
    dados[chave] = valor
    with open(SAIDA_JSON, 'w', encoding='utf-8') as f:
        json.dump(dados, f, indent=1, ensure_ascii=False)


if __name__ == '__main__':
    modo = sys.argv[1] if len(sys.argv) > 1 else 'II2'
    if modo == 'piloto':
        print('PILOTO II.2 (M = 10, N = 64, dps = 30)')
        res, ok = parte_II2(M=10, N=64, dps=30)
        print('piloto:', 'PASSA' if ok else 'FALHA')
    elif modo == 'II2':
        print('PARTE II.2 (M = 60, r = 1/2, N = 256 e 512, dps = 50)')
        res, ok = parte_II2()
        salva('II2_laguerre_vs_cauchy', res)
        print('II.2:', 'PASSA' if ok else 'FALHA')
