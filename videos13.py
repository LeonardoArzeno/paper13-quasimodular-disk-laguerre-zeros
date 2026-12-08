# -*- coding: utf-8 -*-
"""Quatro animações do Paper 13 (disco de Poincaré centrado em τ = i), 30 s, 1920x1080, 24 fps.

  A  laguerre : R exato  ×  soma parcial Σ_{m≤M} a_m w^m (M = 0 → 1500; a_m de laguerre13.py, conferidos).
  B  pecas    : câmera pela geodésica irracional (s = 0 → 6): R, peça dominante entre f⁶P₆, f⁴P₄, f²P₂, 11/48,
                erro relativo de R_pert (0-instanton) e de R_1inst (1-instanton).
  C  zeros    : R no disco fixo, ladrilhos γ⁻¹F, zeros de R (zeros13.py, conferidos) e o círculo C_s crescendo
                (s = 0 → 5) com N_zeros(B_s) e #ladrilhos (a²+b²+c²+d² ≤ 2 cosh s).
  D  p6       : P₆(τ₀; α) = -(5/1728)((E₂+u)³ - 3(E₂+u)E₄ + 2E₆), u = -6i/(π(τ₀-α)), no plano de τ₀ com F desenhado,
                α = 0 → 3; zeros de P₆ marcados e contados em F.

Cor = fase; brilho = y^3|F| (peso 6) ou |P₆| (vídeo D), receita dos mapas anteriores.
Rodar no WSL:  NUMBA_CACHE_DIR=/tmp/nbc python3 videos13.py piloto | A | B | C | D | tudo
Não sobrescreve vídeos existentes.
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
from numba import njit, prange
from PIL import Image, ImageDraw, ImageFont

from nucleo13 import SIG1, SIG3, SIG5, pecas
from zeros13 import ladrilhos

AQUI = os.path.dirname(os.path.abspath(__file__))
LARG, ALT, FPS, DUR = 1920, 1080, 24, 30.0
NQUAD = int(DUR * FPS)
FONTE = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
FUNDO = (8, 10, 15)
RMAX = 0.996


def fonte(t):
    return ImageFont.truetype(FONTE, t)


# ------------------------------------------------------------------ cores
def colorir(ang, logm, p5, escala=0.45):
    hue = (ang / (2 * np.pi)) % 1.0
    stripes = 0.88 + 0.12 * np.cos(2 * np.pi * logm / 1.5)
    vb = 1.0 / (1.0 + np.exp(-np.clip((logm - p5) * escala, -50, 50)))
    val = np.clip(vb * stripes, 0.08, 1.0)
    sat = np.clip(0.82 - 0.25 * vb ** 4, 0.35, 0.90)
    h6 = hue * 6.0
    i = np.floor(h6).astype(int) % 6
    f = h6 - np.floor(h6)
    p = val * (1 - sat)
    q = val * (1 - sat * f)
    t = val * (1 - sat * (1 - f))
    r = np.choose(i, [val, q, p, p, t, val])
    g = np.choose(i, [t, val, val, q, p, p])
    b = np.choose(i, [p, p, t, val, val, q])
    return np.stack([r, g, b], axis=-1) * 255.0


PAL_ERR = np.array([[0.02, 0.02, 0.08], [0.20, 0.05, 0.40], [0.60, 0.10, 0.45], [0.92, 0.35, 0.20],
                    [0.99, 0.75, 0.25], [0.99, 0.99, 0.75]])


def cmap_err(v):
    """v em [0,1] -> RGB (escuro = erro pequeno, claro = erro grande)."""
    v = np.clip(v, 0, 1) * (len(PAL_ERR) - 1)
    i = np.minimum(np.floor(v).astype(int), len(PAL_ERR) - 2)
    f = (v - i)[..., None]
    return (PAL_ERR[i] * (1 - f) + PAL_ERR[i + 1] * f) * 255.0


def reduz_sub(img, sub):
    if sub == 1:
        return img
    h, w = img.shape[0] // sub, img.shape[1] // sub
    return img[:h * sub, :w * sub].reshape(h, sub, w, sub, -1).mean(axis=(1, 3))


# ------------------------------------------------------------------ amostragem no disco
@njit(cache=True)
def tau_da_camera(ur, ui, ar, ai, rotr, roti):
    upr = ur * rotr - ui * roti
    upi = ur * roti + ui * rotr
    pr = (1.0 - ar) - (upr * (1.0 - ar) - upi * ai)
    pi_ = (-ai) - (upr * ai + upi * (1.0 - ar))
    p2 = pr * pr + pi_ * pi_
    a2 = ar * ar + ai * ai
    u2 = upr * upr + upi * upi
    y = (1.0 - a2) * (1.0 - u2) / p2
    c1r = 1.0 + ar * upr + ai * upi
    c1i = ar * upi - ai * upr
    qim = (upi + ai) * c1r - (upr + ar) * c1i
    x = -2.0 * qim / p2
    return x, y


@njit(parallel=True, cache=True)
def amostra_disco(D, ar, ai, rotr, roti, s1t, s3t, s5t, R, P6, P4, P2, RP, R1, Y, GAM, MASK):
    c = (D - 1) / 2.0
    for i in prange(D):
        for j in range(D):
            ur = (j - c) / c
            ui = -(i - c) / c
            if ur * ur + ui * ui <= RMAX * RMAX:
                x, y = tau_da_camera(ur, ui, ar, ai, rotr, roti)
                o = pecas(x, y, s1t, s3t, s5t)
                R[i, j] = o[0]
                P6[i, j] = o[1]
                P4[i, j] = o[2]
                P2[i, j] = o[3]
                RP[i, j] = o[4]
                R1[i, j] = o[5]
                Y[i, j] = y
                A = o[6]
                B = o[7]
                C = o[8]
                Dd = o[9]
                if C < 0.0 or (C == 0.0 and Dd < 0.0):
                    A = -A
                    B = -B
                    C = -C
                    Dd = -Dd
                GAM[i, j] = ((A * 1009.0 + B) * 1013.0 + C) * 1019.0 + Dd
                MASK[i, j] = 1
            else:
                MASK[i, j] = 0


def disco(D, a=0j, rot=1 + 0j):
    R = np.zeros((D, D), np.complex128)
    P6 = np.zeros_like(R)
    P4 = np.zeros_like(R)
    P2 = np.zeros_like(R)
    RP = np.zeros_like(R)
    R1 = np.zeros_like(R)
    Y = np.ones((D, D))
    GAM = np.zeros((D, D))
    MASK = np.zeros((D, D), np.int8)
    amostra_disco(D, a.real, a.imag, rot.real, rot.imag, SIG1, SIG3, SIG5, R, P6, P4, P2, RP, R1, Y, GAM, MASK)
    return R, P6, P4, P2, RP, R1, Y, GAM, MASK.astype(bool)


def logbrilho(F, Y, k=6):
    return 0.5 * k * np.log(Y) + 0.5 * np.log(np.abs(F) ** 2 + 1e-300)


def moldura(img, mask):
    """Fundo fora do disco e anel cinza na borda (img no tamanho final, mask do tamanho final)."""
    D = img.shape[0]
    c = (D - 1) / 2
    yy, xx = np.mgrid[0:D, 0:D]
    r = np.sqrt((xx - c) ** 2 + (yy - c) ** 2) / c
    out = img.copy()
    out[r > RMAX] = FUNDO
    anel = (r > 0.9965) & (r < 1.0035)
    out[anel] = (150, 160, 175)
    return out


def tela_vazia():
    t = np.empty((ALT, LARG, 3), np.uint8)
    t[:] = FUNDO
    return t


def cola(tela, img, cx, cy):
    h, w = img.shape[:2]
    x0, y0 = int(cx - w // 2), int(cy - h // 2)
    tela[y0:y0 + h, x0:x0 + w] = np.clip(img + 0.5, 0, 255).astype(np.uint8)


def ffmpeg(saida):
    parcial = saida + '.parcial.mp4'
    cmd = ['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', '%dx%d' % (LARG, ALT),
           '-r', str(FPS), '-i', '-', '-an', '-c:v', 'libx264', '-preset', 'medium', '-crf', '16', '-pix_fmt', 'yuv420p',
           '-movflags', '+faststart', parcial]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE), parcial


def suave(t, t0, t1):
    """0 -> 1 entre t0 e t1 com início e fim suaves."""
    u = min(max((t - t0) / (t1 - t0), 0.0), 1.0)
    return u * u * (3 - 2 * u)


# ================================================================== A  Laguerre
class VideoA:
    nome = 'A_reconstrucao_de_Laguerre'
    D = 880
    SUB = 2

    def __init__(self):
        Ds = self.D * self.SUB
        self.a = np.load(os.path.join(AQUI, 'a_m_R.npy'))
        R, _, _, _, _, _, Y, _, M = disco(Ds)
        self.Y = Y
        self.mask = M
        lb = logbrilho(R, Y)
        self.p5 = float(np.percentile(lb[M], 5))
        img = colorir(np.angle(R), lb, self.p5)
        img[~M] = FUNDO
        self.esq = moldura(reduz_sub(img, self.SUB), None)
        c = (Ds - 1) / 2
        yy, xx = np.mgrid[0:Ds, 0:Ds]
        self.w = ((xx - c) / c - 1j * (yy - c) / c)
        self.w[~M] = 0
        self.S = np.zeros((Ds, Ds), np.complex128)
        self.wp = np.ones((Ds, Ds), np.complex128)
        self.m = -1
        self.f_tit = fonte(34)
        self.f_m = fonte(30)
        self.f_nota = fonte(17)

    def M_de(self, t):
        u = min(max(t - 0.5, 0.0) / 26.5, 1.0)
        return int(round(math.exp(math.log(1501.0) * u) - 1.0))

    def avanca(self, Mx):
        while self.m < Mx:
            self.m += 1
            self.S += self.a[self.m] * self.wp
            self.wp *= self.w

    def quadro(self, t):
        Mx = self.M_de(t)
        self.avanca(Mx)
        lb = logbrilho(self.S, self.Y)
        img = colorir(np.angle(self.S), lb, self.p5)
        img[~self.mask] = FUNDO
        dir_ = moldura(reduz_sub(img, self.SUB), None)
        tela = tela_vazia()
        cola(tela, self.esq, 480, 575)
        cola(tela, dir_, 1440, 575)
        im = Image.fromarray(tela)
        d = ImageDraw.Draw(im)
        d.text((480, 70), 'R(τ) exato', font=self.f_tit, fill=(225, 228, 235), anchor='mm')
        d.text((1440, 70), 'Σ  aₘ wᵐ  (m ≤ M),   τ = i(1+w)/(1−w)', font=self.f_tit, fill=(225, 228, 235), anchor='mm')
        d.text((1440, 112), 'M = %d' % Mx, font=self.f_m, fill=(255, 214, 90), anchor='mm')
        d.text((1440, 1050), 'perto de w = 1 (cúspide i∞): R ≈ 90q⁴ é menor que o arredondamento das parcelas (ruído de ponto flutuante)',
               font=self.f_nota, fill=(130, 135, 145), anchor='mm')
        return np.asarray(im)


# ================================================================== B  peças
_XI = (math.sqrt(5.0) - 1.0) / 2.0
_WI = (_XI - 1j) / (_XI + 1j)
BETA_IRR = math.atan2(_WI.imag, _WI.real)
COR_PECA = np.array([[235, 80, 70], [80, 200, 110], [80, 140, 245], [150, 150, 150]], dtype=float)


class VideoB:
    nome = 'B_pecas_de_peso_e_instantons'
    D = 480
    SUB = 2
    STOT = 6.0

    def __init__(self):
        self.f_t = fonte(26)
        self.f_p = fonte(22)
        self.p5 = None

    def s_de(self, t):
        return self.STOT * suave(t, 0.5, 29.0)

    def quadro(self, t):
        s = self.s_de(t)
        d = complex(math.cos(BETA_IRR), math.sin(BETA_IRR))
        a = math.tanh(s / 2.0) * d
        rot = d / 1j
        Ds = self.D * self.SUB
        R, P6, P4, P2, RP, R1, Y, GAM, M = disco(Ds, a, rot)
        lb = logbrilho(R, Y)
        novo = float(np.percentile(lb[M], 5))
        self.p5 = novo if self.p5 is None else 0.85 * self.p5 + 0.15 * novo
        imR = colorir(np.angle(R), lb, self.p5)
        mods = np.stack([np.abs(P6), np.abs(P4), np.abs(P2), np.full(R.shape, 11.0 / 48.0)], axis=-1)
        k = np.argmax(mods, axis=-1)
        frac = mods.max(axis=-1) / mods.sum(axis=-1)
        imD = COR_PECA[k] * (0.25 + 0.75 * ((frac - 0.25) / 0.75).clip(0, 1))[..., None]
        absR = np.maximum(np.abs(R), 1e-300)
        eP = np.log10(np.abs(RP - R) / absR + 1e-300)
        e1 = np.log10(np.abs(R1 - R) / absR + 1e-300)
        imP = cmap_err((eP + 14) / 14)
        im1 = cmap_err((e1 + 14) / 14)
        tela = tela_vazia()
        pos = [(700, 280), (1220, 280), (700, 800), (1220, 800)]
        for img, (cx, cy) in zip([imR, imD, imP, im1], pos):
            img = img.copy()
            img[~M] = FUNDO
            cola(tela, moldura(reduz_sub(img, self.SUB), None), cx, cy)
        im = Image.fromarray(tela)
        dr = ImageDraw.Draw(im)
        cor = (225, 228, 235)
        dr.text((440, 200), 'R(τ)', font=self.f_t, fill=cor, anchor='rm')
        dr.text((440, 240), 'cor = fase', font=self.f_p, fill=(170, 175, 185), anchor='rm')
        dr.text((440, 270), 'brilho = y³|R|', font=self.f_p, fill=(170, 175, 185), anchor='rm')
        dr.text((1480, 170), 'peça dominante', font=self.f_t, fill=cor, anchor='lm')
        rot_ = ['f⁶P₆', 'f⁴P₄', 'f²P₂', '11/48']
        for i in range(4):
            y0 = 215 + 38 * i
            dr.rectangle([1480, y0 - 12, 1504, y0 + 12], fill=tuple(int(v) for v in COR_PECA[i]))
            dr.text((1518, y0), rot_[i], font=self.f_p, fill=cor, anchor='lm')
        dr.text((1480, 380), 'brilho = |peça| / Σ|peças|', font=self.f_p, fill=(170, 175, 185), anchor='lm')
        dr.text((440, 720), 'erro relativo', font=self.f_t, fill=cor, anchor='rm')
        dr.text((440, 755), 'R_pert (0-instanton)', font=self.f_p, fill=(170, 175, 185), anchor='rm')
        dr.text((1480, 720), 'erro relativo', font=self.f_t, fill=cor, anchor='lm')
        dr.text((1480, 755), 'R_1inst (1-instanton)', font=self.f_p, fill=(170, 175, 185), anchor='lm')
        # barra de cores 1e-14 .. 1
        bar = cmap_err(np.linspace(0, 1, 300))[None, :, :].repeat(18, axis=0)
        for bx, anc in ((140, 'l'), (1480, 'l')):
            tela2 = np.asarray(im).copy()
            tela2[860:878, bx:bx + 300] = bar.astype(np.uint8)
            im = Image.fromarray(tela2)
            dr = ImageDraw.Draw(im)
            dr.text((bx, 895), '10⁻¹⁴', font=self.f_p, fill=(170, 175, 185), anchor='lm')
            dr.text((bx + 300, 895), '1', font=self.f_p, fill=(170, 175, 185), anchor='rm')
        dr.text((960, 1060), 'câmera na geodésica de i até ξ = (√5−1)/2:  s = %.2f' % s, font=self.f_p,
                fill=(255, 214, 90), anchor='mm')
        return np.asarray(im)


# ================================================================== C  zeros e ladrilhos
class VideoC:
    nome = 'C_zeros_e_ladrilhos'
    D = 1000
    SUB = 2
    SFIM = 5.0

    def __init__(self):
        Ds = self.D * self.SUB
        R, _, _, _, _, _, Y, GAM, M = disco(Ds)
        lb = logbrilho(R, Y)
        p5 = float(np.percentile(lb[M], 5))
        img = colorir(np.angle(R), lb, p5)
        # bordas dos ladrilhos
        b = np.zeros(GAM.shape, bool)
        b[:, :-1] |= GAM[:, :-1] != GAM[:, 1:]
        b[:-1, :] |= GAM[:-1, :] != GAM[1:, :]
        b &= M
        c = (Ds - 1) / 2
        yy, xx = np.mgrid[0:Ds, 0:Ds]
        rr = np.sqrt((xx - c) ** 2 + (yy - c) ** 2) / c
        alfa = 0.85 * np.clip((0.985 - rr) / 0.05, 0, 1)
        img = np.where(b[..., None], img * (1 - alfa[..., None]) + 255 * alfa[..., None], img)
        img[~M] = FUNDO
        self.base = moldura(reduz_sub(img, self.SUB), None)
        z = json.load(open(os.path.join(AQUI, 'zeros_R_B5.json'), encoding='utf-8'))
        self.zw = np.array([complex(a, b) for a, b in z['zeros_w']])
        self.zr = np.array(z['zeros_rho'])
        self.s0 = float(np.min(self.zr))
        self.lad_cache = {}
        self.hist = []
        self.f_t = fonte(30)
        self.f_n = fonte(40)
        self.f_p = fonte(22)

    def s_de(self, t):
        return self.SFIM * suave(t, 0.5, 28.0)

    def lad(self, s):
        k = round(s, 3)
        if k not in self.lad_cache:
            self.lad_cache[k] = ladrilhos(s)
        return self.lad_cache[k]

    def quadro(self, t):
        s = self.s_de(t)
        N = int((self.zr < s).sum())
        L = self.lad(s)
        tela = tela_vazia()
        cx, cy = 560, 540
        cola(tela, self.base, cx, cy)
        im = Image.fromarray(tela)
        d = ImageDraw.Draw(im)
        Rp = (self.D - 1) / 2
        # círculo C_s
        rs = math.tanh(s / 2) * Rp
        if rs > 1:
            d.ellipse([cx - rs, cy - rs, cx + rs, cy + rs], outline=(255, 214, 90), width=3)
        # zeros
        for w, r in zip(self.zw, self.zr):
            px = cx + w.real * Rp
            py = cy - w.imag * Rp
            rad = max(1.8, 9.0 * (1 - abs(w) ** 2))
            if r < s:
                d.ellipse([px - rad - 1, py - rad - 1, px + rad + 1, py + rad + 1], fill=(0, 0, 0))
                d.ellipse([px - rad, py - rad, px + rad, py + rad], fill=(255, 255, 255))
            else:
                d.ellipse([px - rad, py - rad, px + rad, py + rad], outline=(120, 120, 130))
        # painel
        x0 = 1130
        cor = (225, 228, 235)
        d.text((x0, 90), 'zeros de R(τ) na bola hiperbólica B_s(i)', font=self.f_t, fill=cor, anchor='lm')
        d.text((x0, 160), 's = %.2f' % s, font=self.f_n, fill=(255, 214, 90), anchor='lm')
        d.text((x0, 225), 'zeros em B_s:  %d' % N, font=self.f_n, fill=(255, 255, 255), anchor='lm')
        d.text((x0, 285), 'ladrilhos γ⁻¹F:  %d' % L, font=self.f_n, fill=(120, 210, 235), anchor='lm')
        d.text((x0, 330), '(γ ∈ PSL₂(ℤ), a²+b²+c²+d² ≤ 2 cosh s)', font=self.f_p, fill=(170, 175, 185), anchor='lm')
        d.text((x0, 380), 'razão zeros / ladrilhos:  %s' % ('%.3f' % (N / L) if L else '—'), font=self.f_t, fill=cor,
               anchor='lm')
        d.text((x0, 425), 'primeiro zero em s₀ = %.4f' % self.s0, font=self.f_p, fill=(170, 175, 185), anchor='lm')
        # gráfico N(s) e ladrilhos(s)
        gx0, gy0, gw, gh = x0 + 40, 930, 660, 420
        d.line([gx0, gy0, gx0 + gw, gy0], fill=(110, 115, 125), width=2)
        d.line([gx0, gy0, gx0, gy0 - gh], fill=(110, 115, 125), width=2)
        ymax = 460.0
        for k in range(0, 6):
            xx = gx0 + gw * k / 5
            d.text((xx, gy0 + 22), '%d' % k, font=self.f_p, fill=(150, 155, 165), anchor='mm')
        for v in (0, 100, 200, 300, 400):
            yy = gy0 - gh * v / ymax
            d.text((gx0 - 10, yy), '%d' % v, font=self.f_p, fill=(150, 155, 165), anchor='rm')
        d.text((gx0 + gw, gy0 + 50), 's', font=self.f_p, fill=(150, 155, 165), anchor='rm')
        self.hist.append((s, N, L))
        ptsN = [(gx0 + gw * a / 5, gy0 - gh * b / ymax) for a, b, c in self.hist]
        ptsL = [(gx0 + gw * a / 5, gy0 - gh * c / ymax) for a, b, c in self.hist]
        if len(ptsN) > 1:
            d.line(ptsL, fill=(120, 210, 235), width=3)
            d.line(ptsN, fill=(255, 255, 255), width=3)
        d.text((x0, 1040), 'prévia numérica (princípio do argumento, |Δarg| < π/4)',
               font=self.f_p, fill=(130, 135, 145), anchor='lm')
        return np.asarray(im)


# ================================================================== D  transição de P6
class VideoD:
    nome = 'D_transicao_de_P6'
    X0, X1, Y0, Y1 = -2.1, 2.1, 0.2, 2.5625

    def __init__(self):
        xs = np.linspace(self.X0, self.X1, LARG)
        ys = np.linspace(self.Y1, self.Y0, ALT)
        X, Yv = np.meshgrid(xs, ys)
        self.T = X + 1j * Yv
        self.E2, self.E4, self.E6 = self.eis(self.T)
        self.f_t = fonte(30)
        self.f_p = fonte(24)
        self.p5 = None
        self.zs = []

    SIGS = [(sum(d for d in range(1, n + 1) if n % d == 0), sum(d ** 3 for d in range(1, n + 1) if n % d == 0),
             sum(d ** 5 for d in range(1, n + 1) if n % d == 0)) for n in range(1, 61)]

    @staticmethod
    def eis(T):
        q = np.exp(2j * np.pi * T)
        a1 = np.zeros_like(T)
        a3 = np.zeros_like(T)
        a5 = np.zeros_like(T)
        qp = q.copy()
        for n in range(1, 61):
            s1, s3, s5 = VideoD.SIGS[n - 1]
            a1 = a1 + s1 * qp
            a3 = a3 + s3 * qp
            a5 = a5 + s5 * qp
            qp = qp * q
        return 1 - 24 * a1, 1 + 240 * a3, 1 - 504 * a5

    @staticmethod
    def P6(E2, E4, E6, T, al):
        u = -6j / (np.pi * (T - al))
        e = E2 + u
        return -(5.0 / 1728.0) * (e ** 3 - 3 * e * E4 + 2 * E6)

    def P6p(self, t, al):
        T = np.array([t])
        E2, E4, E6 = self.eis(T)
        return self.P6(E2, E4, E6, T, al)[0]

    def zeros(self, F, al):
        ph = np.angle(F)

        def dw(a, b):
            return (b - a + np.pi) % (2 * np.pi) - np.pi

        w = (dw(ph[:-1, :-1], ph[:-1, 1:]) + dw(ph[:-1, 1:], ph[1:, 1:]) + dw(ph[1:, 1:], ph[1:, :-1])
             + dw(ph[1:, :-1], ph[:-1, :-1])) / (2 * np.pi)
        cel = np.argwhere(np.abs(np.round(w)) >= 1)
        zs = []
        for i, j in cel:
            t = 0.5 * (self.T[i, j] + self.T[i + 1, j + 1])
            for _ in range(40):
                f = self.P6p(t, al)
                h = 1e-6
                df = (self.P6p(t + h, al) - self.P6p(t - h, al)) / (2 * h)
                if df == 0:
                    break
                dt = f / df
                if abs(dt) > 0.05:
                    dt = dt / abs(dt) * 0.05
                t = t - dt
                if abs(dt) < 1e-13:
                    break
            if t.imag > 0 and all(abs(t - z) > 1e-6 for z in zs):
                zs.append(t)
        return zs

    @staticmethod
    def em_F(t):
        return abs(t.real) <= 0.5 and abs(t) >= 1.0

    def al_de(self, t):
        return 3.0 * suave(t, 0.5, 28.0)

    def px(self, t):
        return ((t.real - self.X0) / (self.X1 - self.X0) * (LARG - 1),
                (self.Y1 - t.imag) / (self.Y1 - self.Y0) * (ALT - 1))

    def quadro(self, t):
        al = self.al_de(t)
        F = self.P6(self.E2, self.E4, self.E6, self.T, al)
        lm = np.log(np.abs(F) + 1e-300)
        novo = float(np.percentile(lm, 5))
        self.p5 = novo if self.p5 is None else 0.85 * self.p5 + 0.15 * novo
        img = colorir(np.angle(F), lm, self.p5)
        im = Image.fromarray(np.clip(img + 0.5, 0, 255).astype(np.uint8))
        d = ImageDraw.Draw(im)
        # tesselação leve e F
        for n in range(-3, 4):
            for (xa, ya) in [(n + 0.5, 0.0)]:
                pass
        for n in range(-2, 3):
            # arcos |τ - n| = 1
            pts = [self.px(n + complex(math.cos(th), math.sin(th))) for th in np.linspace(0.05, math.pi - 0.05, 200)]
            d.line(pts, fill=(200, 205, 215), width=1)
            x = n + 0.5
            d.line([self.px(complex(x, self.Y0)), self.px(complex(x, self.Y1))], fill=(200, 205, 215), width=1)
        arco = [self.px(complex(math.cos(th), math.sin(th))) for th in np.linspace(math.pi / 3, 2 * math.pi / 3, 120)]
        d.line(arco, fill=(255, 255, 255), width=4)
        yv = math.sqrt(3) / 2
        d.line([self.px(complex(-0.5, yv)), self.px(complex(-0.5, self.Y1))], fill=(255, 255, 255), width=4)
        d.line([self.px(complex(0.5, yv)), self.px(complex(0.5, self.Y1))], fill=(255, 255, 255), width=4)
        zs = self.zeros(F, al)
        nF = 0
        for z in zs:
            x, y = self.px(z)
            dentro = self.em_F(z)
            nF += dentro
            r = 9
            d.ellipse([x - r - 2, y - r - 2, x + r + 2, y + r + 2], fill=(0, 0, 0))
            d.ellipse([x - r, y - r, x + r, y + r], fill=(255, 255, 255) if dentro else (150, 150, 160))
        # marcador de α na borda de baixo
        xa, _ = self.px(complex(al, self.Y0))
        d.polygon([(xa, ALT - 4), (xa - 14, ALT - 30), (xa + 14, ALT - 30)], fill=(255, 214, 90))
        d.rectangle([20, 20, 760, 170], fill=(8, 10, 15))
        d.text((40, 50), 'P₆(τ₀; α),  u = −6i / (π(τ₀ − α))', font=self.f_t, fill=(225, 228, 235), anchor='lm')
        d.text((40, 95), 'α = %.3f' % al, font=self.f_t, fill=(255, 214, 90), anchor='lm')
        d.text((40, 140), 'zeros em F (Im τ₀ < %.2f):  %d' % (self.Y1, nF), font=self.f_t, fill=(255, 255, 255),
               anchor='lm')
        self.zs.append((float(al), [(float(z.real), float(z.imag)) for z in zs], int(nF)))
        return np.asarray(im)


VIDEOS = {'A': VideoA, 'B': VideoB, 'C': VideoC, 'D': VideoD}


def video(chave):
    V = VIDEOS[chave]
    saida = os.path.join(AQUI, V.nome + '__30s_1080p.mp4')
    if os.path.exists(saida):
        print('pula (já existe):', os.path.basename(saida), flush=True)
        return
    t0 = time.time()
    v = V()
    pr, parcial = ffmpeg(saida)
    for k in range(NQUAD):
        pr.stdin.write(v.quadro(k / FPS).tobytes())
        if k % 120 == 0:
            print('  %s quadro %d/%d  (%.0f s)' % (chave, k, NQUAD, time.time() - t0), flush=True)
    pr.stdin.close()
    pr.wait()
    os.replace(parcial, saida)
    if chave == 'D':
        with open(os.path.join(AQUI, 'D_zeros_por_alfa.json'), 'w') as f:
            json.dump(v.zs, f)
    print('pronto %s  %.0f s' % (V.nome, time.time() - t0), flush=True)


def piloto():
    pasta = os.path.join(AQUI, sys.argv[2] if len(sys.argv) > 2 else 'piloto')
    os.makedirs(pasta, exist_ok=True)
    for chave in 'ABCD':
        V = VIDEOS[chave]
        t0 = time.time()
        v = V()
        for tt in (2.0, 15.0, 29.5):
            if chave in 'AC':
                pass
            img = v.quadro(tt)
            Image.fromarray(img).save(os.path.join(pasta, '%s_t%04.1f.png' % (chave, tt)))
        print('piloto %s ok (%.0f s)' % (chave, time.time() - t0), flush=True)


if __name__ == '__main__':
    arg = sys.argv[1] if len(sys.argv) > 1 else 'piloto'
    if arg == 'piloto':
        piloto()
    elif arg == 'tudo':
        for c in 'ABCD':
            video(c)
    else:
        video(arg)
