# -*- coding: utf-8 -*-
"""
Control estadistico de procesos en un taller textil de alpaca en Puno (caso de estudio).
Genera los datos simulados (semilla 2026), construye los graficos de control de la Fase I y II,
calcula la capacidad y dibuja las figuras. Requiere numpy, pandas, scipy y matplotlib.
Uso:  python cep_alpaca.py [carpeta_de_salida]
Parametros reales citados: NTP 231.301:2014 (clase Baby 20,1-23,0 um; humedad maxima 8 %) y
CV del diametro 25,76 % (informe UNAJ 2020). El resto de parametros son supuestos del autor.
"""
import sys, os, json
import numpy as np, pandas as pd
from scipy import stats

OUT_DIR = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(OUT_DIR, exist_ok=True)
os.chdir(OUT_DIR)

rng = np.random.default_rng(2026)
NI, NII = 25, 10                                   # subgrupos o lotes de la Fase I y de la Fase II
A2, D3, D4, d2 = 0.577, 0.0, 2.114, 2.326          # constantes para n = 5
E2, D4mr, d2mr = 2.660, 3.267, 1.128               # constantes para I-MR

LIE1, LSE1 = 20.1, 23.0     # diametro, clase Baby (NTP 231.301:2014), um
LSE2 = 8.0                  # humedad maxima (NTP 231.301:2014), %
CV_real = 25.76             # CV del diametro en Puno (UNAJ, 2020), %
out = {}


def runs8(v, c):
    """Indices (0-based) donde se completa una corrida de 8 puntos del mismo lado de la linea central."""
    s = np.sign(np.asarray(v) - c)
    return [i for i in range(7, len(s)) if (s[i-7:i+1] == 1).all() or (s[i-7:i+1] == -1).all()]


# ------------------------------------------------------------------ V1: diametro medio (X-barra y R, n = 5)
mu1, sg1 = 21.55, 0.45
X1 = rng.normal(mu1, sg1, (NI + NII, 5))
X1[8] += 1.2            # lote 9: fibra de otra procedencia (causa especial supuesta)
X1[17, 2] += 2.0        # lote 18: una muestra anomala
X1[NI + 3:] += 0.7      # Fase II: cambio de proveedor desde el lote 29


def xr_L(X):
    xb, R = X.mean(1), np.ptp(X, axis=1)
    xbb, Rb = xb.mean(), R.mean()
    return dict(xbb=xbb, Rb=Rb, ucl_x=xbb + A2 * Rb, lcl_x=xbb - A2 * Rb, ucl_r=D4 * Rb, lcl_r=D3 * Rb)


def depura_xr(X):
    keep = list(range(len(X))); removed = []; first = None
    for it in range(6):
        L = xr_L(X[keep]); xb = X[keep].mean(1); R = np.ptp(X[keep], axis=1)
        if first is None: first = dict(L)
        bad = [keep[i] for i in range(len(keep)) if xb[i] > L['ucl_x'] or xb[i] < L['lcl_x'] or R[i] > L['ucl_r']]
        if not bad: break
        removed.append([int(b + 1) for b in bad]); keep = [k for k in keep if k not in bad]
    return L, first, keep, removed


L1, L1first, keep1, rem1 = depura_xr(X1[:NI])
xb1, R1 = X1.mean(1), np.ptp(X1, axis=1)
II = slice(NI, NI + NII)
p2x = [int(i + 1) for i in range(NI, NI + NII) if xb1[i] > L1['ucl_x'] or xb1[i] < L1['lcl_x']]
p2r = [int(i + 1) for i in range(NI, NI + NII) if R1[i] > L1['ucl_r']]
p2run = [int(NI + i + 1) for i in runs8(xb1[II], L1['xbb'])]
ss1 = X1[:NI][keep1]
sig1s = L1['Rb'] / d2; sig1l = ss1.std(ddof=1)


def cap2(mu, ss, sl, lie, lse):
    return dict(Cp=(lse - lie) / (6 * ss), Cpk=min((lse - mu) / (3 * ss), (mu - lie) / (3 * ss)),
                Pp=(lse - lie) / (6 * sl), Ppk=min((lse - mu) / (3 * sl), (mu - lie) / (3 * sl)))


cap1 = cap2(L1['xbb'], sig1s, sig1l, LIE1, LSE1)
ppm1 = (stats.norm.cdf((LIE1 - L1['xbb']) / sig1l) + stats.norm.sf((LSE1 - L1['xbb']) / sig1l)) * 1e6
sw1 = stats.shapiro(ss1.ravel()).pvalue
mu_II = xb1[II].mean()
cpk1_II = min((LSE1 - mu_II) / (3 * sig1s), (mu_II - LIE1) / (3 * sig1s))
ppm1_II = (stats.norm.cdf((LIE1 - mu_II) / sig1s) + stats.norm.sf((LSE1 - mu_II) / sig1s)) * 1e6
fiber_sd = CV_real / 100 * mu1; se_fib = fiber_sd / np.sqrt(2000)   # N = 2000 fibras (supuesto)
out['V1'] = dict(L=L1, Lfirst=L1first, removed=rem1, keep_n=len(keep1), p2x=p2x, p2r=p2r, p2run=p2run,
                 sig_s=sig1s, sig_l=sig1l, cap=cap1, ppm=ppm1, sw_p=sw1, mean_II=mu_II, cpk_II=cpk1_II,
                 fiber_sd=fiber_sd, se_fib=se_fib, mean_all=X1.mean(), sd_all=X1.std(ddof=1), n_all=X1.size,
                 ppm_II=ppm1_II, mean_all_ind=X1.mean(), I_mean_after_exclusion_n=ss1.size)

# ------------------------------------------------------------------ V2: humedad (valores individuales y rango movil)
NI2 = 30
x2 = rng.normal(5.9, 0.45, NI2 + NII)
x2[11] += 1.7; x2[24] += 1.5            # lecturas 12 y 25: almacenamiento humedo (causa supuesta)


def imr_L(x, keep):
    xs = x[keep]
    mr = np.array([abs(x[keep[i]] - x[keep[i - 1]]) for i in range(1, len(keep)) if keep[i] - keep[i - 1] == 1])
    xb, mrb = xs.mean(), mr.mean()
    return dict(xb=xb, mrb=mrb, ucl=xb + E2 * mrb, lcl=xb - E2 * mrb, ucl_mr=D4mr * mrb), mr


def depura_imr(x):
    keep = list(range(len(x))); removed = []; first = None
    for it in range(6):
        L, mr = imr_L(x, keep)
        if first is None: first = dict(L)
        bad = [k for k in keep if x[k] > L['ucl'] or x[k] < L['lcl']]
        if not bad: break
        removed.append([int(b + 1) for b in bad]); keep = [k for k in keep if k not in bad]
    return L, first, keep, removed, int((mr > L['ucl_mr']).sum())


L2, L2first, keep2, rem2, mrsig2 = depura_imr(x2[:NI2])
x2II = x2[NI2:]
mrII = np.abs(np.diff(x2[NI2 - 1:]))
p2i = [int(NI2 + i + 1) for i in range(len(x2II)) if x2II[i] > L2['ucl'] or x2II[i] < L2['lcl']]
p2mr = [int(NI2 + i + 1) for i in range(len(mrII)) if mrII[i] > L2['ucl_mr']]
p2run2 = [int(NI2 + i + 1) for i in runs8(x2II, L2['xb'])]
ss2 = x2[:NI2][keep2]; sig2s = L2['mrb'] / d2mr; sig2l = ss2.std(ddof=1)
cpu = (LSE2 - L2['xb']) / (3 * sig2s); ppu = (LSE2 - L2['xb']) / (3 * sig2l)
ppm2 = stats.norm.sf((LSE2 - L2['xb']) / sig2l) * 1e6
sw2 = stats.shapiro(ss2).pvalue
out['V2'] = dict(L=L2, Lfirst=L2first, removed=rem2, keep_n=len(keep2), mr_sig_I=mrsig2, p2i=p2i, p2mr=p2mr, p2run=p2run2,
                 sig_s=sig2s, sig_l=sig2l, Cpu=cpu, Ppu=ppu, ppm=ppm2, sw_p=sw2, mean_II=x2II.mean(),
                 mean_all=x2.mean(), sd_all=x2.std(ddof=1), n_all=len(x2), n_ind=ss2.size)

# ------------------------------------------------------------------ V3: proporcion de chalinas defectuosas (p)
n3 = rng.integers(80, 121, NI + NII)
pt = np.full(NI + NII, 0.055); pt[6] = 0.14; pt[NI + 3:] = 0.14
d3 = rng.binomial(n3, pt); p3 = d3 / n3


def p_L(d, n):
    pb = d.sum() / n.sum(); h = 3 * np.sqrt(pb * (1 - pb) / n)
    return pb, pb + h, np.maximum(0, pb - h)


keep3 = list(range(NI)); rem3 = []; first3 = None
for it in range(6):
    pb, u, l = p_L(d3[keep3], n3[keep3])
    if first3 is None: first3 = float(pb)
    bad = [keep3[i] for i in range(len(keep3)) if p3[keep3[i]] > u[i] or p3[keep3[i]] < l[i]]
    if not bad: break
    rem3.append([int(b + 1) for b in bad]); keep3 = [k for k in keep3 if k not in bad]
pb3, _, _ = p_L(d3[keep3], n3[keep3])
h3 = 3 * np.sqrt(pb3 * (1 - pb3) / n3); U3 = pb3 + h3; Lw3 = np.maximum(0, pb3 - h3)
p2p = [int(i + 1) for i in range(NI, NI + NII) if p3[i] > U3[i] or p3[i] < Lw3[i]]
p2prun = [int(NI + i + 1) for i in runs8(p3[NI:], pb3)]
out['V3'] = dict(pbar=pb3, pbar_first=first3, removed=rem3, keep_n=len(keep3), ucl_mean=U3[:NI].mean(),
                 p2=p2p, p2run=p2prun, pII=d3[NI:].sum() / n3[NI:].sum(), n_insp=n3.sum(),
                 n_def=d3.sum(), pall=d3.sum() / n3.sum(), n_min=n3.min(), n_max=n3.max())

# ------------------------------------------------------------------ V4: defectos por muestra de 20 chalinas (c)
c4 = rng.poisson(8.5, NI + NII); c4[13] = 19      # muestra 14: lote de hilo con nudos (causa supuesta)
keep4 = list(range(NI)); rem4 = []; first4 = None
for it in range(6):
    cb = c4[keep4].mean(); u = cb + 3 * np.sqrt(cb); l = max(0, cb - 3 * np.sqrt(cb))
    if first4 is None: first4 = float(cb)
    bad = [k for k in keep4 if c4[k] > u or c4[k] < l]
    if not bad: break
    rem4.append([int(b + 1) for b in bad]); keep4 = [k for k in keep4 if k not in bad]
cb4 = c4[keep4].mean(); U4 = cb4 + 3 * np.sqrt(cb4); Lc4 = max(0, cb4 - 3 * np.sqrt(cb4))
p2c = [int(i + 1) for i in range(NI, NI + NII) if c4[i] > U4 or c4[i] < Lc4]
p2crun = [int(NI + i + 1) for i in runs8(c4[NI:], cb4)]
out['V4'] = dict(cbar=cb4, cbar_first=first4, ucl=U4, lcl=Lc4, removed=rem4, keep_n=len(keep4),
                 p2=p2c, p2run=p2crun, mean_II=c4[NI:].mean(), total=c4.sum())

# Pareto: reparto del total de defectos entre tipos (proporciones supuestas)
cats = ['Hilos sueltos o nudos', 'Hoyos o roturas', 'Manchas', 'Boleo (pilling)', 'Irregularidad del tejido', 'Otros']
props = [0.30, 0.20, 0.17, 0.15, 0.12, 0.06]
cnt = rng.multinomial(int(c4.sum()), props)
par = pd.DataFrame({'Defecto': cats, 'Frecuencia': cnt}).sort_values('Frecuencia', ascending=False).reset_index(drop=True)
par['%'] = par.Frecuencia / par.Frecuencia.sum() * 100; par['% acum.'] = par['%'].cumsum()
out['pareto'] = par.to_dict('records')
out['desc'] = dict(
    V1=dict(n=X1.size, mean=X1.mean(), sd=X1.std(ddof=1), min=X1.min(), max=X1.max()),
    V2=dict(n=x2.size, mean=x2.mean(), sd=x2.std(ddof=1), min=x2.min(), max=x2.max()))

# ------------------------------------------------------------------ guardar datos y resultados
fase = lambda i, ni: 'I' if i < ni else 'II'
d1 = pd.DataFrame(X1, columns=[f'X{j}' for j in range(1, 6)]); d1.insert(0, 'Subgrupo', range(1, NI + NII + 1))
d1['Media'] = xb1; d1['Rango'] = R1; d1['Fase'] = [fase(i, NI) for i in range(NI + NII)]
d2 = pd.DataFrame({'Lectura': range(1, len(x2) + 1), 'Humedad_pct': x2, 'Fase': [fase(i, NI2) for i in range(len(x2))]})
d3f = pd.DataFrame({'Lote': range(1, NI + NII + 1), 'n': n3, 'Defectuosas': d3, 'p': p3, 'Fase': [fase(i, NI) for i in range(NI + NII)]})
d4f = pd.DataFrame({'Muestra': range(1, NI + NII + 1), 'Defectos': c4, 'Fase': [fase(i, NI) for i in range(NI + NII)]})
for n_, d_ in [('data_v1.csv', d1), ('data_v2.csv', d2), ('data_v3.csv', d3f), ('data_v4.csv', d4f), ('data_pareto.csv', par)]:
    d_.to_csv(n_, index=False)


def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return float(o)
    return o


out = clean(out)
json.dump(out, open('resultados.json', 'w'), indent=1)
print('Resultados guardados en', os.getcwd())

# ===== FIGURAS =====
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "legend.frameon": False})
TEAL, ALARM, GREYT, SAND, MID = "#1F6F7A", "#C0392B", "#555555", "#F1EBE0", "#8A8A8A"
fc = lambda v, d=2: f"{v:.{d}f}".replace(".", ",")
cf = FuncFormatter(lambda v, _: f"{v:g}".replace(".", ","))
W = 6.3
flat = lambda L: [i for s in L for i in s]


def cc(ax, y, cl, ucl, lcl, nI, rem, sig2, ylabel, labels, d=2, ylim=None):
    N = len(y); xs = np.arange(1, N + 1); y = np.asarray(y, float)
    ax.axvspan(nI + 0.5, N + 0.5, color=SAND, lw=0, zorder=0)
    ax.axvline(nI + 0.5, color="#999999", lw=0.8, ls=":", zorder=1)
    ax.plot(xs, y, "-", color=TEAL, lw=1, zorder=2)
    ok = np.array([i for i in xs if i not in rem and i not in sig2])
    ax.plot(ok, y[ok - 1], "o", color=TEAL, ms=3.5, zorder=3)
    if rem: ax.plot(rem, y[np.array(rem) - 1], "o", mfc="white", mec=ALARM, mew=1.4, ms=6.5, zorder=4)
    if sig2: ax.plot(sig2, y[np.array(sig2) - 1], "o", color=ALARM, ms=5, zorder=4)
    for val, ls, lab in [(ucl, "--", labels[0]), (cl, "-", labels[1]), (lcl, "--", labels[2])]:
        if val is None: continue
        if np.ndim(val) > 0: ax.step(xs, val, where="mid", color=MID, lw=1, ls=ls, zorder=1); v_end = float(np.mean(val))
        else: ax.axhline(val, color=MID, lw=1, ls=ls, zorder=1); v_end = float(val)
        ax.annotate(f"{lab} = {fc(v_end, d)}", xy=(1.01, v_end), xycoords=("axes fraction", "data"),
                    va="center", ha="left", fontsize=7, color=GREYT, annotation_clip=False)
    ax.set_xlim(0.5, N + 0.5); ax.set_ylabel(ylabel)
    if ylim: ax.set_ylim(*ylim)
    ax.yaxis.set_major_formatter(cf)


proxies = [Line2D([], [], marker="o", color=TEAL, ms=4, lw=0, label="Bajo control"),
           Line2D([], [], marker="o", mfc="white", mec=ALARM, mew=1.4, ms=6.5, lw=0, label="Excluido en la Fase I"),
           Line2D([], [], marker="o", color=ALARM, ms=5, lw=0, label="Señal en la Fase II"),
           Patch(facecolor=SAND, label="Fase II (monitoreo)")]

# Figura 1: clases de la NTP 231.301:2014 y medias provinciales de Puno (UNAJ, 2020)
clases = [("Súper Baby", 15.0, 20.0, "≤ 20,0"), ("Baby", 20.1, 23.0, "20,1 – 23,0"), ("Fleece", 23.1, 26.5, "23,1 – 26,5"),
          ("Medium Fleece", 26.6, 29.0, "26,6 – 29,0"), ("Huarizo", 29.1, 31.5, "29,1 – 31,5"), ("Gruesa", 31.6, 35.0, "> 31,5")]
fig, ax = plt.subplots(figsize=(W, 2.7))
for i, (nm, a, b, t) in enumerate(clases):
    yy = len(clases) - i
    ax.plot([a, b], [yy, yy], lw=7, solid_capstyle="butt", color=TEAL if nm == "Baby" else "#B9B9B9")
    ax.text(14.7, yy, nm, ha="right", va="center", fontsize=8)
    ax.text((a + b) / 2, yy + 0.42, t, ha="center", va="bottom", fontsize=7, color=GREYT)
ax.plot([17.35, 21.90], [0, 0], lw=1.4, color="black"); ax.plot([17.35, 21.90], [0, 0], "|", color="black", ms=7)
ax.plot([19.45], [0], "o", color="black", ms=5)
ax.text(14.7, 0, "Puno: medias por provincia", ha="right", va="center", fontsize=8)
ax.text(19.45, 0.42, "media regional 19,45", ha="center", va="bottom", fontsize=7, color=GREYT)
ax.set_xlim(15, 35.5); ax.set_ylim(-0.7, 6.9); ax.set_yticks([])
ax.set_xlabel("Diámetro medio de la fibra (µm)"); ax.xaxis.set_major_formatter(cf)
ax.set_title("La clase Baby admite solo 2,9 µm de rango", loc="left", fontsize=9)
for s in ["left", "top", "right"]: ax.spines[s].set_visible(False)
fig.subplots_adjust(left=0.27, right=0.97, bottom=0.2, top=0.9)
fig.savefig("fig1_clases_ntp.png"); plt.close(fig)

# Figura 2: Pareto
fig, ax = plt.subplots(figsize=(W, 2.8))
names = [r['Defecto'] for r in out['pareto']]; fr = [r['Frecuencia'] for r in out['pareto']]; ac = [r['% acum.'] for r in out['pareto']]
wrap = {"Hilos sueltos o nudos": "Hilos sueltos\no nudos", "Irregularidad del tejido": "Irregularidad\ndel tejido", "Hoyos o roturas": "Hoyos o\nroturas"}
ax.bar(range(6), fr, color=[TEAL] * 3 + ["#B9B9B9"] * 3, width=0.7)
ax.set_xticks(range(6)); ax.set_xticklabels([wrap.get(n, n) for n in names])
ax.set_ylabel("Defectos contados (n.º)"); ax.set_ylim(0, max(fr) * 1.12)
ax2 = ax.twinx(); ax2.plot(range(6), ac, "-o", color="black", ms=3.5, lw=1); ax2.set_ylim(0, 105)
ax2.set_ylabel("Porcentaje acumulado (%)"); ax2.spines["right"].set_visible(True)
ax2.annotate(f"{fc(ac[2], 1)} %", (2, ac[2]), textcoords="offset points", xytext=(7, -14), ha="left", fontsize=8)
ax.set_title("Tres tipos de defecto explican el 68 % del total", loc="left", fontsize=9)
fig.subplots_adjust(bottom=0.2, left=0.11, right=0.89)
fig.savefig("fig2_pareto.png"); plt.close(fig)

# Figura 3: X-barra y R del diametro
fig, axs = plt.subplots(2, 1, figsize=(W, 4.7), sharex=True)
V = out['V1']; L = V['L']; rem = flat(V['removed'])
cc(axs[0], xb1, L['xbb'], L['ucl_x'], L['lcl_x'], NI, rem, V['p2x'], "Diámetro medio (µm)", ["LSC", "LC", "LIC"], ylim=(20.6, 23.2))
cc(axs[1], R1, L['Rb'], L['ucl_r'], 0.0, NI, rem, V['p2r'], "Rango (µm)", ["LSC", "LC", "LIC"], ylim=(-0.1, 2.9))
axs[1].set_xlabel("Subgrupo (lote de fibra)")
axs[0].set_title("El diámetro medio se desplaza hacia arriba en la Fase II", loc="left", fontsize=9)
fig.legend(handles=proxies, loc="lower center", ncol=4, fontsize=7)
fig.subplots_adjust(left=0.1, right=0.86, bottom=0.17, top=0.93, hspace=0.12)
fig.savefig("fig3_xbarra_r_diametro.png"); plt.close(fig)

# Figura 4: I-MR de la humedad
fig, axs = plt.subplots(2, 1, figsize=(W, 4.7), sharex=True)
V = out['V2']; L = V['L']; rem = flat(V['removed'])
cc(axs[0], x2, L['xb'], L['ucl'], L['lcl'], NI2, rem, V['p2i'], "Humedad (%)", ["LSC", "LC", "LIC"], ylim=(3.8, 8.4))
cc(axs[1], np.r_[np.nan, np.abs(np.diff(x2))], L['mrb'], L['ucl_mr'], None, NI2, [], V['p2mr'],
   "Rango móvil (% de humedad)", ["LSC", "LC", ""], ylim=(-0.1, 2.4))
axs[1].set_xlabel("Lectura")
axs[0].set_title("La humedad se mantiene estable en la Fase II, lejos del máximo de 8 %", loc="left", fontsize=9)
fig.legend(handles=proxies, loc="lower center", ncol=4, fontsize=7)
fig.subplots_adjust(left=0.1, right=0.86, bottom=0.17, top=0.93, hspace=0.12)
fig.savefig("fig4_imr_humedad.png"); plt.close(fig)

# Figura 5: p
fig, ax = plt.subplots(figsize=(W, 2.9))
V = out['V3']
cc(ax, p3, V['pbar'], U3, Lw3, NI, flat(V['removed']), V['p2'], "Proporción de defectuosas", ["LSC prom.", "p̄", "LIC"], d=3, ylim=(-0.005, 0.185))
ax.axhline(0.05, color="black", lw=0.8, ls="-.", zorder=1)
ax.annotate("Meta interna = 0,050", xy=(1.01, 0.05), xycoords=("axes fraction", "data"), xytext=(0, -7),
            textcoords="offset points", va="center", fontsize=7, annotation_clip=False)
ax.set_xlabel("Lote diario")
ax.set_title("La proporción de chalinas defectuosas sube en la Fase II", loc="left", fontsize=9)
fig.legend(handles=proxies, loc="lower center", ncol=4, fontsize=7)
fig.subplots_adjust(left=0.1, right=0.84, bottom=0.27, top=0.9)
fig.savefig("fig5_p_defectuosas.png"); plt.close(fig)

# Figura 6: c
fig, ax = plt.subplots(figsize=(W, 2.9))
V = out['V4']
cc(ax, c4, V['cbar'], V['ucl'], V['lcl'], NI, flat(V['removed']), V['p2'], "Defectos por muestra", ["LSC", "c̄", "LIC"], d=2, ylim=(-0.5, 21))
ax.set_xlabel("Muestra diaria (20 chalinas)")
ax.set_title("Los defectos por muestra dan una sola señal en la Fase II", loc="left", fontsize=9)
fig.legend(handles=proxies, loc="lower center", ncol=4, fontsize=7)
fig.subplots_adjust(left=0.1, right=0.86, bottom=0.27, top=0.9)
fig.savefig("fig6_c_defectos.png"); plt.close(fig)

# Figura 7: capacidad
fig, axs = plt.subplots(1, 2, figsize=(W, 2.8))
for ax, data, mu, sg, lie, lse, xl, ttl, xr in [
        (axs[0], ss1.ravel(), L1['xbb'], out['V1']['sig_l'], 20.1, 23.0, "Diámetro de fibra (µm)", "Diámetro: poca holgura", (19.5, 23.6)),
        (axs[1], ss2, L2['xb'], out['V2']['sig_l'], None, 8.0, "Humedad (%)", "Humedad: holgura amplia", (3.9, 8.5))]:
    ax.hist(data, bins=14, density=True, color="#B9B9B9", edgecolor="white")
    xx = np.linspace(*xr, 300); ax.plot(xx, stats.norm.pdf(xx, mu, sg), color=TEAL, lw=1.6)
    top = ax.get_ylim()[1]
    for v, lab, ha, dx in [(lie, "LIE", "left", 0.04), (lse, "LSE", "right", -0.04)]:
        if v is None: continue
        ax.axvline(v, color="black", lw=1.2); ax.text(v + dx, top * 0.98, f"{lab} = {fc(v, 1)}", ha=ha, va="top", fontsize=7)
    ax.set_xlim(*xr); ax.set_xlabel(xl); ax.set_title(ttl, loc="left", fontsize=9)
    ax.xaxis.set_major_formatter(cf); ax.yaxis.set_major_formatter(cf)
axs[0].set_ylabel("Densidad")
fig.subplots_adjust(left=0.09, right=0.98, bottom=0.2, top=0.88, wspace=0.25)
fig.savefig("fig7_capacidad.png"); plt.close(fig)
print("Figuras guardadas.")
