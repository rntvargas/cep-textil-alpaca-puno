# -*- coding: utf-8 -*-
"""Pruebas previas (Shapiro-Wilk, rachas, autocorrelacion r1, Levene) de V1 y V2.
Uso: python pruebas_previas.py   (lee data/*.csv y resultados/resultados.json)"""
import json, numpy as np, pandas as pd
from scipy import stats
O = json.load(open('resultados/resultados.json'))
d1 = pd.read_csv('data/data_v1.csv'); d2 = pd.read_csv('data/data_v2.csv')
rm1 = set(sum(O['V1']['removed'], [])); rm2 = set(sum(O['V2']['removed'], []))
k1 = d1[(d1.Fase == 'I') & (~d1.Subgrupo.isin(rm1))]
k2 = d2[(d2.Fase == 'I') & (~d2.Lectura.isin(rm2))]
X = k1[['X1', 'X2', 'X3', 'X4', 'X5']].values
def runs_test(v):
    v = np.asarray(v); m = np.median(v); s = v[v != m] > m
    n1, n2 = s.sum(), (~s).sum(); r = 1 + (s[1:] != s[:-1]).sum()
    mu = 2*n1*n2/(n1+n2) + 1; var = 2*n1*n2*(2*n1*n2-n1-n2)/((n1+n2)**2*(n1+n2-1))
    return int(r), 2*stats.norm.sf(abs((r-mu)/np.sqrt(var)))
r1 = lambda v: np.corrcoef(np.asarray(v)[:-1], np.asarray(v)[1:])[0, 1]
print('V1 Shapiro', stats.shapiro(X.ravel())); print('V1 rachas', runs_test(k1.Media)); print('V1 r1', r1(k1.Media))
print('V1 Levene', stats.levene(*[X[i] for i in range(len(X))]))
print('V2 Shapiro', stats.shapiro(k2.Humedad_pct)); print('V2 rachas', runs_test(k2.Humedad_pct)); print('V2 r1', r1(k2.Humedad_pct))
