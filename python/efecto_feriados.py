"""
Efecto de los feriados sobre la recaudación real (análisis complementario; el modelo no lo usa).

Regresa el componente irregular de cada tributo desestacionalizado sobre:
  - feriados en día de semana del mes (desvío respecto del promedio de ese mes calendario)
  - arrastre neto de días no hábiles al cierre del mes (días que se liberan este mes menos los que pasan al siguiente)
con errores Newey-West (rezago 3). Excluye marzo-julio 2020 y los outliers aditivos.

Uso: python python/efecto_feriados.py   (desde la raíz del repo; requiere haber corrido nowcast_emae.py una vez)
"""
import contextlib
import io
import os
import sys

import numpy as np
import pandas as pd

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
from calendario import calendario_mes  # noqa: E402

# Carga datos y funciones del pipeline principal (secciones 1 y 2) sin correr el backtest
__file__ = os.path.join(AQUI, "nowcast_emae.py")
codigo = open(__file__, encoding="utf-8").read().split("# 3. BASE")[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(codigo)

EXCLUIR = pd.date_range("2020-03-01", "2020-07-01", freq="MS")
DIA_PROMEDIO = 1 / 21          # peso de un día hábil promedio en el mes

filas = []
for col in ["debitos_creditos", "iva_dgi", "seg_social", "der_import"]:
    s = (rec[col] / rec["ipc"]).dropna()
    irr, ao = desestacionalizar(s, devolver_irregular=True)
    cal = calendario_mes(s.index)
    dev = cal - cal.groupby(cal.index.month).transform("mean")
    d = dev.assign(irr=irr.values)
    d = d[(~ao) & (~d.index.isin(EXCLUIR))].dropna()
    X = np.c_[np.ones(len(d)), d[["feriados", "arrastre"]].values]
    y = d["irr"].values
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ X.T @ y
    e = y - X @ b
    u = X * e[:, None]
    S = u.T @ u
    for l in range(1, 4):
        G = u[l:].T @ u[:-l]
        S += (1 - l / 4) * (G + G.T)
    se = np.sqrt(np.diag(XtXi @ S @ XtXi))
    filas.append({"tributo": col,
                  "efecto_feriado_pct": 100 * b[1], "t_feriado": b[1] / se[1],
                  "recuperado_en_el_mes_pct": 100 * (1 - min(0, b[1]) / -DIA_PROMEDIO) if b[1] < 0 else 100.0,
                  "efecto_arrastre_pct": 100 * b[2], "t_arrastre": b[2] / se[2],
                  "n_meses": len(d)})

res = pd.DataFrame(filas).round(3)
res.to_csv(os.path.join(RES, "efecto_feriados.csv"), index=False)
print(res.to_string(index=False))
