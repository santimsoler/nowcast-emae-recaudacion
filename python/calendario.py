"""Días hábiles bancarios en Argentina por mes (aproximación sin feriados puente)."""
import datetime as dt
import pandas as pd

FIJOS = ["01-01", "03-24", "04-02", "05-01", "05-25", "06-20", "07-09", "12-08", "12-25",
         "08-17", "10-12", "11-20", "11-06"]          # trasladables + Día del Bancario (6/11)
EXTRA = ["2010-05-24", "2010-10-27", "2022-05-18", "2022-12-20",
         "2026-11-09", "2026-11-10"]                  # bicentenario, censos, Mundial, visita papal


def pascua(a):
    x = a % 19; b = a // 100; c = a % 100; d = b // 4; e = b % 4; f = (b + 8) // 25
    g = (b - f + 1) // 3; h = (19 * x + b - d - g + 15) % 30; i = c // 4; k = c % 4
    l = (32 + 2 * e + 2 * i - h - k) % 7; m = (x + 11 * h + 22 * l) // 451
    mes = (h + l - 7 * m + 114) // 31; dia = (h + l - 7 * m + 114) % 31 + 1
    return dt.date(a, mes, dia)


def feriados(anio):
    s = {dt.date.fromisoformat(f"{anio}-{f}") for f in FIJOS}
    if anio >= 2016:
        s.add(dt.date(anio, 6, 17))
    p = pascua(anio)
    s |= {p - dt.timedelta(days=d) for d in (48, 47, 3, 2)}   # carnaval, jueves y viernes santo
    s |= {dt.date.fromisoformat(e) for e in EXTRA if e.startswith(str(anio))}
    return s


def dias_habiles(meses):
    out = []
    cache = {}
    for m in meses:
        y = m.year
        if y not in cache:
            cache[y] = feriados(y)
        dias = pd.date_range(m, m + pd.offsets.MonthEnd(0))
        out.append(sum(1 for d in dias if d.weekday() < 5 and d.date() not in cache[y]))
    return pd.Series(out, index=meses)


def calendario_mes(meses):
    """Feriados en día de semana y arrastre neto de días no hábiles en el cierre de mes."""
    filas = []
    cache = {}
    for m in meses:
        y = m.year
        for a in (y, y - 1):
            if a not in cache:
                cache[a] = feriados(a)
        def habil(d):
            return d.weekday() < 5 and d.date() not in cache[d.year]
        dias = pd.date_range(m, m + pd.offsets.MonthEnd(0))
        fer = sum(1 for d in dias if d.weekday() < 5 and not habil(d))
        cola = 0
        for d in dias[::-1]:
            if habil(d):
                break
            cola += 1
        prev = pd.date_range(m - pd.offsets.MonthBegin(1), m - pd.Timedelta(days=1))
        entra = 0
        for d in prev[::-1]:
            if habil(d):
                break
            entra += 1
        filas.append((fer, entra - cola))
    return pd.DataFrame(filas, index=meses, columns=["feriados", "arrastre"], dtype=float)
