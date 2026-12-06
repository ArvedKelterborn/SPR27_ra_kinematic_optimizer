import json
import os
import time
import numpy as np

# Skripte aus dem geklonten Repository, Ergebnisse ins Adams-Arbeitsverzeichnis (File > Select Directory)
ORDNER = r'C:\1_Daten\Scuderia\SPR27_ra_kinematic_optimizer\python'
ARBEIT = os.getcwd()
START = time.strftime('%m%d_%H%M%S')   # eindeutiger Name je Start, damit Adams nichts überschreiben muss
exec(open(os.path.join(ORDNER, 'adams_plugin.py')).read(), globals())
exec(open(os.path.join(ORDNER, 'kinematik.py')).read(), globals())

DB_DATEI = os.path.join(ARBEIT, 'opt_db.json')

# SPR27-Geometrie, linke Seite, Adams-Koordinaten
INNEN = {
    'lca_front':    (2275.4, -170.68, 111.0),
    'lca_rear':     (2623.99, -170.68, 111.0),
    'uca_front':    (2267.67, -177.95, 216.32),
    'uca_rear':     (2635.94, -178.78, 235.12),
    'tierod_inner': (2615.0, -174.39, 167.86),
}
AUSSEN = {
    'lca_outer':    (2545.5, -585.0, 110.44),
    'uca_outer':    (2530.05, -540.17, 288.95),
}

# Erlaubter Bereich je Punkt auf der Wand in mm: (u_min, u_max, v_min, v_max)
# u ungefähr Längsrichtung x, v ungefähr Höhe z, jeweils in der Wandebene, 0 = SPR27-Lage
GRENZEN = {
    'lca_front':    (-20, 20, -15, 15),
    'lca_rear':     (-20, 20, -15, 15),
    'uca_front':    (-20, 20, -15, 15),
    'uca_rear':     (-20, 20, -15, 15),
    'tierod_inner': (-20, 20, -15, 15),
}

STOER = 2.0          # Störung für die Sensitivitäten in mm
RASTER = 0.1         # Rundung der Punktlagen in mm
SCHRITT_MAX = 5.0    # größte Verschiebung eines Freiheitsgrads je Schritt in mm
DAEMPFUNG = 1e-3     # Dämpfung im Gauß-Newton-Schritt, relativ zur größten Diagonale
RESERVE = 0.1        # Sicherheitsabstand zum Korridorrand in Vielfachen der Skala
REL_MIN = 0.1        # unter diesem relativen Gewinn wird neu linearisiert
IT_MAX = 30

NAMEN = list(INNEN)
Z = zielwerte()
LO = np.array([z[2] for z in Z]) + RESERVE * np.array([z[4] for z in Z])
HI = np.array([z[3] for z in Z]) - RESERVE * np.array([z[4] for z in Z])
SK = np.array([z[4] for z in Z], dtype=float)


def wandebene():
    # Ebene y = a0 + a1*x + a2*z durch die fünf inneren Punkte, daraus u und v je Punkt
    P = np.array([INNEN[k] for k in NAMEN])
    A = np.c_[np.ones(len(P)), P[:, 0], P[:, 2]]
    a = np.linalg.lstsq(A, P[:, 1], rcond=None)[0]
    n = np.array([a[1], -1.0, a[2]])
    n = n / np.linalg.norm(n)
    u = np.array([1.0, 0, 0]) - n[0] * n
    u = u / np.linalg.norm(u)
    v = np.cross(n, u)
    if v[2] < 0:
        v = -v
    return u, v


U, V = wandebene()
UNTEN = np.array([g for k in NAMEN for g in (GRENZEN[k][0], GRENZEN[k][2])], dtype=float)
OBEN = np.array([g for k in NAMEN for g in (GRENZEN[k][1], GRENZEN[k][3])], dtype=float)


def punkte(d):
    # d = [u, v] je inneren Punkt, Verschiebung gegenüber SPR27 in mm
    p = {}
    for i, k in enumerate(NAMEN):
        p[k] = tuple(np.array(INNEN[k]) + d[2 * i] * U + d[2 * i + 1] * V)
    return p


def fehler(c):
    r = (np.minimum(c - LO, 0) + np.maximum(c - HI, 0)) / SK
    return float(np.sum(r ** 2))


def laden():
    if os.path.exists(DB_DATEI):
        return json.load(open(DB_DATEI))
    return []


def bewerten(d, db):
    # Ein Adams-Lauf je neuer Punktlage, schon gerechnete Lagen kommen aus der Datenbank
    d = np.round(np.asarray(d) / RASTER) * RASTER
    for e in db:
        if np.allclose(e['d'], d, atol=RASTER / 10):
            return np.array(e['c'])
    name = 'opt_%s_%04d' % (START, len(db) + 1)
    c = kennzahlen(kennlinien(adams_lauf(punkte(d), name)), Z)
    db.append({'name': name, 'd': d.tolist(), 'c': c.tolist(), 'f': fehler(c)})
    json.dump(db, open(DB_DATEI, 'w'), indent=1)
    print('%s  f = %.4g' % (name, fehler(c)))
    return c


def jacobi(d, c, db):
    # Ein Störlauf je Freiheitsgrad, am oberen Rand wird nach unten gestört
    J = np.zeros((len(c), len(d)))
    for j in range(len(d)):
        h = STOER if d[j] + STOER <= OBEN[j] else -STOER
        dj = d.copy()
        dj[j] += h
        J[:, j] = (bewerten(dj, db) - c) / h
    return J


def schritt(d, c, J):
    # Gedämpfter Gauß-Newton-Schritt auf die Kennzahlen außerhalb des Korridors
    # Kennzahlen, die der Schritt aus dem Korridor schieben würde, kommen als Ziel dazu
    ziel = np.clip(c, LO, HI)
    aktiv = ziel != c
    for _ in range(10):
        A = J[aktiv] / SK[aktiv, None]
        b = (ziel - c)[aktiv] / SK[aktiv]
        H = A.T @ A
        dd = np.linalg.solve(H + DAEMPFUNG * np.max(np.diag(H)) * np.eye(len(d)), A.T @ b)
        c_pred = c + J @ dd
        neu = ~aktiv & ((c_pred < LO) | (c_pred > HI))
        if not neu.any():
            break
        ziel[neu] = np.clip(c_pred[neu], LO[neu], HI[neu])
        aktiv |= neu
    return dd


def optimieren():
    db = laden()
    for k, p in AUSSEN.items():
        hardpoint_setzen(k, p)
    # Start an der besten bisher gerechneten Lage, f neu aus c, falls sich die Zielwerte geändert haben
    d = np.array(db[int(np.argmin([fehler(np.array(e['c'])) for e in db]))]['d']) if db else np.zeros(2 * len(NAMEN))
    c = bewerten(d, db)
    f = fehler(c)
    J = jacobi(d, c, db)
    frisch = True
    smax = SCHRITT_MAX
    for it in range(IT_MAX):
        if f == 0:
            break
        dd = schritt(d, c, J)
        dd = dd * min(1.0, smax / np.max(np.abs(dd)))
        d_neu = np.round(np.clip(d + dd, UNTEN, OBEN) / RASTER) * RASTER
        dx = d_neu - d
        if np.max(np.abs(dx)) < RASTER / 2:
            if frisch:
                break
            J = jacobi(d, c, db)
            frisch = True
            smax = SCHRITT_MAX
            continue
        c_neu = bewerten(d_neu, db)
        f_neu = fehler(c_neu)
        J = J + np.outer(c_neu - c - J @ dx, dx) / (dx @ dx)
        print('Schritt %d: f %.4g -> %.4g, größte Verschiebung %.1f mm' % (it + 1, f, f_neu, np.max(np.abs(dx))))
        if f_neu < f:
            gewinn = (f - f_neu) / f
            d, c, f = d_neu, c_neu, f_neu
            smax = SCHRITT_MAX
            frisch = False
            if gewinn < REL_MIN:
                J = jacobi(d, c, db)
                frisch = True
        else:
            smax = np.max(np.abs(dx)) / 2
            if smax < RASTER:
                if frisch:
                    break
                J = jacobi(d, c, db)
                frisch = True
                smax = SCHRITT_MAX
    for k, p in punkte(d).items():
        hardpoint_setzen(k, p)
    return d, c, f


def bericht(d, c):
    for k, p in punkte(d).items():
        print('%-13s %9.2f %9.2f %9.2f' % ((k,) + tuple(p)))
    for z, v in zip(Z, c):
        if np.isfinite(z[2]) or np.isfinite(z[3]):
            marke = '' if z[2] <= v <= z[3] else '  <-- außerhalb'
            print('%-15s %-10s %10.4g   [%g, %g]%s' % (z[0], z[1], v, z[2], z[3], marke))
