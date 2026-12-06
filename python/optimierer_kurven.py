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

DB_DATEI = os.path.join(ARBEIT, 'opt_db_kurven.json')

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
    'lca_front':    (-40, 40, -30, 30),
    'lca_rear':     (-40, 40, -30, 30),
    'uca_front':    (-40, 40, -30, 30),
    'uca_rear':     (-40, 40, -30, 30),
    'tierod_inner': (-40, 40, -30, 30),
}

STOER = 2.0          # Störung für die Sensitivitäten in mm
RASTER = 0.1         # Rundung der Punktlagen in mm
SCHRITT_MAX = 5.0    # größte Verschiebung eines Freiheitsgrads je Schritt in mm
DAEMPFUNG = 1e-3     # Dämpfung im Gauß-Newton-Schritt, relativ zur größten Diagonale
REL_MIN = 0.01       # unter diesem relativen Gewinn wird neu linearisiert bzw. beendet
IT_MAX = 30

NAMEN = list(INNEN)
Z = zielwerte()       # nur noch zur Kontrolle im Bericht
ZK = zielkurven()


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


def fehler(r):
    # Summe der mittleren quadratischen Abweichungen aller Kurven in Vielfachen von sigma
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
            return np.array(e['r'])
    name = 'kurv_%s_%04d' % (START, len(db) + 1)
    K = kennlinien(adams_lauf(punkte(d), name))
    r = residuen(K, ZK)
    db.append({'name': name, 'd': d.tolist(), 'r': r.tolist(), 'c': kennzahlen(K, Z).tolist()})
    json.dump(db, open(DB_DATEI, 'w'), indent=1)
    print('%s  f = %.4g' % (name, fehler(r)))
    return r


def jacobi(d, r, db):
    # Ein Störlauf je Freiheitsgrad, am oberen Rand wird nach unten gestört
    J = np.zeros((len(r), len(d)))
    for j in range(len(d)):
        h = STOER if d[j] + STOER <= OBEN[j] else -STOER
        dj = d.copy()
        dj[j] += h
        J[:, j] = (bewerten(dj, db) - r) / h
    return J


def schritt(r, J):
    # Gedämpfter Gauß-Newton-Schritt auf alle Residuen
    H = J.T @ J
    return -np.linalg.solve(H + DAEMPFUNG * np.max(np.diag(H)) * np.eye(J.shape[1]), J.T @ r)


def optimieren():
    db = laden()
    for k, p in AUSSEN.items():
        hardpoint_setzen(k, p)
    # Start an der besten bisher gerechneten Lage
    d = np.array(db[int(np.argmin([fehler(np.array(e['r'])) for e in db]))]['d']) if db else np.zeros(2 * len(NAMEN))
    r = bewerten(d, db)
    f = fehler(r)
    J = jacobi(d, r, db)
    frisch = True
    smax = SCHRITT_MAX
    for it in range(IT_MAX):
        dd = schritt(r, J)
        dd = dd * min(1.0, smax / np.max(np.abs(dd)))
        d_neu = np.round(np.clip(d + dd, UNTEN, OBEN) / RASTER) * RASTER
        dx = d_neu - d
        if np.max(np.abs(dx)) < RASTER / 2:
            if frisch:
                break
            J = jacobi(d, r, db)
            frisch = True
            smax = SCHRITT_MAX
            continue
        r_neu = bewerten(d_neu, db)
        f_neu = fehler(r_neu)
        J = J + np.outer(r_neu - r - J @ dx, dx) / (dx @ dx)
        print('Schritt %d: f %.4g -> %.4g, größte Verschiebung %.1f mm' % (it + 1, f, f_neu, np.max(np.abs(dx))))
        if f_neu < f:
            gewinn = (f - f_neu) / f
            d, r, f = d_neu, r_neu, f_neu
            smax = SCHRITT_MAX
            if gewinn < REL_MIN:
                if frisch:
                    break
                J = jacobi(d, r, db)
                frisch = True
            else:
                frisch = False
        else:
            smax = np.max(np.abs(dx)) / 2
            if smax < RASTER:
                if frisch:
                    break
                J = jacobi(d, r, db)
                frisch = True
                smax = SCHRITT_MAX
    for k, p in punkte(d).items():
        hardpoint_setzen(k, p)
    return d, r, f


def bericht(d):
    e = [e for e in laden() if np.allclose(e['d'], d, atol=RASTER / 10)][0]
    for k, p in punkte(d).items():
        print('%-13s %9.2f %9.2f %9.2f' % ((k,) + tuple(p)))
    r = np.array(e['r'])
    n = len(r) // len(ZK)
    for i, z in enumerate(ZK):
        print('%-15s RMS-Abweichung %.2f sigma' % (z[0], np.sqrt(np.sum(r[i * n:(i + 1) * n] ** 2))))
    for z, v in zip(Z, e['c']):
        if np.isfinite(z[2]) or np.isfinite(z[3]):
            print('%-15s %-10s %10.4g' % (z[0], z[1], v))


def exportieren(d, datei):
    # Kurven der Lage d noch einmal rechnen und für MATLAB als CSV speichern
    sig = adams_lauf(punkte(d), 'kurv_export_%s' % time.strftime('%m%d_%H%M%S'))
    np.savetxt(os.path.join(ARBEIT, datei), np.column_stack([sig[k] for k in ['hub', 'sturz', 'spur', 'wz_z']]),
               delimiter=',', header='hub,sturz,spur,wz_z', comments='')
