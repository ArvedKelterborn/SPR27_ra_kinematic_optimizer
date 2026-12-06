import numpy as np

WANK_MAX = 1.5    # Auswertebereich Wanken in Grad


def zielwerte():
    # Zielkorridore je Kennlinie und Kennzahl, Referenz ist die alte Achse (Begründung noch offen)
    # Kennzahlen aus dem quadratischen Fit y = c0 + c1*x + c2*x^2:
    # wert = c0 (Konstruktionslage), steigung = c1, kruemmung = c2
    # x ist beim Parallelhub der Radhub in mm, beim Wanken der Wankwinkel in Grad
    # min/max: Korridor, -inf/inf = Kennzahl zählt nicht
    # skala: Abweichung außerhalb des Korridors, die im Zielfehler als 1 zählt
    inf = np.inf
    return [
        # Kennlinie         Kennzahl      min      max     skala
        # Parallelhub
        ('sturz',           'wert',       -inf,    inf,    1),       # statischer Sturz in Grad
        ('sturz',           'steigung',   -0.045,  -0.037, 0.002),   # Grad/mm
        ('sturz',           'kruemmung',  -3e-4,   3e-4,   1e-4),    # Grad/mm²
        ('spur',            'wert',       -inf,    inf,    1),       # statische Vorspur in Grad
        ('spur',            'steigung',   -1.5e-3, 1.5e-3, 2e-4),    # Bump Steer in Grad/mm
        ('spur',            'kruemmung',  -1e-4,   1e-4,   3e-5),    # Grad/mm²
        ('spurweite',       'wert',       -inf,    inf,    1),       # halbe Spurweitenänderung, bei 0 immer 0
        ('spurweite',       'steigung',   -0.05,   0.12,   0.02),    # mm/mm
        ('spurweite',       'kruemmung',  -3e-3,   0,      1e-3),    # mm/mm²
        ('wankzentrum',     'wert',       65,      85,     5),       # Höhe über Fahrbahn in mm
        ('wankzentrum',     'steigung',   -1.6,    -1.3,   0.1),     # mm/mm
        ('wankzentrum',     'kruemmung',  -inf,    inf,    1),
        ('anti_squat',      'wert',       -10,     10,     5),       # Prozent
        ('anti_squat',      'steigung',   -inf,    inf,    1),
        ('anti_squat',      'kruemmung',  -inf,    inf,    1),
        ('anti_lift',       'wert',       0,       15,     5),       # Prozent
        ('anti_lift',       'steigung',   -inf,    inf,    1),
        ('anti_lift',       'kruemmung',  -inf,    inf,    1),
        ('uebersetzung',    'wert',       0.86,    0.91,   0.02),    # Federweg je Radhub
        ('uebersetzung',    'steigung',   0,       2e-3,   5e-4),    # Progression in 1/mm
        ('uebersetzung',    'kruemmung',  -inf,    inf,    1),
        # Wanken
        ('sturz_fahrbahn',  'wert',       -inf,    inf,    1),       # entspricht dem statischen Sturz
        ('sturz_fahrbahn',  'steigung',   0.55,    0.85,   0.05),    # Grad Sturz je Grad Wankwinkel
        ('sturz_fahrbahn',  'kruemmung',  -inf,    inf,    1),
        ('rollsteer',       'wert',       -inf,    inf,    1),       # bei 0 aus Symmetrie immer 0
        ('rollsteer',       'steigung',   -0.03,   0,      0.01),    # Grad je Grad, negativ = untersteuernd
        ('rollsteer',       'kruemmung',  -inf,    inf,    1),
        ('wankzentrum_y',   'wert',       -inf,    inf,    1),       # bei 0 aus Symmetrie immer 0
        ('wankzentrum_y',   'steigung',   -300,    300,    50),      # seitliche Wanderung in mm je Grad
        ('wankzentrum_y',   'kruemmung',  -inf,    inf,    1),
    ]


def kennlinien(sig):
    # Kennlinien der linken Radseite aus den Adams-Signalen eines Parallelhubs
    # Der Hub muss symmetrisch und gleichmäßig um 0 liegen, z. B. -30 bis 30 in 1-mm-Schritten
    # K[name] = (x, y), x ist der Radhub in mm bzw. beim Wanken der Wankwinkel in Grad
    s = np.array(sig['hub'])
    sturz = np.array(sig['sturz'])
    spur = np.array(sig['spur'])
    wz = np.array(sig['wz_z'])
    b = np.abs(np.array(sig['b']))    # halbe Spurweite = Abstand Wankzentrum zum linken Aufstandspunkt
    d = np.array(sig['daempfer'])
    n = len(s)
    k0 = n // 2
    i = np.arange(1, n - 1)           # ohne die beiden Randpunkte

    K = {}
    K['sturz'] = (s[i], sturz[i])
    K['spur'] = (s[i], spur[i])
    K['spurweite'] = (s[i], b[i] - b[k0])
    K['wankzentrum'] = (s[i], wz[i])
    K['anti_squat'] = (s[i], np.array(sig['anti_squat'])[i])
    K['anti_lift'] = (s[i], np.array(sig['anti_lift'])[i])
    K['uebersetzung'] = (s[i], -np.gradient(d, s)[i])

    # Wanken: linkes Rad federt um s ein, rechtes um s aus, rechte Seite = Spiegelbild der linken
    m = n - 1 - np.arange(n)          # Index des Gegenhubs
    phi = np.degrees(np.arctan((s - s[m]) / (b + b[m])))
    sturz_fb = sturz + phi
    lenk = (spur[m] - spur) / 2       # positiv = Achse lenkt nach links

    # Wankzentrum = Schnittpunkt der Kraftlinien in der Frontansicht (y nach links)
    # Jede Kraftlinie geht durch ihren Aufstandspunkt und das Wankzentrum des Parallelhubs
    wz_y = (s - s[m] + wz - wz[m]) / (wz / b + wz[m] / b[m])

    j = np.abs(phi) <= WANK_MAX
    K['sturz_fahrbahn'] = (phi[j], sturz_fb[j])
    K['rollsteer'] = (phi[j], lenk[j])
    K['wankzentrum_y'] = (phi[j], wz_y[j])
    return K


def kennzahlen(K, Z):
    # Ist-Werte in der Form der Zielwerte, c[i] gehört zur Zeile i in Z
    # polyfit liefert p = [c2, c1, c0]
    c = np.zeros(len(Z))
    for i, (name, zahl, _, _, _) in enumerate(Z):
        x, y = K[name]
        p = np.polyfit(x, y, 2)
        if zahl == 'wert':
            c[i] = p[2]
        elif zahl == 'steigung':
            c[i] = p[1]
        else:
            c[i] = p[0]
    return c


HUB_MAX = 25.0    # Bewertungsbereich der Zielkurven in mm, Mindestfederweg nach FS-Reglement


def zielkurven():
    # Zielkurve je Raderhebungskurve, Begründung im Kapitel Zielkurven der Dokumentation
    # Kennlinie, Zielfunktion über dem Radhub s in mm, Normierung sigma, relativ zur Konstruktionslage
    # sigma ist die Abweichung, die in jeder Kurve gleich viel wiegt (etwa 1 % Wirkung)
    # Anti-Werte halten die Seitenansicht der alten Achse, 1 Prozentpunkt = 1 % der Längslastverlagerung
    return [
        ('spur',        lambda s: 0.0 * s,     0.05, True),     # kein Bump Steer, Grad
        ('sturz',       lambda s: -0.047 * s,  0.3,  True),     # 50 % Wankkompensation, Grad
        ('wankzentrum', lambda s: 77.6 - 0.56 * s, 3.0, False),  # Höhe alte HA, Steigung VA, mm
        ('anti_squat',  lambda s: -7.31 + 0.0166 * s, 1.0, False),  # wie alte HA, Prozent
        ('anti_lift',   lambda s: 11.76 - 0.0061 * s, 1.0, False),  # wie alte HA, Prozent
    ]


def residuen(K, ZK):
    # Normierte Abweichung je Hubpunkt, jede Kurve geht mit ihrem mittleren Quadrat ein
    r = []
    for name, ziel, sigma, relativ in ZK:
        s, y = K[name]
        j = np.abs(s) <= HUB_MAX
        s, y = s[j], y[j]
        if relativ:
            y = y - np.interp(0.0, s, y)
        r.append((y - ziel(s)) / (sigma * np.sqrt(len(s))))
    return np.concatenate(r)
