"""Leave-one-out check. Rows were transcribed by eye from the published forest plots.
For each pooled result: (1) reproduce the published estimate with all trials, (2) drop the retracted trial(s) and pool again
with the same model. A result only counts if step 1 matches the published numbers."""
import math, json, sys
Z = 1.959964
def tq(p, df):  # two-sided 97.5% t quantile by bisection
    def cdf(t):
        n = 4000; h = t / n; c = math.gamma((df + 1) / 2) / (math.sqrt(df * math.pi) * math.gamma(df / 2)) if df < 300 else 1 / math.sqrt(2 * math.pi)
        f = lambda x: c * (1 + x * x / df) ** (-(df + 1) / 2)
        return .5 + h / 3 * (f(0) + f(t) + 4 * sum(f((2 * i + 1) * h) for i in range(n // 2)) + 2 * sum(f(2 * i * h) for i in range(1, n // 2)))
    a, b = 0, 60
    for _ in range(60):
        m = (a + b) / 2
        if cdf(m) < p: a = m
        else: b = m
    return a
def fixed(y, v):
    w = [1 / x for x in v]; s = sum(w); return sum(a * b for a, b in zip(w, y)) / s, math.sqrt(1 / s)
def dl(y, v):
    if len(y) < 2: return 0.0
    m, _ = fixed(y, v); w = [1 / x for x in v]; Q = sum(a * (b - m) ** 2 for a, b in zip(w, y)); c = sum(w) - sum(a * a for a in w) / sum(w); return max(0, (Q - (len(y) - 1)) / c)
def reml(y, v):
    if len(y) < 2: return 0.0
    def ll(t):
        w = [1 / (x + t) for x in v]; s = sum(w); m = sum(a * b for a, b in zip(w, y)) / s
        return -.5 * (sum(math.log(x + t) for x in v) + math.log(s) + sum(a * (b - m) ** 2 for a, b in zip(w, y)))
    hi = max(1e-9, 20 * (max(y) - min(y)) ** 2 + max(v)); grid = [0] + [hi * 10 ** (-9 + 9 * i / 400) for i in range(401)]
    k = max(range(len(grid)), key=lambda i: ll(grid[i])); a, b = grid[max(0, k - 1)], grid[min(len(grid) - 1, k + 1)]
    for _ in range(200):
        c, d = a + (b - a) * .382, a + (b - a) * .618
        if ll(c) > ll(d): b = d
        else: a = c
    t = (a + b) / 2; return t if ll(t) > ll(0) else 0.0
def pool(rows, model):
    y = [r[1] for r in rows]; v = [r[2] for r in rows]; k = len(y)
    if model == 'FE': m, s = fixed(y, v); t2 = 0
    else:
        t2 = dl(y, v) if model == 'DL' else reml(y, v); m, s = fixed(y, [x + t2 for x in v])
    q = Z
    if model == 'REML-HK' and k > 1:
        w = [1 / (x + t2) for x in v]; s = math.sqrt(sum(a * (b - m) ** 2 for a, b in zip(w, y)) / ((k - 1) * sum(w))); q = tq(.975, k - 1)
    return m, m - q * s, m + q * s, t2, k
def md(n, m1, s1, n1, m2, s2, n2): return (n, m1 - m2, s1 * s1 / n1 + s2 * s2 / n2)
def smd(n, m1, s1, n1, m2, s2, n2):
    N = n1 + n2; sp = math.sqrt(((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / (N - 2)); g = (m1 - m2) / sp * (1 - 3 / (4 * N - 9)); return (n, g, N / (n1 * n2) + g * g / (2 * (N - 3.94)))
def ci(n, e, lo, hi): return (n, e, ((hi - lo) / (2 * Z)) ** 2)
def rr(n, a, n1, c, n2):
    if a == 0 or c == 0: a += .5; c += .5; n1 += 1; n2 += 1
    return (n, math.log((a / n1) / (c / n2)), 1 / a - 1 / n1 + 1 / c - 1 / n2)
def mhrr(rows):  # Mantel-Haenszel fixed RR; rows = (name, a, n1, c, n2)
    R = sum(a * n2 / (n1 + n2) for _, a, n1, c, n2 in rows); S = sum(c * n1 / (n1 + n2) for _, a, n1, c, n2 in rows)
    P = sum((n1 * n2 * (a + c) - a * c * (n1 + n2)) / (n1 + n2) ** 2 for _, a, n1, c, n2 in rows); s = math.sqrt(P / (R * S)); l = math.log(R / S); return math.exp(l), math.exp(l - Z * s), math.exp(l + Z * s), 0, len(rows)
A = []
def add(paper, trial, outcome, unit, model, rows, drop, pub, log=False): A.append((paper, trial, outcome, unit, model, rows, drop, pub, log))
# ---- PMC13475417 omega-3 in diabetes
P = 'PMC13475417'; T = 'Samimi 2015'
add(P, T, 'Fasting insulin', 'MD, uIU/mL', 'FE', [md('Jamilian 2017', -.4, 6.3, 35, 2.6, 6.5, 35), md('Samimi', -1.5, 7.5, 28, 3.5, 8.5, 28)], ['Samimi'], (-3.68, -6.12, -1.24))
add(P, T, 'HOMA-IR', 'MD', 'DL', [md('Huang 2021', -.2, .1, 80, .3, .1, 70), md('Jamilian 2017', -.2, 1.18, 35, .7, 1.18, 35), md('Samimi', .4, 2.1, 28, 1.1, 2.4, 28)], ['Samimi'], (-.52, -.64, -.40))
add(P, T, 'Triglycerides', 'MD, mg/dL', 'DL', [md('Huang', -44.3, 17.71, 80, 35, 8.9, 70), md('Jamilian', 3.6, 29.9, 35, 20.1, 29.6, 35), md('Mozaffarian a', -26, 32.3, 372, -15.1, 25.2, 148), md('Samimi', 11.1, 7.7, 28, 5.6, 5.7, 28), md('Holman', -25.7, 36.1, 371, -17.7, 32.9, 361), md('Mozaffarian b', -33.5, 26.4, 372, -20.8, 34.5, 148)], ['Samimi'], (-20.34, -49.33, 8.64))
add(P, T, 'Fasting glucose', 'MD, mg/dL', 'DL', [md('Jamilian', 24, 2.5, 35, 1, 11.4, 35), md('Samimi', 1, 2.1, 28, 5.5, 2.1, 28), md('Thota', -.5, 1.3, 17, -.6, 1.3, 16)], ['Samimi'], (5.78, -1.94, 13.50))
# ---- PMC13221027 probiotics / berberine in T2DM
P = 'PMC13221027'; T = 'Raygan 2019 (probiotic + selenium)'
fpg = [('Perraudeau', 21, -.17, .622, 16, .16, .6), ('Palacios', 30, -.2, .6, 30, .1, .7), ('Kanazawa', 42, .34, 2.24, 44, .14, 1.48), ('Zikou', 46, -1.39, 1.08, 45, -.28, .96), ('Gomez Perez', 7, -.53, 1.52, 7, 1.28, 2.42), ('Peng', 103, -.97, .263, 110, -.9, .222), ('Zhang 2025', 40, -1.4, 1.31, 40, -.63, 1.49), ('Sahin', 66, -2, 3.7, 66, .11, 1.93), ('Hata', 28, -.11, 1.4, 25, .11, 1.2), ('Mirjalili', 36, -1.09, 1.62, 36, -.23, 1.34), ('Cuthill', 21, 5.25, .47, 18, 5.23, 9.54), ('Savytska', 24, -1.63, 2.45, 24, -.41, 2.7), ('Jiang', 42, -2.87, 4.26, 34, -1.05, 4.93), ('Su', 8, .3, 2.99, 5, -2.9, 4.06), ('Ming', 49, -.42, .45, 99, .13, .33), ('Horvath', 12, .61, 1.94, 14, -.61, 1.64), ('Kobyliak', 22, -.78, .78, 22, -.06, .63), ('Firouzi a', 48, -.1, 1.5, 53, .3, 2.1), ('Firouzi b', 48, -.3, 1.7, 53, .1, 2.2), ('Khalili', 20, -1.58, 1.4, 20, .07, .55), ('Hsieh', 22, -.02, 1.77, 22, -.58, 2.94), ('Sato a', 34, 7.32, 1.34, 34, 7.23, 1.67), ('Sato b', 34, 7.39, 1.2, 34, 7.62, 1.76), ('Asemi', 51, -.09, 2.43, 51, .2, 1.95), ('Mobini', 14, -1.6, 5.08, 15, 0, 4.76), ('Feizollahzadeh', 20, -.06, 1.19, 20, -.06, 1.16), ('Raygan 2018', 30, -.35, 1.47, 30, -.14, .99), ('Mademspudi', 40, -1.18, 3.07, 40, -.16, 3.71), ('Raygan 2019', 27, -.7, 3.45, 27, -.11, 3.44), ('Chang', 41, -2.6, 4.1, 39, -.7, 4.39), ('Sabico', 31, -4.85, 2.21, 30, .9, 1.77), ('Mafi', 30, -1.3, 2.2, 30, .07, 1.8)]
add(P, T, 'Fasting glucose', 'MD, mmol/L', 'REML-HK', [md(n, a, b, n1, c, d, n2) for n, n1, a, b, n2, c, d in fpg], ['Raygan 2019'], (-.73, -1.18, -.29))
# ---- PMC13123621 TMD drugs
P = 'PMC13123621'; T = 'Mosleh 2024'
pain = [('Mosleh2 2024', -3.62, -4.23, -3.01), ('Pereira', -3.30, -4.04, -2.55), ('Bilici1', -2.84, -3.59, -2.10), ('Batabyal', -1.42, -2.00, -.84), ('Dalewski1', 1.02, .56, 1.48), ('Martins2', -.88, -1.47, -.29), ('Venepally', -.83, -1.37, -.29), ('Bechir2', -.83, -1.29, -.37), ('Dalewski2', -.83, -1.29, -.38), ('Tchivileva', -.74, -1.03, -.45), ('Tepecik1', -.69, -1.22, -.16), ('Ferreira', .63, .18, 1.09), ('Bechir1', -.59, -1.04, -.13), ('Martins1', -.47, -1.05, .11), ('Chandra', -.46, -.98, .07), ('Gibaly', -.36, -.90, .17), ('Tepecik2', -.36, -.89, .17), ('Bilici2', .35, -.27, .96), ('Dordevic1', -.34, -1.00, .32), ('Dordevic2', -.29, -1.12, .53), ('Isacsson', -.25, -.78, .29), ('Yapici1', -.19, -.73, .36), ('Yapici2', .13, -.41, .68), ('Mosleh 2021', -.05, -.73, .64), ('Yapici3', -.01, -.55, .53)]
add(P, T, 'Pain', 'SMD', 'REML', [ci(*r) for r in pain], ['Mosleh2 2024'], (-.68, -1.09, -.26))
mio = [('Bechir2', 1.63, 1.26, 1.99), ('Batabyal', 1.49, .99, 1.98), ('Pereira', 1.34, .82, 1.87), ('Mosleh2 2024', 1.13, .72, 1.55), ('Bechir1', 1.04, .68, 1.40), ('Gibaly', .99, .54, 1.44), ('Martins1', .43, -.06, .92), ('Chandra', .35, -.08, .78), ('Martins2', .35, -.14, .84), ('Yapici3', -.23, -.68, .22), ('Mosleh 2021', -.21, -.80, .38), ('Tepecik2', -.12, -.55, .32), ('Yapici2', -.11, -.57, .34), ('Tepecik1', .11, -.33, .55), ('Tchivileva', -.02, -.30, .26), ('Yapici1', .01, -.44, .46)]
add(P, T, 'Mouth opening', 'SMD', 'REML', [ci(*r) for r in mio], ['Mosleh2 2024'], (.51, .20, .82))
# ---- PMC13613764 tranexamic acid
P = 'PMC13613764'; T = 'Abbas 2019 (tranexamic acid)'; D = ['Abbas']
bl = [('Wongjariyakul', 25, 495.8, 294.6, 25, 925.6, 448.9), ('Ortuanya', 100, 442.94, 200.97, 100, 801.28, 258.68), ('Neumann', 106, 400.87, 200.94, 106, 597.93, 353.66), ('Shojaei', 23, 634.78, 269.02, 23, 1956.52, 674.75), ('Chaiyakarn', 30, 349.5, 285.4, 30, 619, 401.2), ('Hany', 21, 442.19, 244.46, 21, 744.38, 267.05), ('Bharati', 50, 661, 354, 50, 1111, 645), ('Shalaby', 80, 583.23, 379.62, 80, 896.81, 519.6), ('Abbas', 31, 1151.6, 246.38, 31, 1800, 980), ('Ifunanya', 84, 450, 125, 84, 820, 118), ('Shady', 40, 660, 432, 40, 1110, 638), ('Sujata', 31, 432, 379, 29, 819, 689)]
M = lambda rows: [md(n, a, b, n1, c, d, n2) for n, n1, a, b, n2, c, d in rows]
add(P, T, 'Blood loss', 'MD, mL', 'REML', M(bl), D, (-435.44, -581.86, -289.01))
hb = [('Wongjariyakul', 25, -1.1, 7, 25, -6.9, 9.6), ('Ortuanya', 100, -.85, .95, 100, -1.48, .87), ('Neumann', 106, -1.04, .86, 106, -1.61, 1.07), ('Hany', 21, -.69, 1.05, 21, -.91, .84), ('Bharati', 50, -.87, .95, 50, -1.27, .89), ('Shalaby', 80, -.8, 1.05, 80, -1.8, 1.3), ('Abbas', 31, -1.51, .7, 31, -1.78, .8), ('Ifunanya', 84, -.1, 1.4, 84, -4.2, 1.3), ('Shady', 40, -.85, 1.03, 40, -1.26, .99), ('Sujata', 31, -1.1, 14, 29, -2.3, 1.3)]
add(P, T, 'Haemoglobin change', 'MD, g/dL', 'REML', M(hb), D, (1.09, .20, 1.99))
tr = [('Wongjariyakul', 0, 25, 2, 25), ('Ortuanya', 8, 100, 26, 100), ('Bharati', 9, 50, 34, 50), ('Shalaby', 1, 80, 5, 80), ('Abbas', 4, 31, 17, 31), ('Ifunanya', 5, 84, 12, 84), ('Shady', 7, 40, 27, 40), ('Sujata', 1, 31, 4, 29)]
add(P, T, 'Need for transfusion', 'RR', 'REML', [rr(*r) for r in tr], D, (.28, .20, .39), True)
ut = [('Wongjariyakul', 2, 25, 7, 25), ('Ortuanya', 39, 100, 68, 100), ('Neumann', 6, 106, 93, 106), ('Chaiyakarn', 21, 28, 27, 30), ('Bharati', 9, 50, 34, 50), ('Shalaby', 11, 80, 37, 80), ('Abbas', 1, 31, 9, 31), ('Ifunanya', 6, 84, 28, 84), ('Shady', 7, 40, 27, 40), ('Sujata', 7, 31, 25, 29)]
add(P, T, 'Need for uterotonics', 'RR', 'REML', [rr(*r) for r in ut], D, (.28, .18, .46), True)
add(P, T, 'Hospital stay', 'MD, days', 'REML', M([('Wongjariyakul', 25, 3, .7, 25, 3.1, .7), ('Shojaei', 23, 3.13, .48, 23, 3.91, .84), ('Hany', 21, 7.62, .97, 21, 7.62, .97), ('Abbas', 31, 3.9, .9, 31, 4.9, 1.5)]), D, (-.46, -.93, .01))
add(P, T, 'Operation time', 'MD, minutes', 'REML', M([('Wongjariyakul', 25, 44.7, 12.9, 25, 61.5, 19.7), ('Ortuanya', 100, 56.66, 15.67, 100, 59.95, 17.14), ('Shojaei', 23, 69, 16.2, 23, 109.8, 37.2), ('Chaiyakarn', 30, 60, 23.4, 30, 64.02, 25.8), ('Bharati', 50, 48.07, 5.5, 50, 48.15, 5.89), ('Abbas', 31, 98.2, 9.8, 31, 101.9, 11.6), ('Shady', 40, 48.05, 5.49, 40, 48.13, 5.88)]), D, (-8.20, -17.15, .74))
# ---- PMC12895708 melatonin, glycaemia
P = 'PMC12895708'; T = 'Raygan 2019 (melatonin)'; D = ['Raygan']
ins = [('Gonciarz', -6.97, -10.59, -3.35), ('Modabbernia', 5, -2.61, 12.61), ("D'Anna", .7, -2.8, 4.2), ('Raygan', -2.9, -5, -.8), ('Ghaderi', -2.8, -4.3, -1.3), ('Shabani', -1.6, -2.39, -.81), ('Farrokhian', 2.67, -.55, 5.89), ('Daneshvar', -1.9, -3.19, -.61), ('Abood', -1.69, -2.65, -.73), ('Ostadmohammadi', -2, -3.57, -.43), ('Esalatmanesh', -.31, -1.39, .77), ('Satari', -2.4, -3.69, -1.11), ('Alizadeh i', -2.96, -10.9, 4.98), ('Alizadeh ii', 7.94, 1.26, 14.62), ('de Sousa', -4.2, -13.37, 4.97), ('Alamdari', 1.1, -27.19, 29.39)]
add(P, T, 'Insulin', 'MD, uIU/mL', 'DL', [ci(*r) for r in ins], D, (-1.58, -2.40, -.76))
hom = [('Gonciarz', -2.13, -3.3, -.96), ('Modabbernia', .99, -.85, 2.83), ('Amstrup', -.05, -.25, .15), ('Raygan', -1.01, -1.98, -.04), ('Ghaderi', -.6, -1.03, -.17), ('Shabani', -.4, -.61, -.19), ('Farrokhian', .66, -.54, 1.86), ('Daneshvar', -.5, -.89, -.11), ('Abood', -.27, -1.72, 1.18), ('Ostadmohammadi', -1.5, -2.19, -.81), ('Satari', -.7, -1.2, -.2), ('Alizadeh i', -.19, -1.75, 1.37), ('Alizadeh ii', -3.09, -4.41, -1.77), ('Kim', -.2, -.62, .22), ('de Sousa', -.8, -2.95, 1.35), ('Hannemann', .39, .2, .58)]
add(P, T, 'HOMA-IR', 'MD', 'DL', [ci(*r) for r in hom], D, (-.53, -.85, -.20))
fbs = [('Seabra', -2, -4.75, .75), ('Gonciarz', -3.03, -14.05, 7.99), ('Grieco', -8.65, -34.15, 16.85), ('Goyal', 3.4, -2.12, 8.92), ('Romo-Nava', -.3, -5.7, 5.1), ('Modabbernia', -6.3, -14.84, 2.24), ('Amstrup', .1, -4.19, 4.39), ('Raygan', -23.9, -44.92, -2.88), ('Agahi', -4.34, -6.99, -1.69), ('Ghaderi', -1.7, -7.16, 3.76), ('Shabani', -.8, -3.02, 1.42), ('Farrokhian', 2.5, -9.07, 14.07), ('Bahrami 2019', -.6, -9.03, 7.83), ('Bahrami 2020', -8.12, -17.75, 1.51), ('Daneshvar', -4.1, -8.78, .58), ('Abood', -3.6, -27.33, 20.13), ('Ostadmohammadi', -21.1, -38.91, -3.29), ('Bazyar 2021', -17.6, -35.13, -.07), ('Esalatmanesh', 2.06, -6.36, 10.48), ('Satari', -12.8, -23.01, -2.59), ('Alizadeh i', -1.5, -6.32, 3.32), ('Alizadeh ii', -1.19, -6.13, 3.75), ('Kim', -4, -10.86, 2.86), ('Lauritzen', .01, -7.9, 7.92), ('Bazyar 2022', -16.41, -46.35, 13.53), ('de Sousa', 3, -4.33, 10.33), ('Alamdari', -63.28, -89.11, -37.45)]
add(P, T, 'Fasting glucose', 'MD, mg/dL', 'DL', [ci(*r) for r in fbs], D, (-2.66, -4.53, -.80))
# ---- PMC12920485 probiotics in coronary heart disease
P = 'PMC12920485'; T = 'Raygan 2019 (probiotic + selenium)'; D = ['Raygan 2019']
X = lambda rows: [md(n, a, b, n1, c, d, n2) for n, a, b, n1, c, d, n2 in rows]
add(P, T, 'LDL cholesterol', 'MD, mg/dL', 'DL', X([('Liu', 67.61, 44.37, 24, 76.31, 35.76, 24), ('Moludi 2019', 68.7, 40.7, 22, 95.2, 47.9, 22), ('Moludi 2022', 70.05, 41.15, 24, 76.31, 35.76, 24), ('Raygan 2018', 68.1, 21.1, 30, 73, 24.1, 30), ('Raygan 2019', 79.7, 17.6, 27, 91.9, 50.5, 27), ('Sun 2022', 82.37, 7.35, 36, 101.32, 7.35, 24), ('Tajabadi', 70.7, 23, 30, 72.9, 23.5, 30)]), D, (-11.16, -18.82, -3.50))
add(P, T, 'HDL cholesterol', 'MD, mg/dL', 'FE', X([('Liu', 45.23, 9.12, 24, 41.81, 8.83, 24), ('Moludi 2019', 43, 4.7, 22, 44.2, 9.1, 22), ('Moludi 2022', 42.77, 4.84, 24, 41.81, 8.83, 24), ('Raygan 2018', 48.4, 7.4, 30, 42.8, 6.2, 30), ('Raygan 2019', 46.2, 9.4, 27, 47.3, 8.7, 27), ('Tajabadi', 47.7, 6.9, 30, 44.6, 5.9, 30)]), D, (2.24, .61, 3.87))
add(P, T, 'Total cholesterol', 'MD, mg/dL', 'FE', X([('Liu', 150.05, 94.19, 24, 180.36, 103.6, 24), ('Moludi 2019', 137.7, 42.6, 22, 169.3, 46.3, 22), ('Moludi 2022', 139.89, 42.84, 24, 180.36, 103.6, 24), ('Raygan 2018', 144.6, 27.2, 30, 146.3, 34, 30), ('Raygan 2019', 154.6, 24.3, 27, 174.9, 49.3, 27), ('Tajabadi', 149.1, 25.8, 30, 147.7, 32.5, 30)]), D, (-9.32, -18.01, -.63))
add(P, T, 'Fasting glucose', 'MD, mg/dL', 'FE', X([('Liu', 99.95, 30.26, 24, 125.91, 57.02, 24), ('Moludi 2019', 103.14, 13.7, 22, 99.35, 24.4, 22), ('Moludi 2022', 102, 14.4, 24, 125.91, 57.02, 24), ('Raygan 2018', 120.6, 38.7, 30, 138.2, 33.5, 30), ('Raygan 2019', 129.5, 45.5, 27, 132.6, 43.1, 27), ('Tajabadi', 129.7, 40.5, 30, 144.5, 72.3, 30)]), D, (-7.82, -15.60, -.04))
add(P, T, 'Insulin', 'MD, uIU/mL', 'FE', X([('Raygan 2018', 13.1, 5.2, 30, 14.7, 8.5, 30), ('Raygan 2019', 10.3, 2.7, 27, 12.7, 4.9, 27), ('Tajabadi', 15.5, 8, 30, 19.8, 10.2, 30)]), D, (-2.47, -4.16, -.78))
add(P, T, 'Triglycerides', 'MD, mg/dL', 'FE', X([('Liu', 123.8, 90.96, 24, 169.72, 97.3, 24), ('Moludi 2019', 154.8, 56.3, 22, 152, 55.1, 22), ('Moludi 2022', 154.86, 54.97, 24, 169.72, 97.3, 24), ('Raygan 2018', 140.2, 64.9, 30, 152.4, 66.9, 30), ('Raygan 2019', 143.7, 62.8, 27, 179.1, 67.9, 27), ('Tajabadi', 153.6, 64.7, 30, 150.7, 69.9, 30)]), D, (-13.45, -28.60, 1.70))
# ---- PMC13166584 intraosseous vs intravenous
P = 'PMC13166584'; T = 'Ko 2024 (VICTOR)'; D = ['Ko']
neuC = [('Baert', 24, 1568, 25, 1568), ('Benner', 163, 2171, 114, 822), ('Brebner', 20, 537, 98, 1575), ('Hamam', 51, 2597, 119, 2597), ('Kawano', 10, 660, 945, 12495), ('Lee', 6, 401, 40, 1602), ('Mody', 69, 2279, 82, 2279), ('Monaco', 23, 1208, 109, 2416), ('Zhang', 114, 5684, 208, 5684)]
neuR = [('Daya', 97, 657, 431, 2342), ('Ko', 63, 741, 73, 991), ('Nolan', 7, 1116, 67, 2515)]
add(P, T, 'Good neurological outcome, all studies', 'RR', 'DL', [rr(*r) for r in neuC + neuR], D, (.58, .45, .73), True)
add(P, T, 'Good neurological outcome, trials only', 'RR', 'DL', [rr(*r) for r in neuR], D, (.69, .39, 1.21), True)
rosC = [('Baert', 310, 1568, 397, 1568), ('Benner', 528, 2171, 267, 822), ('Brebner', 191, 537, 593, 1575), ('Clemency', 110, 552, 155, 788), ('Hamam', 475, 2597, 599, 2597), ('Kawano', 158, 660, 4783, 12495), ('Monaco', 422, 1208, 1065, 2416), ('Nguyen', 91, 342, 192, 453), ('Vadeyar', 5495, 18288, 19035, 43660), ('Zhang', 980, 5684, 1296, 5684)]
rosR = [('Ko', 80, 741, 89, 991), ('Nolan', 174, 1116, 616, 2515)]
add(P, T, 'Return of circulation, all studies', 'RR', 'DL', [rr(*r) for r in rosC + rosR], D, (.77, .71, .83), True)
add(P, T, 'Return of circulation, trials only', 'RR', 'DL', [rr(*r) for r in rosR], D, (.86, .46, 1.61), True)
add(P, T, 'Sustained return of circulation', 'RR', 'DL', [rr(*r) for r in [('Feinstein', 120, 275, 846, 1525), ('Lee', 74, 401, 333, 1602), ('Mody', 415, 2279, 514, 2279), ('Yang', 9, 22, 23, 90), ('Ko', 233, 741, 329, 991)]], D, (.87, .77, .97), True)
surC = [('Baert', 28, 1568, 38, 1568), ('Benner', 182, 2171, 118, 822), ('Brebner', 25, 537, 107, 1575), ('Feinstein', 41, 275, 348, 1525), ('Hamam', 84, 2597, 168, 2597), ('Kawano', 25, 660, 1287, 12495), ('Mody', 105, 2279, 135, 2279), ('Vadeyar', 654, 18288, 4592, 43660), ('Zhang', 194, 5684, 285, 5684)]
surR = [('Daya', 137, 657, 554, 2347), ('Ko', 79, 741, 102, 991), ('Nolan', 11, 1116, 96, 2515)]
add(P, T, 'Survival to discharge, all studies', 'RR', 'DL', [rr(*r) for r in surC + surR], D, (.59, .45, .78), True)
add(P, T, 'Survival to discharge, trials only', 'RR', 'DL', [rr(*r) for r in surR], D, (.69, .41, 1.14), True)
# ---- PMC12964580 sesame
P = 'PMC12964580'; T = 'Farajbakhsh 2019'; D = ['Farajbakhsh']
add(P, T, 'Systolic blood pressure', 'SMD', 'DL', [ci(*r) for r in [('Wu', -.101, -.584, .382), ('Miyawaki', -.853, -1.673, -.034), ('Wichitsranoi', -.787, -1.529, -.044), ('Helli', -.343, -.938, .252), ('Farajbakhsh', -.515, -1.096, .066), ('Vahedi', -.442, -.987, .103)]], D, (-.425, -.669, -.180))
add(P, T, 'Diastolic blood pressure', 'SMD', 'DL', [ci(*r) for r in [('Wu', .026, -.457, .508), ('Miyawaki', -.849, -1.668, -.030), ('Wichitsranoi', -.479, -1.205, .247), ('Helli', -.153, -.745, .438), ('Farajbakhsh', -.566, -1.150, .017), ('Vahedi', -.725, -1.281, -.169)]], D, (-.405, -.687, -.123))
# the images printed as figures 5 and 6 are swapped relative to their captions; the text gives -0.300 for fasting glucose
add(P, T, 'Fasting glucose', 'SMD', 'DL', [ci(*r) for r in [('Bahadoran', -.365, -1.028, .298), ('Shahi', -.182, -.775, .410), ('Aslam', -.632, -1.230, -.033), ('Farajbakhsh', .073, -.499, .645), ('Ghoreishi', -.405, -.916, .106)]], D, (-.300, -.560, -.040))
add(P, T, 'Total cholesterol', 'SMD', 'DL', [ci(*r) for r in [('Wu', .034, -.448, .517), ('Helli', -.122, -.713, .470), ('Farajbakhsh', -.293, -.868, .282), ('Ghoreishi', -1.631, -2.215, -1.047), ('Vahedi', -.423, -.968, .121)]], D, (-.480, -1.047, .088))
add(P, T, 'LDL cholesterol', 'SMD', 'DL', [ci(*r) for r in [('Wu', -.262, -.746, .223), ('Helli', .093, -.498, .684), ('Farajbakhsh', -.168, -.741, .405), ('Ghoreishi', -1.100, -1.643, -.557), ('Vahedi', -.432, -.977, .113)]], D, (-.380, -.766, .006))
# ---- PMC13038273 melatonin, inflammation
P = 'PMC13038273'; T = 'Raygan 2019 (melatonin)'; D = ['Raygan']
add(P, T, 'CRP', 'SMD', 'DL', [ci(*r) for r in [('Raygan', -2.18, -2.82, -1.53), ('Bazyar', -3.70, -4.71, -2.70), ('Ostadmohammadi', -2.12, -2.80, -1.43), ('Farrokhian', -.74, -1.23, -.26), ('Talari', -.17, -.87, .54)]], D, (-1.74, -2.79, -.69))
add(P, T, 'MDA', 'SMD', 'DL', [ci(*r) for r in [('Raygan', -2.08, -2.72, -1.44), ('Ostadmohammadi', -1.47, -2.09, -.85), ('Kari', -1.43, -2.50, -.36), ('Javid', -1.84, -2.55, -1.12), ('Satari', 0, -.56, .56)]], D, (-1.35, -2.17, -.53))
add(P, T, 'Total antioxidant capacity', 'SMD', 'DL', [ci(*r) for r in [('Raygan', .05, -.45, .56), ('Ostadmohammadi', 7.37, 5.82, 8.92), ('Javid', .82, .21, 1.44), ('Satari', 3.37, 2.45, 4.30)]], D, (2.79, .54, 5.04))
add(P, T, 'Glutathione', 'SMD', 'DL', [ci(*r) for r in [('Raygan', 2.15, 1.51, 2.80), ('Ostadmohammadi', .87, .31, 1.44), ('Satari', 2.64, 1.83, 3.45)]], D, (1.86, .80, 2.93))
# ---- PMC13350032 hesperidin
P = 'PMC13350032'; T = 'Yari 2020'; D = ['Yari 2020']
add(P, T, 'CRP', 'MD, mg/L', 'FE', [ci(*r) for r in [('Buscemi', -.9, -2.09, .29), ('Cheraghpour', -1.11, -2.93, .72), ('Homayouni', -.3, -.87, .27), ('Li', -.56, -1.5, .38), ('Morand', -.37, -.76, .02), ('Navajas', -.5, -3.81, 2.8), ('Notarnicola', 0, -1.81, 1.81), ('Ponce', -2.1, -4.42, .22), ('Ribeiro', -1, -3.77, 1.77), ('Rizza', -1.69, -3.86, .47), ('Simpson', .34, -.54, 1.21), ('Yari 2019', -1.33, -2.66, -.01), ('Yari 2020', -.42, -1.93, 1.09)]], D, (-.43, -.68, -.17))
tnf = [('Buscemi', -16.9, -52.61, 18.81), ('Cheraghpour', -6.35, -10.69, -2.01), ('Homayouni', -2.6, -4.94, -.26), ('Simpson', -.14, -.97, .70), ('Yari 2019', -3.15, -4.89, -1.41), ('Yari 2020', -4.36, -7.56, -1.16)]
add(P, T, 'TNF-alpha', 'MD, pg/mL', 'REML', [ci(*r) for r in tnf], D, (-2.84, -4.81, -.86))
# ---- PMC12894766 PRP (Mantel-Haenszel fixed), handled below. Roohaninasab has 5/5 events in one arm, so RevMan adds 0.5 to each cell
prp = [('Alam', 10, 19, 5, 19), ('Gawdat', 4, 10, 3, 10), ('Hui', 10, 13, 9, 13), ('Pincelli', 4, 18, 4, 18), ('Roohaninasab', 5.5, 6, 10.5, 16), ('Shin', 6, 11, 3, 11), ('Jian Feng', 22, 23, 18, 23)]
# ---- PMC13362101 shoulder
P = 'PMC13362101'; T = 'Akhtar 2020'
add(P, T, 'Pain (VAS), mobilisation + PT vs PT alone', 'MD', 'DL', [md(*r) for r in [('Gutierrez rest', 1.3, .8, 36, 1.2, .9, 36), ('Igrek rest', 3.3, .8, 15, 3, .5, 14), ('Menek rest', 5.2, 2.03, 15, 3.1, 1.36, 15), ('Gutierrez act', 3.2, 1.3, 36, 3, 1.5, 36), ('Igrek act', 6.1, .5, 15, 5.2, .6, 14), ('Menek act', 6.14, .32, 15, 3, .3, 15), ('Neelapala', 3.4, .7, 15, 1, 1.1, 16), ('Igrek night', 7.1, .5, 15, 5.2, .6, 14), ('Akhtar', 4.8, .4, 40, 1.8, .6, 40), ('Conroy', 3.6, 1.4, 7, .2, 2.1, 7), ('Kachingwe GH', 2.78, 2.43, 9, .63, 5.27, 8), ('Kachingwe MWM', 2.87, 1.66, 9, .63, 5.27, 8)]], ['Akhtar'], (1.72, .91, 2.53))
add(P, T, 'Pain (VAS), all-day subgroup', 'MD', 'DL', [md(*r) for r in [('Akhtar', 4.8, .4, 40, 1.8, .6, 40), ('Conroy', 3.6, 1.4, 7, .2, 2.1, 7), ('Kachingwe GH', 2.78, 2.43, 9, .63, 5.27, 8), ('Kachingwe MWM', 2.87, 1.66, 9, .63, 5.27, 8)]], ['Akhtar'], (3.00, 2.78, 3.22))
# ---- remaining outcomes in the same reviews that contain the retracted trial
P = 'PMC13475417'; T = 'Samimi 2015'; D = ['Samimi']
add(P, T, 'LDL cholesterol', 'MD, mg/dL', 'DL', [md(*r) for r in [('Chun', 4, 34, 44, -2, 32.5, 42), ('Huang', -42.5, 15.5, 80, 46.4, 11.6, 70), ('Jamilian', -.9, 24.4, 35, .6, 14.8, 35), ('Mozaffarian a', 8.1, 87.2, 372, 12.6, 120.7, 148), ('Pooya', 1.9, .7, 40, .9, .2, 41), ('Samimi', 10.1, 15.4, 28, 6.4, 25.9, 28), ('Thota', 3, 13.26, 17, -2.7, 7.56, 16), ('Holman', -28.6, 36, 371, -27.5, 31.7, 361), ('Mozaffarian b', 21.2, 87.1, 372, 14.9, 120.7, 148)]], D, (-8.38, -34.07, 17.31))
add(P, T, 'HDL cholesterol', 'MD, mg/dL', 'DL', [md(*r) for r in [('Chun', 40, 8, 44, 43, 7, 42), ('Holman', -28.6, 36, 371, -27.5, 31.7, 361), ('Jamilian', 59.1, 10.7, 35, 58.9, 12.4, 35), ('Mozaffarian a', 9.4, 38.4, 372, 8.8, 35.4, 148), ('Samimi', 10.1, 15.4, 28, 6.4, 25.9, 28), ('Thota', 6.3, 1.24, 17, .2, 1.53, 16), ('Huang', 12.6, 2.86, 80, 10.7, 31.3, 70), ('Mozaffarian b', 12.6, 38.4, 372, 10.7, 35.4, 148)]], D, (1.21, -2.55, 4.98))
add(P, T, 'Cholesterol ratio', 'SMD', 'DL', [smd(*r) for r in [('Jamilian', .9, .8, 35, -1.1, .8, 35), ('Samimi', 3.8, 6.5, 28, .6, 8.9, 28), ('Thota', 3.6, 7.2, 17, .9, 8.8, 16)]], D, (1.07, -.29, 2.43))
add(P, T, 'QUICKI', 'SMD', 'FE', [smd(*r) for r in [('Jamilian', .002, .018, 35, -.005, .018, 35), ('Samimi', -.01, .01, 38, -.008, .01, 28)]], D, (.10, -.24, .44))
T = 'Jamilian 2016 (retracted 2024)'; D = ['Jamilian 2015']
add(P, T, 'MDA', 'SMD', 'DL', [smd(*r) for r in [('Jamilian 2015', 3.1, .9, 27, 3.9, 2.2, 27), ('Jamilian 2017', -.1, .2, 30, .7, .2, 30)]], D, (-2.19, -5.60, 1.22))
add(P, T, 'Total antioxidant capacity', 'SMD', 'DL', [smd(*r) for r in [('Jamilian 2015', 12.7, 111.1, 27, 31.8, 109.7, 27), ('Jamilian 2017', 230.2, 30.3, 30, -75.2, 30.3, 30)]], D, (4.85, -5.07, 14.76))
add(P, T, 'Glutathione', 'SMD', 'DL', [smd(*r) for r in [('Jamilian 2015', -34.5, 15.52, 27, -24, 19.38, 27), ('Jamilian 2017', -2.5, 12.38, 30, -31.3, 14.49, 30)]], D, (.75, -1.89, 3.40))
add(P, T, 'Nitric oxide', 'SMD', 'DL', [smd(*r) for r in [('Jamilian 2015', 1.2, 3.6, 27, 7.5, 4.79, 27), ('Jamilian 2017', 5.5, 7.7, 30, -12, 2.8, 30)]], D, (.75, -3.61, 5.11))
P = 'PMC12920485'; T = 'Raygan 2019 (probiotic + selenium)'; D = ['Raygan 2019']
add(P, T, 'VLDL cholesterol', 'MD, mg/dL', 'FE', X([('Raygan 2018', 28.1, 13, 30, 30.5, 13.4, 30), ('Raygan 2019', 28.7, 12.6, 27, 35.8, 13.6, 27), ('Tajabadi', 30.7, 12.9, 30, 30.1, 14, 30)]), D, (-2.89, -6.83, 1.05))
add(P, T, 'HOMA-IR', 'MD', 'FE', X([('Raygan 2018', 4.4, 2.4, 30, 4.6, 3.2, 30), ('Raygan 2019', 3.6, 1.4, 27, 4.1, 1.9, 27), ('Tajabadi', 5.6, 3.4, 30, 6.1, 4.2, 30)]), D, (-.43, -1.13, .28))
add(P, T, 'QUICKI', 'MD', 'DL', X([('Raygan 2018', .31, .02, 30, .31, .02, 30), ('Raygan 2019', .32, .01, 27, .31, .01, 27), ('Tajabadi', .3, .02, 30, .3, .02, 30)]), D, (0, 0, .01))
add(P, T, 'Systolic blood pressure', 'MD, mmHg', 'FE', X([('Farrokhian', 137.9, 21.5, 30, 128.4, 17.8, 30), ('Liu', 114.48, 25.7, 24, 122.95, 15.09, 24), ('Moludi 2019', 120.7, 13.8, 22, 119.3, 14.84, 22), ('Moludi 2022', 120.23, 13.66, 24, 122.95, 15.09, 24), ('Raygan 2018', 123.2, 13.3, 30, 127, 15.1, 30), ('Raygan 2019', 132.4, 9.6, 27, 135.9, 7.6, 27)]), D, (-1.99, -4.97, 1.00))
add(P, T, 'Diastolic blood pressure', 'MD, mmHg', 'FE', X([('Farrokhian', 81.8, 8.7, 30, 82.1, 10.5, 30), ('Liu', 79.71, 13.76, 24, 83.41, 24.36, 24), ('Moludi 2019', 78.48, 7.6, 22, 77.7, 13.7, 22), ('Moludi 2022', 77.64, 8.42, 24, 83.41, 24.36, 24), ('Raygan 2018', 76.2, 8, 30, 78.2, 8.5, 30), ('Raygan 2019', 77.5, 6.8, 27, 78.5, 5.7, 27)]), D, (-1.23, -3.32, .86))
P = 'PMC12964580'; T = 'Farajbakhsh 2019'; D = ['Farajbakhsh']
add(P, T, 'Fasting insulin', 'SMD', 'DL', [ci(*r) for r in [('Bahadoran', .078, -.580, .735), ('Shahi', -.027, -.618, .564), ('Aslam', -.632, -1.230, -.033), ('Farajbakhsh', .092, -.480, .664)]], D, (-.125, -.463, .214))
add(P, T, 'HOMA-IR', 'SMD', 'DL', [ci(*r) for r in [('Bahadoran', -.159, -.817, .499), ('Shahi', .081, -.511, .672), ('Farajbakhsh', -.008, -.580, .564)]], D, (-.019, -.368, .329))
add(P, T, 'Triglycerides', 'SMD', 'DL', [ci(*r) for r in [('Wu', -.283, -.768, .202), ('Helli', -.089, -.680, .502), ('Farajbakhsh', .145, -.428, .717), ('Ghoreishi', -1.207, -1.757, -.657), ('Vahedi', -.212, -.752, .328)]], D, (-.333, -.777, .111))
add(P, T, 'HDL cholesterol', 'SMD', 'DL', [ci(*r) for r in [('Wu', -.074, -.557, .408), ('Helli', .857, .239, 1.474), ('Farajbakhsh', -.130, -.703, .442), ('Vahedi', .147, -.392, .686)]], D, (.178, -.236, .591))
add('PMC12894766', 'Roohaninasab 2024', 'Adverse reactions with PRP', 'RR', 'DL', [rr(*r) for r in [('Gawdat', 1, 10, 2, 10), ('Pincelli', 8, 18, 2, 18), ('Roohaninasab', 0, 5, 2, 15), ('Shin', 2, 11, 4, 11), ('Lin Li', 5, 50, 3, 50)]], ['Roohaninasab'], (1.21, .50, 2.92), True)
out = []; ex = math.exp
def rec(paper, trial, outcome, unit, model, full, wo, pub, null, weight):
    tol = lambda a, b: abs(a - b) <= max(.03 * max(abs(pub[2] - pub[1]), 1e-9), .0151)
    ok = all(tol(a, b) for a, b in zip(full[:3], pub)); sig = lambda r: r[1] > null or r[2] < null
    out.append(dict(paper=paper, trial=trial, outcome=outcome, unit=unit, model=model, published=pub, reproduced=[round(x, 3) for x in full[:3]], k=full[4], without=[round(x, 3) for x in wo[:3]], k_without=wo[4], weight=round(weight, 1), reproduced_ok=ok, sig_before=pub[1] > null or pub[2] < null, sig_after=sig(wo)))
for paper, trial, outcome, unit, model, rows, drop, pub, lg in A:
    assert all(d in [r[0] for r in rows] for d in drop), (paper, drop)
    f = pool(rows, model); w = pool([r for r in rows if r[0] not in drop], model); t2 = f[3]; W = {r[0]: 1 / (r[2] + t2) for r in rows}; share = 100 * sum(W[d] for d in drop) / sum(W.values())
    if lg: f = (ex(f[0]), ex(f[1]), ex(f[2]), f[3], f[4]); w = (ex(w[0]), ex(w[1]), ex(w[2]), w[3], w[4])
    rec(paper, trial, outcome, unit, model, f, w, pub, 1 if lg else 0, share)
f = mhrr(prp); w = mhrr([r for r in prp if r[0] != 'Roohaninasab']); wt = {r[0]: r[3] * r[2] / (r[2] + r[4]) for r in prp}
rec('PMC12894766', 'Roohaninasab 2024', 'Patient satisfaction with PRP', 'RR', 'MH-FE', f, w, (1.34, 1.07, 1.67), 1, 100 * wt['Roohaninasab'] / sum(wt.values()))
json.dump(out, open(sys.argv[1], 'w', encoding='utf-8'), indent=1)
if len(sys.argv) > 2:  # study-level rows, for plotting
    R = []
    for paper, trial, outcome, unit, model, rows, drop, pub, lg in A:
        t2 = pool(rows, model)[3]; W = [1 / (r[2] + t2) for r in rows]; g = ex if lg else (lambda x: x)
        R.append(dict(paper=paper, outcome=outcome, unit=unit, log=lg, rows=[dict(n=r[0], e=round(g(r[1]), 3), lo=round(g(r[1] - Z * math.sqrt(r[2])), 3), hi=round(g(r[1] + Z * math.sqrt(r[2])), 3), w=round(100 * w / sum(W), 1), x=r[0] in drop) for r, w in zip(rows, W)]))
    json.dump(R, open(sys.argv[2], 'w', encoding='utf-8'))
for r in out: print(r['paper'], '|', r['trial'], '|', r['outcome'], '|', r['model'], '| pub', r['published'], 'repro', r['reproduced'], 'OK' if r['reproduced_ok'] else 'MISMATCH', '| w%', r['weight'], '| k', r['k'], '->', r['k_without'], r['without'], '| CHANGES' if r['sig_before'] != r['sig_after'] else '')
