"""Оценка габаритов кольцевого магнита Хальбаха из кубиков NdFeB.

Модель: каждый кубик заменён точечным диполем, взаимное размагничивание и
температура не учитываются. Годится для выбора габаритов, не для чертежей.

Запуск: python3 halbach_sizing.py  (нужен только numpy)
"""
import numpy as np

BORE = 0.180          # свободный диаметр внутри магнитной системы, м
BR = {"N42": 1.30, "N52": 1.44}
RNG = np.random.default_rng(1)


def ellipsoid(ax, ay, az, n=17):
    """Точки внутри эллипсоида с полными осями ax, ay, az (м)."""
    g = np.linspace(-1, 1, n)
    p = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    p = p[(p ** 2).sum(1) <= 1 + 1e-9]
    return p * np.array([ax, ay, az]) / 2


ROI = ellipsoid(0.10, 0.04, 0.08)    # кисть: ширина (вдоль B0), толщина, длина
DSV100 = ellipsoid(0.10, 0.10, 0.10)
DSV50 = ellipsoid(0.05, 0.05, 0.05)


def ring(a, layers, extra=0.0):
    """Положения и направления намагниченности кубиков одного кольца (z = 0)."""
    pos, ang = [], []
    r1 = BORE / 2 + 0.005 + a / np.sqrt(2) + extra   # 5 мм на стенку держателя
    for j in range(layers):
        r = r1 + j * (np.sqrt(2) * a + 0.002)
        num = int(2 * np.pi * r / (np.sqrt(2) * a + 0.0015))
        phi = 2 * np.pi * np.arange(num) / num
        pos.append(np.c_[r * np.cos(phi), r * np.sin(phi), np.zeros(num)])
        ang.append(2 * phi)
    return np.vstack(pos), np.hstack(ang)


def field(points, pos, mom):
    """B (Тл) в точках points; mom = Br*V*направление (Тл*м^3)."""
    b = np.zeros((len(points), 3))
    for i in range(0, len(pos), 256):
        d = points[:, None, :] - pos[None, i:i + 256, :]
        m = mom[i:i + 256]
        r2 = (d ** 2).sum(-1)
        md = (d * m[None]).sum(-1)
        b += ((3 * d * (md / r2)[..., None] - m[None]) / r2[..., None] ** 1.5).sum(1)
    return b / (4 * np.pi)


def moments(ang, a, br):
    return br * a ** 3 * np.c_[np.cos(ang), np.sin(ang), np.zeros(len(ang))]


def ppm(b):
    m = np.linalg.norm(b, axis=1)
    return (m.max() - m.min()) / m.mean() * 1e6


def ring_positions(nrings, a, gap=0.005):
    return (np.arange(nrings) - (nrings - 1) / 2) * (a + gap)


def design(a, layers, nrings, br, optimise):
    """Подбор радиальных отступов колец (симметрично) для минимума ppm в ROI."""
    z = ring_positions(nrings, a)
    half = z[z > -1e-9]
    offsets = np.arange(0, 0.0451, 0.003) if optimise else np.array([0.0])
    table = []
    for zi in half:
        row = []
        for off in offsets:
            p, ang = ring(a, layers, off)
            f = 0
            for s in ([0] if abs(zi) < 1e-9 else [-1, 1]):
                f = f + field(ROI, p + [0, 0, s * zi], moments(ang, a, br))
            row.append(f)
        table.append(row)
    best, best_val = None, np.inf
    for start in range(12 if optimise else 1):
        idx = RNG.integers(len(offsets), size=len(half)) if start else np.zeros(len(half), int)
        total = sum(table[i][k] for i, k in enumerate(idx))
        val, improved = ppm(total), True
        while improved:
            improved = False
            for i in range(len(half)):
                for k in range(len(offsets)):
                    trial = total - table[i][idx[i]] + table[i][k]
                    v = ppm(trial)
                    if v < val - 1e-6:
                        total, val, idx[i], improved = trial, v, k, True
        if val < best_val:
            best, best_val = idx.copy(), val
    pos, ang = [], []
    for i, zi in enumerate(half):
        p, t = ring(a, layers, offsets[best[i]])
        for s in ([0] if abs(zi) < 1e-9 else [-1, 1]):
            pos.append(p + [0, 0, s * zi])
            ang.append(t)
    return np.vstack(pos), np.hstack(ang), offsets[best], half


def summary(pos, ang, a, br):
    mom = moments(ang, a, br)
    b = field(ROI, pos, mom)
    r = np.hypot(pos[:, 0], pos[:, 1]).max() + a / np.sqrt(2)
    return dict(B=np.linalg.norm(b, axis=1).mean(), n=len(pos),
                mass=len(pos) * a ** 3 * 7500, od=2 * r,
                length=np.ptp(pos[:, 2]) + a, roi=ppm(b),
                d50=ppm(field(DSV50, pos, mom)), d100=ppm(field(DSV100, pos, mom)))


def tolerances(pos, ang, a, br, trials=20, shift=0.3e-3):
    """Разброс Br 1 % (СКО), угла 1 град, положения shift: ppm в ROI."""
    res = []
    for _ in range(trials):
        n = len(pos)
        v = np.c_[np.cos(ang), np.sin(ang), np.zeros(n)] + RNG.normal(0, np.radians(1), (n, 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        mom = br * a ** 3 * v * RNG.normal(1, 0.01, (n, 1))
        res.append(ppm(field(ROI, pos + RNG.normal(0, shift, (n, 3)), mom)))
    return np.median(res)


def exact(pos, ang, a, br, k=4):
    """Проверка дипольного приближения: каждый кубик разбит на k^3 диполей."""
    g = ((np.arange(k) + 0.5) / k - 0.5) * a
    sub = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    c, s, o = np.cos(ang), np.sin(ang), np.zeros_like(ang)
    rot = np.stack([np.c_[c, -s, o], np.c_[s, c, o], np.c_[o, o, o + 1]], 1)
    p = (pos[:, None, :] + np.einsum("nij,kj->nki", rot, sub)).reshape(-1, 3)
    b = field(ROI, p, np.repeat(moments(ang, a, br) / k ** 3, k ** 3, axis=0))
    return np.linalg.norm(b, axis=1).mean(), ppm(b)


def show(label, s):
    print(f"{label:28s} B={s['B']:.3f} Тл  N={s['n']:5d}  m={s['mass']:5.1f} кг  "
          f"OD={s['od']*1e3:3.0f}  L={s['length']*1e3:3.0f}  "
          f"ppm: ROI={s['roi']:6.0f} DSV50={s['d50']:6.0f} DSV100={s['d100']:6.0f}")


# (обозначение, свободный диаметр, марка, ребро кубика, слоёв, колец, подбор радиусов)
VARIANTS = [
    ("A", 0.180, "N42", 0.020, 3, 15, True),
    ("B", 0.180, "N52", 0.020, 3, 13, True),
    ("C", 0.150, "N52", 0.020, 3, 11, True),
    ("D", 0.180, "N42", 0.020, 2, 17, False),
]

if __name__ == "__main__":
    for name, bore, grade, a, layers, nrings, optimise in VARIANTS:
        BORE, RNG = bore, np.random.default_rng(1)
        br = BR[grade]
        pos, ang, off, _ = design(a, layers, nrings, br, optimise)
        show(f"{name}: D{bore*1e3:.0f} {grade} {a*1e3:.0f}x{layers} n={nrings}",
             summary(pos, ang, a, br))
        print("   отступы колец, мм (центр -> край):", np.round(off * 1e3).astype(int).tolist())
        print("   уточнённый расчёт: B=%.3f Тл, ROI=%.0f ppm" % exact(pos, ang, a, br))
        print("   с допусками (медиана): ROI=%.0f ppm" % tolerances(pos, ang, a, br))
