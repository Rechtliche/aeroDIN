"""Независимый VLM интеграции (подковообразные вихри, Био–Савар) для эталона теории несущей поверхности.
Не связан с кодом physics и проверяющего. Проверки: пример Bertin & Cummings (AR 5, Λ 45°, 4 панели на полуразмах),
круглое крыло (Kinner, теория несущей поверхности), сходимость по сетке с экстраполяцией Ричардсона.
"""
import numpy as np, math

def seg_induced(P, A, B):
    """Скорость от отрезка A→B единичной циркуляции в точках P (N×3), A,B (M×3) -> N×M×3."""
    r1 = P[:, None, :] - A[None, :, :]
    r2 = P[:, None, :] - B[None, :, :]
    r0 = B - A
    c = np.cross(r1, r2)
    c2 = np.einsum('ijk,ijk->ij', c, c)
    n1 = np.linalg.norm(r1, axis=2); n2 = np.linalg.norm(r2, axis=2)
    dot = np.einsum('jk,ijk->ij', r0, r1 / n1[..., None] - r2 / n2[..., None])
    with np.errstate(divide='ignore', invalid='ignore'):
        f = np.where(c2 > 1e-14, dot / (4 * np.pi * c2), 0.0)
    return c * f[..., None]

def semi_inf(P, A, d):
    """Полубесконечный вихрь от A в направлении d (единичный), циркуляция 1, Γ по d."""
    r = P[:, None, :] - A[None, :, :]
    c = np.cross(d[None, None, :], r)   # d × r
    c2 = np.einsum('ijk,ijk->ij', c, c)
    nr = np.linalg.norm(r, axis=2)
    cos = np.einsum('k,ijk->ij', d, r) / nr
    with np.errstate(divide='ignore', invalid='ignore'):
        f = np.where(c2 > 1e-14, (1 + cos) / (4 * np.pi * c2) * 1.0, 0.0)
    # |v| = (1+cosθ)/(4π h), h = |d×r|; направление d×r/|d×r|  => v = (d×r)(1+cos)/(4π h²)
    return c * f[..., None]

def vlm(chord_fn, xqc_fn, b, nc, ns, uniform=False):
    """Плоское крыло размаха b; chord_fn(y), xqc_fn(y) — x линии 1/4 хорд. Γ из условия непротекания, α = 1 рад малое."""
    th = np.linspace(0, np.pi, ns + 1)
    ye = np.linspace(-b / 2, b / 2, ns + 1) if uniform else -b / 2 * np.cos(th)
    ex = np.array([1.0, 0, 0])
    A, B, CP, dy = [], [], [], []
    for j in range(ns):
        y0, y1 = ye[j], ye[j + 1]
        ym = 0.5 * (y0 + y1)
        for i in range(nc):
            def xle(y): return xqc_fn(y) - 0.25 * chord_fn(y)
            f_b = (i + 0.25) / nc; f_c = (i + 0.75) / nc
            A.append([xle(y0) + f_b * chord_fn(y0), y0, 0.0])
            B.append([xle(y1) + f_b * chord_fn(y1), y1, 0.0])
            CP.append([xle(ym) + f_c * chord_fn(ym), ym, 0.0])
            dy.append(y1 - y0)
    A = np.array(A); B = np.array(B); CP = np.array(CP); dy = np.array(dy)
    # подкова: A←∞ (полубесконечный от A по +x с обратным знаком), A→B, B→∞
    v = seg_induced(CP, A, B) + semi_inf(CP, B, ex) - semi_inf(CP, A, ex)
    Aij = v[:, :, 2]
    rhs = -np.ones(len(CP)) * 1.0  # V∞·sinα ≈ α·1, нормаль z: w_ind + α = 0
    G = np.linalg.solve(Aij, rhs)
    S = np.trapezoid([chord_fn(y) for y in np.linspace(-b/2, b/2, 200001)], np.linspace(-b/2, b/2, 200001))
    CL = 2 * np.sum(G * dy) / S
    return CL, S
