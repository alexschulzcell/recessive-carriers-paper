"""Human silhouette (drawn for this paper, no external template): control points of the right half, smoothed and mirrored.
Units: body height = 100, x = 0 midline, y = 0 top of the head, increasing downwards."""
import numpy as np
from matplotlib.path import Path as MP
PARTS = [  # split at the corners (armpit, crotch) so that they stay sharp
 [(0, 0), (1.9, .38), (3.75, 1.75), (4.8, 4.5), (4.75, 7.4), (4.1, 9.7), (3.0, 11.7), (2.75, 13.2), (2.95, 14.9), (4.6, 16.4), (7.6, 17.4), (10.4, 18.2), (12.3, 19.9), (13.2, 22.8),
  (13.6, 26.5), (14.1, 30.5), (14.7, 34.5), (15.6, 38.5), (16.7, 43), (17.5, 47), (18.0, 49.6), (18.9, 51.8), (19.5, 54.4), (19.5, 57), (18.8, 59.2), (17.8, 59.5), (17.1, 57.6), (16.5, 55.2),
  (15.9, 53.2), (15.6, 50.8), (15.3, 48.5), (14.2, 44.5), (12.9, 40.5), (11.8, 36.8), (11.0, 33), (10.3, 29), (9.7, 25.6)],
 [(9.7, 25.6), (9.35, 29), (8.7, 33), (8.1, 37), (8.2, 40.5), (9.0, 44.5), (9.75, 48.8), (10.0, 53), (9.75, 58), (9.1, 63.5), (8.3, 68.5), (7.8, 72.5), (7.95, 76.5), (8.05, 80.5), (7.4, 85.5), (6.4, 90.5),
  (5.95, 93.6), (6.5, 96), (7.7, 98), (7.6, 99.4), (5.9, 99.9), (4.1, 99.5), (3.3, 97.4), (3.2, 94.2), (3.25, 90.5), (2.75, 85.5), (2.25, 80.5), (2.45, 76), (2.7, 72), (2.2, 66.5), (1.35, 59.5), (.55, 53.8), (0, 52.4)]]
def _smooth(P, n=24):
    P = np.array(P, float); Q = np.vstack([2 * P[0] - P[1], P, 2 * P[-1] - P[-2]]); o = []
    if P[0][0] == 0 and P[0][1] == 0: Q[0] = (-P[1][0], P[1][1])          # horizontal at the top of the head
    if P[-1][0] == 0: Q[-1] = (-P[-2][0], P[-2][1])                        # round crotch
    for k in range(len(P) - 1):                                            # centripetal Catmull-Rom spline
        p0, p1, p2, p3 = Q[k:k + 4]; d = lambda a, b: max(np.linalg.norm(b - a) ** .5, 1e-6)
        t0 = 0; t1 = t0 + d(p0, p1); t2 = t1 + d(p1, p2); t3 = t2 + d(p2, p3); t = np.linspace(t1, t2, n, endpoint=False)[:, None]
        a1 = (t1 - t) / (t1 - t0) * p0 + (t - t0) / (t1 - t0) * p1; a2 = (t2 - t) / (t2 - t1) * p1 + (t - t1) / (t2 - t1) * p2; a3 = (t3 - t) / (t3 - t2) * p2 + (t - t2) / (t3 - t2) * p3
        b1 = (t2 - t) / (t2 - t0) * a1 + (t - t0) / (t2 - t0) * a2; b2 = (t3 - t) / (t3 - t1) * a2 + (t - t1) / (t3 - t1) * a3
        o.append((t2 - t) / (t2 - t1) * b1 + (t - t1) / (t2 - t1) * b2)
    return np.vstack(o + [P[-1:]])
def body(cx=0, y0=0, s=1.0):
    r = np.vstack([_smooth(T) for T in PARTS]); v = np.vstack([r, (r * [-1, 1])[::-1]]); return MP(np.vstack([v, v[:1]]) * s + [cx, y0], closed=True)
# positions of the organ systems (body units); blood, immune system and metabolism are symbolic
POSITION = {"nervous": (0, 5.2), "lung": (5.2, 22.5), "circulatory": (1.6, 27.5), "immune": (5.3, 32.3), "kidney": (6.0, 40), "skeletal": (5.2, 68), "muscle": (-12.2, 27), "liver": (-4.1, 33.2),
        "glucose": (-.2, 37.6), "lipids": (-3.1, 45.6), "blood": (-5.4, 62)}
def person(ax, cx, y0, h, fc, **k):
    from matplotlib.patches import PathPatch
    q = PathPatch(body(cx, y0, h / 100), fc=fc, ec="none", **k); ax.add_patch(q); return q
