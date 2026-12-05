"""Side-by-side maps of two runs of ct_gantry_example.py's study, still and turning: the
temperature on the plane through the rotor's parts (the warmest cell of each column of the grid
across them), with the air's in-plane direction and speed as arrows.

    python3 ct_gantry_maps.py run-still/ run-60rpm/ out.png [hottest_c]

Each run folder is a finished run's output (its last flow_*.vtu and thermal.vtu; porous blocks,
such as the tube's cooler, are outlined dashed from its porous_zones.json, whose cell indices
are the map's on the study's 40-cell grid). hottest_c
caps the colour scale (default: the 99.5th percentile). Needs numpy and Pillow.
"""
import json
import os
import re
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont


def arrays(path):
    text = open(path).read()
    out = {}
    for m in re.finditer(r'<DataArray type="(\w+)"(?: Name="([^"]*)")? NumberOfComponents="(\d+)"[^>]*>(.*?)</DataArray>|<DataArray type="(\w+)" Name="([^"]*)"[^>]*>(.*?)</DataArray>', text, re.S):
        if m.group(1):
            name, comps, body = m.group(2) or "points", int(m.group(3)), m.group(4)
        else:
            name, comps, body = m.group(6), 1, m.group(7)
        v = np.array(body.split(), dtype=float)
        out[name] = v.reshape(-1, comps) if comps > 1 else v
    return out


def centres(a):
    pts, conn, off = a["points"], a["connectivity"].astype(int), a["offsets"].astype(int)
    start = np.concatenate([[0], off[:-1]])
    return np.array([pts[conn[s:e]].mean(axis=0) for s, e in zip(start, off)])


def last_flow(run):
    import glob
    return sorted(glob.glob(f"{run}/flow_*.vtu"))[-1]


def panel(run, y0, y1, n=40, size=2.0):
    flow = arrays(last_flow(run))
    th = arrays(f"{run}/thermal.vtu")
    cf, ct = centres(flow), centres(th)
    temp = np.full((n, n), np.nan)
    tname = next(k for k in th if k.startswith("temperature_k"))
    sel = (ct[:, 1] > y0) & (ct[:, 1] < y1)
    region = np.zeros((n, n), dtype=int)
    acc = {}
    for c, t, r in zip(ct[sel], th[tname][sel], th["region_index"][sel]):
        key = (int(c[0] / size * n), int(c[2] / size * n))
        acc.setdefault(key, []).append((t, int(r)))
    for (i, k), ts in acc.items():
        if 0 <= i < n and 0 <= k < n:
            temp[k, i] = max(t for t, _ in ts)
            region[k, i] = max(r for _, r in ts)
    vel = np.zeros((n, n, 2))
    cnt = np.zeros((n, n))
    sel = (cf[:, 1] > y0) & (cf[:, 1] < y1)
    for c, v in zip(cf[sel], flow["velocity_m_per_s"][sel]):
        i, k = int(c[0] / size * n), int(c[2] / size * n)
        if 0 <= i < n and 0 <= k < n:
            vel[k, i] += (v[0], v[2])
            cnt[k, i] += 1
    vel[cnt > 0] /= cnt[cnt > 0][:, None]
    return temp, vel, cnt > 0, region


def colour(t, lo, hi):
    s = min(max((t - lo) / (hi - lo), 0.0), 1.0)
    stops = [(0.0, (49, 54, 149)), (0.25, (116, 173, 209)), (0.5, (255, 255, 191)), (0.75, (244, 109, 67)), (1.0, (165, 0, 38))]
    for (a, ca), (b, cb) in zip(stops, stops[1:]):
        if s <= b:
            f = (s - a) / (b - a)
            return tuple(int(ca[q] + f * (cb[q] - ca[q])) for q in range(3))
    return stops[-1][1]


def main(still, ring, out):
    y0, y1 = 0.33, 0.63
    panels = [(still, "Still"), (ring, "Rotor at 60 rpm")]
    data = [panel(r, y0, y1) for r, _ in panels]
    temps = np.concatenate([d[0][np.isfinite(d[0])] for d in data])
    lo, hi = 293.15, (273.15 + float(sys.argv[4])) if len(sys.argv) > 4 else float(np.nanpercentile(temps, 99.5))
    px, n, pad = 12, 40, 40
    w = len(panels) * (n * px + pad) + pad
    img = Image.new("RGB", (w, n * px + 2 * pad + 40), "white")
    d = ImageDraw.Draw(img)
    font = ImageFont.load_default()
    vmax = max(np.abs(dd[1]).max() for dd in data) or 1.0
    for p, ((temp, vel, fluid, region), (_, title)) in enumerate(zip(data, panels)):
        ox = pad + p * (n * px + pad)
        oy = pad
        d.text((ox, 12), title, fill="black", font=font)
        for k in range(n):
            for i in range(n):
                t = temp[k, i]
                fill = colour(t, lo, hi) if np.isfinite(t) and region[k, i] != 1 else (170, 170, 170)
                y = oy + (n - 1 - k) * px
                d.rectangle([ox + i * px, y, ox + (i + 1) * px - 1, y + px - 1], fill=fill)
        # Outline each part: an edge between cells of different solids, or solid and air.
        for k in range(n):
            for i in range(n):
                y = oy + (n - 1 - k) * px
                if i + 1 < n and region[k, i] != region[k, i + 1] and max(region[k, i], region[k, i + 1]) > 1:
                    d.line([ox + (i + 1) * px, y, ox + (i + 1) * px, y + px], fill="black", width=2)
                if k + 1 < n and region[k, i] != region[k + 1, i] and max(region[k, i], region[k + 1, i]) > 1:
                    d.line([ox + i * px, y, ox + (i + 1) * px, y], fill="black", width=2)
        zones = os.path.join(panels[p][0], "porous_zones.json")
        for zone in json.load(open(zones))["zones"] if os.path.exists(zones) else []:
            (i0, _, k0), (i1, _, k1) = zone["min"], zone["max"]
            x0, x1, ya, yb = ox + i0 * px, ox + i1 * px, oy + (n - k1) * px, oy + (n - k0) * px
            for a in range(0, x1 - x0, 6):
                d.line([x0 + a, ya, min(x0 + a + 3, x1), ya], fill="black", width=2)
                d.line([x0 + a, yb, min(x0 + a + 3, x1), yb], fill="black", width=2)
            for a in range(0, yb - ya, 6):
                d.line([x0, ya + a, x0, min(ya + a + 3, yb)], fill="black", width=2)
                d.line([x1, ya + a, x1, min(ya + a + 3, yb)], fill="black", width=2)
        for k in range(0, n, 2):
            for i in range(0, n, 2):
                if not fluid[k, i]:
                    continue
                vx, vz = vel[k, i]
                cx, cy = ox + (i + 0.5) * px, oy + (n - 1 - k + 0.5) * px
                L = 2.2 * px / vmax
                ex, ey = cx + vx * L, cy - vz * L
                d.line([cx, cy, ex, ey], fill="black", width=1)
                length = (vx * vx + vz * vz) ** 0.5 * L
                if length > 3:
                    ux, uy = (ex - cx) / length, (ey - cy) / length
                    head = min(4.0, 0.4 * length)
                    d.polygon([(ex, ey), (ex - head * ux - 0.6 * head * uy, ey - head * uy + 0.6 * head * ux),
                               (ex - head * ux + 0.6 * head * uy, ey - head * uy - 0.6 * head * ux)], fill="black")
    ly = oy + n * px + 14
    for q in range(200):
        d.line([pad + q, ly, pad + q, ly + 10], fill=colour(lo + (hi - lo) * q / 199, lo, hi))
    d.text((pad, ly + 13), f"{lo - 273.15:.0f} °C", fill="black", font=font)
    d.text((pad + 120, ly + 13), f"{hi - 273.15:.0f} °C and over", fill="black", font=font)
    d.text((pad + 230, ly), f"air arrows: in-plane speed, longest {vmax:.2f} m/s; grey: housing and the bore's air, filled; outlines: the rotor's parts; dashed: the porous cooler", fill="black", font=font)
    img.save(out)


if __name__ == "__main__":
    main(*sys.argv[1:4])
