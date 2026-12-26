"""행성의 자리를 어림으로 계산합니다. 표준 라이브러리만 씁니다.

예: python3 운영안내/도구/행성계산.py 화성 2027 2 19 21      (한국 시각, 서울에서 보이는 자리)

JPL이 공개한 1800년부터 2050년까지의 어림 궤도 요소(https://ssd.jpl.nasa.gov/planets/approx_pos.html)를 썼습니다. 지구 중심에서 본 자리이고
빛이 오는 시간은 넣고 장동은 뺐습니다. 오차는 화성까지 1분각 안팎, 목성과 토성은 10분각 안팎입니다.
"""
import math
import os
import sys
from math import atan2, cos, degrees, hypot, radians, sin, sqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib

하늘 = importlib.import_module("천체계산")

# 긴반지름(AU), 이심률, 기울기, 평균 황경, 근일점 황경, 승교점 황경(도)과 100년마다의 변화
ELEMENTS = {
    "수성": ((0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
           (0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081)),
    "금성": ((0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
           (0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418)),
    "지구": ((1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0),
           (0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0)),
    "화성": ((1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
           (0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343)),
    "목성": ((5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
           (-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106)),
    "토성": ((9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
           (-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794)),
}


def heliocentric(name, jd):
    """태양 중심 황도 좌표(2000년 기준), 단위는 AU."""
    t = (jd - 2451545) / 36525
    a, e, inc, lon, peri, node = (x + v * t for x, v in zip(*ELEMENTS[name]))
    m = radians((lon - peri + 180) % 360 - 180)
    ecc = m
    for _ in range(12):
        ecc -= (ecc - e * sin(ecc) - m) / (1 - e * cos(ecc))
    x, y = a * (cos(ecc) - e), a * sqrt(1 - e * e) * sin(ecc)
    w, o, i = radians(peri - node), radians(node), radians(inc)
    u, v = x * cos(w) - y * sin(w), x * sin(w) + y * cos(w)
    return (u * cos(o) - v * cos(i) * sin(o), u * sin(o) + v * cos(i) * cos(o), v * sin(i))


def geocentric(name, jd):
    """지구에서 본 황경, 황위(2000년 기준, 도)와 거리(AU)."""
    earth, delay = heliocentric("지구", jd), 0.0
    for _ in range(3):
        p = heliocentric(name, jd - delay)
        d = [p[k] - earth[k] for k in range(3)]
        r = sqrt(sum(c * c for c in d))
        delay = r * 0.0057755183
    return degrees(atan2(d[1], d[0])) % 360, degrees(atan2(d[2], hypot(d[0], d[1]))), r


def equatorial(name, jd):
    """2000년 기준 적경, 적위와 거리(AU)."""
    lon, lat, r = geocentric(name, jd)
    return (*하늘.ecliptic_to_equatorial(lon, lat, 23.43928), r)


if __name__ == "__main__":
    if len(sys.argv) != 6 or sys.argv[1] not in ELEMENTS or sys.argv[1] == "지구":
        sys.exit(__doc__)
    y, mo, da, hour = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    when = 하늘.julian(y, mo, da, hour - 9)
    ra, dec, r = equatorial(sys.argv[1], when)
    alt, az = 하늘.altaz(*하늘.precess(ra, dec, when), when)
    print(f"{sys.argv[1]}\t적경 {ra / 15:.3f}시\t적위 {dec:+.2f}도\t거리 {r:.3f}AU\t고도 {alt:.1f}\t방위 {az:.1f}")
