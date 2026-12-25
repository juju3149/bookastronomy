"""그림과 본문에 쓰는 별, 태양, 달의 위치를 어림으로 계산합니다. 표준 라이브러리만 씁니다.

예: python3 운영안내/도구/천체계산.py 2026 12 25 21      (한국 시각, 서울에서 보이는 밝은 별의 고도와 방위)

정확도: 별은 세차만 넣어 0.1도 안팎(고유운동, 장동, 대기 굴절은 뺌), 태양은 0.02도 안팎,
달은 큰 항만 넣어 0.2도 안팎이고 지구 중심 기준이라 실제 보이는 자리와 최대 1도쯤 다를 수 있습니다.
날짜와 시각을 본문에 쓸 때는 한국천문연구원 자료로 다시 확인합니다.
"""
import math
import sys
from math import acos, asin, atan2, cos, degrees, radians, sin, tan

SEOUL = (37.5665, 126.978)

# 이름: (적경, 적위, 등급). 2000년 기준 좌표, 단위는 도.
STARS = {
    "베텔게우스": (88.793, 7.407, 0.5), "벨라트릭스": (81.283, 6.350, 1.6), "메이사": (83.784, 9.934, 3.4),
    "민타카": (83.002, -0.299, 2.2), "알닐람": (84.053, -1.202, 1.7), "알니타크": (85.190, -1.943, 1.8),
    "사이프": (86.939, -9.670, 2.1), "리겔": (78.634, -8.202, 0.1), "시리우스": (101.287, -16.716, -1.5),
    "프로키온": (114.825, 5.225, 0.4), "폴룩스": (116.329, 28.026, 1.1), "카스토르": (113.650, 31.888, 1.6),
    "카펠라": (79.172, 45.998, 0.1), "알데바란": (68.980, 16.509, 0.9), "좀생이별": (56.750, 24.117, 1.6),
    "북극성": (37.955, 89.264, 2.0), "두베": (165.932, 61.751, 1.8), "메라크": (165.460, 56.383, 2.4),
    "페크다": (178.458, 53.695, 2.4), "메그레즈": (183.857, 57.033, 3.3), "알리오트": (193.507, 55.960, 1.8),
    "미자르": (200.981, 54.925, 2.2), "알카이드": (206.885, 49.313, 1.9),
    "카프": (2.295, 59.150, 2.3), "셰다르": (10.127, 56.537, 2.2), "나비": (14.177, 60.717, 2.5),
    "루크바": (21.454, 60.235, 2.7), "세긴": (28.599, 63.670, 3.4),
    "투반": (211.097, 64.376, 3.7), "베가": (279.235, 38.784, 0.0), "데네브": (310.358, 45.280, 1.3),
}


def julian(year, month, day, hour_ut=0.0):
    if month <= 2:
        year, month = year - 1, month + 12
    b = 2 - year // 100 + year // 400
    return int(365.25 * (year + 4716)) + int(30.6001 * (month + 1)) + day + b - 1524.5 + hour_ut / 24


def precess(ra, dec, jd):
    """2000년 좌표를 그날의 좌표로 옮깁니다."""
    t = (jd - 2451545) / 36525
    z = radians((2306.2181 * t + 0.30188 * t**2 + 0.017998 * t**3) / 3600)
    y = radians((2306.2181 * t + 1.09468 * t**2 + 0.018203 * t**3) / 3600)
    n = radians((2004.3109 * t - 0.42665 * t**2 - 0.041833 * t**3) / 3600)
    a, d = radians(ra), radians(dec)
    p = cos(d) * sin(a + z)
    q = cos(n) * cos(d) * cos(a + z) - sin(n) * sin(d)
    r = sin(n) * cos(d) * cos(a + z) + cos(n) * sin(d)
    return degrees(atan2(p, q) + y) % 360, degrees(asin(r))


def altaz(ra, dec, jd, place=SEOUL):
    """고도와 방위(북 0, 동 90, 남 180)를 돌려줍니다."""
    t = (jd - 2451545) / 36525
    sidereal = 280.46061837 + 360.98564736629 * (jd - 2451545) + 0.000387933 * t * t
    h, p, d = radians(sidereal + place[1] - ra), radians(place[0]), radians(dec)
    alt = asin(sin(p) * sin(d) + cos(p) * cos(d) * cos(h))
    az = atan2(-cos(d) * sin(h), sin(d) * cos(p) - cos(d) * cos(h) * sin(p))
    return degrees(alt), degrees(az) % 360


def separation(a, b):
    r1, d1, r2, d2 = map(radians, (a[0], a[1], b[0], b[1]))
    return degrees(acos(max(-1, min(1, sin(d1) * sin(d2) + cos(d1) * cos(d2) * cos(r1 - r2)))))


def sun_longitude(jd):
    n = jd - 2451545
    g = radians(357.528 + 0.9856003 * n)
    return (280.460 + 0.9856474 * n + 1.915 * sin(g) + 0.020 * sin(2 * g)) % 360


def moon_ecliptic(jd):
    """달의 황경과 황위."""
    t = (jd + 70 / 86400 - 2451545) / 36525
    lon = 218.3164477 + 481267.88123421 * t - 0.0015786 * t * t
    d = 297.8501921 + 445267.1114034 * t - 0.0018819 * t * t
    m = 357.5291092 + 35999.0502909 * t
    k = 134.9633964 + 477198.8675055 * t + 0.0087414 * t * t
    f = 93.2720950 + 483202.0175233 * t - 0.0036539 * t * t
    s = lambda a, b, c, e: sin(radians(a * d + b * m + c * k + e * f))
    lon += (6.288774 * s(0, 0, 1, 0) + 1.274027 * s(2, 0, -1, 0) + 0.658314 * s(2, 0, 0, 0)
            + 0.213618 * s(0, 0, 2, 0) - 0.185116 * s(0, 1, 0, 0) - 0.114332 * s(0, 0, 0, 2)
            + 0.058793 * s(2, 0, -2, 0) + 0.057066 * s(2, -1, -1, 0) + 0.053322 * s(2, 0, 1, 0)
            + 0.045758 * s(2, -1, 0, 0) - 0.040923 * s(0, 1, -1, 0) - 0.034720 * s(1, 0, 0, 0)
            - 0.030383 * s(0, 1, 1, 0) + 0.015327 * s(2, 0, 0, -2))
    lat = (5.128122 * s(0, 0, 0, 1) + 0.280602 * s(0, 0, 1, 1) + 0.277693 * s(0, 0, 1, -1)
           + 0.173237 * s(2, 0, 0, -1) + 0.055413 * s(2, 0, -1, 1) + 0.046271 * s(2, 0, -1, -1)
           + 0.032573 * s(2, 0, 0, 1))
    return lon % 360, lat


def ecliptic_to_equatorial(lon, lat, tilt=23.436):
    l, b, e = radians(lon), radians(lat), radians(tilt)
    return (degrees(atan2(sin(l) * cos(e) - tan(b) * sin(e), cos(l))) % 360,
            degrees(asin(sin(b) * cos(e) + cos(b) * sin(e) * sin(l))))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    y, mo, da, hour = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    when = julian(y, mo, da, hour - 9)
    print(f"{y}년 {mo}월 {da}일 {hour:g}시(한국 시각), 서울")
    for name, (ra, dec, mag) in sorted(STARS.items(), key=lambda s: s[1][2]):
        alt, az = altaz(*precess(ra, dec, when), when)
        print(f"{name}\t{mag:+.1f}등급\t고도 {alt:5.1f}\t방위 {az:5.1f}" + ("" if alt > 0 else "\t(지평선 아래)"))
    moon = ecliptic_to_equatorial(*moon_ecliptic(when))
    alt, az = altaz(*moon, when)
    age = (moon_ecliptic(when)[0] - sun_longitude(when)) % 360
    print(f"달\t밝은 면 {50 * (1 - math.cos(radians(age))):.0f}%\t고도 {alt:5.1f}\t방위 {az:5.1f}")
