"""목성의 자리와 갈릴레오 위성 네 개의 자리를 어림합니다.

사용: python3 운영안내/도구/목성위성.py 2027 2 11 21 [며칠 동안]
날짜와 시각은 한국 시각입니다. 위성의 값은 목성 반지름의 몇 배 떨어졌는지이고,
더하기는 서쪽(북반구에서 맨눈이나 쌍안경으로 보면 오른쪽), 빼기는 동쪽입니다.
절댓값이 1보다 작으면 목성 앞이나 뒤에 있어 안 보입니다.
식은 널리 쓰는 저정밀 급수라 가까이 붙은 위성의 순서는 틀릴 수 있습니다.
"""
import sys
from math import asin, atan2, cos, degrees, radians, sin, sqrt

from 천체계산 import altaz, ecliptic_to_equatorial, julian, precess

이름 = ("이오", "유로파", "가니메데", "칼리스토")


def s(x):
    return sin(radians(x))


def c(x):
    return cos(radians(x))


def moons(jd):
    """네 위성의 동서 위치(목성 반지름 단위)와 지구에서 목성까지의 거리(AU)"""
    D = jd + 70 / 86400 - 2451545
    V = 172.74 + 0.00111588 * D
    M = 357.529 + 0.9856003 * D
    N = 20.020 + 0.0830853 * D + 0.329 * s(V)
    J = 66.115 + 0.9025179 * D - 0.329 * s(V)
    A = 1.915 * s(M) + 0.020 * s(2 * M)
    B = 5.555 * s(N) + 0.168 * s(2 * N)
    K = J + A - B
    R = 1.00014 - 0.01671 * c(M) - 0.00014 * c(2 * M)
    r = 5.20872 - 0.25208 * c(N) - 0.00611 * c(2 * N)
    d = sqrt(r * r + R * R - 2 * r * R * c(K))
    psi = degrees(asin(R / d * s(K)))
    t = D - d / 173
    u = [163.8069 + 203.4058646 * t, 358.4140 + 101.2916335 * t,
         5.7176 + 50.2345180 * t, 224.8092 + 21.4879800 * t]
    u = [x + psi - B for x in u]
    G, H = 331.18 + 50.310482 * t, 87.45 + 21.569231 * t
    a, b = u[0] - u[1], u[1] - u[2]
    dist = (5.9057 - 0.0244 * c(2 * a), 9.3966 - 0.0882 * c(2 * b),
            14.9883 - 0.0216 * c(G), 26.3627 - 0.1939 * c(H))
    u = (u[0] + 0.473 * s(2 * a), u[1] + 1.065 * s(2 * b),
         u[2] + 0.165 * s(G), u[3] + 0.843 * s(H))
    return [q * s(v) for q, v in zip(dist, u)], d


# 1800~2050년용 궤도 요소: 긴반지름, 이심률, 기울기, 평균황경, 근일점황경, 승교점황경과 100년당 변화
ORBIT = {
    "지구": (1.00000261, 5.62e-6, 0.01671123, -4.392e-5, -1.531e-5, -0.01294668,
           100.46457166, 35999.37244981, 102.93768193, 0.32327364, 0, 0),
    "목성": (5.202887, -1.1607e-4, 0.04838624, -1.3253e-4, 1.30439695, -0.00183714,
           34.39644051, 3034.74612775, 14.72847983, 0.21252668, 100.47390909, 0.20469106),
}


def heliocentric(name, jd):
    t = (jd - 2451545) / 36525
    a, da, e, de, i, di, L, dL, w, dw, O, dO = ORBIT[name]
    a, e, i, L, w, O = a + da * t, e + de * t, i + di * t, L + dL * t, w + dw * t, O + dO * t
    M = radians((L - w + 180) % 360 - 180)
    E = M
    for _ in range(20):
        E = M + e * sin(E)
    x, y, p = a * (cos(E) - e), a * sqrt(1 - e * e) * sin(E), w - O
    return ((c(p) * c(O) - s(p) * s(O) * c(i)) * x + (-s(p) * c(O) - c(p) * s(O) * c(i)) * y,
            (c(p) * s(O) + s(p) * c(O) * c(i)) * x + (-s(p) * s(O) + c(p) * c(O) * c(i)) * y,
            s(p) * s(i) * x + c(p) * s(i) * y)


def jupiter_altaz(jd):
    """서울에서 본 목성의 고도와 방위(북 0도, 동 90도)"""
    x, y, z = (p - q for p, q in zip(heliocentric("목성", jd), heliocentric("지구", jd)))
    lon, lat = degrees(atan2(y, x)) % 360, degrees(atan2(z, sqrt(x * x + y * y)))
    return altaz(*precess(*ecliptic_to_equatorial(lon, lat), jd), jd)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    y, m, d, h = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    for k in range(int(sys.argv[5]) if len(sys.argv) > 5 else 1):
        jd = julian(y, m, d, h - 9) + k
        xs, _ = moons(jd)
        alt, az = jupiter_altaz(jd)
        print(f"{y}-{m:02d}-{d:02d}+{k}일 {h:g}시  목성 고도 {alt:.0f}도, 방위 {az:.0f}도  "
              + ", ".join(f"{n} {x:+.1f}" for n, x in zip(이름, xs)))
