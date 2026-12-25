"""달과 태양의 자리를 더 정밀하게 구하고, 어느 곳에서 일식이 얼마나 보이는지 계산합니다.

사용: python3 운영안내/도구/일식계산.py 2035 9 2 [위도 경도]
날짜는 한국 시각이고, 장소를 안 적으면 서울입니다. 식은 널리 쓰는 급수에서 큰 항만 골랐습니다.
2035년 9월 2일 강원도 고성의 개기일식 시각이 NASA 표와 1분 안에서 맞았습니다.
이 계산으로 관측 장소를 정하지 말고, 관측 전에는 한국천문연구원의 예보를 확인하세요.
"""
import sys
from math import *

from 천체계산 import SEOUL, julian

LON='''0 0 1 0 6288774
2 0 -1 0 1274027
2 0 0 0 658314
0 0 2 0 213618
0 1 0 0 -185116
0 0 0 2 -114332
2 0 -2 0 58793
2 -1 -1 0 57066
2 0 1 0 53322
2 -1 0 0 45758
0 1 -1 0 -40923
1 0 0 0 -34720
0 1 1 0 -30383
2 0 0 -2 15327
0 0 1 2 -12528
0 0 1 -2 10980
4 0 -1 0 10675
0 0 3 0 10034
4 0 -2 0 8548
2 1 -1 0 -7888
2 1 0 0 -6766
1 0 -1 0 -5163
1 1 0 0 4987
2 -1 1 0 4036
2 0 2 0 3994
4 0 0 0 3861
2 0 -3 0 3665
0 1 -2 0 -2689
2 0 -1 2 -2602
2 -1 -2 0 2390
1 0 1 0 -2348
2 -2 0 0 2236
0 1 2 0 -2120
0 2 0 0 -2069
2 -2 -1 0 2048'''
LAT='''0 0 0 1 5128122
0 0 1 1 280602
0 0 1 -1 277693
2 0 0 -1 173237
2 0 -1 1 55413
2 0 -1 -1 46271
2 0 0 1 32573
0 0 2 1 17198
2 0 1 -1 9266
0 0 2 -1 8822
2 -1 0 -1 8216
2 0 -2 -1 4324
2 0 1 1 4200
2 1 0 -1 -3359
2 -1 -1 1 2463
2 -1 0 1 2211
2 -1 -1 -1 2065
0 1 -1 -1 -1870
4 0 -1 -1 1828
0 1 0 1 -1794
0 0 0 3 -1749
0 1 -1 1 -1565
1 0 0 1 -1491
0 1 1 1 -1475
0 1 1 -1 -1410
0 1 0 -1 -1344
1 0 0 -1 -1335
0 0 3 1 1107
4 0 0 -1 1021
4 0 -1 1 833'''
P = lambda s: [tuple(map(int, l.split())) for l in s.split('\n')]
LON,LAT=P(LON),P(LAT)
def moon(jde):
    t=(jde-2451545)/36525
    L=218.3164477+481267.88123421*t-.0015786*t*t+t**3/538841
    D=297.8501921+445267.1114034*t-.0018819*t*t+t**3/545868
    M=357.5291092+35999.0502909*t-.0001536*t*t
    K=134.9633964+477198.8675055*t+.0087414*t*t+t**3/69699
    F=93.2720950+483202.0175233*t-.0036539*t*t
    E=1-.002516*t
    g=lambda X:sum(c*E**abs(b)*sin(radians(a*D+b*M+k*K+f*F)) for a,b,k,f,c in X)/1e6
    A1,A2,A3=119.75+131.849*t,53.09+479264.29*t,313.45+481266.484*t
    lo=L+g(LON)+(3958*sin(radians(A1))+1962*sin(radians(L-F))+318*sin(radians(A2)))/1e6
    la=g(LAT)+(-2235*sin(radians(L))+382*sin(radians(A3))+175*sin(radians(A1-F))+175*sin(radians(A1+F))+127*sin(radians(L-K))-115*sin(radians(L+K)))/1e6
    return lo%360,la
def sun(jde):
    t=(jde-2451545)/36525
    L=280.46646+36000.76983*t+.0003032*t*t; M=radians(357.52911+35999.05029*t-.0001537*t*t)
    C=(1.914602-.004817*t)*sin(M)+(.019993-.000101*t)*sin(2*M)+.000289*sin(3*M)
    e=.016708634-.000042037*t
    return (L+C-.00569)%360, 1.000001018*(1-e*e)/(1+e*cos(M+radians(C)))


def moon_distance(jde):
    t=(jde-2451545)/36525
    d,m=297.8501921+445267.1114034*t,357.5291092+35999.0502909*t
    k,f=134.9633964+477198.8675055*t,93.2720950+483202.0175233*t
    c=lambda a,b,e,g:cos(radians(a*d+b*m+e*k+g*f))
    return (385000.56-20905.355*c(0,0,1,0)-3699.111*c(2,0,-1,0)-2955.968*c(2,0,0,0)-569.925*c(0,0,2,0)
            +48.888*c(0,1,0,0)+246.158*c(2,0,-2,0)-152.138*c(2,-1,-1,0)-170.733*c(2,0,1,0)
            -204.586*c(2,-1,0,0)-129.62*c(0,1,-1,0)+108.743*c(1,0,0,0)+104.755*c(0,1,1,0))


def covered(jd,lat,lon,delta_t=72):
    """태양 지름이 가려진 비율(1이 넘으면 개기일식, 0보다 작으면 안 가려짐)과 태양의 고도."""
    jde=jd+delta_t/86400
    sl,r=sun(jde); ml,mb=moon(jde)
    tilt=radians(23.4393-0.0130042*(jde-2451545)/36525)
    def place(l,b,q):
        l,b=radians(l),radians(b); x,y,z=q*cos(b)*cos(l),q*cos(b)*sin(l),q*sin(b)
        return x,y*cos(tilt)-z*sin(tilt),y*sin(tilt)+z*cos(tilt)
    t=(jd-2451545)/36525
    h=radians(280.46061837+360.98564736629*(jd-2451545)+0.000387933*t*t+lon)
    u=atan(0.99664719*tan(radians(lat)))
    me=(6378.14*cos(u)*cos(h),6378.14*cos(u)*sin(h),6378.14*0.99664719*sin(u))
    s=[a-b for a,b in zip(place(sl,0,r*149597870.7),me)]
    m=[a-b for a,b in zip(place(ml,mb,moon_distance(jde)),me)]
    n=lambda v:sqrt(sum(a*a for a in v))
    gap=acos(min(1,sum(a*b for a,b in zip(s,m))/n(s)/n(m)))
    rs,rm=asin(696000/n(s)),asin(1737.4/n(m))
    alt=degrees(asin(sum(a*b for a,b in zip(s,me))/n(s)/n(me)))
    return (rs+rm-gap)/(2*rs),alt


if __name__=="__main__":
    if len(sys.argv) not in (4,6):
        sys.exit(__doc__)
    y,mo,d=map(int,sys.argv[1:4]); lat,lon=map(float,sys.argv[4:6]) if len(sys.argv)==6 else SEOUL[:2]
    rows=[(covered(julian(y,mo,d,-9)+i/1440,lat,lon),i) for i in range(1440)]
    seen=[(c,i) for (c,a),i in rows if a>0 and c>0]
    if not seen:
        sys.exit("이날 이곳에서는 일식이 보이지 않습니다.")
    clock=lambda i:f"{i//60}시 {i%60}분"
    best=max(seen)
    print(f"시작 {clock(seen[0][1])}, 가장 많이 가려짐 {clock(best[1])}(지름의 {min(1,best[0])*100:.0f}%), 끝 {clock(seen[-1][1])}"
          +(" 개기일식" if best[0]>=1 else ""))
