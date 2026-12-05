#include <bits/stdc++.h>
#define TT int _T;cin >> _T;while(_T--)
#define S second
#define F first
#define ll long long
#define ld long double
#define pb push_back
#define TLE ios_base::sync_with_stdio(false);cin.tie(NULL)
#define All(v) v.begin(),v.end()
#define INF 9223372036854775807
using namespace std;
#include<complex>

typedef complex<ld> pt;
#define x real()
#define y imag()
#define EPS 1e-12
const ld PI = 3.141592653589793238462643383279502884L;

struct line{pt a, d; bool finite;};
struct circle{pt O; ld r;};

auto cmp = [](const pt& a, const pt& b){
    if(a.real() + EPS < b.real()) return true;
    if(b.real() + EPS < a.real()) return false;
    return a.imag() < b.imag();
};

ld dot(pt a, pt b){
    return (conj(a)*b).x;
}

ld cross(pt a, pt b){
    return (conj(a)*b).y;
}

ld p2pdist(pt a, pt b){
    return abs(a-b);
}

pt rotatedP(pt a, ld angle, pt b = {0,0}){
    a -= b;
    a = polar(abs(a), arg(a) + angle);
    a += b;
    return a;
}

pt projPV(pt a, pt d){
    return dot(a, d)/norm(d)*d;
}

line lineFromPoints(pt a, pt b, bool finite = false){
    return {a, b-a, finite};
}

line segmentFromPoints(pt a, pt b){
    return {a, b-a, true};
}

ld PlineRelation(pt a, line l){
    return cross(l.d, a - l.a);
}

ld p2linedist(pt a, line l){
    return abs(projPV(a - l.a, l.d) - (a - l.a));
}

bool pOnLine(pt a, line l){
    return p2linedist(a, l) < EPS;
}

bool pOnSegment(pt a, line l){
    pt proj = projPV(a - l.a, l.d);
    if(abs(proj - (a - l.a)) > EPS) return false;
    return dot(proj, l.d) > -EPS && dot(proj - l.d, l.d) < EPS;
}

pt closestPonSegment(pt a, line l){
    pt b = l.a + projPV(a - l.a, l.d);
    if(pOnSegment(b, l)) return b;
    if(p2pdist(a, l.a+l.d) < p2pdist(a, l.a)) return l.a + l.d;
    return l.a;
}

pt lineIntersect(line l1, line l2){
    ld t = cross((l2.a-l1.a), l2.d)/cross(l1.d, l2.d);
    return l1.a + t*l1.d;
}

bool segmentsIntersects(line l1, line l2){
    pt p = lineIntersect(l1, l2);
    return pOnSegment(p, l1) && pOnSegment(p, l2);
}

ld PolygonArea(vector<pt> &polygon){
    ld ans = 0;
    pt last = polygon.back();
    for(pt p: polygon){
        ans += cross(last, p);
        last = p;
    }
    return abs(ans)*.5L;
}

bool PinPolygon(pt a, vector<pt> &polygon){
    line ray = {a, {1e15, 1e8}, true};
    pt last = polygon.back();
    int res = 0;
    for(pt p: polygon){
        line l = lineFromPoints(last, p, true);
        res += segmentsIntersects(ray, l);
        last = p;
    }
    return res%2;
}

bool isConvex(vector<pt> &polygon){
    int n = polygon.size();
    bool pos = false, neg = false;
    for(int i = 0; i < n; i++){
        ld c = cross(polygon[(i+1)%n] - polygon[i], polygon[(i+2)%n] - polygon[(i+1)%n]);
        if(c > EPS) pos = true;
        if(c < -EPS) neg = true;
        if(pos && neg) return false;
    }
    return true;
}

vector<pt> convexHull(vector<pt> &points){
    int n = points.size();
    sort(points.begin(), points.end(), cmp);
    vector<pt> hull;
    // lower hull
    for(int i = 0; i < n; i++){
        while(hull.size() >= 2 && cross(hull.back()-hull[hull.size()-2], points[i]-hull[hull.size()-2]) < EPS)
            hull.pop_back();
        hull.pb(points[i]);
    }
    // upper hull
    int lower_size = hull.size();
    for(int i = n-2; i >= 0; i--){
        while(hull.size() > lower_size && cross(hull.back()-hull[hull.size()-2], points[i]-hull[hull.size()-2]) < EPS)
            hull.pop_back();
        hull.pb(points[i]);
    }
    hull.pop_back();
    return hull;
}

vector<pt> circleLineIntersect(circle c, line l){
    pt p = l.a + projPV(c.O - l.a, l.d);
    ld d = p2pdist(c.O, p);
    vector<pt> res;
    if(abs(c.r - d) < EPS) res.pb(p);
    else if(c.r > d){
        ld dst = sqrt(c.r*c.r - d*d);
        pt diff = polar(dst, arg(l.d));
        res.pb(p+diff);
        res.pb(p-diff);
    }
    return res;
}

vector<pt> circleCircleIntersect(circle c1, circle c2){
    ld d = p2pdist(c1.O, c2.O);
    vector<pt> res;
    if(d > c1.r + c2.r + EPS) return res;
    if(d < abs(c1.r - c2.r) - EPS) return res;
    ld a = (c1.r*c1.r - c2.r*c2.r + d*d) / (2*d);
    ld h = sqrt(max((ld)0, c1.r*c1.r - a*a));
    pt mid = c1.O + polar(a, arg(c2.O - c1.O));
    pt perp = polar(h, arg(c2.O - c1.O) + PI/2);
    if(h < EPS) res.pb(mid);
    else { res.pb(mid+perp); res.pb(mid-perp); }
    return res;
}
