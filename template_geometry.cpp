#include <bits/stdc++.h>
#define TT int _T;cin >> _T;while(_T--)
#define S second
#define F first
#define ll long long
#define ld long double
#define ug(times ,x) for(int _i = 0; _i < times; _i++){int _u, _v;cin >> _u >> _v;x[_u].push_back(_v);x[_v].push_back(_u);}
#define dg(times ,x) for(int _i = 0; _i < times; _i++){int _u, _v;cin >> _u >> _v;x[_u].push_back(_v);}
#define pb push_back
#define TLE ios_base::sync_with_stdio(false);cin.tie(NULL)
#define All(v) v.begin(),v.end()
#define INF 9223372036854775807
using namespace std;

typedef complex<ld> pt;
#define x real()
#define y imag()
#define EPS 1e-12L
const ld PI = 3.141592653589793238462643383279502884L;

struct line{pt a, d; bool finite;};
struct circle{pt O; ld r;};

// points and vectors
int sgn(ld a){
    return (a > EPS) - (a < -EPS);
}

bool sameP(pt a, pt b){
    return abs(a-b) <= EPS;
}

auto cmp = [](const pt& a, const pt& b){
    if(a.x != b.x) return a.x < b.x;
    return a.y < b.y;
};

ld dot(pt a, pt b){
    return (conj(a)*b).x;
}

ld cross(pt a, pt b){
    ld p = a.x*b.y, q = a.y*b.x, c = p-q;
    if(a.x == 0 || a.y == 0 || b.x == 0 || b.y == 0) return c;
    if(abs(c) > 4*numeric_limits<ld>::epsilon()*max(abs(p),abs(q))) return c;
    // Keep the low bits of the products when they nearly cancel.
    return fma(a.x,b.y,-q) + fma(-a.y,b.x,q);
}

// 1 = left, -1 = right, 0 = collinear. No EPS cutoff for turns.
// Use finite coordinates. Input and coordinate differences must retain enough precision.
int orientation(pt a, pt b, pt c){
    ld turn = cross(b-a,c-a);
    return (turn > 0) - (turn < 0);
}

ld p2pdist(pt a, pt b){
    return abs(a-b);
}

ld p2pdistSq(pt a, pt b){
    return norm(a-b);
}

pt unitV(pt a){
    if(a == pt{}) return {0,0};
    return a/abs(a);
}

pt perpV(pt a){
    return {-a.y,a.x};
}

pt midpoint(pt a, pt b){
    return a/2.L + b/2.L;
}

pt rotatedP(pt a, ld angle, pt b = {0,0}){
    return b + (a-b)*polar(1.L, angle);
}

// radians, from a to b, [-PI,PI]; undefined for zero vectors
ld signedAngle(pt a, pt b){
    return atan2(cross(a,b), dot(a,b));
}

ld angleBetween(pt a, pt b){
    return abs(signedAngle(a,b));
}

ld degToRad(ld a){return a*PI/180;}
ld radToDeg(ld a){return a*180/PI;}

pt projPV(pt a, pt d){
    if(d == pt{}) return {0,0};
    pt u = unitV(d);
    return dot(a,u)*u;
}

// lines and segments: a+t*d, 0<=t<=1 for segments
line lineFromPoints(pt a, pt b, bool finite = false){
    return {a, b-a, finite};
}

line segmentFromPoints(pt a, pt b){
    return {a, b-a, true};
}

bool parallel(line l1, line l2){
    return l1.d != pt{} && l2.d != pt{} && cross(l1.d,l2.d) == 0;
}

bool perpendicular(line l1, line l2){
    return l1.d != pt{} && l2.d != pt{} && abs(dot(unitV(l1.d),unitV(l2.d))) <= EPS;
}

ld PlineRelation(pt a, line l){
    return cross(l.d, a-l.a);
}

pt projPline(pt a, line l){
    return l.a + projPV(a-l.a,l.d);
}

pt reflectedP(pt a, line l){
    return l.a + (2.L*projPV(a-l.a,l.d)-(a-l.a));
}

ld p2linedist(pt a, line l){
    if(l.d == pt{}) return abs(a-l.a);
    return abs(PlineRelation(a,l))/abs(l.d);
}

// Approximate membership, within EPS in distance units.
bool pOnLine(pt a, line l){
    return p2linedist(a,l) <= EPS;
}

bool pOnSegment(pt a, line l){
    if(l.d == pt{}) return sameP(a,l.a);
    if(!pOnLine(a,l)) return false;
    ld t = dot(a-l.a,unitV(l.d));
    return t >= -EPS && t <= abs(l.d)+EPS;
}

bool pOnObject(pt a, line l){
    return l.finite ? pOnSegment(a,l) : pOnLine(a,l);
}

pt closestPonSegment(pt a, line l){
    if(l.d == pt{}) return l.a;
    pt u = unitV(l.d);
    ld t = dot(a-l.a,u);
    if(t <= 0) return l.a;
    if(t >= abs(l.d)) return l.a+l.d;
    return l.a+t*u;
}

ld p2segmentdist(pt a, line l){
    return abs(a-closestPonSegment(a,l));
}

ld p2objectdist(pt a, line l){
    return l.finite ? p2segmentdist(a,l) : p2linedist(a,l);
}

bool inSegmentBounds(pt p, pt a, pt b){
    return min(a.x,b.x) <= p.x && p.x <= max(a.x,b.x) &&
           min(a.y,b.y) <= p.y && p.y <= max(a.y,b.y);
}

// Lexicographic bounds of two collinear segments. If hi < lo, they are disjoint.
pair<pt,pt> overlapBounds(line l1, line l2){
    pt a = l1.a, b = l1.a+l1.d, c = l2.a, d = l2.a+l2.d;
    if(cmp(b,a)) swap(a,b);
    if(cmp(d,c)) swap(c,d);
    return {max(a,c,cmp),min(b,d,cmp)};
}

// 0 = none, 1 = one point, 2 = overlap or infinitely many
// p is only meaningful when the return value is 1. Tests use represented coordinates.
int lineIntersect(line l1, line l2, pt &p){
    if(l1.d == pt{}){
        p = l1.a;
        if(l2.d == pt{}) return p == l2.a;
        return PlineRelation(p,l2) == 0 &&
               (!l2.finite || inSegmentBounds(p,l2.a,l2.a+l2.d));
    }
    if(l2.d == pt{}) return lineIntersect(l2,l1,p);

    pt dif = l2.a-l1.a;
    ld c = cross(l1.d,l2.d);
    if(c == 0){
        if(cross(l1.d,dif) != 0) return 0;
        if(!l1.finite || !l2.finite) return 2;
        auto [lo,hi] = overlapBounds(l1,l2);
        if(cmp(hi,lo)) return 0;
        if(lo == hi){
            p = lo;
            return 1;
        }
        return 2;
    }
    ld t = cross(dif,l2.d), u = cross(dif,l1.d);
    if(c < 0) c = -c, t = -t, u = -u;
    if(l1.finite && (t < 0 || t > c)) return 0;
    if(l2.finite && (u < 0 || u > c)) return 0;
    p = l1.a + (t/c)*l1.d;
    return 1;
}

bool segmentsIntersects(line l1, line l2){
    l1.finite = l2.finite = true;
    pt p;
    return lineIntersect(l1,l2,p) != 0;
}

// returns endpoints of overlap, or one intersection, or empty
vector<pt> segmentIntersection(line l1, line l2){
    l1.finite = l2.finite = true;
    pt p;
    int t = lineIntersect(l1,l2,p);
    if(t == 0) return {};
    if(t == 1) return {p};
    auto [lo,hi] = overlapBounds(l1,l2);
    if(cmp(l1.a+l1.d,l1.a)) swap(lo,hi);
    return {lo,hi};
}

ld segment2segmentdist(line l1, line l2){
    if(segmentsIntersects(l1,l2)) return 0;
    return min({p2segmentdist(l1.a,l2),p2segmentdist(l1.a+l1.d,l2),
                p2segmentdist(l2.a,l1),p2segmentdist(l2.a+l2.d,l1)});
}

ld line2linedist(line l1, line l2){
    if(l1.d == pt{}) return p2objectdist(l1.a,l2);
    if(l2.d == pt{}) return p2objectdist(l2.a,l1);
    pt p;
    if(lineIntersect(l1,l2,p)) return 0;
    if(l1.finite && l2.finite) return segment2segmentdist(l1,l2);
    if(l1.finite) return min(p2linedist(l1.a,l2),p2linedist(l1.a+l1.d,l2));
    if(l2.finite) return min(p2linedist(l2.a,l1),p2linedist(l2.a+l2.d,l1));
    return p2linedist(l2.a,l1);
}

line perpendicularBisector(pt a, pt b){
    return {midpoint(a,b),perpV(b-a),false};
}

// triangles
ld TriangleArea(pt a, pt b, pt c){
    return abs(cross(b-a,c-a))/2.L;
}

pt centroid(pt a, pt b, pt c){
    return (a+b+c)/3.L;
}

// false for collinear points
bool circumcircle(pt a, pt b, pt c, circle &res){
    pt u = b-a, v = c-a;
    ld d = 2*cross(u,v);
    if(d == 0) return false;
    pt p = (norm(v)*perpV(u)-norm(u)*perpV(v))/d;
    res = {a+p,abs(p)};
    return true;
}

bool incircle(pt a, pt b, pt c, circle &res){
    if(orientation(a,b,c) == 0) return false;
    ld A = abs(b-c), B = abs(a-c), C = abs(a-b);
    pt p = a + (B*(b-a)+C*(c-a))/(A+B+C);
    res = {p,2*TriangleArea(a,b,c)/(A+B+C)};
    return true;
}

// polygons: ordered vertices, first vertex not repeated
ld signedPolygonArea(const vector<pt> &polygon){
    if(polygon.size() < 3) return 0;
    ld ans = 0;
    pt a = polygon[0];
    for(int i = 1; i+1 < (int)polygon.size(); i++)
        ans += cross(polygon[i]-a,polygon[i+1]-a);
    return ans/2.L;
}

ld PolygonArea(const vector<pt> &polygon){
    return abs(signedPolygonArea(polygon));
}

ld PolygonPerimeter(const vector<pt> &polygon){
    ld ans = 0;
    int n = polygon.size();
    for(int i = 0; i < n; i++) ans += abs(polygon[i]-polygon[(i+1)%n]);
    return ans;
}

// -1 = outside, 0 = boundary, 1 = inside; simple polygon
int PpolygonRelation(pt a, const vector<pt> &polygon){
    bool res = false;
    int n = polygon.size();
    for(int i = 0; i < n; i++){
        pt b = polygon[i], c = polygon[(i+1)%n];
        int t = orientation(b,c,a);
        if(t == 0 && inSegmentBounds(a,b,c)) return 0;
        if((b.y > a.y) != (c.y > a.y) && (t > 0) == (c.y > b.y)) res = !res;
    }
    return res ? 1 : -1;
}

bool PinPolygon(pt a, const vector<pt> &polygon, bool boundary = true){
    int t = PpolygonRelation(a,polygon);
    return t == 1 || (boundary && t == 0);
}

// Requires a simple polygon in cyclic order. Allows collinear edge points.
bool isConvex(const vector<pt> &polygon){
    int n = polygon.size();
    if(n < 3) return false;
    bool pos = false, neg = false;
    for(int i = 0; i < n; i++){
        int c = orientation(polygon[i],polygon[(i+1)%n],polygon[(i+2)%n]);
        if(c > 0) pos = true;
        if(c < 0) neg = true;
        if(pos && neg) return false;
    }
    return pos || neg;
}

// Sorts and deduplicates points in place. Returns a CCW hull without collinear edge points.
vector<pt> convexHull(vector<pt> &points){
    sort(All(points),cmp);
    points.erase(unique(All(points)),points.end());
    int n = points.size();
    if(n <= 1) return points;
    vector<pt> hull;
    // lower hull
    for(int i = 0; i < n; i++){
        while(hull.size() >= 2 && orientation(hull[hull.size()-2],hull.back(),points[i]) <= 0)
            hull.pop_back();
        hull.pb(points[i]);
    }
    // upper hull
    int lower_size = hull.size();
    for(int i = n-2; i >= 0; i--){
        while((int)hull.size() > lower_size && orientation(hull[hull.size()-2],hull.back(),points[i]) <= 0)
            hull.pop_back();
        hull.pb(points[i]);
    }
    hull.pop_back();
    return hull;
}

// O(log n), strictly convex CCW hull (no collinear edge points)
int PconvexRelation(pt a, const vector<pt> &polygon){
    int n = polygon.size();
    if(n < 3) return PpolygonRelation(a,polygon);
    pt o = polygon[0];
    int l = orientation(o,polygon[1],a), r = orientation(o,polygon.back(),a);
    if(l < 0 || r > 0) return -1;
    if(l == 0) return inSegmentBounds(a,o,polygon[1]) ? 0 : -1;
    if(r == 0) return inSegmentBounds(a,o,polygon.back()) ? 0 : -1;
    int lo = 1, hi = n-1;
    while(hi-lo > 1){
        int mid = (lo+hi)/2;
        if(orientation(o,polygon[mid],a) >= 0) lo = mid;
        else hi = mid;
    }
    int t = orientation(polygon[lo],polygon[hi],a);
    if(t == 0) return inSegmentBounds(a,polygon[lo],polygon[hi]) ? 0 : -1;
    return t;
}

// rotating calipers, O(n), strictly convex CCW hull
ld convexDiameter(const vector<pt> &hull){
    int n = hull.size();
    if(n <= 1) return 0;
    if(n == 2) return abs(hull[0]-hull[1]);
    ld ans = 0;
    int j = 1;
    for(int i = 0; i < n; i++){
        int ni = (i+1)%n;
        pt d = hull[ni]-hull[i];
        while(cross(d,hull[(j+1)%n]-hull[j]) > 0) j = (j+1)%n;
        ans = max({ans,norm(hull[i]-hull[j]),norm(hull[ni]-hull[j]),
                   norm(hull[i]-hull[(j+1)%n]),norm(hull[ni]-hull[(j+1)%n])});
    }
    return sqrt(ans);
}

// Clips a convex polygon to the closed left half-plane of an infinite directed line.
vector<pt> cutPolygon(const vector<pt> &polygon, line l){
    vector<pt> res;
    if(l.d == pt{}) return polygon;
    int n = polygon.size();
    for(int i = 0; i < n; i++){
        pt a = polygon[i], b = polygon[(i+1)%n];
        ld A = PlineRelation(a,l), B = PlineRelation(b,l);
        if(A >= 0) res.pb(a);
        if((A < 0 && B > 0) || (A > 0 && B < 0)) res.pb(a + A/(A-B)*(b-a));
    }
    return res;
}

// circles: radii must be nonnegative
ld circleArea(circle c){return PI*c.r*c.r;}
ld circlePerimeter(circle c){return 2*PI*c.r;}

// -1 = outside, 0 = boundary, 1 = inside
int PcircleRelation(pt a, circle c){
    return sgn(c.r-abs(a-c.O));
}

vector<pt> circleLineIntersect(circle c, line l){
    vector<pt> res;
    if(l.d == pt{}){
        if(abs(l.a-c.O) == c.r) res.pb(l.a);
        return res;
    }
    ld len = abs(l.d);
    pt u = l.d/len;
    ld t = dot(c.O-l.a,u), d = p2linedist(c.O,l);
    if(d > c.r) return res;
    ld h = sqrt((c.r-d)*(c.r+d));
    pt mid = c.O - (PlineRelation(c.O,l)/len)*perpV(u);
    auto add = [&](ld off){
        ld at = t+off;
        if(!l.finite || (-EPS <= at && at <= len+EPS)) res.pb(mid+off*u);
    };
    add(h);
    if(h > 0) add(-h);
    if(res.size() == 2 && res[0] == res[1]) res.pop_back();
    return res;
}

bool sameCircle(circle c1, circle c2){
    return sameP(c1.O,c2.O) && abs(c1.r-c2.r) <= EPS;
}

// Half-chord for intersecting circles. d > 0, gaps are nonnegative.
ld circleHalfChord(ld d, ld A, ld B, ld innerGap, ld outerGap){
    ld v = (innerGap/d)*(1 + abs(A-B)/d);
    return sqrt(v)*sqrt(outerGap)*sqrt(A+B+d)/2.L;
}

// Empty also means coincident positive-radius circles. Compare centers and radii exactly for that case.
vector<pt> circleCircleIntersect(circle c1, circle c2){
    pt dif = c2.O-c1.O;
    ld d = abs(dif), A = c1.r, B = c2.r;
    if(d == 0){
        if(A == 0 && B == 0) return {c1.O};
        return {};
    }
    ld innerGap = d-abs(A-B), outerGap = min(A,B)-(d-max(A,B));
    if(innerGap < 0 || outerGap < 0) return {};
    ld a = (d + ((A-B)/d)*(A+B))/2.L;
    pt u = dif/d, mid = c1.O+a*u;
    ld h = circleHalfChord(d,A,B,innerGap,outerGap);
    pt off = h*perpV(u);
    if(mid+off == mid-off) return {mid};
    return {mid+off,mid-off};
}

// Points where tangents from a touch c. Radius must be positive.
vector<pt> tangentPoints(pt a, circle c){
    ld d = abs(a-c.O);
    if(d < c.r || c.r <= 0) return {};
    pt u = (a-c.O)/d;
    if(d == c.r) return {a};
    ld t = c.r/d;
    pt mid = c.O+(c.r*t)*u;
    pt off = (c.r*sqrt(((d-c.r)/d)*(1+t)))*perpV(u);
    if(mid+off == mid-off) return {mid};
    return {mid+off,mid-off};
}

ld sectorArea(circle c, ld angle){return c.r*c.r*angle/2.L;}
ld arcLength(circle c, ld angle){return c.r*angle;}

// Sector minus triangle for a circular segment. angle is the full central angle.
ld circleSegmentArea(ld r, ld angle){
    ld v = angle-sin(angle);
    if(angle < 0.01L){
        ld t = angle*angle;
        v = angle*t*(1.L/6-t/120+t*t/5040);
    }
    return r*r*v/2.L;
}

ld circleOverlapArea(circle c1, circle c2){
    ld d = abs(c1.O-c2.O), A = c1.r, B = c2.r;
    ld innerGap = d-abs(A-B), outerGap = min(A,B)-(d-max(A,B));
    if(outerGap <= 0) return 0;
    if(innerGap <= 0) return PI*min(A,B)*min(A,B);
    ld off = ((A-B)/d)*(A+B);
    ld h = circleHalfChord(d,A,B,innerGap,outerGap);
    return circleSegmentArea(A,2*atan2(h,(d+off)/2.L)) +
           circleSegmentArea(B,2*atan2(h,(d-off)/2.L));
}

circle diameterCircle(pt a, pt b){
    return {midpoint(a,b),abs(a-b)/2.L};
}

// Circle through three points. For a collinear triple, use the longest diameter.
circle circleFrom3Points(pt a, pt b, pt c){
    circle res;
    if(circumcircle(a,b,c,res)) return res;
    res = diameterCircle(a,b);
    if(abs(a-c)/2.L > res.r) res = diameterCircle(a,c);
    if(abs(b-c)/2.L > res.r) res = diameterCircle(b,c);
    return res;
}

// Minimum enclosing circle, randomized. Expected O(n), worst-case O(n^3).
circle minEnclosingCircle(vector<pt> points){
    if(points.empty()) return {{0,0},0};
    mt19937 rng(chrono::steady_clock::now().time_since_epoch().count());
    shuffle(All(points),rng);
    circle c = {points[0],0};
    int n = points.size();
    auto outside = [&](pt a){
        ld d = abs(a-c.O);
        return d-c.r > 8*numeric_limits<ld>::epsilon()*max(d,c.r);
    };
    for(int i = 0; i < n; i++) if(outside(points[i])){
        c = {points[i],0};
        for(int j = 0; j < i; j++) if(outside(points[j])){
            c = diameterCircle(points[i],points[j]);
            for(int k = 0; k < j; k++) if(outside(points[k]))
                c = circleFrom3Points(points[i],points[j],points[k]);
        }
    }
    for(pt a: points) c.r = max(c.r,abs(a-c.O));
    return c;
}

// If the coordinate macros clash with other snippets, undefine x and y after this section.
