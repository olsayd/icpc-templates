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
    return (conj(a)*b).y;
}

// 1 = left, -1 = right, 0 = collinear (distance tolerance)
int orientation(pt a, pt b, pt c){
    if(sameP(a,b)) return 0;
    return sgn(cross((b-a)/abs(b-a), c-a));
}

ld p2pdist(pt a, pt b){
    return abs(a-b);
}

ld p2pdistSq(pt a, pt b){
    return norm(a-b);
}

pt unitV(pt a){
    if(abs(a) <= EPS) return {0,0};
    return a/abs(a);
}

pt perpV(pt a){
    return {-a.y,a.x};
}

pt midpoint(pt a, pt b){
    return (a+b)/2.L;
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
    if(abs(d) <= EPS) return {0,0};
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
    return abs(l1.d) > EPS && abs(l2.d) > EPS && abs(cross(unitV(l1.d),unitV(l2.d))) <= EPS;
}

bool perpendicular(line l1, line l2){
    return abs(l1.d) > EPS && abs(l2.d) > EPS && abs(dot(unitV(l1.d),unitV(l2.d))) <= EPS;
}

ld PlineRelation(pt a, line l){
    return cross(l.d, a-l.a);
}

pt projPline(pt a, line l){
    return l.a + projPV(a-l.a,l.d);
}

pt reflectedP(pt a, line l){
    return 2.L*projPline(a,l)-a;
}

ld p2linedist(pt a, line l){
    return abs(a-projPline(a,l));
}

bool pOnLine(pt a, line l){
    return p2linedist(a,l) <= EPS;
}

bool pOnSegment(pt a, line l){
    if(abs(l.d) <= EPS) return sameP(a,l.a);
    if(!pOnLine(a,l)) return false;
    ld t = dot(a-l.a,unitV(l.d));
    return t >= -EPS && t <= abs(l.d)+EPS;
}

bool pOnObject(pt a, line l){
    return l.finite ? pOnSegment(a,l) : pOnLine(a,l);
}

pt closestPonSegment(pt a, line l){
    if(abs(l.d) <= EPS) return l.a;
    ld t = dot(a-l.a,l.d)/norm(l.d);
    return l.a + clamp(t,0.L,1.L)*l.d;
}

ld p2segmentdist(pt a, line l){
    return abs(a-closestPonSegment(a,l));
}

ld p2objectdist(pt a, line l){
    return l.finite ? p2segmentdist(a,l) : p2linedist(a,l);
}

// 0 = none, 1 = one point, 2 = overlap or infinitely many
// p is only meaningful when the return value is 1
int lineIntersect(line l1, line l2, pt &p){
    if(abs(l1.d) <= EPS){
        p = l1.a;
        return pOnObject(p,l2);
    }
    if(abs(l2.d) <= EPS){
        p = l2.a;
        return pOnObject(p,l1);
    }
    pt u = unitV(l1.d), v = unitV(l2.d);
    ld c = cross(u,v);
    if(abs(c) <= EPS){
        if(!pOnLine(l2.a,l1)) return 0;
        if(!l1.finite && !l2.finite) return 2;
        if(!l1.finite || !l2.finite) return 2;
        ld a = dot(l2.a-l1.a,u), b = dot(l2.a+l2.d-l1.a,u);
        if(a > b) swap(a,b);
        ld lo = max(0.L,a), hi = min(abs(l1.d),b);
        if(lo > hi+EPS) return 0;
        if(hi-lo <= EPS){
            p = l1.a + (lo+hi)/2.L*u;
            return 1;
        }
        return 2;
    }
    ld t = cross(l2.a-l1.a,v)/c;
    ld s = cross(l2.a-l1.a,u)/c;
    p = l1.a+t*u;
    if(l1.finite && (t < -EPS || t > abs(l1.d)+EPS)) return 0;
    if(l2.finite && (s < -EPS || s > abs(l2.d)+EPS)) return 0;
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
    pt u = unitV(l1.d);
    ld a = dot(l2.a-l1.a,u), b = dot(l2.a+l2.d-l1.a,u);
    if(a > b) swap(a,b);
    return {l1.a+max(0.L,a)*u,l1.a+min(abs(l1.d),b)*u};
}

ld segment2segmentdist(line l1, line l2){
    if(segmentsIntersects(l1,l2)) return 0;
    return min({p2segmentdist(l1.a,l2),p2segmentdist(l1.a+l1.d,l2),
                p2segmentdist(l2.a,l1),p2segmentdist(l2.a+l2.d,l1)});
}

ld line2linedist(line l1, line l2){
    pt p;
    if(lineIntersect(l1,l2,p)) return 0;
    if(l1.finite && l2.finite) return segment2segmentdist(l1,l2);
    if(l1.finite) return min(p2linedist(l1.a,l2),p2linedist(l1.a+l1.d,l2));
    if(l2.finite) return min(p2linedist(l2.a,l1),p2linedist(l2.a+l2.d,l1));
    if(abs(l1.d) <= EPS) return p2linedist(l1.a,l2);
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
    pt p;
    if(lineIntersect(perpendicularBisector(a,b),perpendicularBisector(a,c),p) != 1 || orientation(a,b,c) == 0) return false;
    res = {p,abs(p-a)};
    return true;
}

bool incircle(pt a, pt b, pt c, circle &res){
    if(orientation(a,b,c) == 0) return false;
    ld A = abs(b-c), B = abs(a-c), C = abs(a-b);
    pt p = (A*a+B*b+C*c)/(A+B+C);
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
        if(pOnSegment(a,segmentFromPoints(b,c))) return 0;
        if((b.y > a.y) != (c.y > a.y)){
            ld dst = (b.x-a.x)+(a.y-b.y)*(c.x-b.x)/(c.y-b.y);
            if(dst > 0) res = !res;
        }
    }
    return res ? 1 : -1;
}

bool PinPolygon(pt a, const vector<pt> &polygon, bool boundary = true){
    int t = PpolygonRelation(a,polygon);
    return t == 1 || (boundary && t == 0);
}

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

// CCW, no repeated first point; removes collinear boundary points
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
    if(l == 0) return pOnSegment(a,segmentFromPoints(o,polygon[1])) ? 0 : -1;
    if(r == 0) return pOnSegment(a,segmentFromPoints(o,polygon.back())) ? 0 : -1;
    int lo = 1, hi = n-1;
    while(hi-lo > 1){
        int mid = (lo+hi)/2;
        if(orientation(o,polygon[mid],a) >= 0) lo = mid;
        else hi = mid;
    }
    int t = orientation(polygon[lo],polygon[hi],a);
    if(t == 0) return pOnSegment(a,segmentFromPoints(polygon[lo],polygon[hi])) ? 0 : -1;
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

// clips a polygon to the left of an infinite directed line
vector<pt> cutPolygon(const vector<pt> &polygon, line l){
    vector<pt> res;
    if(abs(l.d) <= EPS) return polygon;
    int n = polygon.size();
    pt u = unitV(l.d);
    for(int i = 0; i < n; i++){
        pt a = polygon[i], b = polygon[(i+1)%n];
        ld A = cross(u,a-l.a), B = cross(u,b-l.a);
        if(A >= -EPS) res.pb(a);
        if(sgn(A)*sgn(B) == -1) res.pb(a + A/(A-B)*(b-a));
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
    if(abs(l.d) <= EPS){
        if(PcircleRelation(l.a,c) == 0) res.pb(l.a);
        return res;
    }
    pt p = projPline(c.O,l);
    ld d = abs(c.O-p);
    if(d > c.r+EPS) return res;
    if(abs(c.r-d) <= EPS) res.pb(p);
    else{
        ld dst = sqrt(max(0.L,(c.r-d)*(c.r+d)));
        pt diff = dst*unitV(l.d);
        res.pb(p+diff);
        res.pb(p-diff);
    }
    if(l.finite) res.erase(remove_if(All(res),[&](pt a){return !pOnSegment(a,l);}),res.end());
    return res;
}

bool sameCircle(circle c1, circle c2){
    return sameP(c1.O,c2.O) && abs(c1.r-c2.r) <= EPS;
}

// empty also for identical positive-radius circles (check sameCircle)
vector<pt> circleCircleIntersect(circle c1, circle c2){
    ld d = abs(c1.O-c2.O);
    if(d <= EPS){
        if(c1.r <= EPS && c2.r <= EPS) return {c1.O};
        return {};
    }
    if(d > c1.r+c2.r+EPS || d < abs(c1.r-c2.r)-EPS) return {};
    ld a = ((c1.r-c2.r)*(c1.r+c2.r)+d*d)/(2*d);
    pt u = unitV(c2.O-c1.O);
    pt mid = c1.O+a*u;
    if(abs(d-c1.r-c2.r) <= EPS || abs(d-abs(c1.r-c2.r)) <= EPS) return {mid};
    ld h = sqrt(max(0.L,(c1.r-a)*(c1.r+a)));
    pt perp = h*perpV(u);
    if(h <= EPS) return {mid};
    return {mid+perp,mid-perp};
}

// points where tangents from a touch c (positive radius)
vector<pt> tangentPoints(pt a, circle c){
    ld d = abs(a-c.O);
    if(d < c.r-EPS || d <= EPS || c.r <= EPS) return {};
    if(abs(d-c.r) <= EPS) return {c.O+c.r*unitV(a-c.O)};
    ld angle = acos(clamp(c.r/d,-1.L,1.L));
    pt p = c.O+c.r*unitV(a-c.O);
    return {rotatedP(p,angle,c.O),rotatedP(p,-angle,c.O)};
}

ld sectorArea(circle c, ld angle){return c.r*c.r*angle/2.L;}
ld arcLength(circle c, ld angle){return c.r*angle;}

ld circleOverlapArea(circle c1, circle c2){
    ld d = abs(c1.O-c2.O), a = c1.r, b = c2.r;
    if(d >= a+b) return 0;
    if(d <= abs(a-b) || d <= EPS) return PI*min(a,b)*min(a,b);
    ld A = 2*acos(clamp((d*d+a*a-b*b)/(2*d*a),-1.L,1.L));
    ld B = 2*acos(clamp((d*d+b*b-a*a)/(2*d*b),-1.L,1.L));
    return max(0.L,(a*a*(A-sin(A))+b*b*(B-sin(B)))/2.L);
}

// minimum enclosing circle, expected O(n), randomized incremental
circle diameterCircle(pt a, pt b){
    return {midpoint(a,b),abs(a-b)/2.L};
}

circle circleFrom3Points(pt a, pt b, pt c){
    circle res;
    if(circumcircle(a,b,c,res)) return res;
    res = diameterCircle(a,b);
    if(abs(a-c)/2.L > res.r) res = diameterCircle(a,c);
    if(abs(b-c)/2.L > res.r) res = diameterCircle(b,c);
    return res;
}

circle minEnclosingCircle(vector<pt> points){
    if(points.empty()) return {{0,0},0};
    mt19937 rng(chrono::steady_clock::now().time_since_epoch().count());
    shuffle(All(points),rng);
    circle c = {points[0],0};
    int n = points.size();
    for(int i = 0; i < n; i++) if(PcircleRelation(points[i],c) == -1){
        c = {points[i],0};
        for(int j = 0; j < i; j++) if(PcircleRelation(points[j],c) == -1){
            c = diameterCircle(points[i],points[j]);
            for(int k = 0; k < j; k++) if(PcircleRelation(points[k],c) == -1)
                c = circleFrom3Points(points[i],points[j],points[k]);
        }
    }
    return c;
}
