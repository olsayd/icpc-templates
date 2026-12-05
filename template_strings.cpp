#include <bits/stdc++.h>
#define TT int _T;cin >> _T;while(_T--)
#define S second
#define F first
#define ll long long
#define ld long double
#define pb push_back
#define TLE ios_base::sync_with_stdio(false);cin.tie(NULL);cout.tie(NULL);
#define All(v) v.begin(),v.end()
#define INF 9223372036854775807
using namespace std;

const int MAXN = 1e6 + 5;
const ll HMOD = (1LL << 61) - 1;
ll HB, hpw[MAXN + 1];

inline ll hmul(ll a, ll b) {
    __int128 t = (__int128)a * b;
    ll r = (ll)(t & HMOD) + (ll)(t >> 61);
    return r >= HMOD ? r - HMOD : r;
}
inline ll hadd(ll a, ll b) { ll r = a + b; return r >= HMOD ? r - HMOD : r; }
inline ll hsub(ll a, ll b) { return a >= b ? a - b : a + HMOD - b; }


void initHash() {
    mt19937_64 rng(chrono::steady_clock::now().time_since_epoch().count());
    HB = uniform_int_distribution<ll>(1000, HMOD - 1)(rng);
    hpw[0] = 1;
    for (int i = 1; i <= MAXN; i++) hpw[i] = hmul(hpw[i - 1], HB);
}

struct StringHash {
    int n = 0;
    vector<ll> h;

    StringHash() = default;
    explicit StringHash(const string& s) { build(s); }

    void build(const string& s) {
        n = s.size();
        h.assign(n + 1, 0);
        for (int i = 0; i < n; i++)
            h[i + 1] = hadd(h[i], hmul((unsigned char)s[i] + 1, hpw[i]));
    }

    ll get(int l, int r) const { return hmul(hsub(h[r + 1], h[l]), hpw[MAXN - l]); }
    ll get() const { return get(0, n - 1); }
};



//Prefix function. Knuth–Morris–Pratt algorithm

vector<int> prefix_function(string s) { 
    int n = (int)s.length();
    vector<int> pi(n);
    for (int i = 1; i < n; i++) {
        int j = pi[i-1];
        while (j > 0 && s[i] != s[j]) j = pi[j-1];
        if (s[i] == s[j]) j++;
        pi[i] = j;
    }
    return pi;
}

vector<int> number_of_appearences(string s,vector<int>pi) {
    int n=s.size();
    vector<int> ans(n + 1);
    for (int i = 0; i < n; i++)
        ans[pi[i]]++;
    for (int i = n-1; i > 0; i--)
        ans[pi[i-1]] += ans[i];
    for (int i = 0; i <= n; i++)
        ans[i]++;
    return ans;
}
