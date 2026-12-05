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

const int MAXN = 1000005; 
const ll MOD = 1000000007; // Change to 998244353 if needed

// =========================================================================
// 1. BASIC NUMBER THEORY & MODULAR ARITHMETIC
// =========================================================================

// TASK: Fast Exponentiation | TC: O(log b)
ll fast_pow(ll a, ll b, ll m = MOD) {
    ll res = 1; a %= m;
    while (b) {
        if (b & 1) res = res * a % m;
        a = a * a % m;
        b >>= 1;
    }
    return res;
}

// TASK: Modular Inverse (Fermat's Little Theorem) | TC: O(log MOD)
ll mod_inv(ll n, ll m = MOD) { return fast_pow(n, m - 2, m); }

// =========================================================================
// 2. PRIMES, EULER TOTIENT (PHI), AND MOBIUS
// =========================================================================

int spf[MAXN], phi[MAXN], mobius[MAXN];

// TASK: Precompute SPF, Phi, and Mobius in one pass | TC: O(N log log N)
void build_sieve() {
    for (int i = 1; i < MAXN; i++) spf[i] = i, phi[i] = i;
    mobius[1] = 1;
    for (int i = 2; i < MAXN; i++) {
        if (spf[i] == i) {
            for (int j = i; j < MAXN; j += i) {
                if (spf[j] == j) spf[j] = i;
                phi[j] -= phi[j] / i;
            }
        }
        if (i / spf[i] % spf[i] == 0) mobius[i] = 0;
        else mobius[i] = -mobius[i / spf[i]];
    }
}

// TASK: Prime Factorization using SPF | TC: O(log X)
vector<pair<ll, ll>> get_factorization(ll x) {
    vector<pair<ll, ll>> factors;
    while (x > 1) {
        ll p = spf[x], count = 0;
        while (x % p == 0) count++, x /= p;
        factors.push_back({p, count});
    }
    return factors;
}

// TASK: Euler's Totient for single large N | TC: O(sqrt N)
ll get_phi_single(ll n) {
    ll res = n;
    for (ll i = 2; i * i <= n; i++) {
        if (n % i == 0) {
            while (n % i == 0) n /= i;
            res -= res / i;
        }
    }
    if (n > 1) res -= res / n;
    return res;
}

// =========================================================================
// 3. DIVISORS ANALYSIS (Storage, Sum, Product)
// =========================================================================

// TASK: Get all divisors of N (Unsorted) | TC: O(sqrt N)
vector<ll> get_divisors(ll n) {
    vector<ll> divs;
    for (ll i = 1; i * i <= n; i++) {
        if (n % i == 0) {
            divs.push_back(i);
            if (i * i != n) divs.push_back(n / i);
        }
    }
    return divs;
}

// TASK: Get Sum of Divisors from prime factors modulo M | TC: O(prime factors count)
ll get_divisors_sum(const vector<pair<ll, ll>>& factors) {
    ll sum = 1;
    for (auto p : factors) {
        ll prime = p.first, k = p.second;
        ll num = (fast_pow(prime, k + 1) - 1 + MOD) % MOD;
        ll den = mod_inv(prime - 1);
        sum = sum * (num * den % MOD) % MOD;
    }
    return sum;
}

// TASK: Get Product of Divisors dynamically modulo M | TC: O(prime factors count)
ll get_divisors_product(const vector<pair<ll, ll>>& factors) {
    ll product = 1, cnt_so_far = 1;
    for (auto p : factors) {
        ll prime = p.first, k = p.second;
        ll prev_pow = fast_pow(product, k + 1);
        ll current_pow = ((k * (k + 1) / 2) % (MOD - 1)) * cnt_so_far % (MOD - 1);
        ll current_term = fast_pow(prime, current_pow);
        product = prev_pow * current_term % MOD;
        cnt_so_far = cnt_so_far * (k + 1) % (MOD - 1);
    }
    return product;
}

// =========================================================================
// 4. COMBINATORICS (nCr, Derangements, Catalan)
// =========================================================================

ll fact[MAXN], inv[MAXN];

// TASK: Precompute Factorials & Inverses for nCr | TC: O(N)
void build_comb() {
    fact[0] = inv[0] = 1;
    for (int i = 1; i < MAXN; i++) fact[i] = fact[i - 1] * i % MOD;
    inv[MAXN - 1] = mod_inv(fact[MAXN - 1]);
    for (int i = MAXN - 2; i >= 1; i--) inv[i] = inv[i + 1] * (i + 1) % MOD;
}

// TASK: Calculate nCr | TC: O(1)
ll nCr(int n, int r) {
    if (r < 0 || r > n) return 0;
    return fact[n] * inv[r] % MOD * inv[n - r] % MOD;
}

// TASK: Catalan Number | TC: O(1)
ll catalan(int n) {
    return (nCr(2 * n, n) * mod_inv(n + 1)) % MOD;
}

// TASK: Derangements (Subfactorial) | TC: O(N)
ll derangement(int n) {
    if (n == 0) return 1; if (n == 1) return 0;
    ll a = 0, b = 1, c = 0;
    for (int i = 3; i <= n; i++) {
        c = (i - 1) * (a + b) % MOD;
        a = b; b = c;
    }
    return b;
}

// =========================================================================
// 5. FAST FIBONACCI (Without Matrices)
// =========================================================================

// TASK: Fast Doubling for Fibonacci. Returns {F(n), F(n+1)} | TC: O(log N)
pair<ll, ll> fib(ll n) {
    if (n == 0) return {0, 1};
    auto p = fib(n >> 1);
    ll c = p.first * (2 * p.second % MOD - p.first + MOD) % MOD;
    ll d = (p.first * p.first % MOD + p.second * p.second % MOD) % MOD;
    if (n & 1) return {d, (c + d) % MOD};
    return {c, d};
}

// =========================================================================
// 6. ADVANCED NUMBER THEORY (Miller-Rabin & CRT)
// =========================================================================

// TASK: Miller-Rabin Primality Test for up to 10^18 | TC: O(12 * log N)
bool is_prime(ll n) {
    if (n < 2) return false;
    int r = 0; ll d = n - 1;
    while ((d & 1) == 0) d >>= 1, r++;
    vector<ll> bases = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (ll a : bases) {
        if (n == a) return true;
        if (n % a == 0) return false;
        ll x = 1, base = a % n, exp = d;
        while (exp > 0) {
            if (exp & 1) x = (ll)((__int128)x * base % n);
            base = (ll)((__int128)base * base % n);
            exp >>= 1;
        }
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int i = 1; i < r; i++) {
            x = (ll)((__int128)x * x % n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

// TASK: Extended GCD | TC: O(log(min(a, b)))
ll extGCD(ll a, ll b, ll &x, ll &y) {
    if (b == 0) { x = 1; y = 0; return a; }
    ll x1, y1, d = extGCD(b, a % b, x1, y1);
    x = y1; y = x1 - y1 * (a / b);
    return d;
}

// TASK: Chinese Remainder Theorem (General Case) | TC: O(N * log(min(m)))
pair<ll, ll> solve_crt(const vector<ll>& rems, const vector<ll>& mods) {
    ll c_rem = rems[0], c_mod = mods[0];
    for (int i = 1; i < rems.size(); i++) {
        ll x, y, g = extGCD(c_mod, mods[i], x, y);
        if ((rems[i] - c_rem) % g != 0) return {-1, -1};
        ll lcm = (c_mod / g) * mods[i], fact = (rems[i] - c_rem) / g;
        x = (x % (mods[i] / g) + (mods[i] / g)) % (mods[i] / g);
        ll step = (ll)((__int128)x * fact % (mods[i] / g));
        c_rem = (c_rem + (ll)((__int128)step * c_mod % lcm)) % lcm;
        c_mod = lcm;
    }
    return {c_rem, c_mod};
}

// =========================================================================
// 7. LINEAR ALGEBRA (MATRIX OPERATIONS)
// =========================================================================

struct Matrix {
    int r, c;
    vector<vector<ll>> m;

    // Constructor: Creates an r x c matrix, supports Identity creation
    Matrix(int r, int c, bool is_identity = false) : r(r), c(c) {
        m.assign(r, vector<ll>(c, 0));
        if (is_identity) {
            for (int i = 0; i < min(r, c); i++) m[i][i] = 1;
        }
    }

    // Matrix Multiplication | TC: O(r * c * other.c)
    Matrix operator*(const Matrix& other) const {
        Matrix res(r, other.c);
        for (int i = 0; i < r; i++) {
            for (int k = 0; k < c; k++) {
                if (m[i][k] == 0) continue; 
                for (int j = 0; j < other.c; j++) {
                    res.m[i][j] = (res.m[i][j] + m[i][k] * other.m[k][j]) % MOD;
                }
            }
        }
        return res;
    }

    // Matrix Exponentiation | TC: O(r^3 * log(exp))
    Matrix power(ll exp) const {
        Matrix res(r, c, true);
        Matrix base = *this;
        while (exp > 0) {
            if (exp % 2 == 1) res = res * base;
            base = base * base;
            exp /= 2;
        }
        return res;
    }

    // Determinant 2x2 | TC: O(1)
    ll det2x2() const {
        return (m[0][0] * m[1][1] - m[0][1] * m[1][0] % MOD + MOD) % MOD;
    }

    // Determinant 3x3 | TC: O(1)
    ll det3x3() const {
        ll val = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
               - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
               + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        return (val % MOD + MOD) % MOD;
    }
};