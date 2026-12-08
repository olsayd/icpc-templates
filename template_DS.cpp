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


// DSU

const int MX = 1e6;
int parent[MX+1];
int sz[MX+1];

int find_set(int v) {
    if (v == parent[v]) return v;
    return parent[v] = find_set(parent[v]);
}

void make_set(int v) {
    parent[v] = v;
    sz[v] = 1;
}

void union_sets(int a, int b) {
    a = find_set(a);
    b = find_set(b);
    if (a != b) {
        if (sz[a] < sz[b]) swap(a, b);
        parent[b] = a;
        sz[a] += sz[b];
    }
}


// Lazy segment tree

typedef ll ST;
vector<ST> tree(4*MX+4, 0);
vector<ST> lazy(4*MX+4, 0);
ST ID = 0;

ST f(ST x, ST y){
	return x + y;
}

void push(int v, int tl, int tr){
	if(tl == tr || lazy[v] == 0) return;
	int tm = (tl + tr)/2;
	tree[v*2] += lazy[v]*(tm-tl+1);
	tree[v*2+1] += lazy[v]*(tr-tm);
	lazy[v*2] += lazy[v];
	lazy[v*2+1] += lazy[v];
	lazy[v] = 0;
}

void update(int v, int tl, int tr, int l, int r, ST value){
	if(l > r) return;
	if(tl == l && tr == r){
		tree[v] += value*(r-l+1);
		lazy[v] += value;
	}
	else{
		push(v, tl, tr);
		int tm = (tl + tr)/2;
		update(v*2, tl, tm, l, min(r, tm), value);
		update(v*2+1, tm+1, tr, max(tm + 1, l), r, value);
		tree[v] = f(tree[2*v], tree[2*v+1]);
	}
}

void build(int a[], int v, int tl, int tr){
	lazy[v] = 0;
	if(tr == tl) tree[v] = a[tr];
	else{
		int tm = (tr + tl)/2;
		build(a, v*2, tl, tm);
		build(a, v*2+1, tm+1, tr);
		tree[v] = f(tree[2*v], tree[2*v+1]);
	}
}

ST get(int v, int tl, int tr, int l, int r){
	if (l > r) return ID;
	push(v, tl, tr);
    if (l == tl && r == tr) return tree[v];
    int tm = (tl + tr) / 2;
    return f(get(v*2, tl, tm, l, min(r, tm)), get(v*2+1, tm+1, tr, max(l, tm+1), r));
}


// Feinwick tree

void update(ll t[], int n, int i, ll delta){
    for(;i <= n; i += i&-i) t[i] += delta;
}
 
ll query(ll t[], int i){
    ll sum = 0;
    for(;i > 0; i -= i&-i) sum += t[i];
    return sum;
}

ll query(ll t[], int l, int r) {
    if(l == 0) return query(t, r);
    return query(t, r) - query(t, l-1);
}


// Presistent segment tree

struct Vertex{
    Vertex *l, *r;
    ST val;
 
    Vertex(ST a) : l(nullptr), r(nullptr), val(a) {}
    Vertex(Vertex *l, Vertex *r) : l(l), r(r), val(0) {
        if(l) val += l->val;
        if(r) val += r->val;
    }
};
 
Vertex *build(vector<ST> &a, int tl, int tr){
    if(tl == tr) return new Vertex(a[tl]);
    int tm = (tl + tr)/2;
    return new Vertex(build(a, tl, tm), build(a, tm+1, tr));
}
 
Vertex *update(Vertex *v, int tl, int tr, int ind, ST value){
    if(tl == tr) return new Vertex(value);
    int tm = (tl + tr)/2;
    if(tm < ind) return new Vertex(v->l, update(v->r, tm+1, tr, ind, value));
    return new Vertex(update(v->l, tl, tm, ind, value), v->r);
}
 
ST get(Vertex *v, int tl, int tr, int l, int r){
    if(l > r) return ID;
    if(tl == l && tr == r) return v->val;
    int tm = (tl + tr)/2;
    return get(v->l, tl, tm, l, min(tm, r)) + get(v->r, tm+1, tr, max(tm+1, l), r);
}


// Sparse table

// Seed st[0][l..r], then build(l,r). All intervals are inclusive.
ll st[20][200001];
 
ll log2_floor(unsigned long long i) {
    return i ? __builtin_clzll(1) - __builtin_clzll(i) : -1;
}
 
ll get_min(int l, int r){
    int k = log2_floor(r - l + 1);
    return min(st[k][l], st[k][r - (1 << k) + 1]);
}

void build(int l, int r){
    for(int k = 1; (1 << k) <= r-l+1; k++)
        for(int i = l; i + (1 << k) - 1 <= r; i++)
            st[k][i] = min(st[k-1][i], st[k-1][i + (1 << (k-1))]);
}


// 2D Sparse table: copy log2_floor from above.
// Seed stt[0][0][1..n][1..m]. Queries are inclusive and 1-based.
// The table reserves about 382 MiB.

int n, m, stt[10][10][1001][1001];

void build(){
    for(int i = 1; i <= n; i++)
        for(int k = 1; k < 10; k++)
            for(int j = 1; j + (1<<k) - 1 <= m; j++)
                stt[0][k][i][j] = max(stt[0][k-1][i][j], stt[0][k-1][i][j + (1<<(k-1))]);
    for(int ki = 1; ki < 10; ki++)
        for(int i = 1; i + (1<<ki) - 1 <= n; i++)
            for(int kj = 0; kj < 10; kj++)
                for(int j = 1; j + (1<<kj) - 1<= m; j++)
                    stt[ki][kj][i][j] = max(stt[ki-1][kj][i][j], stt[ki-1][kj][i + (1 << (ki-1))][j]);
}

int get(int il, int jl, int ir, int jr){
    int kw = log2_floor(ir-il+1);
    int kl = log2_floor(jr-jl+1);
    return max(
        max(stt[kw][kl][il][jl], stt[kw][kl][il][jr-(1<<kl)+1]),
        max(stt[kw][kl][ir-(1<<kw)+1][jl], stt[kw][kl][ir-(1<<kw)+1][jr-(1<<kl)+1])
    );
}


// Monotonic stack

void monotonic_stack(){
    vector<int> a(n+1), l(n+1), r(n+1);
    stack<int> st;
    for(int i = 1; i <= n; i++){ // biggest index j that satisfies a[j] < a[i] and j =< i
        while(st.size() && a[st.top()] >= a[i]) st.pop();
        if(st.size()) l[i] = st.top()+1;
        else l[i] = 1;
        st.push(i);
    }
    while(st.size()) st.pop();
    for(int i = n; i >= 1; i--){ // smallest index j that satisfies a[j] < a[i] and j >= i
        while(st.size() && a[st.top()] >= a[i]) st.pop();
        if(st.size()) r[i] = st.top()-1;
        else r[i] = n;
        st.push(i);
    }
}

// Trie

struct Trie{

    struct Node{
        int children[26] = {};
        int cnt = 0;
        int pass = 0;
    };

    vector<Node> trie = {Node()};
    
    inline bool valid(int u){
        return u && trie[u].pass;
    }

    void insert(string s) {
        int u = 0;
        for(char c: s) {
            if(!trie[u].children[c-'a']){
                trie[u].children[c - 'a'] = trie.size();
                trie.push_back(Node());
            }
            trie[u].pass++;
            u = trie[u].children[c-'a'];
        }
        trie[u].pass++;
        trie[u].cnt++;
    }

    void erase(string s){
        if(!search(s)) return;
        int u = 0;
        for(char c: s) {
            trie[u].pass--;
            u = trie[u].children[c-'a'];
        }
        trie[u].pass--;
        trie[u].cnt--;
    }

    int search(string s){
        int u = 0;
        for(int i = 0; i < s.size(); i++) {
            if(valid(trie[u].children[s[i] - 'a'])) u = trie[u].children[s[i]-'a'];
            else return 0;
        }
        return trie[u].cnt;
    }

    int prefixCount(string s){
        int u = 0;
        for(int i = 0; i < s.size(); i++) {
            if(valid(trie[u].children[s[i] - 'a'])) u = trie[u].children[s[i]-'a'];
            else return 0;
        }
        return trie[u].pass;
    }

    void clear() {
        trie.clear();
        trie.push_back(Node());
    }
};


// Binary Trie

struct Trie{
    
    struct Node{
        int children[2] = {};
        int cnt = 0;
        int pass = 0;
    };

    vector<Node> trie = {Node()};
    int B;

    Trie(int b){
        B = b;
    }

    inline bool valid(int u) {
        return u && trie[u].pass;
    }

    void insert(ll x) {
        int u = 0;
        for(ll i = B; i >= 0; i--) {
            int c = (x >> i) & 1;
            if(!trie[u].children[c]){
                trie[u].children[c] = trie.size();
                trie.push_back(Node());
            }
            trie[u].pass++;
            u = trie[u].children[c];
        }
        trie[u].pass++;
        trie[u].cnt++;
    }


    void erase(ll x) {
        if(!search(x)) return;
        int u = 0;
        for(ll i = B; i >= 0; i--) {
            int c = (x >> i) & 1;
            trie[u].pass--;
            u = trie[u].children[c];
        }
        trie[u].pass--;
        trie[u].cnt--;
    }

    ll search(ll x) {
        int u = 0;
        for(ll i = B; i >= 0; i--) {
            int c = (x >> i) & 1;
            if(valid(trie[u].children[c])) u = trie[u].children[c];
            else return 0;
        }
        return trie[u].cnt;
    }

    ll prefixCount(ll x) {
        int u = 0;
        for(ll i = B; i >= 0; i--) {
            int c = (x >> i) & 1;
            if(valid(trie[u].children[c])) u = trie[u].children[c];
            else return 0;
        }
        return trie[u].pass;
    }

    ll maxXor(ll x) {
        ll ans = 0;
        int u = 0;
        for(ll i = B; i >= 0; i--) {
            int c = (x >> i) & 1;
            if(valid(trie[u].children[1 - c])) u = trie[u].children[1 - c], ans |= (1ll << i);
            else if(valid(trie[u].children[c])) u = trie[u].children[c];
            else break;
        }
        return ans;
    }
    
    void clear() {
        trie.clear();
        trie.push_back(Node());
    }
};