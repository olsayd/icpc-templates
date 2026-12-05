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

const int tsize = 2e5+1;
int parent[20][tsize];
int depth[tsize], tin[tsize], tout[tsize], flat[tsize], og[tsize];
bool visited[tsize];
vector<int> adj[tsize];
int timer = 0;

void dfs(int u = 1, int d = 0){
    visited[u] = true;
    tin[u] = ++timer;
    flat[tin[u]] = og[u];
    depth[u] = d;
    for(int v: adj[u]) if(!visited[v]){
        parent[0][v] = u;
        dfs(v, d + 1);
    }
    tout[u] = timer;
}

void buildparents(int n){
    for(int i = 1; i < 20; i++)
        for(int v = 1; v <= n; v++)
            parent[i][v] = parent[i-1][parent[i-1][v]];
}

bool isParent(int prnt, int chld){
    return (tin[chld] >= tin[prnt] && tout[chld] <= tout[prnt]) || !prnt;
}

int lca(int a, int b){
    if(isParent(a, b) || a == b) return a;
    if(isParent(b, a)) return b;
    if(depth[a] < depth[b]) swap(a, b);
    for(int i = 19; i >= 0; i--)
        if(depth[a] - (1<<i) >= depth[b]) a = parent[i][a];
    for(int i = 19; i >= 0; i--)
        if(parent[i][a] != parent[i][b]){ a = parent[i][a]; b = parent[i][b]; }
    return parent[0][a];
}

int dist(int a, int b){
    return depth[a] + depth[b] - 2*depth[lca(a, b)];
}