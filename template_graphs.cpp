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

int n, k;
vector<vector<int>> adj;
vector<int> match;
vector<bool> visited;


// O(V^3)
void floydWarshall(vector<vector<ll>> &dist) {
    int V = dist.size(); // dist initialized to INF/2ll
    for (int u = 1; u < V; u++) 
        for (int v = 1; v < V; v++) 
            for (int w = 1; w < V; w++) 
                dist[v][w] = min(dist[v][w], dist[v][u] + dist[u][w]);
}

// O(V*E)
vector<ll> bellmanFord(ll V, vector<vector<ll>> &edges, ll src) {
	vector<ll> dist(V, INF/2ll);         
	dist[src] = 0;                       
	for (ll i = 1; i <= V; i++)          
		for (vector<ll> edge : edges) {  
			ll u = edge[0];              
			ll v = edge[1];              
			ll wt = edge[2];
			if (dist[u] != INF/2ll && dist[u] + wt < dist[v]) {
                if(i == V) return {-1}; // negative cycle
                dist[v] = dist[u] + wt;
            }
		}
    return dist;
}


// O(V) = dfs
bool try_kuhn(int u) {
    if (visited[u]) return false;
    visited[u] = true;
    for (int v : adj[u])
        if (match[v] == -1 || try_kuhn(match[v])) {
            match[v] = u;
            return true;
        }
    return false;
}


// O(V*E) // choose minimum N to start with
// Min vertex cover = Max matching 
// V\(Min vertex cover) = Max independent set
int kuhn() {
    match.assign(k, -1);
    for (int v = 0; v < n; ++v) {
        visited.assign(n, false);
        try_kuhn(v);
    }
}


// O(VlogE)
vector<int> dijkstra(vector<vector<pair<int,int>>>& adj, int src) {
    int V = adj.size();
    priority_queue<pair<int, int>, vector<pair<int, int>>, greater<pair<int, int>>> pq;
    vector<int> dist(V, INT_MAX);
    dist[src] = 0;
    pq.emplace(0, src);
    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();  
        if(d > dist[u]) continue;
        for (auto [v, w] : adj[u]) 
            if (dist[u] + w < dist[v]) {
                dist[v] = dist[u] + w;
                pq.emplace(dist[v], v);
            }
    }
    return dist;
}

// 
// deg(v) even & graph connected(except isolated nodes) -> Euler circuit
// deg(v) odd for exactly 2 & graph connected -> Euler path
// O(V+E) // fills start by ref, returns {} if no path/circuit exists
vector<int> directed_euler_tour(vector<vector<int>>& adj, int &start) {
    int V = adj.size(), E = 0;
    vector<int> indeg(V, 0), outdeg(V, 0);
    for (int u = 0; u < V; u++)
        for (int v : adj[u]) indeg[v]++, outdeg[u]++, E++;
    // weak connectivity check on non-isolated vertices
    vector<vector<int>> und(V);
    for (int u = 0; u < V; u++)
        for (int v : adj[u]) und[u].pb(v), und[v].pb(u);
    int root = -1;
    for (int u = 0; u < V; u++) if (indeg[u] + outdeg[u] > 0) { root = u; break; }
    if (root != -1) {
        vector<bool> vis(V, false);
        stack<int> st; st.push(root); vis[root] = true;
        while (!st.empty()) {
            int u = st.top(); st.pop();
            for (int v : und[u]) if (!vis[v]) vis[v] = true, st.push(v);
        }
        for (int u = 0; u < V; u++)
            if (indeg[u] + outdeg[u] > 0 && !vis[u]) return {}; // disconnected
    } else return {}; // empty graph
    int plus1 = -1, minus1 = -1, bad = 0;
    for (int u = 0; u < V; u++) {
        int d = outdeg[u] - indeg[u];
        if (d == 1) { if (plus1 != -1) bad++; plus1 = u; }
        else if (d == -1) { if (minus1 != -1) bad++; minus1 = u; }
        else if (d != 0) bad++;
    }
    if (bad || (plus1 == -1) != (minus1 == -1)) return {}; // unbalanced -> no path/circuit
    start = (plus1 != -1) ? plus1 : root;
    vector<int> it(V, 0), path;
    stack<int> st;
    st.push(start);
    while (!st.empty()) {
        int u = st.top();
        if (it[u] < (int)adj[u].size()) st.push(adj[u][it[u]++]);
        else {
            path.pb(u);
            st.pop();
        }
    }
    reverse(All(path));
    if ((int)path.size() != E + 1) return {}; // safety net, shouldn't trigger if checks above hold
    return path;
}


// in(v) = out(v) & graph connected -> Euler circuit
// in(v) = out(v) ± 1 for exactly 2 & graph connected -> Euler path
// O(V+E) // adj[u] = {v, edge_id}, build with adj[u].pb({v,id}); adj[v].pb({u,id});
vector<int> undirected_euler_tour(vector<vector<pair<int,int>>>& adj, int E, int &start) {
    int V = adj.size();
    int root = -1;
    for (int u = 0; u < V; u++) if (!adj[u].empty()) { root = u; break; }
    if (root == -1) return {}; // empty graph
    vector<bool> vis(V, false);
    stack<int> st; st.push(root); vis[root] = true;
    while (!st.empty()) {
        int u = st.top(); st.pop();
        for (auto [v, id] : adj[u]) if (!vis[v]) vis[v] = true, st.push(v);
    }
    for (int u = 0; u < V; u++)
        if (!adj[u].empty() && !vis[u]) return {}; // disconnected
    int odd = 0;
    start = root;
    for (int u = 0; u < V; u++) if (adj[u].size() & 1) { odd++; start = u; }
    if (odd != 0 && odd != 2) return {}; // no euler path/circuit
    vector<int> it(V, 0), path;
    vector<bool> used(E, false);
    stack<int> st2;
    st2.push(start);
    while (!st2.empty()) {
        int u = st2.top();
        bool found = false;
        while (it[u] < (int)adj[u].size()) {
            auto [v, id] = adj[u][it[u]++];
            if (!used[id]) {
                used[id] = true;
                st2.push(v);
                found = true;
                break;
            }
        }
        if (!found) {
            path.pb(u);
            st2.pop();
        }
    }
    reverse(All(path));
    if ((int)path.size() != E + 1) return {};
    return path;
}
