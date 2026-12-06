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


vector<int> z_function(string s) {
    int n = s.size();
    vector<int> z(n);
    int l = 0, r = 0;
    for(int i = 1; i < n; i++) {
        if(i < r) {
            z[i] = min(r - i, z[i - l]);
        }
        while(i + z[i] < n && s[z[i]] == s[i + z[i]]) {
            z[i]++;
        }
        if(i + z[i] > r) {
            l = i;
            r = i + z[i];
        }
    }
    return z;
}

//////////////////////////////////////////////////////

vector<int> CountSort(vector<int> p, vector<int>c)
{
    int n=p.size();
    vector<int>cnt(n,0);
    for(auto x:c) cnt[x]++;
    vector<int>pos(n);
    vector<int>p_new(n);
    pos[0]=0;
    for(int i=1;i<n;i++)
        pos[i]=pos[i-1]+cnt[i-1];
    for(auto x:p)
    {
        int i=c[x];
        p_new[pos[i]]=x;
        pos[i]++;
    }
    return p_new;
}
vector<int>SuffixArray(string s) //O(nlogn)
{
    s+='$';
    int n=s.size();
    vector<pair<char,int>>a(n);
    for(int i=0;i<n;i++) a[i]={s[i],i};
    sort(a.begin(),a.end());
    vector<int>p(n),c(n);
    for(int i=0;i<n;i++) p[i]=a[i].S;
    c[p[0]]=0;
    for(int i=1;i<n;i++)
    {
        c[p[i]]=c[p[i-1]];
        if(a[i].F!=a[i-1].F) c[p[i]]++;
    }
    int k=0;
    while((1<<k)<n)
    {
        for(int i=0;i<n;i++) p[i]=(p[i]-(1<<k)+n)%n;   
        p=CountSort(p,c);
        vector<int>c_new(n);
        c_new[p[0]]=0;
        for(int i=1;i<n;i++)
        {
            pair<int,int>cur={c[p[i]],c[(p[i]+(1<<k))%n]};
            pair<int,int>prev={c[p[i-1]],c[(p[i-1]+(1<<k))%n]};
            c_new[p[i]]=c_new[p[i-1]];
            if(cur!=prev) c_new[p[i]]++;
        }
        c=c_new;
        k++;
    }
    return p;
    // to print the suffixes use s.substr(p[i],n-p[i])
}
vector<int> LCP(string s, vector<int>p, vector<int>c) //O(n)
{   //lcp(i,j) =min(lcp[pos[i]+1.... pos[j]])
    int n=p.size();
    vector<int>lcp(n);
    int k=0;
    for(int i=0;i<n-1;i++)
    {
        int pi=c[i];
        int j=p[pi-1];  // lcp[i]= lcp(s[i...n-1],s[j...n-1])
        while(s[i+k]==s[j+k]) k++;
        lcp[pi]=k;
        k=max(k-1,0);
    }
    return lcp;
}

ll CountUniqeSubstrings(vector<int> p, vector<int> lcp) //O(nlogn)  
{
    int n = p.size();
    ll ans = 0;
    for(int i = 1; i < n; i++)
        ans += (n - 1 - p[i]) - lcp[i];
    return ans;
}

// Using BS to find the range of occurences of pt in s, the range is in p so the indexes are p[i] for each mn<=i<=mx
pair<int,int> RangeOfOcc(string s, string pt, vector<int> p)
{
    int a = pt.size();
    int n = p.size();
    int l = 0, r = n - 1;
    int mn = n;
    
    while(l <= r)
    {
        int m = (l + r) / 2;
        // String view compare to prevent substring TLE dynamically allocating strings
        if(s.compare(p[m], a, pt) >= 0) {
            mn = m;
            r = m - 1;
        } else {
            l = m + 1;
        }
    }
    
    l = 0, r = n - 1;
    int mx = -1;
    while(l <= r)
    {
        int m = (l + r) / 2;
        if(s.compare(p[m], a, pt) <= 0) {
            mx = m;
            l = m + 1;
        } else {
            r = m - 1;
        }
    }
    
    if(mn <= mx && s.compare(p[mn], a, pt) == 0) return {mn, mx}; // Number of occurences=mx-mn+1;
    else return {-1, -1}; //No occurences
}

///////////////////////////////////////////////////

const int MAXLEN = 100005;
struct SuffixAutomaton {
    struct state {
        int len, link, firstpos;
        map<char, int> next;
        bool is_clone;
        vector<int> inv_link; // Inverse suffix links (for finding all occurrences)
    };

    state st[MAXLEN * 2];
    int cnt[MAXLEN * 2];
    int sz, last;
    
    // Variables to track state and prevent redundant calculations
    int str_len; 
    bool counts_propagated; 

    // [FIXED] Added init() to handle multiple test cases cleanly
    void init() {
        for (int i = 0; i < sz; i++) {
            st[i].next.clear();
            st[i].inv_link.clear();
            st[i].is_clone = false;
            cnt[i] = 0;
        }
        st[0].len = 0;
        st[0].link = -1;
        st[0].firstpos = -1;
        sz = 1;
        last = 0;
        str_len = 0;
        counts_propagated = false;
    }

    void sam_extend(char c) {
        int cur = sz++;
        cnt[cur] = 1; // for counting number of appearances of substrings
        st[cur].len = st[last].len + 1;
        st[cur].firstpos = st[cur].len - 1; // ans is: st[t].firstpos - p.length() + 1, first occurence of a substring p
        st[cur].is_clone = false; // [FIXED] Explicitly mark as original

        int p = last;
        while (p != -1 && !st[p].next.count(c)) {
            st[p].next[c] = cur;
            p = st[p].link;
        }

        if (p == -1) {
            st[cur].link = 0;
        } else {
            int q = st[p].next[c];
            if (st[p].len + 1 == st[q].len) {
                st[cur].link = q;
            } else {
                int clone = sz++;
                st[clone].len = st[p].len + 1;
                st[clone].next = st[q].next;
                st[clone].link = st[q].link;
                st[clone].firstpos = st[q].firstpos; 
                st[clone].is_clone = true; // [FIXED] Explicitly mark as clone

                while (p != -1 && st[p].next[c] == q) {
                    st[p].next[c] = clone;
                    p = st[p].link;
                }
                st[q].link = st[cur].link = clone;
            }
        }
        last = cur;
    }

    void build_sam(const string& s) {
        init();
        str_len = s.size();
        for (char c : s) sam_extend(c);
        
        // Build the inverse suffix link tree
        for (int v = 1; v < sz; v++) {
            st[st[v].link].inv_link.push_back(v);
        }
    }

    void propagate_counts() {
        if (counts_propagated) return; // [ADDED] Ensure this O(N) operation runs only once!

        vector<int> bucket(str_len + 1, 0);
        vector<int> order(sz);

        // O(N) Counting Sort
        for (int i = 1; i < sz; i++) bucket[st[i].len]++;
        for (int i = 1; i <= str_len; i++) bucket[i] += bucket[i - 1];
        for (int i = 1; i < sz; i++) order[--bucket[st[i].len]] = i;

        // Propagate counts down the suffix link tree
        for (int i = sz - 2; i >= 0; i--) {
            int v = order[i];
            cnt[st[v].link] += cnt[v];
        }
        counts_propagated = true;
    }

    long long get_diff_strings() { // Number of different substrings in O(N)
        long long tot = 0;
        for (int i = 1; i < sz; i++) tot += st[i].len - st[st[i].link].len;
        return tot;
    }

    long long get_tot_len_diff_substrings() { // Total length of all different substrings in O(N)
        long long tot = 0;
        for (int i = 1; i < sz; i++) {
            long long shortest = st[st[i].link].len + 1;
            long long longest = st[i].len;
            long long num_strings = longest - shortest + 1;
            tot += num_strings * (longest + shortest) / 2;
        }
        return tot;
    }

    // Takes a substring, returns the number of its occurences in s in O(p.length())
    int count_occurrences(const string& p) {
        propagate_counts();
        int v = 0;
        for (char c : p) {
            if (st[v].next.count(c)) {
                v = st[v].next[c];
            } else {
                return 0; // substring not found
            }
        }
        return cnt[v];
    }

    // helper function to gather positions
    void dfs_occurrences(int v, int p_length, vector<int>& res) {
        if (!st[v].is_clone) {
            res.push_back(st[v].firstpos - p_length + 1);
        }
        for (int u : st[v].inv_link) {
            dfs_occurrences(u, p_length, res);
        }
    }

    // returns a sorted vector of starting indices
    vector<int> get_all_occurrences(const string& p) {
        vector<int> res;
        int v = 0;
        for (char c : p) {
            if (st[v].next.count(c)) {
                v = st[v].next[c];
            } else {
                return res; // Pattern not found, return empty vector
            }
        }
        dfs_occurrences(v, p.length(), res);
        sort(res.begin(), res.end()); // if needed
        return res;
    }

    // Assuming SAM is already built with string S. Pass T as argument.
    string lcs(const string& T) { // longest common substring in O(T.length() * log(Alphabet))
        int v = 0, l = 0, best = 0, bestpos = 0;
        for (int i = 0; i < T.size(); i++) {
            while (v && !st[v].next.count(T[i])) {
                v = st[v].link;
                l = st[v].len;
            }
            if (st[v].next.count(T[i])) {
                v = st[v].next[T[i]];
                l++;
            }
            if (l > best) {
                best = l;
                bestpos = i;
            }
        }
        if (best == 0) return "";
        return T.substr(bestpos - best + 1, best);
    }

    // Find LCS of an array of multiple strings in O(K*log k + N_total * log(Alphabet))
    string lcs_multiple(vector<string>& strings) {
        if (strings.empty()) return "";
        if (strings.size() == 1) return strings[0];

        sort(strings.begin(), strings.end(), [](const string& a, const string& b) {
            return a.size() < b.size();
        });

        // 1. Build SAM on the first string
        build_sam(strings[0]);

        // min_len tracks the shortest maximum-match across ALL strings
        vector<int> min_len(sz);
        for (int i = 0; i < sz; i++) {
            min_len[i] = st[i].len;
        }

        // We need the topological order to push values up the link tree
        vector<int> bucket(str_len + 1, 0);
        vector<int> order(sz - 1);
        for (int i = 1; i < sz; i++) bucket[st[i].len]++;
        for (int i = 1; i <= str_len; i++) bucket[i] += bucket[i - 1];
        for (int i = 1; i < sz; i++) order[--bucket[st[i].len]] = i;

        // 2. Process each subsequent string
        for (int k = 1; k < strings.size(); k++) {
            vector<int> cur_len(sz, 0);
            int v = 0, l = 0;
            
            // Traverse the SAM with the current string
            for (char c : strings[k]) {
                while (v && !st[v].next.count(c)) {
                    v = st[v].link;
                    l = st[v].len;
                }
                if (st[v].next.count(c)) {
                    v = st[v].next[c];
                    l++;
                }
                // Record the maximum length matched at this state
                cur_len[v] = max(cur_len[v], l);
            }

            // 3. Propagate lengths UP the suffix link tree
            for (int i = sz - 2; i >= 0; i--) {
                int node = order[i];
                int link = st[node].link;
                
                // If a string matches at `node`, it matches at `link` (its suffix)
                if (link != -1) {
                    cur_len[link] = max(cur_len[link], min(st[link].len, cur_len[node]));
                }
                
                // Update the global minimum for this node
                min_len[node] = min(min_len[node], cur_len[node]);
            }
        }

        // 4. Find the state with the largest valid minimum length
        int best = 0, best_node = 0;
        for (int i = 1; i < sz; i++) {
            if (min_len[i] > best) {
                best = min_len[i];
                best_node = i;
            }
        }

        if (best == 0) return "";
        
        // 5. Extract the actual substring using firstpos!
        int end_pos = st[best_node].firstpos;
        return strings[0].substr(end_pos - best + 1, best);
    }

    string get_smallest_cyclic_shift(const string& s) {
        build_sam(s + s);
        int curr = 0;
        string res = "";
        for (int i = 0; i < s.size(); i++) {
            auto it = st[curr].next.begin(); // Smallest character transition
            res += it->first;
            curr = it->second;
        }
        return res;
    }

    int paths[MAXLEN * 2];
    string get_kth_substring(long long k, bool distinct) {
        if (!distinct) {
            propagate_counts();
        }

        vector<int> bucket(str_len + 1, 0), order(sz - 1);
        for (int i = 1; i < sz; i++) bucket[st[i].len]++;
        for (int i = 1; i <= str_len; i++) bucket[i] += bucket[i - 1];
        for (int i = 1; i < sz; i++) order[--bucket[st[i].len]] = i;

        for (int i = sz - 2; i >= 0; i--) {
            int u = order[i];
            paths[u] = distinct ? 1 : cnt[u]; // Base weight depends on flag
            for (auto& edge : st[u].next) {
                paths[u] += paths[edge.second];
            }
        }
        
        // Root doesn't count as a valid string, just sum its branches
        paths[0] = 0; 
        for (auto& edge : st[0].next) {
            paths[0] += paths[edge.second];
        }

        // K is larger than total possible substrings
        if (k > paths[0]) return ""; 

        string res = "";
        int curr = 0;
        while (k > 0) {
            for (auto& edge : st[curr].next) {
                char c = edge.first;
                int nxt = edge.second;
                
                if (k <= paths[nxt]) {
                    // The target is down this branch!
                    res += c;
                    k -= (distinct ? 1 : cnt[nxt]); // Subtract base weight of the state
                    curr = nxt;
                    break; // Move to the next depth level
                } else {
                    // Skip this entire branch
                    k -= paths[nxt]; 
                }
            }
        }
        return res;
    }
};
SuffixAutomaton sam;