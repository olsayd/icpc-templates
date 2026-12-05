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

#include <ext/pb_ds/assoc_container.hpp>
#include <ext/pb_ds/tree_policy.hpp>
#include <ext/rope>
using namespace __gnu_pbds;
using namespace __gnu_cxx;

template<typename T>
using ordered_set = tree<T, null_type, less<T>, rb_tree_tag, tree_order_statistics_node_update>;

template<typename Key, typename Value>
using ordered_map = tree<Key, Value, less<Key>, rb_tree_tag, tree_order_statistics_node_update>;

template <class K, class V, class Hash = std::hash<K>, class Eq = std::equal_to<K>>
using ht = gp_hash_table<
    K, V, Hash, Eq,
    direct_mask_range_hashing<>,
    linear_probe_fn<>,
    hash_standard_resize_policy<
        hash_exponential_size_policy<>,
        hash_load_check_resize_trigger<>,
        true
    >
>;

struct custom_hash {
    static uint64_t splitmix64(uint64_t x) {
        x += 0x9e3779b97f4a7c15;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
        x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
        return x ^ (x >> 31);
    }

    template <class T>
    size_t operator()(const T& x) const {
        static const uint64_t FIXED_RANDOM =
            std::chrono::steady_clock::now().time_since_epoch().count();
        return splitmix64(static_cast<uint64_t>(std::hash<T>{}(x)) + FIXED_RANDOM);
    }
};


int main() {
    ordered_set<int> s;
    ordered_map<int, int> mp;
    ht<string, int, custom_hash> hashmp;
    ht<char, null_type, custom_hash> unorderdset;
    hashmp.resize(100); // speedup: input expected size#

    rope<char> r;
    r.append("hello");
    r.insert(2, "xyz"); // O(log N) mutation

    s.insert(10);
    s.insert(20);
    s.insert(30);

    cout << s.order_of_key(25) << "\n";  // Outputs: 2 (because 10 and 20 < 25)
    cout << *s.find_by_order(2) << "\n";  // Outputs: 30 (0 based indexing)
}

#pragma GCC optimize("Ofast,unroll-loops")
#pragma GCC target("sse,sse2,sse3,ssse3,sse4,popcnt,abm,mmx,avx,avx2,fma,tune=native")