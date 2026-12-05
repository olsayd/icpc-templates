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


ll inv(vector<int> &a, int l, int r){ // count number of inversions recursively
    if(l == r) return 0;
    int mid = (l+r)/2;
    ll ret = inv(a, l, mid) + inv(a, mid+1, r);
    int i = l, j = mid+1;
    vector<int> b;
    while(i <= mid && j <= r){
        if(a[i] > a[j]) {
            ret += mid - i + 1;
            b.pb(a[j++]);
        }
        else b.pb(a[i++]);
    }
    while(i <= mid) b.pb(a[i++]);
    while(j <= r) b.pb(a[j++]);
    for(int i = 0; i < b.size(); i++) a[l + i] = b[i];
    return ret;
}

int main(){
    int a = 5;
    if(a > 0) [[likely]] {
        
    }
    else [[unlikely]] {
        
    }
    unsigned int x = 5;
    bit_width(x); // = 3
    bit_floor(x); // Output: 4
    bit_ceil(x);  // Output: 8
    rotr(x, 2); // 0100000..01
    rotl(x, 2); // ...10100

    vector<int> v = {1, 2, 3, 2, 4, 2};
    // Erase all instances of 2 instantly
    erase(v, 2); 

    // Erase all odd numbers using a lambda predicate
    erase_if(v, [](int x) { return x % 2 != 0; });
}