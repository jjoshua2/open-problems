// Standalone GMP check. The only matrix data are literal edges on stdin.
// No reduced matrix, solver, floating-point calculation or iteration history.
#include <gmpxx.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Mask = unsigned;
constexpr unsigned precision_bits = 80;

static void require(bool ok, const string& why) {
    if (!ok) throw runtime_error(why);
}

static pair<mpz_class,mpz_class> read_pair(const string& line) {
    istringstream fields(line);
    string a, b, extra;
    require((fields >> a >> b) && !(fields >> extra), "need two integers");
    mpz_class left(a,10), right(b,10);
    require(left.get_str()==a && right.get_str()==b, "noncanonical integer");
    return {left,right};
}

struct Sector {
    mpz_class low, high;
    size_t reps = 0, rows = 0, swaps = 0;
    long low_mask = -1, high_mask = -1;
};

int main(int argc, char** argv) try {
    require(argc==4, "usage: full_rows WITNESSES N P|O < edges");
    int n=stoi(argv[2]);
    string boundary=argv[3];
    require(n>=4 && n<=24 && n%2==0 && (boundary=="P" || boundary=="O"), "unsupported graph");
    const bool periodic=boundary=="P";
    const bool auxiliary=n==10 && !periodic;
    const int start=auxiliary ? n/2 : 0;
    const Mask all=(Mask(1)<<n)-1;

    vector<Mask> edges;
    for (int j=0; j<n-1+int(periodic); ++j) {
        int left, right;
        require(bool(cin >> left >> right), "incomplete edge list");
        require((j<n-1 && left==j && right==j+1) ||
                (j==n-1 && left==n-1 && right==0), "unexpected edge");
        require((left^right)&1, "non-bipartite edge");
        edges.push_back((1U<<left)|(1U<<right));
    }
    string extra;
    require(cin.eof() || (!(cin>>extra) && cin.eof()), "trailing edge");
    vector<Sector> sectors(n/2+1);
    vector<unsigned> index(all+1);
    vector<mpz_class> coefficient(1);
    for (int k=start; k<=n/2; ++k) {
        string prefix=string(argv[1])+"/"+to_string(n)+boundary+"-"+to_string(k);
        Sector& s=sectors[k];
        ifstream bounds(prefix+".bounds"), data(prefix+".txt");
        string line;
        require(bool(getline(bounds,line)), "missing bounds "+prefix);
        auto [low,high]=read_pair(line);
        require(!getline(bounds,line) && bounds.eof(), "extra bounds");
        s.low=low; s.high=high;
        require(low<=high && (high-low)*mpz_class("100000000000000000000") < (mpz_class(1)<<precision_bits),
                "invalid enclosure width");
        while (getline(data,line)) {
            auto [mask,z]=read_pair(line);
            require(mask>=0 && mask<=all && z>0, "bad mask or weight");
            Mask a=mask.get_ui();
            require(__builtin_popcount(a)==k, "wrong sector");
            Mask b=0;
            for (int i=0; i<n; ++i) b |= ((a>>i)&1U)<<(n-1-i);
            unsigned id=coefficient.size();
            coefficient.push_back(z);
            ++s.reps;
            // Place a positive vector in BOTH weight k and weight n-k.
            // The latter has no extra minimum-mask constraint unless k=n/2.
            for (Mask v : {a,b}) {
                for (int j=0; j<(periodic?n:1); ++j) {
                    require(v>=a && (2*k!=n || (all^v)>=a), "not orbit minimum");
                    for (Mask w : {v,all^v}) {
                        require(index[w]==0 || index[w]==id, "overlapping orbits");
                        index[w]=id;
                    }
                    v=(v>>1)|((v&1U)<<(n-1));
                }
            }
        }
        require(data.eof() && s.reps, "missing or unreadable witness "+prefix);
    }

    mpz_class y, lower, upper;
    for (Mask x=0; x<=all; ++x) {
        int k=__builtin_popcount(x);
        k=min(k,n-k);
        if (k<start) continue;
        auto& s=sectors[k];
        ++s.rows;
        if (!index[x]) throw runtime_error("uncovered state "+to_string(x));
        const auto& z=coefficient[index[x]];
        y=0;
        int zz=0;
        for (Mask edge : edges) {
            Mask pair=x&edge;
            if (!pair || pair==edge) {
                ++zz;
            } else {
                --zz;
                ++s.swaps;
                Mask neighbor=x^edge;
                if (!index[neighbor]) throw runtime_error("uncovered neighbor");
                // Each swap has original coefficient +2 and changes the
                // parity of the down-spin count on even-index sites.
                mpz_submul_ui(y.get_mpz_t(),coefficient[index[neighbor]].get_mpz_t(),2);
            }
        }
        y+=zz*z;
        y<<=precision_bits;
        lower=y-s.low*z;
        upper=s.high*z-y;
        if (lower<0 || upper<0) throw runtime_error("row outside bounds "+to_string(x));
        // Equality of the submitted integers to the true floor/ceil
        // of the minimum/maximum scaled ratios, including exact integers.
        if (lower<z && s.low_mask<0) s.low_mask=x;
        if (upper<z && s.high_mask<0) s.high_mask=x;
    }
    for (int k=start; k<=n/2; ++k) {
        const Sector& s=sectors[k];
        require(s.low_mask>=0 && s.high_mask>=0, "dyadic endpoint not tight");
        cout<<k<<' '<<s.reps<<' '<<s.rows<<' '<<s.swaps<<' '
            <<s.low_mask<<' '<<s.high_mask<<' '<<s.low<<' '<<s.high<<'\n';
    }
    return 0;
} catch (const exception& e) {
    cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
}
