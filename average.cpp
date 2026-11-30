// Exact local-block verifier. Compile with a C++17 compiler; OpenMP is optional.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using U32 = std::uint32_t;
constexpr unsigned width = 12;
constexpr U32 radix = 1u << width;
constexpr int scale = 256;
struct Jump { U32 factor, offset, odd; };
std::array<Jump,radix> jumps;

// An ordinary base 2^32 natural, used only above the small-integer threshold.
// For 12 shortcut steps the multiplier is at most 5^12 < 2^28.
struct Wide {
    std::vector<U32> d;
    explicit Wide(U64 x) : d{U32(x),U32(x>>32)} {
        if (!d.back()) d.pop_back();
    }
    bool exceeds(U64 limit) const {
        return d.size()>2 || value()>limit;
    }
    U64 value() const {
        return d[0] | (d.size()>1 ? U64(d[1])<<32 : U64(0));
    }
    unsigned advance() {
        const auto j = jumps[d[0] & (radix-1)];
        U64 carry=j.offset;
        for (std::size_t i=0;i<d.size();i++) {
            U32 shifted=d[i] >> width;
            if(i+1<d.size()) shifted |= d[i+1] << (32-width);
            const U64 digit=U64(shifted)*j.factor+carry;
            d[i]=U32(digit);
            carry=digit>>32;
        }
        if(carry) d.push_back(U32(carry));
        while(d.size()>1 && !d.back()) d.pop_back();
        return j.odd;
    }
};

enum Outcome { block, cannotReturn, observedKnown, unexpectedReturn };
Outcome classify(U64 seed, U64 K, U64 M) {
    const U64 scaled=scale*M;
    const U64 threshold=scaled*radix;
    U64 x=seed, odds=0;
    std::int64_t debt=0;
    for (;;) {
        if (x>threshold) {
            Wide y(x);
            while(y.exceeds(threshold)) {
                // Every state consumed in this block exceeds scale*M:
                // a shortcut step decreases its input by at most a factor 2.
                auto p=y.advance();
                odds+=p;
                debt-=std::int64_t(p)*(scale-1);
                if(debt<=0) return block;
                // A trailing run of even steps may lead to the next odd
                // state, so wait for strictly more than K odd transitions.
                if(odds>K) return cannotReturn;
            }
            x=y.value();
        }
        while ((x&1)==0) x>>=1;
        if(x==1 || x==13 || x==17) return observedKnown;
        if(x==seed && odds) return unexpectedReturn;
        if(odds>=K) return cannotReturn;
        debt+=std::int64_t(1+(scaled-1)/x)-scale;
        odds++;
        if(debt<=0) return block;
        // x <= threshold here. The caller checks the representable range.
        x=5*x+1;
        x >>= __builtin_ctzll(x);
    }
}

int main(int argc,char** argv) {
    if(argc!=3) {std::cerr<<"Usage: average K M (computed by bounds.py)\n"; return 2;}
    const U64 K=std::stoull(argv[1]), M=std::stoull(argv[2]);
    if(K==0 || K>100000 || M<2 || M>2200000000ull) return 2;
    // Upper bound on each debt increment, summed over the checked horizon.
    if(M>std::uint64_t(std::numeric_limits<std::int64_t>::max())/scale/(K+width)) return 2;
    for(U32 r=0;r<radix;r++) {
        U64 y=r, f=1, p=0;
        for(unsigned i=0;i<width;i++){
            if(y&1) {y=(5*y+1)/2; f*=5; p++;} else y/=2;
        }
        jumps[r]={U32(f),U32(y),U32(p)};
    }
    U64 blocks=0,periods=0,known=0,failures=0;
    #pragma omp parallel for schedule(dynamic,256) reduction(+:blocks,periods,known,failures)
    for(std::int64_t seed=1;seed<std::int64_t(M);seed+=2) {
        if(seed%5==0) continue; // No periodic orbit can contain a multiple of 5.
        switch(classify(seed,K,M)) {
            case block: blocks++; break;
            case cannotReturn: periods++; break;
            case observedKnown: known++; break;
            case unexpectedReturn: failures++; break;
        }
    }
    const U64 oddBelow=M/2, oddMultiplesOf5=((M-1)/5+1)/2;
    std::cout<<"K="<<K<<" M="<<M<<" blocks="<<blocks<<" nonperiodic="<<periods
             <<" reaches_known="<<known<<" unexpected="<<failures<<"\n";
    return failures==0 && blocks+periods+known==oddBelow-oddMultiplesOf5 ? 0 : 1;
}
