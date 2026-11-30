// Independent implementation of reciprocal blocks. Small exact integers use
// the 53-bit mantissa; beyond that range use JavaScript's built-in BigInt.
import assert from 'node:assert/strict';
const K=21305, C=64;
let M=1, worst=0, five=1n, two=1n;
for(let k=1;k<=K;k++) {
    five*=5n;
    while(two<=five) two*=2n;
    const candidate=1+Number(BigInt(k)*two/(5n*(two-five)));
    if(candidate>M) { M=candidate; worst=k; }
}
assert.equal(M,48821971);
assert.equal(worst,17302);
const weight=C*M;
const cache=new Uint8Array(Math.ceil(M/8));
const contains=x=>(cache[Math.floor(x/8)] & (1<<(x%8)))!==0;
const record=x=>{cache[Math.floor(x/8)] |= 1<<(x%8);};
for(const start of [1,13,17]) {
    let x=start;
    do {
        record(x);
        x=5*x+1;
        while(x%2===0) x/=2;
    } while(x!==start);
}
const w=16,base=2**w,mask=BigInt(base-1);
const factor=[],tail=[],odd=[];
for(let r=0;r<base;r++) {
    let x=r, count=0;
    for(let i=0;i<w;i++) {
        if(x%2) {x=(5*x+1)/2; count++;} else x/=2;
    }
    factor.push(5n**BigInt(count)); tail.push(BigInt(x)); odd.push(count);
}
const bigLimit=2**49, bigLimitExact=BigInt(bigLimit);
assert.ok(bigLimit>=weight*base);
assert.ok(K*weight<Number.MAX_SAFE_INTEGER);
const split=Number(process.argv[2]??0), parts=Number(process.argv[3]??1);
assert.ok(Number.isInteger(parts)&&parts>=1&&parts<=64&&Number.isInteger(split)&&split>=0&&split<parts);

function classify(seed) {
    let x=seed, balance=0, count=0;
    for(;;) {
        if(x>bigLimit) {
            let y=BigInt(x);
            while(y>bigLimitExact) {
                const r=Number(y & mask);
                count+=odd[r];
                balance+=(C-1)*odd[r];
                y=(y>>16n)*factor[r]+tail[r];
                if(balance>=0) return 0;
                if(count>K) return 1;
            }
            x=Number(y);
        }
        // An even block boundary precedes the next odd state.
        while(x%2===0) x/=2;
        if(x<M && contains(x)) return 1;
        assert.ok(count===0 || x!==seed,'unexpected repeated seed '+seed);
        if(count>=K) return 1;
        // The floor here is exact: the numerator is <2^32. For a
        // noninteger quotient its distance to an integer is at least 1/x,
        // which exceeds the binary64 division error (<2^-52*weight/x).
        balance+=C-1-Math.floor((weight-1)/x);
        count++;
        if(balance>=0) return 0;
        const even=5*x+1;
        assert.ok(Number.isSafeInteger(even));
        const lo=even>>>0;
        x=lo ? even/2**(31-Math.clz32(lo & -lo)) : even/2**32;
    }
}
let paid=0, discarded=0;
for(let seed=1;seed<M;seed+=2) {
    if(seed%5===0) continue;
    // Independently certify the same small prefix in every optional shard.
    if(seed>=100000 && (seed>>1)%parts!==split) continue;
    if(classify(seed)===0) paid++;
    else {record(seed); discarded++;}
}
console.log({K,M,split,parts,paid,discarded});
