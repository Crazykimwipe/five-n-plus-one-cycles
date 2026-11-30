import assert from 'node:assert/strict';

const K = Number(process.argv[2] ?? 4646);
assert.ok(Number.isSafeInteger(K) && K >= 3 && K <= 100000);
let power = 1n, bound = 0n, witness = 0;
for (let k=1; k<=K; k++) {
    power *= 5n;
    const ceilPower = 1n << BigInt(power.toString(2).length);
    const limit = (BigInt(k)*ceilPower/(ceilPower-power)-1n)/5n;
    if (limit > bound) { bound = limit; witness=k; }
}
const B = Number(bound);
assert.ok(Number.isSafeInteger(B) && B<=2**31);
// The shortcut map takes exactly a steps per cycle; 2^a <= 6^K.
const H = (6n**BigInt(K)).toString(2).length-1;
const w = 14, radix = 2**w, W = BigInt(w), mask = BigInt(radix-1);
const scales=[], offsets=[];
for (let r=0; r<radix; r++) {
    let x=r, factor=1;
    for (let j=0;j<w;j++) {
        if (x%2) {x=(5*x+1)/2; factor*=5;} else {x/=2;}
    }
    assert.ok(Number.isSafeInteger(factor) && Number.isSafeInteger(x));
    scales.push(BigInt(factor)); offsets.push(BigInt(x));
}
const safeJump = bound << W;
// Mark only after an orbit has been certified. A marked point cannot lie
// on an unknown cycle of length <=H meeting [1,B].
const cacheMax = Math.min(8*B, 240000000);
const good = new Uint8Array(1+Math.floor(cacheMax/8));
const known = x => (good[x>>>3] & (1<<(x&7))) !== 0;
const mark = x => {good[x>>>3] |= 1<<(x&7);};
const next = x => (x&1n) ? (5n*x+1n)>>1n : x>>1n;
const knownCycles=[];
for (const a of [1,13,17]) {
    const cycle=[];
    let x=BigInt(a);
    do {cycle.push(Number(x)); x=next(x);} while(x!==BigInt(a));
    assert.equal(Math.min(...cycle),a);
    for(const z of cycle) if(z<=cacheMax) mark(z);
    knownCycles.push(cycle);
}
let escapes=0, hits=0;
console.log(JSON.stringify({K,B,witness,H,knownCycles}));
for(let seed=1;seed<=B;seed+=2) {
    if(seed%5===0 || known(seed)) continue;
    let x=BigInt(seed), away=0;
    const path=[];
    // Once the same point <=B is seen again, its period can be measured.
    const small = new Map();
    let time=0;
    while(away<H) {
        if(x<=cacheMax) {
            const v=Number(x);
            if(known(v)) {hits++; break;}
            path.push(v);
            if(v<=B) {
                const before=small.get(v);
                if(before!==undefined) {
                    const period=time-before;
                    assert.ok(period>H,'unclassified short cycle at '+v+' with shortcut period '+period);
                    break;
                }
                small.set(v,time);
                away=0;
            }
        }
        if(x>safeJump) {
            // Every intermediate value is >= x/2^w > B.
            const r=Number(x & mask);
            x=(x>>W)*scales[r]+offsets[r];
            time+=w; away+=w;
        } else {
            if(x>bound) away++;
            x=next(x);
            time++;
        }
    }
    if(away>=H) escapes++;
    for(const v of path) mark(v);
}
console.log(JSON.stringify({allOddMinimaThrough:B,excludedOddPeriodsThrough:K,escapes,hits}));
