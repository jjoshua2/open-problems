function supplement(trial,res,author){
const ok=(x,m)=>{if(!x)throw Error(m)},Q=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b);
let old={num:trial.product.num,den:trial.product.den},v=res.ray;
function diff(a,b){let n=BigInt(a.num)*BigInt(b.den)-BigInt(b.num)*BigInt(a.den),d=BigInt(a.den)*BigInt(b.den);return[fl(n*Q,d),ce(n*Q,d)].map(String)}
let comparisons={gainStructured:diff(old,v.structured),gainMatched:diff(old,v.matched),gainOrdinary:diff(old,v.ordinary),advStructured:diff(v.matched,v.structured),matchedVsOrdinary:diff(v.ordinary,v.matched)};
for(let [k,x] of Object.entries(comparisons))ok(JSON.stringify(x)===JSON.stringify(author[k]),'difference');
ok(BigInt(comparisons.gainStructured[0])>=78457543669n&&BigInt(comparisons.gainMatched[0])>=78457543669n&&BigInt(comparisons.gainOrdinary[0])>=78457543669n&&BigInt(comparisons.advStructured[0])>=10000000000n,'gates');
let deficit=BigInt(v.structured.ticks[1])+12999780000000n;ok(String(deficit)===author.nominalDeficit,'nominal');
// End-point parity representatives in ternary, independent global occupied-list removal/insertion.
let tests=0,legal=0,exchange=0,diagonal=0;for(let k=0;k<729;k++){let digits=[],x=k;for(let i=0;i<6;i++){digits.push(x%3);x=Math.floor(x/3)}
let occ=digits.flatMap((d,i)=>d?[2*i+d-1]:[]);
function direct(A,from,to){let idx=A.indexOf(from);if(idx<0)return null;let B=A.filter((_,j)=>j!==idx);if(B.some(z=>Math.floor(z/2)===Math.floor(to/2)))return null;let r=B.filter(z=>z<to).length;B.splice(r,0,to);return{B,s:(idx+r)%2?-1:1}}
for(let s=0;s<2;s++){for(let dir=0;dir<2;dir++){let a=1,b=4,from=dir?a:b,to=dir?b:a,r=direct(occ,2*from+s,2*to+s);tests++;let compatible=digits[from]===s+1&&!digits[to];ok(!!r===compatible,'seam support');if(r){legal++;let pref=digits.slice(0,3).filter(Boolean).length,pa=digits[0]?1:0,pb=digits[3]?1:0,sg=(pref+pa+pb+dir)%2?-1:1;ok(sg===r.s,'seam parity')}}let a=direct(occ,2+1-s,2+s),b=a&&direct(a.B,8+s,8+1-s);exchange++;ok(!!b===(digits[1]===2-s&&digits[4]===s+1),'spin flip support');if(b)ok(a.s*b.s===1,'spin exchange parity');diagonal++;ok(Number(digits[1]===s+1&&digits[4]===2-s)===Number(occ.includes(2+s)&&occ.includes(8+1-s)),'density')}
}
ok(tests===2916&&legal===324&&exchange===1458&&diagonal===1458,'seam tally');
return{comparisons,nominalDeficit:String(deficit),seam:{tests,legal,exchange,diagonal},gates:{primary:'PASS all three',matched:'PASS',nominalEquality:'not a gate; deficit remains'}};
}
if(typeof module!=='undefined')module.exports=supplement;
