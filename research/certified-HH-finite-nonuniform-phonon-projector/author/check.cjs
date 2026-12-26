const D=10n**15n;
const src=[
 ["32_A",32n,-1522825787547n*(D/250000000000n),-318821788668073n*(D/250000000000000n)],
 ["32_O",32n,-1522825787547n*(D/250000000000n),-334446788668073n*(D/250000000000000n)],
 ["504_A",504n,-304681709063n*(D/50000000000n),-1273247789903171n]];
function need(t,m){if(!t)throw Error(m)}
function isqrt(a){let l=0n,h=1n;while(h*h<=a)h*=2n;while(h-l>1n){let m=(h+l)>>1n;if(m*m<=a)l=m;else h=m}return l}
function sqrtUp(a){let s=isqrt(a);if(s*s<a)s++;need((s===0n||((s-1n)**2n<a))&&s*s>=a,"sqrt direction");return s}
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
function ratio(a,b){const g=gcd(a,b);return String(a/g)+"/"+String(b/g)}
function fracUp(a,b,d=12n){return (a*10n**d+b-1n)/b}
function fmt(a,d=12){const s=String(a).padStart(d+1,'0');return s.slice(0,-d)+'.'+s.slice(-d)}
const results=[];
for(const [id,N,u,kin] of src){
 const rows=[];let firstNonwin;
 for(let k=0n;k<=16n*N/25n;k++){
  // Exact A_k lower: optimum electronic doublon expectation d at each occupation expectation s.
  // At s<=N/64, d=32s and contribution (5-32)s; else d=N/2.
  const modeTerm=k*64n<=N?-27n*k*D:(5n*k+N/2n)*D-8n*sqrtUp(N*k*D*D);
  const A=N*kin-16n*N*(D/5n)+modeTerm;
  const gap=A-N*u, B=16n*N*(k+1n)*D*D;
  const pass=gap>0n; if(!pass&&firstNonwin===undefined)firstNonwin=Number(k);
  const cap=pass?B:B+0n, den=pass?B+gap*gap:B;
  if(pass)need(cap<den,"no strict");
  const simple=N*kin-16n*N*(D/5n)+5n*k*D-8n*sqrtUp(N*k*D*D);
  need(A>=simple,"onsite retention regressed");
  rows.push({k:String(k),lowerTotal:ratio(A,D),gapTotal:ratio(gap,D),capExact:ratio(cap,den),capUp12:fmt(fracUp(cap,den)),strict:pass,retainedOnsiteGain:ratio(A-simple,D)});
 }
 need(firstNonwin!==undefined,"missing endpoint control");
 results.push({id,N:String(N),upperPerSite:ratio(u,D),kineticPerSite:ratio(kin,D),firstNonwin,strictCount:rows.filter(r=>r.strict).length,rows});
}
console.log(JSON.stringify(results,null,2));
