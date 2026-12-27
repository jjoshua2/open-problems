const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y){[x,y]=[y,x%y]}return x},lcm=(x,y)=>x/gcd(x,y)*y;
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},P=x=>Q(...x.split("/")), F=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),N=x=>[-x[0],x[1]],S=(x,y)=>F(x,N(y)),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],z=Q(0),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1];
if(a.n!==30||a.pairs.length!==228||a.G.length!==228||a.D.length!==228||a.D.some(r=>r.length!==228))throw Error("shape");
const G=a.G.map(P),A=a.D.map(r=>r.map(P));
if(!eq(G[0],Q(1,16)))throw Error("G00");
for(let i=0;i<228;i++){if(G[i][0]<=0n||A[i][i][0]<=0n)throw Error("positive metric");for(let j=0;j<228;j++)if(!eq(A[i][j],A[j][i]))throw Error("symmetry");}
let allPairs=new Set(a.pairs.map(x=>x.join(",")));if(allPairs.size!==228||a.pairs.some((p,i)=>i<196&&(p[0]!==Math.floor(i/14)||p[1]!==i%14)))throw Error("pair A");for(let j=14;j<30;j++)if(!allPairs.has("0,"+j)||!allPairs.has(j+",0"))throw Error("B shell");
for(let i=0;i<228;i++){let [m,n]=a.pairs[i],j=a.pairs.findIndex(p=>p[0]===n&&p[1]===m);if(j<0||!eq(G[i],G[j]))throw Error("swap metric");for(let k=0;k<228;k++){let [p,q]=a.pairs[k],l=a.pairs.findIndex(s=>s[0]===q&&s[1]===p);if(!eq(A[i][k],A[j][l]))throw Error("swap D");}}
function components(cap){let rem=new Set(Array.from({length:cap},(_,i)=>i)),comps=[];while(rem.size){let x=rem.values().next().value,cc=[x];rem.delete(x);for(let k=0;k<cc.length;k++)for(let j=0;j<cap;j++)if(rem.has(j)&&A[cc[k]][j][0]!==0n){cc.push(j);rem.delete(j)}cc.sort((a,b)=>a-b);comps.push(cc)}return comps}
function bareiss(cc,solve){let n=cc.length,L=1n;for(let i of cc)for(let j of cc)L=lcm(L,A[i][j][1]);if(solve)L=lcm(L,G[0][1]);let mat=cc.map(i=>cc.map(j=>A[i][j][0]*(L/A[i][j][1])).concat(solve?[i===0?G[0][0]*(L/G[0][1]):0n]:[])),piv=[],prev=1n;
for(let k=0;k<n;k++){let d=mat[k][k];if(d<=0n)throw Error("Bareiss nonpositive");piv.push(Q(d,prev*L));for(let i=k+1;i<n;i++){for(let j=k+1;j<mat[i].length;j++){let t=d*mat[i][j]-mat[i][k]*mat[k][j];if(t%prev)throw Error("not exact Bareiss");mat[i][j]=t/prev}mat[i][k]=0n;}prev=d}
if(!solve)return {n,piv};let q=Array(n).fill(z);for(let i=n-1;i>=0;i--){let v=Q(mat[i][n]);for(let j=i+1;j<n;j++)v=S(v,M(Q(mat[i][j]),q[j]));q[i]=D(v,Q(mat[i][i]))}return {n,L:L.toString(),q,piv}}
const out=[];for(let row of rows){const cap=row.cap,comps=components(cap),c0=comps.find(x=>x.includes(0));let s=bareiss(c0,true);for(let i=0;i<cap;i++){let v=z;for(let j=0;j<c0.length;j++)v=F(v,M(A[i][c0[j]],s.q[j]));if(!eq(v,i===0?G[0]:z))throw Error("residual mismatch")}
if(JSON.stringify(c0)!==JSON.stringify(row.idx)||s.q.some((v,i)=>!eq(v,P(row.q[i])))||s.piv.some((v,i)=>!eq(v,P(row.piv[i]))))throw Error("author mismatch");
let nPSD=s.n;for(let cc of comps)if(cc!==c0)nPSD+=bareiss(cc,false).n;
let x=s.q[0],n5=F(Q(-459,50),M(Q(3),x)),diff=F(Q(-9),M(Q(3),x)),target=Q(-7492682587325n,10n**12n),need=D(F(target,Q(9)),Q(3)),need5=D(F(target,Q(459,50)),Q(3)),short=S(need,x),short5=S(need5,x);
for(let [key,val] of Object.entries({diagonal:x,n5OrExteriorBoundary:n5,diffuseLimit:diff,target,requiredLimitReserve:need,requiredN5Reserve:need5,limitShortfall:short,actualShortfall:short5}))if(!eq(val,P(row[key])))throw Error("author numeric "+key);
if(cmp(n5,target)>=0n||cmp(diff,target)>=0n||cmp(short,z)<=0n||cmp(short5,z)<=0n)throw Error("nonwin");
const floor12=x=>{let n=x[0]*10n**12n,r=n/x[1];if(n<0n&&n%x[1])r--;return r.toString()};
out.push({cap,nComps:comps.length,sizes:comps.map(x=>x.length).sort((a,b)=>b-a),nPSD,seedComponent:s.n,residualRows:cap,qAndPivMatch:s.n,allNumericMatches:8,diagFloor12:floor12(x),n5Floor12:floor12(n5),diffuseFloor12:floor12(diff),limitShortfallFloor12:floor12(short),n5ShortfallFloor12:floor12(short5),LCMDigits:s.L.length});}
console.log(JSON.stringify(out,null,2));