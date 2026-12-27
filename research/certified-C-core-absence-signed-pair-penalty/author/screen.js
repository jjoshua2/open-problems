const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);
const sqrt=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x){if(!(x*x<=n&&(x+1n)*(x+1n)>n))throw Error('sqrt bracket');return x}x=y}};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const occupied=m=>Array.from({length:10},(_,a)=>a).filter(a=>m>>a&1);
const min=(x,y)=>x.cmp(y)<0?x:y;
const max=(x,y)=>x.cmp(y)>0?x:y;function verifyB(pair,old){
const G=pair.G.map(q),D=pair.D.map(r=>r.map(q)),cat=pair.pairs.map(([i,j])=>+(i>=5)+ +(j>=5)),w=G.map((g,i)=>q(sqrt(q(10n**24n).div(g).fl())).mul([one,q('1/5'),q('1/40')][cat[i]])),shift=G.map(()=>zero),ix=cat.map((c,i)=>c? -1:i).filter(i=>i>=0);let erase=0;
for(let i=0;i<196;i++)for(let j=0;j<i;j++){if(D[i][j].cmp(D[j][i]))throw Error('sym');if(!cat[i]&&!cat[j]||!D[i][j].a)continue;let a=D[i][j].abs().mul(w[j]).div(w[i]),b=D[i][j].abs().mul(w[i]).div(w[j]);if(a.mul(b).cmp(D[i][j].mul(D[i][j])))throw Error('pair PSD');shift[i]=shift[i].add(a);shift[j]=shift[j].add(b);erase++}
const diag=D.map((r,i)=>r[i].add(shift[i])),H=ix.map(i=>ix.map(j=>i===j?diag[i]:D[i][j])),L=H.map((r,i)=>r.map((_,j)=>i===j?one:zero)),p=[];
for(let j=0;j<25;j++){let d=H[j][j];for(let k=0;k<j;k++)d=d.sub(L[j][k].mul(L[j][k]).mul(p[k]));if(d.cmp(0)<=0)throw Error('inverse LDL');p.push(d);for(let i=j+1;i<25;i++){let x=H[i][j];for(let k=0;k<j;k++)x=x.sub(L[i][k].mul(L[j][k]).mul(p[k]));L[i][j]=x.div(d)}}
const B=H.map(()=>Array(25).fill(zero));for(let c=0;c<25;c++){const y=[];for(let i=0;i<25;i++){let x=i===c?G[ix[c]]:zero;for(let k=0;k<i;k++)x=x.sub(L[i][k].mul(y[k]));y.push(x)}for(let i=24;i>=0;i--){let x=y[i].div(p[i]);for(let k=i+1;k<25;k++)x=x.sub(L[k][i].mul(B[k][c]));B[i][c]=x}}
const Qv=[zero,null,null],Q1=Array(5).fill(null);for(let i=0;i<196;i++)if(cat[i]){const x=G[i].div(diag[i]);if(x.cmp(0)<=0)throw Error('diag pos');Qv[cat[i]]=Qv[cat[i]]===null?x:min(Qv[cat[i]],x);if(cat[i]===1){const a=pair.pairs[i].find(x=>x<5);Q1[a]=Q1[a]===null?x:min(Q1[a],x)}}
for(let i=0;i<25;i++)for(let j=0;j<25;j++){const x=H[i].reduce((s,v,k)=>s.add(v.mul(B[k][j])),zero);if(x.cmp(i===j?G[ix[i]]:zero))throw Error('inverse residual')}
const str=x=>x.map(v=>v.str()),b={norm:pair.norm.slice(0,5),B:B.map(str),Q:str(Qv),Q1:str(Q1),t1:'1/5',t2:'1/40',weights:str(w),shifts:str(shift),diag:str(diag)};
if(JSON.stringify(b)!==JSON.stringify(old))throw Error('old B mismatch');return {b,erase,inversePivots:25,inverseResiduals:625};}
function build(b,nu,nd){
const norms=b.norm.map(q),B=b.B.map(r=>r.map(q)),Q1=b.Q1.map(q),Q2=q(b.Q[2]),pairs=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)pairs.push([i,j]);
const V=pairs.map(([i,j])=>pairs.map(([k,l])=>{let v=zero;if((i<5)===(k<5)&&(j<5)===(l<5))v=v.add(B[(i%5)*5+j%5][(k%5)*5+l%5]);if((i<5)===(l<5)&&(j<5)===(k<5))v=v.sub(B[(i%5)*5+j%5][(l%5)*5+k%5]);return v.mul(6)}));
function phase(a,b,rest){let n=0;for(const r of rest)n+=+(r<a)+ +(r<b);return n%2?-1:1}
const blocks=[];for(let u=0;u<=Math.min(nu,5);u++)for(let d=0;d<=Math.min(nd,5);d++){
const masks=Array.from({length:1024},(_,i)=>i).filter(m=>pop(m&31)===u&&pop(m>>5)===d),M=new Map(masks.map((m,i)=>[m,i])),H=masks.map(()=>masks.map(()=>zero)),G=masks.map(m=>occupied(m).reduce((s,i)=>s.mul(norms[i%5]),one));
for(let c=0;c<masks.length;c++){const m=masks[c],o=occupied(m),sum=o.reduce((s,i)=>s.add(Q1[i%5]),zero),rr=nu+nd-u-d;let e=null;
for(let n=0;n<=rr;n++){if(Math.max(0,n-Math.min(9,nd-d))>Math.min(n,9,nu-u))continue;let x=q(-36*n).div(18).add(q(-36*(rr-n)).div(32)).add(sum.mul(6*n)).add(Q2.mul(6*n*(n-1)).div(2));e=e===null?x:min(e,x)}
H[c][c]=e.add(o.reduce((s,i)=>s.add(i%5===0?q(-36).div(2):q(-36).div(8)),zero));
for(let k=0;k<pairs.length;k++){const [a,b]=pairs[k];if(!(m>>a&1)||!(m>>b&1))continue;const rem=m^(1<<a)^(1<<b),rest=occupied(rem),p1=phase(a,b,rest);for(let l=0;l<pairs.length;l++){if(!V[l][k].a)continue;const [i,j]=pairs[l];if((rem>>i&1)||(rem>>j&1))continue;const row=M.get(rem|(1<<i)|(1<<j));if(row===undefined)throw Error('CAR sector');H[row][c]=H[row][c].add(V[l][k].mul(p1*phase(i,j,rest)))}}}
for(let i=0;i<H.length;i++)for(let j=0;j<i;j++)if(H[i][j].mul(G[i]).cmp(H[j][i].mul(G[j])))throw Error('metric sym');blocks.push({u,d,masks,H,G})}return blocks}
function certify(blocks,lam,t,mode,author){
const rows=[];let pivots=0,metric=0;
for(let b of blocks){const {u,d,masks,H,G}=b,n=masks.length,pen=masks.map(m=>{const c=+(!!(m&1)) + +(!!(m&32));return q(lam).mul(mode==='empty'?+(c===0):mode==='deficiency'?2-c:+(c<2))}),di=H.map((r,i)=>r[i].sub(pen[i])),minD=di.reduce(min),minMask=masks[di.findIndex(x=>!x.cmp(minD))],A=H.map((r,i)=>r.map((v,j)=>(i===j?di[i].sub(t):v).mul(G[i])));
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){if(A[i][j].cmp(A[j][i]))throw Error('penalty sym');metric++}
const K=A.map((r,i)=>r.map((v,j)=>v.mul(10n**12n).fl()-(i===j?BigInt(n):0n))),seen=new Set(),parts=[];
for(let i=n-1;i>=0;i--){if(seen.has(i))continue;const part=[i];seen.add(i);for(let k=0;k<part.length;k++)for(let j=n-1;j>=0;j--)if(!seen.has(j)&&K[part[k]][j]){part.push(j);seen.add(j)}parts.push(part)}
let pass=true,ps=[];for(let part of parts){const V=part.map(i=>part.map(j=>K[i][j]));let last=1n;for(let k=0;k<V.length;k++){let p=V[k][k];if(p<=0n){pass=false;break}ps.push(p.toString().length);for(let i=k+1;i<V.length;i++)for(let j=k+1;j<=i;j++){let z=V[i][j]*p-V[i][k]*V[j][k];if(z%last)throw Error('nonexact division');V[i][j]=z/last;V[j][i]=V[i][j]}last=p}if(!pass)break}
pivots+=ps.length;rows.push({u,d,n,pass,minD:minD.str(),minMask,components:parts.map(x=>x.length),pivotDigits:ps})}
return {mode,lam,t,pass:rows.every(r=>r.pass),pivots,metric,rows};}
function numerical(blocks,lam,mode){const cv=x=>Number(x.mul(10n**14n).fl())/1e14,lambda=cv(q(lam)),rows=[];for(let b of blocks){const {u,d,masks,H,G}=b,n=H.length,gg=G.map(x=>Math.sqrt(cv(x))),pen=masks.map(m=>{const c=+(!!(m&1))+ +(!!(m&32));return lambda*(mode==='empty'?+(c===0):mode==='deficiency'?2-c:+(c<2))}),A=H.map((r,i)=>r.map((v,j)=>cv(v)*gg[i]/gg[j]-(i===j?pen[i]:0)));function pos(t){const L=A.map(r=>r.slice());for(let j=0;j<n;j++){let z=L[j][j]-t;if(!(z>0))return false;let d=Math.sqrt(z);for(let i=j+1;i<n;i++)L[i][j]/=d;for(let i=j+1;i<n;i++)for(let k=j+1;k<=i;k++)L[i][k]-=L[i][j]*L[k][j]}return true}let lo=-150,hi=100;for(let k=0;k<45;k++){let t=(lo+hi)/2;if(pos(t))lo=t;else hi=t}rows.push({u,d,n,lo,hi})}rows.sort((a,b)=>a.lo-b.lo);return {lam,mode,min:rows[0],rows};}
function screen(pair,bounds){const z=verifyB(pair,bounds[1]);const cs=[[3,3],[4,2],[5,1],[6,0]].map(([u,d])=>build(z.b,u,d));const cases=[['0','absence'],['45/4','absence'],['45/2','empty'],['45/4','deficiency'],['20','absence'],['40','empty'],['20','deficiency']];let r=cases.map(([l,m])=>({l,m,sector:cs.slice(0,2).map(x=>numerical(x,l,m))}));return {r,spin:cs.slice(2).map(x=>numerical(x,'0','absence'))}}
if(typeof module!=='undefined')module.exports={screen};
