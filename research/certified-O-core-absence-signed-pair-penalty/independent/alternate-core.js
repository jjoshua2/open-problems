const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);
const sqrt=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x){if(!(x*x<=n&&(x+1n)*(x+1n)>n))throw Error('sqrt bracket');return x}x=y}};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const occupied=m=>Array.from({length:10},(_,a)=>a).filter(a=>m>>a&1);
const min=(x,y)=>x.cmp(y)<0?x:y;
const max=(x,y)=>x.cmp(y)>0?x:y;function verifyB(pair,old){
const G=pair.G.map(q),D=pair.D.map(r=>r.map(q)),cat=pair.pairs.map(([i,j])=>+(i>=5)+ +(j>=5)),w=G.map((g,i)=>q(sqrt(q(10n**24n).div(g).fl())).mul([one,q('3/20'),q('1/20')][cat[i]])),shift=G.map(()=>zero),ix=cat.map((c,i)=>c? -1:i).filter(i=>i>=0);let erase=0;
for(let i=0;i<196;i++)for(let j=0;j<i;j++){if(D[i][j].cmp(D[j][i]))throw Error('sym');if(!cat[i]&&!cat[j]||!D[i][j].a)continue;let a=D[i][j].abs().mul(w[j]).div(w[i]),b=D[i][j].abs().mul(w[i]).div(w[j]);if(a.mul(b).cmp(D[i][j].mul(D[i][j])))throw Error('pair PSD');shift[i]=shift[i].add(a);shift[j]=shift[j].add(b);erase++}
const diag=D.map((r,i)=>r[i].add(shift[i])),H=ix.map(i=>ix.map(j=>i===j?diag[i]:D[i][j])),L=H.map((r,i)=>r.map((_,j)=>i===j?one:zero)),p=[];
for(let j=0;j<25;j++){let d=H[j][j];for(let k=0;k<j;k++)d=d.sub(L[j][k].mul(L[j][k]).mul(p[k]));if(d.cmp(0)<=0)throw Error('inverse LDL');p.push(d);for(let i=j+1;i<25;i++){let x=H[i][j];for(let k=0;k<j;k++)x=x.sub(L[i][k].mul(L[j][k]).mul(p[k]));L[i][j]=x.div(d)}}
const B=H.map(()=>Array(25).fill(zero));for(let c=0;c<25;c++){const y=[];for(let i=0;i<25;i++){let x=i===c?G[ix[c]]:zero;for(let k=0;k<i;k++)x=x.sub(L[i][k].mul(y[k]));y.push(x)}for(let i=24;i>=0;i--){let x=y[i].div(p[i]);for(let k=i+1;k<25;k++)x=x.sub(L[k][i].mul(B[k][c]));B[i][c]=x}}
const Qv=[zero,null,null],Q1=Array(5).fill(null);for(let i=0;i<196;i++)if(cat[i]){const x=G[i].div(diag[i]);if(x.cmp(0)<=0)throw Error('diag pos');Qv[cat[i]]=Qv[cat[i]]===null?x:min(Qv[cat[i]],x);if(cat[i]===1){const a=pair.pairs[i].find(x=>x<5);Q1[a]=Q1[a]===null?x:min(Q1[a],x)}}
for(let i=0;i<25;i++)for(let j=0;j<25;j++){const x=H[i].reduce((s,v,k)=>s.add(v.mul(B[k][j])),zero);if(x.cmp(i===j?G[ix[i]]:zero))throw Error('inverse residual')}
const str=x=>x.map(v=>v.str()),b={norm:pair.norm.slice(0,5),B:B.map(str),Q:str(Qv),Q1:str(Q1),t1:'3/20',t2:'1/20',weights:str(w),shifts:str(shift),diag:str(diag)};
if(JSON.stringify(b)!==JSON.stringify(old))throw Error('old B mismatch');return {b,erase,inversePivots:25,inverseResiduals:625};}
function build(b,nu,nd){
const norms=b.norm.map(q),B=b.B.map(r=>r.map(q)),Q1=b.Q1.map(q),Q2=q(b.Q[2]),pairs=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)pairs.push([i,j]);
const V=pairs.map(([i,j])=>pairs.map(([k,l])=>{let v=zero;if((i<5)===(k<5)&&(j<5)===(l<5))v=v.add(B[(i%5)*5+j%5][(k%5)*5+l%5]);if((i<5)===(l<5)&&(j<5)===(k<5))v=v.sub(B[(i%5)*5+j%5][(l%5)*5+k%5]);return v.mul(8)}));
function phase(a,b,rest){let n=0;for(const r of rest)n+=+(r<a)+ +(r<b);return n%2?-1:1}
const blocks=[];for(let u=0;u<=Math.min(nu,5);u++)for(let d=0;d<=Math.min(nd,5);d++){
const masks=Array.from({length:1024},(_,i)=>i).filter(m=>pop(m&31)===u&&pop(m>>5)===d),M=new Map(masks.map((m,i)=>[m,i])),H=masks.map(()=>masks.map(()=>zero)),G=masks.map(m=>occupied(m).reduce((s,i)=>s.mul(norms[i%5]),one));
for(let c=0;c<masks.length;c++){const m=masks[c],o=occupied(m),sum=o.reduce((s,i)=>s.add(Q1[i%5]),zero),rr=nu+nd-u-d;let e=null;
for(let n=0;n<=rr;n++){if(Math.max(0,n-Math.min(9,nd-d))>Math.min(n,9,nu-u))continue;let x=q(-64*n).div(18).add(q(-2*(rr-n))).add(sum.mul(8*n)).add(Q2.mul(4*n*(n-1)));e=e===null?x:min(e,x)}
H[c][c]=e.add(o.reduce((s,i)=>s.add(i%5===0?-32:-8),zero));
for(let k=0;k<pairs.length;k++){const [a,b]=pairs[k];if(!(m>>a&1)||!(m>>b&1))continue;const rem=m^(1<<a)^(1<<b),rest=occupied(rem),p1=phase(a,b,rest);for(let l=0;l<pairs.length;l++){if(!V[l][k].a)continue;const [i,j]=pairs[l];if((rem>>i&1)||(rem>>j&1))continue;const row=M.get(rem|(1<<i)|(1<<j));if(row===undefined)throw Error('CAR sector');H[row][c]=H[row][c].add(V[l][k].mul(p1*phase(i,j,rest)))}}}
for(let i=0;i<H.length;i++)for(let j=0;j<i;j++)if(H[i][j].mul(G[i]).cmp(H[j][i].mul(G[j])))throw Error('metric sym');blocks.push({u,d,masks,H,G})}return blocks}
function certify(blocks,lam,t,mode,author){
const rows=[];let pivots=0,metric=0;
for(let b of blocks){const {u,d,masks,H,G}=b,n=masks.length,pen=masks.map(m=>{const c=+(!!(m&1)) + +(!!(m&32));return lam*(mode==='empty'?+(c===0):mode==='deficiency'?2-c:+(c<2))}),di=H.map((r,i)=>r[i].sub(pen[i])),minD=di.reduce(min),minMask=masks[di.findIndex(x=>!x.cmp(minD))],A=H.map((r,i)=>r.map((v,j)=>(i===j?di[i].sub(t):v).mul(G[i])));
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){if(A[i][j].cmp(A[j][i]))throw Error('penalty sym');metric++}
const K=A.map((r,i)=>r.map((v,j)=>v.mul(10n**12n).fl()-(i===j?BigInt(n):0n))),seen=new Set(),parts=[];
for(let i=n-1;i>=0;i--){if(seen.has(i))continue;const part=[i];seen.add(i);for(let k=0;k<part.length;k++)for(let j=n-1;j>=0;j--)if(!seen.has(j)&&K[part[k]][j]){part.push(j);seen.add(j)}parts.push(part)}
let pass=true,ps=[];for(let part of parts){const V=part.map(i=>part.map(j=>K[i][j]));let last=1n;for(let k=0;k<V.length;k++){let p=V[k][k];if(p<=0n){pass=false;break}ps.push(p.toString().length);for(let i=k+1;i<V.length;i++)for(let j=k+1;j<=i;j++){let z=V[i][j]*p-V[i][k]*V[j][k];if(z%last)throw Error('nonexact division');V[i][j]=z/last;V[j][i]=V[i][j]}last=p}if(!pass)break}
const r=author.results.find(x=>x.u===u&&x.d===d);if(!r||r.n!==n||r.diagMin!==minD.str()||r.diagMask!==minMask||r.diagBelow!==(minD.cmp(t)<0)||pass!==r.pass)throw Error('receipt mismatch '+[u,d,lam,mode,pass,r?.pass]);pivots+=ps.length;rows.push({u,d,n,pass,minD:minD.str(),minMask,components:parts.map(x=>x.length),pivotDigits:ps})}
return {mode,lam,t,pass:rows.every(r=>r.pass),pivots,metric,rows};}
function probability(d,m){let x=q(m).mul(2),e=one,z=one;for(let j=1;j<=80;j++){z=z.mul(x).div(j);e=e.add(z)}let s=one.sub(one.add(x).add(x.mul(x).div(2)).div(e)),S=10n**18n,rt=(v,h)=>q(sqrt(v.mul(S*S).fl())+BigInt(h)).div(S),angle=s.mul(rt(d,0)).sub(rt(one.sub(s.mul(s)),1).mul(rt(one.sub(d),1))),lo=max(zero,angle);return {ZR:m,s:s.str(),angle:angle.str(),prob:lo.mul(lo).str()}}
function physicalCheck(p,prior,shell){const U=q(prior.trial[1].best.E),L=q('-4033/50'),cost=U.sub(L),d=one.sub(cost.div(20)),mean=q(2).sub(cost.div(20)),empty=cost.div(40),spin2=one.sub(d).mul('3/4'),gain=d.sub(prior.reserves[3].best.d),S3deficit=U.sub('-321/4');let scalars={U:U.str(),L:L.str(),d:d.str(),mean:mean.str(),empty:empty.str(),spin2:spin2.str(),gain:gain.str(),S3deficit:S3deficit.str()};for(let k in scalars)if(p[k]!==scalars[k])throw Error('physical '+k);
for(let [name,dd] of [['newSpatial',d],['priorSpatial',q(prior.reserves[3].best.d)]])for(let row of p[name].spatial){let r=probability(dd,row.ZR);for(let k of ['s','angle','prob'])if(r[k]!==row[k])throw Error('spatial '+name+' '+k)}
for(let r of shell.result)for(let row of r.spatial){let z=probability(q(r.d),row.ZR);if(z.s!==row.s||z.prob!==row.prob)throw Error('shell spatial')}
return {scalars,spatial:p.newSpatial.spatial.map(r=>({ZR:r.ZR,prob:r.prob,floor12:q(r.prob).mul(10n**12n).fl().toString()})),allSpatial:12+shell.result.length*4}}
function coreAudit(pair,b,f){const z=verifyB(pair,b);const cs=[[4,4],[5,3],[7,1]].map(([u,d])=>build(z.b,u,d));const cases=[[0,20,'-4033/50','absence','absence-0.json'],[1,20,'-4033/50','absence','absence-1.json'],[2,0,'-321/4','absence','absence-2.json'],[0,24,'-4033/50','absence','absence-3.json'],[2,0,'-739/10','absence','absence-4.json'],[0,40,'-4033/50','empty','emptyDeficiency-0.json'],[1,40,'-4033/50','empty','emptyDeficiency-1.json'],[0,20,'-4033/50','deficiency','emptyDeficiency-2.json'],[1,20,'-4033/50','deficiency','emptyDeficiency-3.json'],[0,44,'-4033/50','empty','emptyDeficiency-4.json']];return {erase:z.erase,inversePivots:z.inversePivots,inverseResiduals:z.inverseResiduals,cases:cases.map(([i,l,t,m,k])=>certify(cs[i],l,t,m,f[k]))}}
if(typeof module!=='undefined')module.exports={coreAudit,physicalCheck};
