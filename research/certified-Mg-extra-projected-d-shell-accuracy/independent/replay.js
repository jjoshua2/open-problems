const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);
const sqrt=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x){if(!(x*x<=n&&(x+1n)*(x+1n)>n))throw Error('sqrt bracket');return x}x=y}};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const occupied=m=>Array.from({length:10},(_,a)=>a).filter(a=>m>>a&1);
const min=(x,y)=>x.cmp(y)<0?x:y;
const max=(x,y)=>x.cmp(y)>0?x:y;function model(seed,exps){
const S=10n**75n,F=n=>{let r=1n;for(let i=2;i<=n;i++)r*=BigInt(i);return r},power=(x,n)=>{x=q(x);return new Q(x.a**BigInt(n),x.b**BigInt(n))},I=(n,e)=>new Q(F(n)*100n**BigInt(n+1),BigInt(e)**BigInt(n+1)),IR=x=>[x.mul(S).fl(),x.neg().mul(S).fl()*-1n],addI=(a,b)=>[a[0]+b[0],a[1]+b[1]],mulI=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],floor=(a,b)=>q(a).div(b).fl(),ceil=(a,b)=>-floor(-a,b),ratio=(a,b)=>{if(b[0]<=0n)throw Error('den');const v=[...a.flatMap(x=>b.map(y=>floor(x*S,y)))],w=[...a.flatMap(x=>b.map(y=>ceil(x*S,y)))];return[v.reduce((x,y)=>x<y?x:y),w.reduce((x,y)=>x>y?x:y)]},scale=(a,x)=>{const b=x.a>=0n?a:[a[1],a[0]];return [floor(b[0]*x.a,x.b),ceil(b[1]*x.a,x.b)]},root=x=>{const t=sqrt(x.mul(S*S).fl());return[t,t*t*x.b===x.a*S*S?t:t+1n]};
function compress(a){const m=new Map;for(let [p,e,c] of a){const k=p+','+e;m.set(k,(m.get(k)||zero).add(c))}return [...m].filter(([_,c])=>c.a).map(([k,c])=>[...k.split(',').map(Number),c])}
function prod(a,b){return compress(a.flatMap(([p,e,c])=>b.map(([r,f,d])=>[p+r,e+f,c.mul(d)])))}
function integ(a,n){return a.reduce((s,[p,e,c])=>s.add(c.mul(I(p+n,e))),zero)}
function derivative(a){return compress(a.flatMap(([p,e,c])=>[[p,e,c.mul(q(-e).div(100))],...(p?[[p-1,e,c.mul(p)]]:[])]))}
function dot(a,b){return integ(prod(a,b),2)}
function orth(a,b){const c=dot(a,b).div(dot(a,a));const r=compress([...b,...a.map(([p,e,x])=>[p,e,x.mul(c).neg()])]);if(dot(a,r).a)throw Error('rad orth');return r}
const mk=(B,C)=>compress(B.map(([p,e],i)=>[p,e,q(C[i])])),f=mk(seed.s,seed.f),g=orth(f,mk(seed.s,seed.g)),h=mk(seed.p,seed.h),sv=orth(g,orth(f,[[0,exps.s,one]])),pv=orth(h,[[1,exps.p,one]]),d=[[2,exps.d,one]],sx=orth(sv,orth(g,orth(f,[[0,exps.sx,one]]))),px=orth(pv,orth(h,[[1,exps.px,one]])),dx=orth(d,[[2,exps.dx,one]]),raw=[f,g,h,sv,pv,d,sx,px,dx];
// Independently clear denominators to avoid unnecessary loss of precision. Positive scale only.
const rad=raw.map(a=>{let l=a.reduce((s,[,,c])=>s/gcd(s,c.b)*c.b,1n),g0=0n;let z=a.map(([p,e,c])=>[p,e,c.a*l/c.b]);for(let x of z)g0=gcd(g0,x[2]);return z.map(([p,e,c])=>[p,e,q(c/g0)])});
for(let [i,j] of [[0,1],[0,3],[1,3],[2,4],[0,6],[1,6],[3,6],[2,7],[4,7],[5,8]])if(dot(rad[i],rad[j]).a)throw Error('orth');
const ang=[[[1,0,0,0]],[[1,1,0,0]],[[1,0,1,0]],[[1,0,0,1]],[[1,1,1,0]],[[1,1,0,1]],[[1,0,1,1]],[[1,2,0,0],[-1,0,2,0]],[[3,0,0,2],[-1,0,0,0]]],ls=[0,1,1,1,2,2,2,2,2],par=[0,1,2,4,3,5,6,0,0],orb=[[0,0],[1,0],[2,1],[2,2],[2,3],[3,0],[4,1],[4,2],[4,3],[5,4],[5,5],[5,6],[5,7],[5,8],[6,0],[7,1],[7,2],[7,3],[8,4],[8,5],[8,6],[8,7],[8,8]];
// Direct sphere moment recurrence, one axis at a time.
function moment(a){if(a.some(x=>x%2))return zero;let z=one,b=a.slice();for(let i=0;i<3;i++)while(b[i]){const v=b.reduce((x,y)=>x+y,0);z=z.mul(b[i]-1).div(v+1);b[i]-=2}return z}
const aprod=(a,b)=>a.flatMap(([c,i,j,k])=>b.map(([d,x,y,z])=>[c*d,i+x,j+y,k+z])),am=(p,e=[0,0,0])=>p.reduce((s,[c,a,b,d])=>s.add(moment([a+e[0],b+e[1],d+e[2]]).mul(c)),zero),an=ang.map(a=>am(aprod(a,a)));
for(let i=0;i<9;i++)for(let j=0;j<i;j++)if(am(aprod(ang[i],ang[j])).a)throw Error('angular orth');
let N=orb.map(([r,a])=>dot(rad[r],rad[r]).mul(an[a]));for(let x of N)if(x.cmp(0)<=0)throw Error('norm');
// Legendre recurrence, direct Cartesian dot sequences rather than multinomial coefficients.
const pol=[[one],[zero,one]];for(let l=1;l<4;l++){let v=Array(l+2).fill(zero);for(let k=0;k<pol[l].length;k++)v[k+1]=v[k+1].add(pol[l][k].mul(2*l+1));for(let k=0;k<pol[l-1].length;k++)v[k]=v[k].sub(pol[l-1][k].mul(l));pol.push(v.map(x=>x.div(l+1)))}
const seq=[[[0,0,0]]];for(let l=1;l<=4;l++)seq.push(seq[l-1].flatMap(e=>[0,1,2].map(j=>e.map((x,i)=>x+ +(j===i)))));
const pk=(i,j)=>i<j?i+','+j:j+','+i,tk=(i,j,k,l)=>[pk(i,j),pk(k,l)].sort().join('|'),AC=new Map(),RC=new Map(),KC=new Map(),PC=new Map(),EC=new Map(),HC=new Map(),NC=new Map();
function angular(i,j,k,l,m){let key=tk(i,j,k,l)+':'+m;if(AC.has(key))return AC.get(key);const A=aprod(ang[i],ang[j]),B=aprod(ang[k],ang[l]);let z=zero;for(let p=0;p<pol[m].length;p++)if(pol[m][p].a)for(let e of seq[p])z=z.add(pol[m][p].mul(am(A,e)).mul(am(B,e)));AC.set(key,z);return z}
// Alternate incomplete-gamma lower radial primitive, not ordered r_outer=r_inner+t.
function ordered(p,e,r,f,l){let n=p+2+l,m=r+1-l;if(m<0)throw Error('radial exp');const A=I(n,e);let sum=zero;for(let k=0;k<=n;k++)sum=sum.add(new Q(BigInt(e)**BigInt(k),100n**BigInt(k)*F(k)).mul(I(m+k,e+f)));return A.mul(I(m,f).sub(sum))}
function kern(p,e,r,f,l){const key=[p+','+e,r+','+f].sort().join('|')+':'+l;if(!KC.has(key))KC.set(key,IR(ordered(p,e,r,f,l).add(ordered(r,f,p,e,l))));return KC.get(key)}
function rp(i,j){const key=pk(i,j);if(!PC.has(key))PC.set(key,prod(rad[i],rad[j]));return PC.get(key)}
function radial(i,j,k,l,m){const key=tk(i,j,k,l)+':'+m;if(RC.has(key))return RC.get(key);let z=[0n,0n];for(let [p,e,c] of rp(i,j))for(let [r,f,d] of rp(k,l)){let v=c.mul(d);if(v.b!==1n)throw Error('integer coeff');z=addI(z,mulI(kern(p,e,r,f,m),v.a))}RC.set(key,z);return z}
function den(ix){const key=ix.slice().sort((a,b)=>a-b).join(',');if(!NC.has(key))NC.set(key,root(ix.reduce((s,i)=>s.mul(N[i]),one)));return NC.get(key)}
function h1(i,j){const key=pk(i,j);if(HC.has(key))return HC.get(key);const [r,a]=orb[i],[s,b]=orb[j];let z=[0n,0n];if(a===b){const W=rp(r,s),db=derivative(rad[s]),ddb=derivative(db),K=integ(prod(rad[r],ddb),2).neg().sub(integ(prod(rad[r],db),1).mul(2)).add(integ(W,0).mul(ls[a]*(ls[a]+1)));z=ratio(IR(K.div(2).sub(integ(W,1).mul(12)).mul(an[a])),den([i,j]))}HC.set(key,z);return z}
function eri(i,j,k,l){const key=tk(i,j,k,l);if(EC.has(key))return EC.get(key);const [r,a]=orb[i],[s,b]=orb[j],[t,c]=orb[k],[u,d]=orb[l];let z=[0n,0n];for(let m=0;m<=Math.min(ls[a]+ls[b],ls[c]+ls[d]);m++){const v=angular(a,b,c,d,m);if(v.a)z=addI(z,scale(radial(r,s,t,u,m),v))}z=ratio(z,den([i,j,k,l]));EC.set(key,z);return z}

return {S,par:orb.map(([r,a])=>par[a]),h1,eri,addI,mulI,floor,ceil,stats:{angular:AC.size,radial:RC.size,kernels:KC.size,eri:EC.size,h1:HC.size}}}

function ci(m,record){
const input=record.input,n=23,B=2**23,words=input.words,amp=input.q.map(BigInt),up=x=>x%B,down=x=>Math.floor(x/B),pop=x=>{let z=0;while(x){x&=x-1;z++}return z},occ=x=>[...Array.from({length:23},(_,i)=>i).filter(i=>up(x)>>i&1),...Array.from({length:23},(_,i)=>i).filter(i=>down(x)>>i&1).map(i=>i+23)],osp=words.map(occ),Z=[0n,0n],A=m.addI,C=m.mulI,diff=(a,b)=>pop(up(a)^up(b))+pop(down(a)^down(b));
function allowed(x){let u=up(x),d=down(x),cost=pop(u&~63)+pop(d&~63),fresh=(u|d)&~32767;return Number.isSafeInteger(x)&&x>=0&&x<B*B&&pop(u)===6&&pop(d)===6&&(u&1)&&(d&1)&&occ(x).reduce((z,i)=>z^m.par[i%n],0)===0&&cost<=3&&(!fresh||cost<=2)}
if(words.length!==amp.length||new Set(words).size!==words.length||words.some(x=>!allowed(x)))throw Error('support');
const vvCache=new Map(),hh=(i,j)=>(i<n)===(j<n)?m.h1(i%n,j%n):Z;function vv(i,j,k,l){const key=((i*46+j)*46+k)*46+l;if(vvCache.has(key))return vvCache.get(key);let v=Z;if((i<n)===(k<n)&&(j<n)===(l<n))v=A(v,m.eri(i%n,k%n,j%n,l%n));if((i<n)===(l<n)&&(j<n)===(k<n))v=A(v,C(m.eri(i%n,l%n,j%n,k%n),-1n));vvCache.set(key,v);return v}
const front=(r,s)=>{let n=0;for(let x of r)for(let y of s)n+=+(y<x);return n%2?-1n:1n};let carChecks=0;
function checkCAR(x,y,rem,add,sign){let w=BigInt(y),s=1n;for(let [seq,create]of [[rem,false],[add.slice().reverse(),true]])for(let i of seq){let b=1n<<BigInt(i),v=w&(b-1n),p=0;while(v){v&=v-1n;p++}if(p%2)s=-s;if(Boolean(w&b)===create)throw Error('CAR occupancy');w^=b}if(w!==BigInt(x)||s!==sign)throw Error('CAR wedge disagreement');carChecks++}
function elem(i,j){const a=words[i],b=words[j],x=osp[i],y=osp[j];if(i===j){let v=Z;for(let k=0;k<x.length;k++){v=A(v,hh(x[k],x[k]));for(let l=0;l<k;l++)v=A(v,vv(x[l],x[k],x[l],x[k]))}return v}const add=x.filter(k=>!y.includes(k)),rem=y.filter(k=>!x.includes(k)),sp=y.filter(k=>x.includes(k));if(add.length!==rem.length||add.length>2)throw Error('link');let v=Z;if(add.length===1){v=hh(add[0],rem[0]);for(let s of sp)v=A(v,vv(add[0],s,rem[0],s))}else v=vv(add[0],add[1],rem[0],rem[1]);let sign=front(add,sp)*front(rem,sp);checkCAR(a,b,rem,add,sign);return C(v,sign)}
let H=Z,N=amp.reduce((s,x)=>s+x*x,0n),visits=0,nz=0,zeros=0,reverse=0;for(let i=0;i<words.length;i++)if(amp[i])for(let j=0;j<=i;j++)if(amp[j]&&diff(words[i],words[j])<=4){let h=elem(i,j),r=elem(j,i);if(h[0]>r[1]||r[0]>h[1])throw Error('Herm');reverse++;H=A(H,C(h,amp[i]*amp[j]*(i===j?1n:2n)));visits++;if(h[0]||h[1])nz++;else zeros++}
let E=[m.floor(H[0],N),m.ceil(H[1],N)],ticks=[m.floor(E[0]*10n**12n,m.S),m.ceil(E[1]*10n**12n,m.S)].map(String),a=record.row,ss=m.S/(10n**65n);if(a.nonzero!==nz||a.zeros!==zeros||a.norm!==String(N)||a.visits!==visits||a.support!==amp.filter(x=>x).length||ticks.join()!==a.ticks.join()||E[0]>BigInt(a.E[1])*ss||BigInt(a.E[0])*ss>E[1])throw Error('row mismatch '+input.label+' '+ticks+' vs '+a.ticks);return{label:input.label,N:words.length,support:amp.filter(x=>x).length,visits,nz,zeros,reverse,carChecks,norm:String(N),H:H.map(String),E:E.map(String),scale:String(m.S),ticks};}
if(typeof module!=='undefined')module.exports={model,ci};
