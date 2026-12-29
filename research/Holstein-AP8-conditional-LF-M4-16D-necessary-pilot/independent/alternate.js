function verify(author){
const S=10n**55n,A=BigInt(author.S),fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),q=(n,d=1n)=>[fl(BigInt(n)*S,BigInt(d)),ce(BigInt(n)*S,BigInt(d))],add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let x=[a*c,a*d,b*c,b*d];return[fl(x.reduce((a,b)=>a<b?a:b),S),ce(x.reduce((a,b)=>a>b?a:b),S)]}
function div(a,[b,c]){if(b<=0n)throw Error('den');return mul(a,[fl(S*S,c),ce(S*S,b)])}
function expneg(x){let v=q(1),t=v;for(let k=1;k<=100;k++){t=div(mul(t,x),q(k));v=add(v,t)}t=div(mul(t,x),q(101));let tail=div(t,sub(q(1),div(x,q(102))));return div(q(1),[v[0],v[1]+tail[1]])}
let exp=[0,9,18].reduce((o,k)=>(o[k]=expneg(q(k,4)),o),{});
let masks=[],occ={},adj={},u={};for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++){let m=(1<<a)|(1<<b)|(1<<c)|(1<<d);masks.push(m);occ[m]=[a,b,c,d];u[m]=Array.from({length:8},(_,i)=>2*(m>>i&1)-1)}
masks.sort((a,b)=>a-b);let hops=0,seam=0;for(let m of masks){adj[m]=[];for(let [i,v]of occ[m].entries())for(let step of[-1,1]){let w=(v+step+8)%8;if(occ[m].includes(w))continue;let rem=occ[m].filter(x=>x!==v),j=rem.filter(x=>x<w).length,wrap=Math.abs(v-w)===7;if((i+j+(wrap?1:0))%2)throw Error('CAR');hops++;if(wrap)seam++;adj[m].push(m^(1<<v)^(1<<w))}}
let reps=[],key={},rot=m=>((m<<1)&255)|(m>>7),ref=m=>{let n=0;for(let i=0;i<8;i++)n|=(m>>i&1)<<((8-i)%8);return n};
for(let m of masks){if(key[m]!==undefined)continue;let k=reps.length,seen=new Set([m]),todo=[m];reps.push(m);for(let i=0;i<todo.length;i++)for(let v of[rot(todo[i]),ref(todo[i])])if(!seen.has(v)){seen.add(v);todo.push(v)}for(let v of seen)key[v]=2*k;}
let G=Array(16).fill(0);for(let m of masks){G[key[m]]++;G[key[m]+1]+=2}
let H=Array.from({length:16},()=>Array.from({length:16},()=>q(0))),B=H.map(r=>r.map(a=>a.slice()));
const E=q(-11965562034400n,10n**12n),d=[q(2739310034400n,10n**12n)[0],q(2739312034400n,10n**12n)[1]];
for(let i=0;i<16;i++)H[i][i]=mul(q(G[i]),sub(q(i%2-9),E));
const v=(m,n)=>Array.from({length:8},(_,i)=>3*((m>>i&1)-(n>>i&1))),dot=(a,b)=>a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n);
let hc=0,bc=0;
for(let n of masks)for(let m of adj[n]){let w=v(m,n),l=u[m],r=u[n],lw=q(dot(l,w),4n),rw=q(dot(r,w),4n),lr=q(dot(l,r),4n);
let cell=[[q(1),neg(rw)],[lw,sub(lr,mul(lw,rw))]];
for(let i=0;i<2;i++)for(let j=0;j<2;j++){H[key[m]+i][key[n]+j]=sub(H[key[m]+i][key[n]+j],mul(exp[9],cell[i][j]));hc++}}
function wings(x4){let x=q(x4,4),acc=q(1),t=q(1),out=[];for(let j=0;j<=4;j++){if(j){t=div(mul(t,x),q(j));acc=add(acc,t)}out.push(sub(exp[18-Number(x4)],mul(exp[18],acc)))}return out}
for(let y of masks)for(let m of adj[y])for(let n of adj[y]){let a=v(y,m),b=v(y,n),l=u[m],r=u[n],x4=dot(a,b);if(![0n,9n,18n].includes(x4))throw Error('dot');
let tail=wings(x4),ua=q(dot(l,a),4),ub=q(dot(l,b),4),za=q(dot(r,a),4),zb=q(dot(r,b),4),uz=q(dot(l,r),4);
// polynomial coefficient of t^r in <W(a) L| t^N |W(b) R> after common exp
let P=[[ [q(1),q(0),q(0)], [neg(zb),za,q(0)] ],[[neg(ua),ub,q(0)],[mul(ua,zb),sub(uz,add(mul(ua,za),mul(zb,ub))),mul(ub,za)]]];
for(let i=0;i<2;i++)for(let j=0;j<2;j++){let sum=q(0);for(let k=0;k<3;k++)sum=add(sum,mul(P[i][j][k],tail[4-k]));B[key[m]+i][key[n]+j]=add(B[key[m]+i][key[n]+j],sum);bc++}}
let M=H.map((r,i)=>r.map((x,j)=>sub(x,div(B[i][j],d))));
function intersect(x,y){let l=x[0]>y[0]?x[0]:y[0],h=x[1]<y[1]?x[1]:y[1];if(l>h)throw Error('sym');return[l,h]}
for(let i=0;i<16;i++)for(let j=0;j<i;j++)M[i][j]=M[j][i]=intersect(M[i][j],M[j][i]);
function compare(x,y){let l=fl(BigInt(y[0])*S,A),h=ce(BigInt(y[1])*S,A);if(x[0]>h||x[1]<l)throw Error('author disjoint');}
for(let X of['H','B','M']){let Z={H,B,M}[X];for(let i=0;i<16;i++)for(let j=0;j<16;j++)compare(Z[i][j],author[X][i][j])}
function ldl(order){let R=order.map(i=>order.map(j=>M[i][j].slice())),piv=[];for(let k=0;k<16;k++){let p=R[k][k];if(p[0]<=0n)throw Error('PSD');piv.push(p);for(let i=k+1;i<16;i++)for(let j=k+1;j<16;j++)R[i][j]=sub(R[i][j],div(mul(R[i][k],R[k][j]),p))}return piv}
let piv=ldl(Array.from({length:16},(_,i)=>i)),rev=ldl(Array.from({length:16},(_,i)=>15-i));for(let i=0;i<16;i++)compare(piv[i],author.pivots[i]);
let z=author.quant.map(BigInt),norm=0n,energy=q(0);for(let i=0;i<16;i++){norm+=z[i]*z[i]*BigInt(G[i]);for(let j=0;j<16;j++)energy=add(energy,mul(q(z[i]*z[j]),M[i][j]))}let ray=div(energy,q(norm));compare(ray,author.ray);
if(reps.toString()!==author.reps.toString()||G.toString()!==author.G.toString()||hops!==author.hops||seam!==author.seam||hc!==author.hcount||bc!==author.bcount)throw Error('counts');
return JSON.parse(JSON.stringify({S,reps,G,hops,seam,hc,bc,H,B,M,piv,rev,quant:z,norm,ray},(_,x)=>typeof x==='bigint'?String(x):x))
}
console.log(JSON.stringify(verify(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
