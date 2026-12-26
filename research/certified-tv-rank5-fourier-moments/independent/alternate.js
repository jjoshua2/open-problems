'use strict';
const {energy,thermal,author}=JSON.parse(require('fs').readFileSync(0,'utf8'));
const coords=Array.from({length:16},(_,i)=>[Math.floor(i/4),i%4]);
const sets=[];for(let z=0;z<65536;z++){let a=[];for(let i=0;i<16;i++)if(z&(1<<i))a.push(i);if(a.length===5)sets.push(a)}
if(sets.length!==4368)throw Error('fixed rank');const key=a=>a.join(','),mom=a=>a.reduce((s,i)=>[(s[0]+coords[i][0])%4,(s[1]+coords[i][1])%4],[0,0]);const lex=(a,b)=>{for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0};
const basis=sets.filter(a=>mom(a).every(x=>x===0)).sort(lex);if(basis.length!==273)throw Error('basis');
const ks=coords.slice(1),reps=[[0,1],[0,2],[1,1],[1,2],[2,2]],pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const orbits=reps.map(k=>{let s=new Set;for(let a of [-1,1])for(let b of [-1,1])for(let flip of [false,true]){let [x,y]=flip?[k[1],k[0]]:k;s.add(((a*x+4)%4)+','+((b*y+4)%4));}return s});
if(orbits.map(s=>s.size).join(',')!=='4,2,4,4,1'||new Set(orbits.flatMap(s=>[...s])).size!==15)throw Error('D4');
function phase(a,k){let r=0,i=0;for(let x of a){let d=(coords[x][0]*k[0]+coords[x][1]*k[1])&3;if(d%2===0)r+=d===0?1:-1;else i+=d===1?1:-1;}return r*r+i*i}
const spectra=ks.map(k=>sets.map(a=>phase(a,k))),mins=spectra.map(v=>Math.min(...v)),maxs=spectra.map(v=>Math.max(...v)),ridx=reps.map(k=>ks.findIndex(q=>key(q)===key(k)));
let rng=pairs.map(([i,j])=>{let s=spectra[ridx[i]].map((x,k)=>x-spectra[ridx[j]][k]);return[Math.min(...s),Math.max(...s)]});
if(JSON.stringify(rng)!==JSON.stringify(author.physical.range)||JSON.stringify(pairs)!==JSON.stringify(author.physical.pairs))throw Error('ranges');
const signals=[];
for(let e of energy){
 let q=e.q.map(BigInt),N=q.reduce((a,b)=>a+b*b,0n);if(N!==BigInt(e.norm))throw Error('norm');
 let vals=[];for(let [a,b]of ks){let m=new Map;for(let j=0;j<basis.length;j++){let occ=basis[j];for(let h=0;h<5;h++){let i=occ[h],dest=4*((coords[i][0]+a)%4)+(coords[i][1]+b)%4,rem=occ.filter((_,k)=>k!==h);if(rem.includes(dest))continue;let pos=rem.filter(x=>x<dest).length,neu=[...rem.slice(0,pos),dest,...rem.slice(pos)];if(mom(neu).join(',')!==[a,b].join(','))throw Error('momentum');let k=key(neu),v=((h+pos)%2?-q[j]:q[j]);m.set(k,(m.get(k)||0n)+v)}}vals.push([...m.values()].reduce((a,b)=>a+b*b,0n))}
 let a=author.signal.find(x=>x.V===e.V).rows;for(let i=0;i<ks.length;i++){if(key(a[i].k)!==key(ks[i])||BigInt(a[i].num)!==vals[i]||BigInt(a[i].den)!==16n*N||a[i].min!==mins[i]||a[i].max!==maxs[i])throw Error('signal '+e.V+' '+i)}
 for(let o of orbits){let ix=ks.map((k,i)=>o.has(key(k))?i:-1).filter(i=>i>=0);for(let i of ix)if(vals[i]!==vals[ix[0]])throw Error('trial orbit');}
 signals.push({e,N,vals});
}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},F=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);let g=gcd(x,y);return[x/g,y/g]},p=x=>F(...String(x).split('/')),add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b;
const scale=10n**12n,R=10n**30n,fl=a=>F(a[0]>=0n?a[0]*scale/a[1]:-((-a[0]*scale+a[1]-1n)/a[1]),scale),ce=a=>neg(fl(neg(a))),same=(a,b)=>cmp(a,p(b))===0;
function isqrt(a){if(a<2n)return a;let x=1n<<BigInt((a.toString(2).length+1)>>1);while(true){let y=(x+a/x)>>1n;if(y>=x)return x;x=y}}
function root(a){let z=a[0]*R*R/a[1],u=isqrt(z);if(u*u*a[1]<a[0]*R*R)u++;return F(u,R)}
let strict=0,base=0,tight=0,lo=0,hi=0,output=[];
for(let {e,N,vals}of signals){let L=p(e.Ltotal),U=p(e.Utotal),B=p(e.E1lower);if(cmp(L,U)>0||cmp(U,B)>=0)throw Error('gap');let err=root(div(sub(U,L),sub(B,L))),mean=ridx.map(i=>F(vals[i],16n*N));
 for(let t of thermal.filter(t=>t.V===e.V)){
 let pg=p(t.ground_mass_floor12),interval=(z,a,b)=>{let errz=mul(sub(b,a),err),L=max(a,sub(z,errz)),U=min(b,add(z,errz));return[fl(add(a,mul(pg,sub(L,a)))),ce(sub(b,mul(pg,sub(b,U))))]};
 let S=ridx.map((i,j)=>interval(mean[j],F(mins[i],16),F(maxs[i],16))),dif=pairs.map(([i,j],n)=>interval(sub(mean[j],mean[i]),F(-rng[n][1],16),F(-rng[n][0],16)));
 let row=author.physical.rows.find(x=>x.V===e.V&&x.T===t.T);if(!same(err,row.err))throw Error('fidelity');
 for(let i=0;i<5;i++)for(let j=0;j<2;j++)if(!same(S[i][j],row.S[i][j]))throw Error('S');
 for(let i=0;i<10;i++){for(let j=0;j<2;j++)if(!same(dif[i][j],row.dif[i][j]))throw Error('dif');let sg=cmp(dif[i][0],F(0))>0?1:cmp(dif[i][1],F(0))<0?-1:0;if(sg!==row.strict[i])throw Error('strict');strict+=sg!==0;let [a,b]=pairs[i],L=sub(S[b][0],S[a][1]),U=sub(S[b][1],S[a][0]);base+=cmp(L,F(0))>0||cmp(U,F(0))<0;tight+=cmp(dif[i][0],L)>0||cmp(dif[i][1],U)<0;}
 let old=t.M2.map(p),ql=div(S[4][0],F(4)),qh=div(S[4][1],F(4));if(cmp(ql,old[0])<0||cmp(qh,old[1])>0)throw Error('checker old');lo+=cmp(ql,old[0])>0;hi+=cmp(qh,old[1])<0;
 output.push({V:e.V,T:t.T,S});
 }
}
let cross=[];for(let i=0;i<output.length;i++)for(let j=i+1;j<output.length;j++){let a=output[i],b=output[j];if(a.T!==b.T||a.V===b.V)continue;for(let k=0;k<5;k++)cross.push({V1:a.V,V2:b.V,T:a.T,k,sg:cmp(b.S[k][0],a.S[k][1])>0?1:cmp(b.S[k][1],a.S[k][0])<0?-1:0})}
const sum={strict,base,tight,lo,hi,crossStrict:cross.filter(x=>x.sg).length};for(let k of Object.keys(sum))if(sum[k]!==author.comparisons[k])throw Error(k);if(JSON.stringify(cross)!==JSON.stringify(author.comparisons.cross))throw Error('cross');
console.log(JSON.stringify({basis:basis.length,masks:sets.length,orbitSizes:orbits.map(s=>s.size),ranges:rng,rows:output.length,...sum,crossRows:cross.length}));
