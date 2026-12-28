
function audit(rows,cross,sum,sources){
const R=10n**115n, f=(a,b)=>{if(b<=0n)throw Error('den');return a>=0n?a/b:-((-a+b-1n)/b)},c=(a,b)=>-f(-a,b), add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[-a[1]*(-k),-a[0]*(-k)],mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return[f(v[0],R),c(v[3],R)]},rat=(a,b=1n)=>[f(a*R,b),c(a*R,b)],frac=x=>{let [a,b]=x.split('/').map(BigInt);return rat(a,b)},dec=x=>{let a=String(x).split('.');return rat(BigInt(a.join('')),10n**BigInt(a[1]?.length||0))},divN=(a,b)=>[f(a[0],b),c(a[1],b)],sg=a=>a[0]>0n?1:a[1]<0n?-1:(()=>{throw Error('zero determinant '+a)})(),unit=[R,R],zero=[0n,0n];
let at=(d)=>{let s=zero;for(let j=0;j<220;j++){let a=rat(1n,BigInt(2*j+1)*d**BigInt(2*j+1));s=add(s,j%2?neg(a):a)}return [s[0],s[1]+rat(1n,441n*d**441n)[1]]};
let pi=scale(add(at(2n),at(3n)),4n),cos=[];
for(let k=0;k<8;k++){if(k===0){cos.push(unit);continue}if(k===7){cos.push(zero);continue}let x=divN(scale(pi,BigInt(k)),14n),xx=mul(x,x),term=unit,s=unit;for(let j=1;j<=90;j++){term=divN(mul(term,xx),BigInt((2*j)*(2*j-1)));s=add(s,j%2?neg(term):term)}let t=divN(mul(term,xx),181n*182n);cos.push([s[0]-t[1],s[1]])}
let blocks=[];let census=[0,0];
for(let k=0;k<8;k++)for(let p of [1,-1]){let l=p===1?0:1,h=p===(k%2?-1:1)?7:6,n=h-l+1,star=(k===0||k===7)?1:2;let edges=[];for(let i=l;i<h;i++)edges.push(i===0||i===6&&h===7?2:1);blocks.push({k,p,n,star,l,h,edges});census[p===1?0:1]+=n*star}
if(census.join()!= '105,91')throw Error('census');
let calc=(b,U,E)=>{let a=unit,prev=sg(a),D=unit,signs=[1],negCount=0,t2=scale(mul(cos[b.k],cos[b.k]),4n);for(let j=0;j<b.n;j++){let d=sub(j===0&&b.l===0?U:zero,E),z=mul(d,D);if(j)z=sub(z,mul(scale(t2,BigInt(b.edges[j-1])),a));a=D;D=z;let s=sg(D);if(s!==prev)negCount++;prev=s;signs.push(s)}return {n:b.n,neg:negCount,signs}};
let check=(rs,U,E)=>{return rs.map((r,i)=>{let b=blocks[i],z=calc(b,U,E);if(r.k!==b.k||r.parity!==b.p||r.star!==b.star||z.n!==r.n||z.neg!==r.neg)throw Error('rank');return z})};
let o=[];for(let i=0;i<rows.out.length;i++){let x=rows.out[i],U=dec(x.U),p=sources[i].source;if(p.model!=='Hubbard'||p.n_sites!==14||p.boundary!=='P'||p.params.Nf!==4||p.params.U!==x.U)throw Error('source shape');let a=x.gates.map(g=>{let rr=check(g.rows,U,rat(BigInt(g.tick),1000000000n)),count=rr.reduce((s,r,j)=>s+r.neg*blocks[j].star,0);if(count!==g.count)throw Error('count');return{tick:g.tick,count,rr}});let ut=BigInt(String(x.U).replace('.',''))*10n**BigInt(9-(String(x.U).split('.')[1]?.length||0)),levels=[];for(let j=0;j<3;j++){let lo=a[2*j],hi=a[2*j+1],delta=hi.rr.map((r,k)=>r.neg-lo.rr[k].neg),inds=delta.map((r,k)=>r? k:-1).filter(k=>k>=0);if(inds.length!==1||delta[inds[0]]!==1)throw Error('multiplicity');let b=blocks[inds[0]];if(b.k!==x.labels[j].k||b.p!==x.labels[j].parity||hi.tick>=0||hi.tick>=lo.tick+6)throw Error('label');levels.push([BigInt(lo.tick)+3n*ut,BigInt(hi.tick)+3n*ut])}
let ss=sum[i],g1=[levels[1][0]-levels[0][1],levels[1][1]-levels[0][0]],g2=[levels[2][0]-levels[0][1],levels[2][1]-levels[0][0]],fg=BigInt(a[0].tick)+4000000000n,D=BigInt(ss.dimerU),N=ut*ut+16n*10n**18n;
if((2n*ut-D)**2n>4n*N||(2n*ut-D+2n)**2n<=4n*N)throw Error('dimer');let sep=levels[0][0]-D;
if(JSON.stringify(levels.map(r=>r.map(String)))!==JSON.stringify(ss.levels)||g1.map(String).join()!=ss.gap1.join()||g2.map(String).join()!=ss.gap2.join()||String(fg)!==ss.freeGain||String(sep)!==ss.separation||String(4n*ut)!==ss.eta7)throw Error('summary');
o.push({U:x.U,a,levels:ss.levels,g1:ss.gap1,g2:ss.gap2,sep:ss.separation});}
let Ee=scale(cos[2],-4n),Eb=cross.E.map(frac);if(Eb[0][1]>=Ee[0]||Eb[1][0]<=Ee[1])throw Error('E star bracket');
let cr=[];for(let r of cross.rows){let U=frac(r.U),rr=Eb.map(E=>calc(blocks[2],U,E));if(rr.some(z=>z.neg!==(r.side<0?1:0)))throw Error('cross');let all=r.all?.map((g,i)=>check(g,U,Eb[i]));cr.push({U:r.U,side:r.side,rr,all})}
let byTick=cr.map(r=>[BigInt(r.U.split('/')[0])*100000000n/BigInt(r.U.split('/')[1]),r.side]);let lo=byTick[0][0],hi=byTick[1][0];for(let [t,s]of byTick.slice(2)){if(t!==(lo+hi)/2n)throw Error('bisection');if(s<0)lo=t;else hi=t}if(String(lo)!==cross.lo||String(hi)!==cross.hi||hi-lo!==1n)throw Error('bracket');
return{census,blocks,cos:cos.map(x=>x.map(String)),pi:pi.map(String),o,cr,lo:String(lo),hi:String(hi)};
}

if(typeof require!=="undefined"&&require.main===module){let fs=require('fs'),[r,c,s,p]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')));console.log(JSON.stringify(audit(r,c,s,p)))}
