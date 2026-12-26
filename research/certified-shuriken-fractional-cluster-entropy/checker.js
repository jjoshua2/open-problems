
const Q=10n**30n;
function gcd(a,b){a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a}
function r(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);if(g<0n)g=-g;return [a/g,b/g]}
function parse(s){const [a,b="1"]=s.split("/");return r(a,b)}
function add(a,b){return r(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function neg(a){return [-a[0],a[1]]}
function sub(a,b){return add(a,neg(b))}
function mul(a,b){return r(a[0]*b[0],a[1]*b[1])}
function div(a,b){return r(a[0]*b[1],a[1]*b[0])}
function cmp(a,b){let z=a[0]*b[1]-a[1]*b[0];return z<0n?-1:z>0n?1:0}
function ceil(a){if(a[0]<0n)return a[0]/a[1];return (a[0]+a[1]-1n)/a[1]}
function floor(a){return -ceil(neg(a))}
function out(a){return a[0]+"/"+a[1]}
function assert(x){if(!x)throw Error("assert")}
const zero=r(0),one=r(1);
function expNeg(x){ // exp(-x), x>=0, Taylor positive reciprocal
 assert(cmp(x,zero)>=0&&cmp(x,r(8))<0);
 let p=one,s=one;for(let k=1;k<=80;k++){p=div(mul(p,x),r(k));s=add(s,p)}
 let tail=div(div(mul(p,x),r(81)),sub(one,div(x,r(82))));
 return [r(floor(mul(div(one,add(s,tail)),r(Q))),Q),r(ceil(mul(div(one,s),r(Q))),Q)]
}
function logUnitHi(x){assert(cmp(x,one)>=0&&cmp(x,r(2))<=0);let z=div(sub(x,one),add(x,one));let z2=mul(z,z),p=z,s=zero;
 for(let k=0;k<40;k++){s=add(s,div(p,r(2*k+1)));p=mul(p,z2)}
 return r(ceil(mul(mul(r(2),add(s,div(p,mul(r(81),sub(one,z2))))),r(Q))),Q)
}
const ln2hi=logUnitHi(r(2));
function logHi(x){assert(cmp(x,one)>=0);let k=0;while(cmp(x,r(2))>0){x=div(x,r(2));k++}return add(logUnitHi(x),mul(r(k),ln2hi))}
function tracePartitionHi(spec,lambda){let emin=Math.min(...spec.map(t=>t[0]));let z=zero;for(const [en,m]of spec)z=add(z,mul(r(m),expNeg(mul(lambda,r(en-emin,4)))[1]));return add(logHi(z),mul(lambda,r(-emin,4)))}
const bow=[[-6,6],[-4,4],[-2,2],[0,8],[2,2],[4,4],[6,6]],tri=[[-3,4],[3,4]];
// Exact literal Pauli H=4 S.S on bowtie and triangle; trace moments 0..2^N verify spectrum.
function checkSpectrum(N,edges,spec){let d=1<<N,A=Array.from({length:d},()=>Array(d).fill(0n));
 for(let x=0;x<d;x++)for(const [i,j]of edges){let diff=((x>>i)^(x>>j))&1;A[x][x]+=diff?-1n:1n;if(diff)A[x^((1<<i)|(1<<j))][x]+=2n}
 let P=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j)));
 for(let k=0;k<=d;k++){let tr=P.reduce((s,row,i)=>s+row[i],0n);assert(tr===spec.reduce((s,[e,m])=>s+BigInt(m)*BigInt(e)**BigInt(k),0n)); if(k===d)break;
 let R=Array.from({length:d},()=>Array(d).fill(0n));for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(A[i][j])for(let t=0;t<d;t++)R[i][t]+=A[i][j]*P[j][t];P=R}
}
checkSpectrum(5,[[0,1],[0,2],[1,2],[0,3],[0,4],[3,4]],bow);checkSpectrum(3,[[0,1],[0,2],[1,2]],tri);
// Exact actual torus graph and triangle/centered-bowtie support/edge multiplicity coverage.
function geometry(L){let p=4*L,mod=x=>(x%p+p)%p,idx=(x,y)=>mod(x)*p+mod(y);
 let basis=[[-1,-1],[-1,1],[1,1],[1,-1],[0,-2],[2,0]],sites=[];for(let i=0;i<L;i++)for(let j=0;j<L;j++)for(const [x,y]of basis)sites.push(idx(x+4*i,y+4*j));
 let siteSet=new Set(sites);assert(siteSet.size===6*L*L);
 let adj=new Map(sites.map(v=>[v,new Set()]));
 for(let v of sites){let x=Math.floor(v/p),y=v%p;for(let dx=-2;dx<=2;dx++)for(let dy=-2;dy<=2;dy++){let u=x+dx,w=y+dy,R=dx*dx+dy*dy;if(siteSet.has(idx(u,w))&&(R===2||(R===4&&x%2&&Math.abs(u%2)&&Math.floor((x+1)/4)===Math.floor((u+1)/4)&&Math.floor((y+1)/4)===Math.floor((w+1)/4))))adj.get(v).add(idx(u,w))}}
 const ekey=(a,b)=>a<b?a+":"+b:b+":"+a;
 let edges=new Set(),Ts=new Map();for(let [v,ns]of adj){assert(ns.size===4);let nbr=[...ns];for(let u of nbr){assert(adj.get(u).has(v));edges.add(ekey(u,v));for(let w of nbr)if(w>u&&adj.get(u).has(w)){let s=[v,u,w].sort((a,b)=>a-b);Ts.set(s.join(":"),s)}}}
 assert(edges.size===2*sites.length&&Ts.size===2*sites.length/3);let vc=new Map(sites.map(v=>[v,0])),ec=new Map([...edges].map(v=>[v,0]));
 let by=new Map(sites.map(v=>[v,[]]));for(let s of Ts.values())for(let v of s)by.get(v).push(s);
 for(let v of sites){let t=by.get(v);assert(t.length===2);let s=new Set(t.flat());assert(s.size===5);for(let u of s)vc.set(u,vc.get(u)+1);
 for(let a of t)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let k=ekey(a[i],a[j]);assert(edges.has(k));ec.set(k,ec.get(k)+1)}}
 assert([...vc.values()].every(x=>x===5)&&[...ec.values()].every(x=>x===3));
 // removing one patch breaks exact site coverage (negative control)
 for(let u of by.get(sites[0]).flat())vc.set(u,vc.get(u)-1);
 assert(![...vc.values()].every(x=>x===5));
 return {sites:sites.length,edges:edges.size,triangles:Ts.size,patches:sites.length,siteCover:5,bondCover:3}
}
function run(rows){let res=[];for(let row of rows){let U=parse(row.U),g=geometry(row.L);
 for(let [name,alpha,beta,bt,oldKey]of [["depth5",r(-8439,20000),r(192,100),r(1646,1000),"thermal_depth5"],["depth4",r(-383,1000),r(1493,1000),r(1346,1000),"depth4_sufficient"],["original-square/connector",r(-313,750),r(1856,1000),r(1604,1000),"ring_sufficient"]]){
 let gap=sub(alpha,U);assert(cmp(gap,zero)>0);
 let c=add(div(tracePartitionHi(bow,beta),r(5)),mul(mul(r(3,5),beta),alpha));
 let tr=add(div(tracePartitionHi(tri,bt),r(3)),mul(mul(r(1,2),bt),alpha));
 let old=parse(row[oldKey]),globalExact=div(gap,ln2hi);
 let T=r(floor(mul(div(gap,c),r(1000000))),1000000),Ttri=r(floor(mul(div(gap,tr),r(1000000))),1000000);
 assert(cmp(c,zero)>0&&cmp(c,tr)<0&&cmp(tr,ln2hi)<0&&cmp(T,globalExact)>0);
 assert(cmp(sub(one,mul(mul(r(3,5),beta),T)),zero)>0);
 assert(cmp(add(U,mul(T,c)),alpha)<0&&cmp(add(U,mul(Ttri,tr)),alpha)<0);
 assert(cmp(add(U,mul(add(T,r(1,1000000)),c)),alpha)>=0); // next grid point not certified by this precise directed bound
 assert(cmp(sub(one,mul(mul(r(3,5),beta),r(10))),zero)<0); // invalid high-T slope rejected
 res.push({id:row.id,source:row.sha,geometry:g,class:name,alpha:out(alpha),upper:out(U),lambda:out(beta),entropy_at_class_upper:out(c),triangle_lambda:out(bt),triangle_entropy_upper:out(tr),old_T:out(old),exact_global_ln2_T:out(r(floor(mul(globalExact,r(1000000))),1000000)),triangle_T:out(Ttri),bowtie_T:out(T)})
 }}return res}

console.log(JSON.stringify(run([
  {
    "id": "Heisenberg/shuriken_96_P",
    "sha": "28f0b949f19903344fdc6ff3cb7c8049e1c573c5",
    "L": 4,
    "block_sites": 48,
    "blocks": 2,
    "periodic_x": true,
    "inside": 176,
    "cross": 16,
    "U": "-9873772449421112678909083992775377373612381680362861/23250998941808012005025625418237428697442968987849056",
    "raw_total": "-39495089797684450715636335971101509494449526721451444/242197905643833458385683598106639882265030926956761",
    "class_floor": "-8439/20000",
    "gap": "1230731365726992448994557569337779975123455389452184/454121073082187734473156746449949779246932988043926875",
    "thermal_depth5": "3871/1000000",
    "conditional_nonclass_weight": "9845850925815939591956460554702239800987643115617472000/99647242121136755950163417085416740120419409246893221469",
    "depth4_sufficient": "29757/500000",
    "ring_sufficient": "5233/500000"
  },
  {
    "id": "Heisenberg/shuriken_216_P",
    "sha": "acaa18306c491e38a86790a4f3342295f9948f89",
    "L": 6,
    "block_sites": 72,
    "blocks": 3,
    "periodic_x": true,
    "inside": 396,
    "cross": 36,
    "U": "-10159250790706861225885584801620071349724866059775648435420233/23987895028873475973238224148633401974821708125433069942378560",
    "raw_total": "-10159250790706861225885584801620071349724866059775648435420233/27763767394529486080136833505362733767154754774806793914790",
    "class_floor": "-8439/20000",
    "gap": "4694810409212254872214515263025923306105789531145571654199951/2998486878609184496654778018579175246852713515679133742797320000",
    "thermal_depth5": "559/250000",
    "conditional_nonclass_weight": "586851301151531859026814407878240413263223691393196456774993875/10280537149827484735618155545050095771978042242019585972211321419",
    "depth4_sufficient": "57879/1000000",
    "ring_sufficient": "8831/1000000"
  },
  {
    "id": "Heisenberg/shuriken_384_P",
    "sha": "cc5218ccb4fbb2dc1043ea7c8652c258e36ae48f",
    "L": 8,
    "block_sites": 48,
    "blocks": 8,
    "periodic_x": false,
    "inside": 672,
    "cross": 96,
    "U": "-3068344487545886434728340149393826206533222349769483/7270299201563852628310959649386160529320229225289024",
    "raw_total": "-24546755900367091477826721195150609652265778798155864/37866141674811732439119581507219586090209527215047",
    "class_floor": "-8439/20000",
    "gap": "401087153761761382831703334584856991594767599237077/4543937000977407892694349780866350330825143265805640000",
    "thermal_depth5": "63/500000",
    "conditional_nonclass_weight": "50135894220220172853962916823107123949345949904634625/15579228803126116265694530299933847085508815572559572163",
    "depth4_sufficient": "6971/125000",
    "ring_sufficient": "6721/1000000"
  }
]
),null,2));
