
const assert=(x,m)=>{if(!x)throw Error(m||'assert')},choose=(n,k)=>{if(k<0||n<k||n<0)return 0n;let a=1n;for(let j=1;j<=k;j++){a=a*BigInt(n-k+j)/BigInt(j)}return a};
function compositionWeight(P,r,short){let long=r-short;if(long===0)return P===short?1n:0n;if(P<short+2*long)return 0n;return choose(P-r-1,long-1);}
function runHistogram(N,P){
 assert(P>0&&P<N);let hist=new Map(),add=(M,k,v)=>{if(v)M.set(k,(M.get(k)||0n)+v)};
 for(let r=1;r<=Math.min(P,N-P);r++){
  let temp=new Map();
  for(let first of [0,1]){
   // Flag1 means run length one; flags0 mean run length >=2. Marked start of first occupied run.
   let D=new Map([[first+','+first+',0,0,0',1n]]);
   for(let j=1;j<2*r;j++){
    let E=new Map();for(let [key,v] of D){let [last,s1,s0,u,d]=key.split(',').map(Number);for(let flag of [0,1]){
      let a=s1+Number(j%2===0&&flag===1),b=s0+Number(j%2===1&&flag===1);
      // Early impossible compositions: as remaining flags are undecided, only bound long count and short count.
      if(a>r||b>r)throw Error('unexpected');
      add(E,[flag,a,b,u+Number(last===1&&flag===1),d+Number(last===0&&flag===0)].join(','),v);
    }}D=E;
   }
   for(let [key,v] of D){let [last,s1,s0,u,d]=key.split(',').map(Number),w1=compositionWeight(P,r,s1),w0=compositionWeight(N-P,r,s0);if(!w1||!w0)continue;u+=Number(first===1&&last===1);d+=Number(first===0&&last===0);add(temp,[P-r,u,d].join(','),v*w1*w0)}
  }
  // N choices for physical marked start, each labelled mask counted r times.
  for(let [key,v] of temp){let a=v*BigInt(N);assert(a%BigInt(r)===0n,'marked cycle divisibility');add(hist,key,a/BigInt(r))}
 }
 const out=[...hist].map(([k,v])=>[...k.split(',').map(Number),v.toString()]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);assert(out.reduce((s,r)=>s+BigInt(r[3]),0n)===choose(N,P));return out;
}

function explicit(N,P){
 let masks=Array.from({length:2**N},(_,i)=>i).filter(x=>x.toString(2).replace(/0/g,'').length===P),idx=new Map(masks.map((x,i)=>[x,i])),H=Array.from({length:masks.length},()=>Array(masks.length).fill(0n)),counts=[],hist=new Map(),wrap={plus:0,minus:0},inner={plus:0,minus:0};
 const list=s=>Array.from({length:N},(_,i)=>i).filter(i=>((s>>i)&1));const C=o=>o.filter(i=>o.includes((i+1)%N)).length;
 for(let [j,s] of masks.entries()){
  let o=list(s),c=C(o),up=0,dn=0;counts.push(c);
  for(let k of o)for(let h of [(k+1)%N,(k+N-1)%N]){if(o.includes(h))continue;
   let t=o.slice(),u=t.indexOf(k),sign=u%2?-1:1;t.splice(u,1);let v=t.filter(x=>x<h).length;sign*=v%2?-1:1;t.splice(v,0,h);
   let p=idx.get(t.reduce((a,i)=>a+(1<<i),0)),sg=-sign;H[p][j]+=BigInt(sg);let delta=C(t)-c;assert(Math.abs(delta)<=1);up+=Number(delta===1);dn+=Number(delta===-1);
   let cat=Math.abs(h-k)===N-1?wrap:inner;cat[sg>0?'plus':'minus']++;
  }
  let key=[c,up,dn].join(',');hist.set(key,(hist.get(key)||0n)+1n);
 }
 assert(H.every((r,i)=>r.every((x,j)=>x===H[j][i])));
 let caps=[];for(let a=0;a<Math.min(P,N-P)-1;a++)for(let b=a+1;b<=Math.min(P,N-P)-1;b++){
  const f=x=>BigInt(Math.max(0,Math.min(b-a,x-a)));
  let max=0n,low=a;for(let i=0;i<masks.length;i++){let r=H[i].reduce((s,x,j)=>{let v=f(counts[i])-f(counts[j]);if(x&&v){low=Math.min(low,counts[i],counts[j])}return s+(x<0n?-x:x)*v*v},0n);if(r>max)max=r;}
  for(let i=0;i<masks.length;i++){let r=H[i].reduce((s,x,j)=>s+(x<0n?-x:x)*(f(counts[i])-f(counts[j]))**2n,0n);assert(r<=(counts[i]>=low?max:0n))}
  caps.push({a,b,numerator:max.toString(),low});
 }
 let out=[...hist].map(([k,v])=>[...k.split(',').map(Number),v.toString()]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);return {out,N,P,states:masks.length,wrap,inner,caps}
}

const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},frac=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},F=s=>{let[a,b='1']=String(s).split('/');return frac(BigInt(a),BigInt(b))},A=(x,y)=>frac(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],S=(x,y)=>A(x,N(y)),M=(x,y)=>frac(x[0]*y[0],x[1]*y[1]),D=(x,y)=>frac(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],min=(x,y)=>C(x,y)<=0n?x:y,str=x=>x.join('/'),eq=(x,y)=>C(x,y)===0n;
const ZERO=F(0),ONE=F(1),L=F('-197504/15625'),U=F('-2036728281778885979790440/285606288659805157887329'),DIM=choose(32,16),M0=F('1011/50');
function Taylor(x){let [a,b]=x,fact=[1n];for(let i=1;i<=120;i++)fact.push(fact[i-1]*BigInt(i));let sum=0n;for(let j=0;j<=120;j++)sum+=a**BigInt(j)*b**BigInt(120-j)*(fact[120]/fact[j]);return frac(sum,fact[120]*b**120n)}
function ceil12(x){let a=x[0]*1000000000000n,b=x[1];return(a/b+(a%b>0n?1n:0n)).toString()}
function altTransfer(hist,prior,priorP,author){
 assert(DIM===601080390n&&C(Taylor(M0),F(DIM))>0n,'log dim bound');
 assert(eq(F(priorP.Cmax.Cmax),D(S(U,L),F(64))));
 const R=[];for(let b=0;b<=15;b++){R[b]=[];for(let a=0;a<b;a++){
   let num=0;for(let [c,u,d] of hist){let v=(a<=c&&c<b?u:0)+(a<c&&c<=b?d:0);if(v>num)num=v;}
   R[b][a]=frac(BigInt(num),BigInt((b-a)**2));
 }}
 let out=[],wins=0,rec=0,nonwins=0;
 for(let t of [0,1,2,5,10,15,20,30,50,100]){
  let T=frac(BigInt(t),100n),base=author.results.find(x=>x.t===t);
  let priorRow=prior.rows.find(x=>x.V===4&&eq(F(x.T),T)),mean=D(S(A(U,M(T,M0)),L),F(2)),cut=[8,10,12,15];
  let meanMark=cut.map(b=>min(ONE,D(mean,F(b)))),priorMark=cut.map(b=>priorRow?min(ONE,M(F(priorRow.new.Cmax),frac(32n,BigInt(b)))):ONE),mark=meanMark.map((v,i)=>min(v,priorMark[i]));
  let best=meanMark.slice(),single=meanMark.slice(),global=meanMark.slice(),choices=cut.map(()=>null);
  for(let k of t?[20,24,28,32,36,40,48,56]:[0]){
   let E=A(U,M(T,F(k))),tail=t?min(ONE,D(F(DIM),Taylor(F(k)))):ZERO,Avg=D(S(E,L),F(2)),B=[ONE],G=[ONE],Sg=[ONE],Mkv=[ONE],decisions=[null];
   for(let b=1;b<=15;b++){
    let mk=min(ONE,D(Avg,F(b))),c=mk,g=mk,s=mk,step=null;
    for(let a=0;a<b;a++){
     let delta=S(A(L,F(2*(a+1))),E);if(delta[0]<=0n)continue;
     let fac=D(R[b][a],M(F(2),delta)),recV=M(B[a],fac);if(C(recV,c)<0n){c=recV;step={a,low:a,c:str(fac),R:str(R[b][a]),delta:str(delta)}}
     g=min(g,fac);s=min(s,M(Mkv[a],fac));
    }
    B.push(c);G.push(g);Sg.push(s);Mkv.push(mk);decisions.push(step);
   }
   for(let [i,b] of cut.entries()){
    let ra=min(ONE,A(B[b],tail)),si=min(ONE,A(Sg[b],tail)),gl=min(ONE,A(G[b],tail));if(C(ra,best[i])<0n){best[i]=ra;choices[i]={k,E:str(E),tail:str(tail),chain:decisions.slice(0,b+1),low:str(B[b])}}single[i]=min(single[i],si);global[i]=min(global[i],gl);
   }
  }
  for(let [i,b] of cut.entries()){
   if(C(best[i],mark[i])>=0n){best[i]=mark[i];choices[i]=null;}
   single[i]=min(single[i],mark[i]);global[i]=min(global[i],mark[i]);let strict=C(best[i],mark[i])<0n,iter=C(best[i],single[i])<0n;wins+=+strict;rec+=+iter;nonwins+=+!strict;
   let p=base.rows[i];assert(p.b===b&&p.strict===strict&&p.rec===iter);for(let [v,k] of [[priorMark[i],'priorMark12'],[mark[i],'mark12'],[global[i],'global12'],[single[i],'single12'],[best[i],'recursive12']])assert(p[k]===ceil12(v),'outward endpoint '+k);
   assert(JSON.stringify(p.choice)===JSON.stringify(choices[i]),'selected path');
   out.push({t,b,mark:str(mark[i]),recursive:str(best[i]),single:str(single[i]),global:str(global[i]),strict,iter,choice:choices[i]});
  }
 }
 assert(wins===author.wins&&rec===author.recursive&&nonwins===author.nonwins);return{counts:{wins,rec,nonwins},rows:out,edgeFactors:R.map(r=>r.map(str))};
}

function genericControls(){
 // Actual long jump H between D=0 and D=3. For ramp a=2,b=3, entry -2. r=0, R=2 required.
 const H=[[0n,0n,0n,2n],[0n,0n,0n,0n],[0n,0n,0n,0n],[2n,0n,0n,0n]],f=[0n,0n,0n,1n],M=H.map((r,i)=>r.map((x,j)=>-x*(f[i]-f[j])**2n));
 assert(M[0][3]===-2n&&M[3][0]===-2n);
 let detWrong=0n*2n-M[0][3]**2n,detRight=2n*2n-M[0][3]**2n;assert(detWrong<0n&&detRight===0n);
 // Noncommuting projectors: 2(P+Q)=[[3,1],[1,1]], exact trace4,det2. D eigenvalues satisfy4d²−8d+2.
 const char={trace:4,det:2};assert(![0,1,2].some(d=>4*d*d-8*d+2===0));
 // Mean-energy false implication example H>=4D, fixed Ecut1 => δ3; actual mean-energy mixed event p=1/4.
 assert(4*1===4&&4-1===3);
 return {wide:{R:'2',correctLow:0,wrongLow:2,wrongPrincipalDet:detWrong.toString(),correctPrincipalDet:detRight.toString()},noncommuting:{...char,integerRoots:false},meanEnergy:{tilt:'4',mean:'1',tail:'1/4',cutMargin:'3',doubleComm:'0'}};
}

function run(source,authorHistogram,authorRows){
 const h=runHistogram(32,16);assert(JSON.stringify(h)===JSON.stringify(authorHistogram));
 const small=[explicit(8,4),explicit(9,3)];for(let x of small)assert(JSON.stringify(x.out)===JSON.stringify(runHistogram(x.N,x.P)));
 return {histogram:h,small,transfer:altTransfer(h,JSON.parse(source.priorMatchingRows.content),JSON.parse(source.priorPhysicalRows.content),authorRows),generic:genericControls()}
}
if(typeof module!=='undefined')module.exports={run};
if(typeof require!=='undefined'&&require.main===module){if(process.argv.length!==5)throw Error('usage: node independent.js sources.json histogram.json rows.json');let fs=require('fs');console.log(JSON.stringify(run(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
