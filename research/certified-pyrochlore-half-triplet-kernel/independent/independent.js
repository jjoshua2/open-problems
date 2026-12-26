
const assert=(x,m)=>{if(!x)throw Error(m||'assert')},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
function sector(nup){
 // reversed mask order, center labelled 6, left outer sites 0,1,2, right 3,4,5.
 let S=Array.from({length:128},(_,i)=>127-i).filter(x=>x.toString(2).replace(/0/g,'').length===nup),d=S.length,ix=new Map(S.map((x,i)=>[x,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0n)),I=zero();for(let i=0;i<d;i++)I[i][i]=1n;
 const add=(A,B,k=1n)=>A.map((r,i)=>r.map((x,j)=>x+k*B[i][j])),scale=(A,k)=>A.map(r=>r.map(x=>x*k)),mul=(A,B)=>{let C=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k])for(let j=0;j<d;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C},eq=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j]));
 function sumSwap(t){let A=zero();for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=0;k<d;k++){let s=S[k],a=t[i],b=t[j],u=((s>>a)^(s>>b))&1;A[ix.get(u?s^(1<<a)^(1<<b):s)][k]++}return A;}
 // sum of six swaps = total S_t^2, because sum swaps =2H_t+3I.
 let J1=sumSwap([6,0,1,2]),J2=sumSwap([6,3,4,5]),HA=add(scale(J1,2n),I,-6n),HB=add(scale(J2,2n),I,-6n),H=add(HA,HB);
 // projector denominator 24, eigenvalues of J_t=0,2,6.
 function project(J){let q=[scale(mul(add(J,I,-2n),add(J,I,-6n)),2n),scale(mul(J,add(J,I,-6n)),-3n),mul(J,add(J,I,-2n))];assert(eq(add(add(q[0],q[1]),q[2]),scale(I,24n)));for(let a=0;a<3;a++){assert(eq(mul(q[a],q[a]),scale(q[a],24n)));for(let b=0;b<a;b++)assert(eq(mul(q[a],q[b]),zero()))}return q}
 let PA=project(J1),PB=project(J2),P=PA.map((a,i)=>add(a,PB[i]));
 function schur(A,permitFail=false){
   let M=A.map(r=>r.slice()),prev=1n,piv=[],positive=0;
   assert(eq(M,M[0].map((_,i)=>M.map(r=>r[i]))));
   for(let k=0;k<d;k++){let j=k;for(let i=k+1;i<d;i++)if(M[i][i]>M[j][j])j=i;
    if(M[j][j]<=0n){if(M[j][j]<0n||M.slice(k).some(r=>r.slice(k).some(x=>x!==0n)))return {positive,zeros:d-positive,fail:true,k};break;}
    if(j!==k){[M[j],M[k]]=[M[k],M[j]];for(let r of M)[r[j],r[k]]=[r[k],r[j]]}
    let p=M[k][k];piv.push(p.toString());positive++;
    for(let i=k+1;i<d;i++)for(let j=i;j<d;j++){let w=p*M[i][j]-M[i][k]*M[k][j];assert(w%prev===0n,'exact Schur div');M[i][j]=M[j][i]=w/prev}
    prev=p;
   }
   return {positive,zeros:d-positive,fail:false,first:piv[0],last:piv.at(-1)};
 }
 let forms=[];
 for(let [a,F2] of [[8n,3n],[15n,6n]]){let M=add(add(scale(H,6n),scale(P[1],a)),I,-12n*F2),r=schur(M);assert(!r.fail);forms.push({a:a.toString(),F2:F2.toString(),...r})}
 let geo=schur(add(scale(I,36n),P[0],-1n));assert(!geo.fail);
 let high=schur(add(add(scale(H,2400n),scale(P[1],3200n)),I,-14401n));
 let result={nup,d,forms,geo,overstrongRejected:high.fail};if(nup===3){
  let v=S.map(()=>0n);for(let a of [0,1])for(let b of [3,4])for(let c of [6,2,5])v[ix.get((1<<a)|(1<<b)|(1<<c))]+=BigInt((a===0?1:-1)*(b===3?1:-1)*(c===6?2:-1));
  const mv=(A,v)=>A.map(r=>r.reduce((s,x,j)=>s+x*v[j],0n)),dot=(v,w)=>v.reduce((s,x,j)=>s+x*w[j],0n);
  assert(mv(P[2],v).every(x=>x===0n));let norm=dot(v,v),num=dot(v,mv(H,v));assert(norm===24n&&num===-240n);result.control={norm:norm.toString(),rawH:num.toString(),v:v.map(String)};
 }
 return result;
}
function alternateLocal(){let R=Array.from({length:8},(_,nup)=>sector(nup));assert(R[3].forms[0].positive===27&&R[3].forms[1].positive===30&&R[3].geo.positive===31&&R[3].overstrongRejected);return R}

function alternateGeometry(){
 const d=[[0,0,0],[-1,0,0],[0,-1,0],[0,0,-1]],delta=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
 let directions=[[],[],[],[]],checked=0;
 // If distance squared 8 then coordinates even <=2 => |q_j+q_k|<=1, each q_i half sum difference <=1.5.
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){
  let q=[x,y,z],v=[4*(y+z)+delta[j][0]-delta[i][0],4*(x+z)+delta[j][1]-delta[i][1],4*(x+y)+delta[j][2]-delta[i][2]],near=v.reduce((a,b)=>a+b*b,0)===8;
  let endpoints=(i!==j)&&((x===0&&y===0&&z===0)||q.every((v,k)=>v+d[j][k]===d[i][k]));
  assert(near===endpoints,'metric endpoint mismatch');if(near)directions[i].push([j,x,y,z]);checked++;
 }
 assert(directions.every(r=>r.length===6));
 let out=[];for(let L of [3,4,6,8]){
  let mod=x=>(x%L+L)%L,N=4*L**3,C=L**3,id=(i,x,y,z)=>(((mod(z)*L+mod(y))*L+mod(x))*4+i),T=Array.from({length:2*C},()=>[]),nb=Array.from({length:N},()=>new Set()),bondCounts=new Map(),pairCounts=new Map(),cell=(x,y,z)=>((mod(z)*L+mod(y))*L+mod(x)),key=(u,v)=>u<v?u+':'+v:v+':'+u;
  for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let z=0;z<L;z++)for(let i=0;i<4;i++){
    let u=id(i,x,y,z),a=cell(x,y,z),b=C+cell(x+d[i][0],y+d[i][1],z+d[i][2]);T[a].push(u);T[b].push(u);
    let k=key(a,b);assert(!pairCounts.has(k));pairCounts.set(k,u);
    for(let [j,dx,dy,dz] of directions[i]){let v=id(j,x+dx,y+dy,z+dz);assert(v!==u);nb[u].add(v)}
  }
  assert(nb.every((r,u)=>r.size===6&&[...r].every(v=>nb[v].has(u))));assert(T.every(r=>new Set(r).size===4));
  for(let r of T)for(let u of r)for(let v of r)if(u<v){assert(nb[u].has(v));let k=key(u,v);bondCounts.set(k,(bondCounts.get(k)||0)+1)}
  assert(bondCounts.size===3*N&&[...bondCounts.values()].every(x=>x===1));
  let deg=Array(2*C).fill(0),double=new Map();for(let [k,u] of pairCounts){let [a,b]=k.split(':').map(Number);assert(T[a].filter(x=>T[b].includes(x)).length===1);deg[a]++;deg[b]++;for(let r of [T[a],T[b]])for(let v of r)for(let w of r)if(v<w){let kk=key(v,w);double.set(kk,(double.get(kk)||0)+1)}}
  assert(pairCounts.size===N&&deg.every(x=>x===4)&&double.size===3*N&&[...double.values()].every(x=>x===4));
  let seen=new Set(),stack=[0];while(stack.length){let u=stack.pop();if(seen.has(u))continue;seen.add(u);for(let v of nb[u])if(!seen.has(v))stack.push(v)}assert(seen.size===N,'connected');
  let matched=new Set();for(let r of T.slice(0,C))for(let [a,b] of [[r[0],r[1]],[r[2],r[3]]]){assert(!matched.has(a)&&!matched.has(b)&&nb[a].has(b));matched.add(a);matched.add(b)}assert(matched.size===N);
  out.push({L,N,bonds:bondCounts.size,pairs:pairCounts.size,tetra:T.length,connected:seen.size,matching:matched.size/2,everyPairBondCoverage:4})
 }
 return {checked,degree:directions.map(x=>x.length),out};
}

const F=x=>{if(Array.isArray(x))return x;let [a,b='1']=String(x).split('/');return norm(BigInt(a),BigInt(b))},norm=(a,b)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>norm(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>norm(x[0]*y[0],x[1]*y[1]),N=x=>[-x[0],x[1]],S=(x,y)=>A(x,N(y)),D=(x,y)=>norm(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],min=a=>a.reduce((x,y)=>C(x,y)<=0n?x:y),max=a=>a.reduce((x,y)=>C(x,y)>=0n?x:y),str=x=>x.join('/');
const eq=(a,b)=>assert(C(a,F(b))===0n,'exact '+str(a)+' != '+b);
function round(x,up){let n=x[0]*1000000000000n,d=x[1],q=n/d,r=n%d;if(up&&r>0n)q++;if(!up&&r<0n)q--;return q.toString()+'/1000000000000'}
function alternateTransfer(input,rows){
 let L=F(input.L),U=F(input.U),lines=input.entropyRows.filter(x=>x.spin==='1/2'),out=[],ramps=[],counts={entropyGains:0,dimerGains:0,strictVsGlobal:0,rampStrict:0,rampNonwins:0};
 // energy-only elimination from P1 two pair inequalities.
 function multiplet(e){
  let p1=max([F(0),S(F('3/32'),D(e,F(4))),S(F('1/10'),M(F('2/15'),e))]);
  return[p1,D(S(A(F(3),M(F(4),e)),M(F(2),p1)),F(6)),max([F(0),S(F('-1/2'),M(F(2),e))])]
 }
 // B0=.5−(2/3)e−(2/3)B1, substitute each separate lower before minimizing at spectral e=L.
 let p0u=min([F('3/4'),S(F('7/16'),D(L,F(2))),S(F('13/30'),M(F('26/45'),L))]);
 for(let raw of rows.transfer.rows){
  let T=F(raw.T),global=min([F(0),A(U,M(F('7/10'),T))]),cand=[{label:!T[0]?'ground U':global[0]===0n?'zero trace':'global entropy',e:global,b:F(0)}];
  for(let x of lines){let [a,b]=x.line.map(F),f=S(F(1),M(b,T));if(f[0]>0n)cand.push({label:'rank-specific depth '+x.depth,e:D(A(U,M(T,a)),f),b})}
  if(T[0]){
   // x/(1+x) with denominators cleared: x=(6T+1)/(64T³).
   let xt=A(M(F(6),T),F(1)),den=A(M(F(64),M(T,M(T,T))),xt),dimer=N(D(M(T,xt),M(F(2),den)));cand.push({label:'rational dimer pressure',e:dimer,b:F(0)});eq(dimer,raw.dimerEnergyUpper);
  }else assert(raw.dimerEnergyUpper===null);
  let best=cand.reduce((a,b)=>C(a.e,b.e)<=0n?a:b),[p1,p2,p0l]=multiplet(best.e),p2old=D(A(F(3),M(F(4),best.e)),F(6)),p1global=multiplet(global)[0];
  for(let [v,k] of [[best.e,'energyUpper'],[p1,'p1Lower'],[p2,'p2Upper'],[p0l,'p0Lower'],[p0u,'p0Upper'],[p2old,'p2EnergyOnly'],[p1global,'p1GlobalOnlyLower']])eq(v,raw[k]);
  for(let [v,k,z] of [[p1,'p1LowerOutward12',false],[p2,'p2UpperOutward12',true],[p0l,'p0LowerOutward12',false],[p0u,'p0UpperOutward12',true]])assert(raw[k]===round(v,z));
  assert(raw.label===best.label);assert(raw.entropyGain===best.label.startsWith('rank-specific'));assert(raw.dimerGain===(best.label==='rational dimer pressure'));assert(raw.strictVsGlobal===(C(p1,p1global)>0n));
  counts.entropyGains+=+raw.entropyGain;counts.dimerGains+=+raw.dimerGain;counts.strictVsGlobal+=+raw.strictVsGlobal;
  out.push({T:raw.T,label:best.label,u:str(best.e),p1:str(p1),p2:str(p2),p0Lower:str(p0l),p0Upper:str(p0u)});
  for(let w of rows.transfer.ramps.filter(x=>x.T===raw.T)){
    let d=F(w.d),strict=C(p1,d)>0n;
    assert(strict===w.strict);if(!strict){counts.rampNonwins++;ramps.push({T:w.T,d:w.d,strict});continue}
    counts.rampStrict++;let variants=[];
    for(let [a,f] of [[F(8),F('3/2')],[F(15),F(3)]]){
      let g=S(S(D(f,F(4)),M(D(a,F(2)),d)),best.e);if(g[0]<=0n)continue;
      let width=D(M(F('2/3'),g),a),d2=A(d,width),c=A(best.e,D(g,F(3))),margin=D(g,F(3)),factor=M(F(6),A(F(1),D(F(1),M(width,width)))),coef=D(M(F(864),M(factor,factor)),margin);
      // Verify independent identity by substitution (not relying on author expression).
      eq(margin,S(S(D(f,F(4)),M(D(a,F(2)),d2)),c));assert(C(d2,d)>0n&&C(d2,F(1))<0n);
      let rate=T[0]?D(M(S(F(1),M(T,best.b)),D(g,F(3))),M(F(2),T)):F(0);variants.push({a,F:f,width,d2,c,margin,coef,rate});
    }
    let b=variants.reduce((a,b)=>C(a.coef,b.coef)<=0n?a:b);for(let [k,v] of Object.entries(b))eq(v,w[k]);ramps.push({T:w.T,d:w.d,strict,...Object.fromEntries(Object.entries(b).map(([k,v])=>[k,str(v)]))});
  }
 }
 for(let [k,v] of Object.entries(counts))assert(v===rows.transfer.counts[k],k);return {rows:out,ramps,counts};
}

function run(input,rows){return {local:alternateLocal(),geometry:alternateGeometry(),transfer:alternateTransfer(input,rows)}}
if(typeof module!=='undefined')module.exports={run};
if(typeof require!=='undefined'&&require.main===module){if(process.argv.length!==4)throw Error('usage: node independent.js inputs.json rows.json');let fs=require('fs');console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2))}
