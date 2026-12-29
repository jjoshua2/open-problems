
function ints6(cap=3){
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),sc=(a,b)=>Q(a[0]*BigInt(b),a[1]),zero=Q(0),fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},df=n=>{let z=1n;for(let i=n;i>=1;i-=2)z*=BigInt(i);return z},bin=(n,k)=>fact(n)/(fact(k)*fact(n-k));
let orb=[];for(let n=0;n<=cap;n++)for(let x=0;x<=n;x++)orb.push({x,y:n-x,n,N:(2n**BigInt(n)*fact(x)*fact(n-x)).toString()});let L=orb.length,herm=[[1n],[0n,2n]];
for(let n=2;n<=cap;n++){let p=Array(n+1).fill(0n);for(let j=0;j<herm[n-1].length;j++)p[j+1]+=2n*herm[n-1][j];for(let j=0;j<herm[n-2].length;j++)p[j]-=2n*BigInt(n-1)*herm[n-2][j];herm.push(p)}
let prod=(a,b)=>{let p=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return p};
let cond=(a,b)=>{let p=Array(a.length+b.length-1).fill(zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){if(!a[i]||!b[j])continue;for(let k=0;k<=i;k++)for(let l=0;l<=j;l++){let m=i+j-k-l;if(m%2)continue;let v=a[i]*b[j]*bin(i,k)*bin(j,l)*(l%2?-1n:1n)*df(m-1);p[k+l]=add(p[k+l],Q(v,2n**BigInt(k+l+m)))}}return p};
let pol=(i,j,k,l,axis)=>cond(prod(herm[orb[i][axis]],herm[orb[k][axis]]),prod(herm[orb[j][axis]],herm[orb[l][axis]]));
let moment=(a,b)=>a%2||b%2?zero:Q(df(a+b-1)*df(a-1)*df(b-1),2n**BigInt((a+b)/2)*fact((a+b)/2));
let pairs=[];for(let i=0;i<L;i++)for(let j=i;j<L;j++)pairs.push([i,j]);let ids=Array.from({length:L},()=>Array(L));pairs.forEach(([i,j],a)=>ids[i][j]=ids[j][i]=a);let I=Array.from({length:pairs.length},()=>Array(pairs.length)),D=1n;
for(let a=0;a<pairs.length;a++)for(let b=a;b<pairs.length;b++){let [i,k]=pairs[a],[j,l]=pairs[b],x=pol(i,j,k,l,'x'),y=pol(i,j,k,l,'y'),z=zero;for(let p=0;p<x.length;p++)for(let q=0;q<y.length;q++)if(x[p][0]&&y[q][0])z=add(z,mul(mul(x[p],y[q]),moment(p,q)));I[a][b]=I[b][a]=z;D=D*z[1]/gcd(D,z[1])}
let integrals=I.map(r=>r.map(q=>(q[0]*(D/q[1])).toString()));
return {orb,ids,D:String(D),integrals};
}
function extension6(baseMat,baseFit,prior) {
 const ints=ints6(4),{orb,ids,D}=ints,L=orb.length;
 const integrals=ints.integrals.map(r=>r.map(BigInt)),spin=x=>Math.floor(x/L),I=(a,b,c,d)=>integrals[ids[a%L][c%L]][ids[b%L][d%L]],
 V=(a,b,c,d)=>(spin(a)===spin(c)&&spin(b)===spin(d)?I(a,b,c,d):0n)-(spin(a)===spin(d)&&spin(b)===spin(c)?I(a,b,d,c):0n);
 let pop=x=>{let s=0;while(x){x&=x-1;s++}return s},act=(m,i,create)=>{if(!!(m&(1<<i))===create)throw Error('CAR');return[m^(1<<i),pop(m&((1<<i)-1))%2?-1n:1n]},sig=(m,a,b,c,d,target)=>{let s=1n;for(let [i,cr]of [[c,false],[d,false],[b,true],[a,true]]){let z=act(m,i,cr);m=z[0];s*=z[1]}if(m!==target)throw Error('target');return s};
 const NN=orb.map(x=>BigInt(x.N));
 function state(q) {return {q,mask:q.reduce((m,i)=>m|(1<<i),0),norm:q.reduce((s,i)=>s*NN[i%L],1n).toString(),one:q.reduce((s,i)=>s+100*(1+orb[i%L].n),0)}}
 function cell(A,B) {let diff=A.mask^B.mask;if(pop(diff)>4)return 0n;let a=A.q.filter(x=>!(B.mask&(1<<x))),b=B.q.filter(x=>!(A.mask&(1<<x))),c=A.q.filter(x=>B.mask&(1<<x)),norm=c.reduce((s,k)=>s*NN[k%L],1n),v=0n;
  if(a.length===0){for(let k=0;k<c.length;k++)for(let l=k+1;l<c.length;l++){let x=c[k],y=c[l];v+=V(x,y,x,y)*(norm/(NN[x%L]*NN[y%L]))}}
  else if(a.length===1){for(let x of c){let [p,q]=[a[0],x].sort((x,y)=>x-y),[r,s]=[b[0],x].sort((x,y)=>x-y);v+=sig(B.mask,p,q,r,s,A.mask)*V(p,q,r,s)*(norm/NN[x%L])}}
  else v=sig(B.mask,a[0],a[1],b[0],b[1],A.mask)*V(a[0],a[1],b[0],b[1])*norm;return v;
 }

 function oneCell(A,B){let a=A.q.filter(x=>!(B.mask&(1<<x))),b=B.q.filter(x=>!(A.mask&(1<<x)));if(a.length!==1)return 0n;let p=a[0],r=b[0],x=orb[p%L],y=orb[r%L];if(Math.floor(p/L)!==Math.floor(r/L)||!((x.x===y.x&&Math.abs(x.y-y.y)===2)||(x.y===y.y&&Math.abs(x.x-y.x)===2)))return 0n;let cc=A.q.filter(k=>B.mask&(1<<k)),norm=cc.reduce((s,k)=>s*NN[k%L],1n),sg=(pop(B.mask&((1<<r)-1))+pop((B.mask^(1<<r))&((1<<p)-1)))%2?-1n:1n;return sg*norm*BigInt((x.n>y.n?x:y).N)}
 const R=10n**100n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),root=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},at=(d,n)=>{let lo=0n,hi=0n;for(let i=0;i<n;i++){let den=BigInt(2*i+1)*d**BigInt(2*i+1),v=(i%2?-R:R);lo+=F(v,den);hi+=C(v,den)}let rem=C(R,BigInt(2*n+1)*d**BigInt(2*n+1));return n%2?[lo-rem,hi]:[lo,hi+rem]},a=at(5n,100),b=at(239n,45),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]],klo=root(F(2n*pi[0]*R,1n)),khi=root(C(2n*pi[1]*R,1n))+1n,DD=BigInt(D);
 const old=baseMat.states.map(s=>state(s.q.map(x=>x<10?x:x+L-10)));
 if(old.length!==610||L!==15||old.some((s,i)=>s.norm!==baseMat.states[i].norm||s.one!==baseMat.states[i].one)||baseFit.omega!==4||baseFit.ratio.join()!=='1,1'||baseFit.cap!==3)throw Error('embed');
 const prev=prior.arms[0];for(let s of prev.extensionStates){let t=state(s.q);if(t.mask!==s.mask||t.norm!==s.norm||t.one!==s.one)throw Error('prior extension state');old.push(t)}if(old.length!==738||prev.fit.q.length!==738)throw Error('prior rank');const qold=prev.fit.q.map(BigInt),nz=qold.map((v,i)=>v!==0n?i:-1).filter(i=>i>=0),Nold=qold.reduce((s,v,i)=>s+v*v*BigInt(old[i].norm),0n),HF=old[0];
 const candidates=[],counts={shell4:0,triple3:0},all=[];for(let a=0;a<L;a++)for(let b=a+1;b<L;b++)for(let c=b+1;c<L;c++)all.push([a,b,c]);
 function score(v,b,st,weighted=true){let A=0n,B=v,l=A*R+B*(B>=0n?klo:khi),u=A*R+B*(B>=0n?khi:klo),lo=l<=0n&&u>=0n?0n:l*l<u*u?l*l:u*u,hi=l*l>u*u?l*l:u*u,den=BigInt(st.norm)*BigInt(weighted?st.one-HF.one:1);if(den<=0n)throw Error('positive excitation');return {lo,hi,den,A,B}}
 let scanned=0,minDen=Infinity,maxDen=0,existing=new Set(old.map(s=>s.mask));
 for(let a of all)for(let b of all){let promotions=a.filter(x=>x>=3).length+b.filter(x=>x>=3).length,ac=a[2],bc=b[2],tag=promotions<=2&&(ac>=10||bc>=10)?'shell4':promotions===3&&ac<10&&bc<10?'triple3':null;if(!tag)continue;
  let st=state(a.concat(b.map(x=>x+L)));if(existing.has(st.mask))continue;counts[tag]++;minDen=Math.min(minDen,st.one-HF.one);maxDen=Math.max(maxDen,st.one-HF.one);let rv=0n,rb=0n;for(let i of nz){rv+=qold[i]*cell(st,old[i]);rb+=qold[i]*oneCell(st,old[i]);if(++scanned>1080000)throw Error('candidate cap')}
  candidates.push({...st,tag,rv,rb,sA:score(rv,rb,st),sB:score(rv,rb,st,false)})
 }
 if(new Set(candidates.map(x=>x.mask)).size!==3743||counts.shell4!==1075||counts.triple3!==2668||scanned!==1077984||nz.length!==288)throw Error('pool');
 let ties=0;function take(key){return candidates.slice().sort((a,b)=>{let x=a[key],y=b[key];if(x.lo*y.den>y.hi*x.den)return -1;if(y.lo*x.den>x.hi*y.den)return 1;let equal=x.A*x.A*y.den===y.A*y.A*x.den&&x.B*x.B*y.den===y.B*y.B*x.den&&x.A*x.B*y.den===y.A*y.B*x.den;if(!equal)throw Error('unresolved ranking');ties++;return a.mask-b.mask}).slice(0,128)}
 let sels=[take('sA'),take('sB')],oldEntries=[],oldMap=new Map(baseMat.entries.map(e=>[e.i+','+e.j,e]));for(let i=0;i<610;i++)for(let j=0;j<=i;j++){let v=cell(old[i],old[j]),b=oneCell(old[i],old[j]);if(v||b||i===j){let p=oldMap.get(i+','+j);if(!p||v*BigInt(baseMat.D)!==BigInt(p.v)*DD||b!==BigInt(p.b))throw Error('old cell exact');oldEntries.push({i,j,v:String(v),b:String(b)})}}if(oldEntries.length!==baseMat.entries.length)throw Error('old cell count');let pmap=new Map(prev.extensionEntries.map(e=>[e.i+','+e.j,e]));for(let i=610;i<738;i++)for(let j=0;j<=i;j++){let v=cell(old[i],old[j]),b=oneCell(old[i],old[j]);if(v||b||i===j){let p=pmap.get(i+','+j);if(!p||v!==BigInt(p.v)||b!==BigInt(p.b))throw Error('retained extension mismatch');oldEntries.push({i,j,v:p.v,b:p.b})}}if(oldEntries.length!==prev.rowCount)throw Error('prior extension count');
 function exact(states,entries,q){let qv=q.map(BigInt),N=0n,A0=0n,B0=0n,V=0n;for(let i=0;i<states.length;i++){let w=qv[i]**2n*BigInt(states[i].norm);N+=w;A0+=w*BigInt(states[i].one/100)}for(let e of entries){let w=(e.i===e.j?1n:2n)*qv[e.i]*qv[e.j];V+=w*BigInt(e.v);B0+=w*BigInt(e.b)}if(N<=0n||V<=0n)throw Error('norm/repulsion');let h=4n*A0,lo=F((h*DD*R+V*klo)*T,N*DD*R),hi=C((h*DD*R+V*khi)*T,N*DD*R);return {N,A0,B0,V,lo,hi}}
 let priorExact=exact(old,oldEntries,prev.fit.q);if(priorExact.hi!==62352623189428n)throw Error('old ray');
 function calc(sel){let states=old.concat(sel.map(({q,mask,norm,one})=>({q,mask,norm,one}))),n=states.length,entries=oldEntries.slice();for(let i=old.length;i<n;i++)for(let j=0;j<=i;j++){let v=cell(states[i],states[j]),b=oneCell(states[i],states[j]);if(v||b||i===j)entries.push({i,j,v:String(v),b:String(b)})}
  let norm=states.map(s=>Number(s.norm)),one=states.map(s=>s.one/100*4),ee=entries.map(({i,j,v,b})=>[i,j,(Number(v)*Math.sqrt(2*Math.PI)/Number(D))/Math.sqrt(norm[i]*norm[j])]),rows=Float64Array.from(one);for(let [i,j,v]of ee){rows[i]+=Math.abs(v);if(i!==j)rows[j]+=Math.abs(v)}let shift=Math.ceil(Math.max(...rows))+1;
  let vec=Float64Array.from(states,(_,i)=>i<738?Number(qold[i])*Math.sqrt(norm[i])/Math.sqrt(Number(Nold)):0),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),apply=v=>{let w=Float64Array.from(v,(x,i)=>x*one[i]);for(let [i,j,a]of ee){w[i]+=a*v[j];if(i!==j)w[j]+=a*v[i]}return w};
  for(let k=0;k<1200;k++){let w=apply(vec);for(let i=0;i<n;i++)w[i]=shift*vec[i]-w[i];let z=Math.sqrt(dot(w,w));for(let i=0;i<n;i++)vec[i]=w[i]/z}
  let w=apply(vec),E=dot(vec,w),q=Array.from(vec,(x,i)=>Math.round(1e12*x/Math.sqrt(norm[i])));if(!q.every(Number.isSafeInteger))throw Error('q rounding');return {rowCount:entries.length,fit:{E,q,shift,res:Math.sqrt(vec.reduce((s,x,i)=>s+(w[i]-E*x)**2,0))},exact:exact(states,entries,q),states,entries}
 }
 let arms=sels.map(calc),ga=priorExact.lo-arms[0].exact.hi,gb=priorExact.lo-arms[1].exact.hi,matched=arms[1].exact.lo-arms[0].exact.hi;
 return JSON.parse(JSON.stringify({D,counts,scanned,nz:nz.length,minDen,maxDen,ties,priorExact,pi,k:[klo,khi],candidates:candidates.map(({mask,tag,norm,one,rv,rb})=>[mask,tag,norm,one,rv,rb]),sels:sels.map(a=>a.map(x=>x.mask)),tags:sels.map(a=>a.reduce((s,x)=>(s[x.tag]=(s[x.tag]||0)+1,s),{})),overlap:sels[0].filter(x=>sels[1].some(y=>x.mask===y.mask)).length,arms:arms.map(({states,entries,...a})=>({...a,extensionStates:states.slice(738),extensionEntries:entries.slice(oldEntries.length)})),ga,gb,matched,primary:ga>=10301006453n,controlPrimary:gb>=10301006453n,matchedPass:matched>=1000000000n,stretch:arms[0].exact.hi<=62259613124900n,controlStretch:arms[1].exact.hi<=62259613124900n},(_,x)=>typeof x==='bigint'?String(x):x))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),read=f=>JSON.parse(fs.readFileSync(f));console.log(JSON.stringify(extension6(read('prior-matrix.json'),read('prior-q.json')[7],read('prior-rows.json')),null,2))}
