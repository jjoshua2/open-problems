function auditIMPScalar(src,expected){
 const S=10n**12n,B=2n**100n,fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y);
 function exact(x){let a=new ArrayBuffer(8),d=new DataView(a);d.setFloat64(0,x);let t=d.getBigUint64(0),e=Number(t>>52n&2047n),m=(t&((1n<<52n)-1n))+(e?1n<<52n:0n),p=(e||1)-1075+100;if(!m)return 0n;if(p<0)throw Error("dyadic range");return (t>>63n?-m:m)<<BigInt(p)}
 let h=src.actual.spins.up,ed=exact(h[0]),e=h[1].map(z=>exact(z[0])),v=h[1].map(z=>exact(z[1])),rd=fl(ed*S,B),re=e.map(x=>fl(x*S,B)),rv=v.map(x=>fl(x*S,B));
 if(String(rd)!==expected.ed||JSON.stringify(re.map(String))!==JSON.stringify(expected.e)||JSON.stringify(rv.map(String))!==JSON.stringify(expected.v))throw Error("rounding");
 function inertia(d,e,v,x,a){let p=e.map(z=>z-x);if(p.some(z=>!z))return null;let prod=p.reduce((z,t)=>z*t,1n),Q=(d+a-x)*prod;for(let i=0;i<p.length;i++)Q-=v[i]*v[i]*(prod/p[i]);if(!Q)return null;return p.filter(z=>z<0n).length+Number(Q*prod<0n)}
 let floor=[],actualChecks=0,roundedChecks=0;
 for(let j=0;j<=100;j++){let a=BigInt(j)*S/50n,x=expected.floor[j];if(String(a)!==x.a)throw Error("grid");let ev=[];
 for(let k=0;k<10;k++){let lo=-6n*S,hi=6n*S;if(inertia(rd,re,rv,lo,a)!==0||inertia(rd,re,rv,hi,a)!==10)throw Error("endpoints");
 while(hi-lo>4n){let t=(hi+lo)/2n,c=inertia(rd,re,rv,t,a);if(c===null){t++;c=inertia(rd,re,rv,t,a);if(c===null){t-=2n;c=inertia(rd,re,rv,t,a);if(c===null)break}}if(c<=k)lo=t;else hi=t}
 let l=lo-10n;if(String(l)!==x.ev[k])throw Error("stored floor");if(inertia(rd,re,rv,lo,a)>k)throw Error("rounded lower");roundedChecks++;
 // Exact actual matrix direct integer representation on common denominator B*S.
 let c=inertia(ed*S,e.map(y=>y*S),v.map(y=>y*S),l*B,a*B);if(c===null||c>k)throw Error("actual floor");actualChecks++;ev.push(l)}
 let sp=[0n];for(let i of ev)sp.push(sp.at(-1)+i);if(JSON.stringify(sp.map(String))!==JSON.stringify(x.sp))throw Error("prefix");floor.push({a,sp})}
 let rows=[];for(let u=0;u<=10;u++)for(let v=u;v<=10;v++){let best;for(let {a,sp}of floor){let L=sp[u]+sp[v]-a;if(!best||L>best.L)best={u,v,L,a}}rows.push({...best,L:String(best.L),a:String(best.a)})}
 if(JSON.stringify(rows)!==JSON.stringify(expected.rows))throw Error("sector max");return{rows,actualChecks,roundedChecks}}
function auditAHFScalar(src,expected){
 const S=10n**12n,B=2n**100n,fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y);
 function exact(x){let a=new ArrayBuffer(8),d=new DataView(a);d.setFloat64(0,x);let t=d.getBigUint64(0),e=Number(t>>52n&2047n),m=(t&((1n<<52n)-1n))+(e?1n<<52n:0n),p=(e||1)-1075+100;if(!m)return 0n;if(p<0)throw Error("dyadic range");return (t>>63n?-m:m)<<BigInt(p)}
 let h=src.actual.spins.up,ed=exact(h[0]),e=h[1].map(z=>exact(z[0])),v=h[1].map(z=>exact(z[1])),rd=fl(ed*S,B),re=e.map(x=>fl(x*S,B)),rv=v.map(x=>fl(x*S,B));
 if(String(rd)!==expected.ed||JSON.stringify(re.map(String))!==JSON.stringify(expected.e)||JSON.stringify(rv.map(String))!==JSON.stringify(expected.v))throw Error("rounding");
 function inertia(d,e,v,x,a){let p=e.map(z=>z-x);if(p.some(z=>!z))return null;let prod=p.reduce((z,t)=>z*t,1n),Q=(d+a-x)*prod;for(let i=0;i<p.length;i++)Q-=v[i]*v[i]*(prod/p[i]);if(!Q)return null;return p.filter(z=>z<0n).length+Number(Q*prod<0n)}
 let floor=[],actualChecks=0,roundedChecks=0;
 for(let j=0;j<=200;j++){let a=BigInt(j)*S/50n,x=expected.floor[j];if(String(a)!==x.a)throw Error("grid");let ev=[];
 for(let k=0;k<10;k++){let lo=-12n*S,hi=12n*S;if(inertia(rd,re,rv,lo,a)!==0||inertia(rd,re,rv,hi,a)!==10)throw Error("endpoints");
 while(hi-lo>4n){let t=(hi+lo)/2n,c=inertia(rd,re,rv,t,a);if(c===null){t++;c=inertia(rd,re,rv,t,a);if(c===null){t-=2n;c=inertia(rd,re,rv,t,a);if(c===null)break}}if(c<=k)lo=t;else hi=t}
 let l=lo-10n;if(String(l)!==x.ev[k])throw Error("stored floor");if(inertia(rd,re,rv,lo,a)>k)throw Error("rounded lower");roundedChecks++;
 // Exact actual matrix direct integer representation on common denominator B*S.
 let c=inertia(ed*S,e.map(y=>y*S),v.map(y=>y*S),l*B,a*B);if(c===null||c>k)throw Error("actual floor");actualChecks++;ev.push(l)}
 let sp=[0n];for(let i of ev)sp.push(sp.at(-1)+i);if(JSON.stringify(sp.map(String))!==JSON.stringify(x.sp))throw Error("prefix");floor.push({a,sp})}
 let rows=[];for(let u=0;u<=10;u++)for(let v=u;v<=10;v++){let best;for(let {a,sp}of floor){let L=sp[u]+sp[v]-a;if(!best||L>best.L)best={u,v,L,a}}rows.push({...best,L:String(best.L),a:String(best.a)})}
 if(JSON.stringify(rows)!==JSON.stringify(expected.rows))throw Error("sector max");return{rows,actualChecks,roundedChecks}}
function auditThermal(data,rows,U,N0,windows,temps,expected,tight=false){
 const S=10n**36n,T=10n**12n,ce=(a,b)=>(a+b-1n)/b,n=data.e.length+1,choose=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
 function expUp(g,t){if(g<0n)throw Error("gap");if(!g)return S;if(g>=120n*t)return 1n;
 // use lower x, halving with floor exactly equivalent to floor(g*S/(t*2^h)).
 let h=0n;while(g*S/(t<<h)>S)h++;let y=g*S/(t<<h),a=S,b=S;for(let j=1n;j<=(tight?40n:20n);j++){a=a*y/(S*j);b+=a}
 let e=ce(S*S,b);for(let j=0n;j<h;j++)e=ce(e*e,S);return e>S?S:e}
 let fMap=new Map(data.floor.map(x=>[x.a,x])),hist=new Map;
 function subset(f,k){let id=f.a+":"+k;if(hist.has(id))return hist.get(id);
 // independently enumerate with DP coefficient map by species cardinality.
 let dp=Array.from({length:k+1},()=>new Map);dp[0].set(0n,1n);let count=0;for(let e0 of f.ev){let e=BigInt(e0);for(let j=Math.min(k,++count);j>0;j--)for(let [z,c]of dp[j-1]){let y=z+e;dp[j].set(y,(dp[j].get(y)||0n)+c)}}
 let out=dp[k];if([...out.values()].reduce((a,b)=>a+b,0n)!==choose(n,k))throw Error("hist rank");if([...out.keys()].reduce((a,b)=>a<b?a:b)!==BigInt(f.sp[k]))throw Error("free floor");hist.set(id,out);return out}
 let bad=[],clipped=new Map,full=0n,singBad=0n;
 for(let x of rows){let d=x.u+x.v-N0,m=x.v-x.u,dim=choose(n,x.u)*choose(n,x.v);if(d===0&&m===0)continue;let weight=BigInt(d===0?(m===2?3:2):(m===0?1:2)),g=BigInt(x.selected)-U,f=fMap.get(x.a),base=BigInt(f.sp[x.u])+BigInt(f.sp[x.v])-BigInt(f.a)-U;if(base!==BigInt(x.L)-U)throw Error("scalar row");if(d===0)singBad+=weight*dim;full+=weight*dim;
 let rec={...x,d,weight,dim,g,base,f};
 if(g>base){let z=new Map;for(let [v,c]of subset(f,x.u))for(let [w,e]of subset(f,x.v)){let E=v+w-BigInt(f.a)-U;if(E<g)E=g;z.set(E,(z.get(E)||0n)+c*e)}if([...z.values()].reduce((s,x)=>s+x,0n)!==dim)throw Error("clip dimension");clipped.set(x.u+":"+x.v,z)}
 bad.push(rec)}
 // independent total spin multiplicity dimension by differences d_m-d_(m+1).
 let u=N0/2,dim0=choose(n,u)**2n,dim1=choose(n,u-1)*choose(n,u+1),Dgood=dim0-dim1;if(full!==4n**BigInt(n)-Dgood)throw Error("SU2 full dimension");let spBad=0n;for(let s=1;s<=Math.min(u,n-u);s++){let dim=choose(n,u-s)*choose(n,u+s),next=s===Math.min(u,n-u)?0n:choose(n,u-s-1)*choose(n,u+s+1);spBad+=BigInt(2*s+1)*(dim-next)}if(spBad!==singBad)throw Error("spin dimension");
 let out=[];for(let t of temps.map(BigInt)){let memo=new Map,zMemo=new Map;function exp(g){let key=String(g);if(!memo.has(key))memo.set(key,expUp(g,t));return memo.get(key)}function zrank(f,k){let key=f.a+":"+k;if(!zMemo.has(key)){let z=0n;for(let [e,c]of subset(f,k))z+=c*exp(e-BigInt(f.sp[k]));zMemo.set(key,z)}return zMemo.get(key)}
 for(let win of windows){let lo=BigInt(win[0]),hi=BigInt(win[1]),min=null,eligible=0,strict=0,clipStrict=0,jD=0n,jS=0n,jC=0n,cD=0n,cS=0n,cC=0n;
 for(let x of bad){let shift=BigInt(x.d)*(x.d<0?lo:hi),g=x.g-shift,base=x.base-shift;if(g<=0n)throw Error("window");if(min===null||g<min)min=g;let vd=x.dim*exp(g),vs=vd;if(base>=0n){eligible++;let tmp=ce(exp(base)*zrank(x.f,x.u)*zrank(x.f,x.v),S*S);if(tmp<vs){vs=tmp;strict++}}let vc=vs,h=clipped.get(x.u+":"+x.v);if(h){let v=0n;for(let [e,c]of h)v+=c*exp(e-shift);if(v<vc){vc=v;clipStrict++}}jD+=x.weight*vd;jS+=x.weight*vs;jC+=x.weight*vc;if(x.d!==0){cD+=x.weight*vd;cS+=x.weight*vs;cC+=x.weight*vc}}
 let B={naive:(4n**BigInt(n)-1n)*exp(min),jointDim:jD,jointTrace:jS,chargeDim:cD,chargeTrace:cS,jointClip:jC,chargeClip:cC},P=Object.fromEntries(Object.entries(B).map(([k,v])=>[k,String(S*T/(S+v))])),r={T:String(t),mu:win,minGap:String(min),eligible,strict,clipStrict,B:Object.fromEntries(Object.entries(B).map(([k,v])=>[k,String(v)])),P};if(!tight&&JSON.stringify(r)!==JSON.stringify(expected.rows[out.length]))throw Error("row mismatch "+out.length);if(tight)for(let [k,v]of Object.entries(B))if(v>BigInt(expected.rows[out.length].B[k]))throw Error("tight worse");out.push(r)}
 }
 let clipHist=[...clipped].map(([k,z])=>({k,bins:z.size,total:String([...z.values()].reduce((s,x)=>s+x,0n)),floorCount:String(z.get([...z.keys()].reduce((a,b)=>a<b?a:b)))}));if(JSON.stringify(clipHist)!==JSON.stringify(expected.clipHist))throw Error("clip hist");return {rows:out,clipHist,dimGood:String(Dgood),dimBad:String(full),sameChargeBad:String(singBad),histograms:hist.size}}
function stabilityAudit(rows,U,N){let lo,hi;for(let {u,v,selected}of rows){let d=u+v-N;if(!d)continue;let g=BigInt(selected)-U,D=BigInt(Math.abs(d)),obj={u,v,g:String(g),d:String(D),safe:String(g/D)};if(g<=0n)throw Error("gap");if(d<0){if(!lo||g*BigInt(lo.d)<BigInt(lo.g)*D)lo=obj}else{if(!hi||g*BigInt(hi.d)<BigInt(hi.g)*D)hi=obj}}return {lo,hi}}
const fs=require('fs'),read=p=>JSON.parse(fs.readFileSync(p,'utf8')),source=read(process.argv[2]),imp=read(process.argv[3]),ahf=read(process.argv[4]),expected=read(process.argv[5]),impSrc=read(process.argv[6]),ahfSrc=read(process.argv[7]);let ir=auditIMPScalar(impSrc,imp.scalar),ar=auditAHFScalar(ahfSrc,ahf.scalar),out={},tight={};for(let [id,d,rows]of [["IMP",imp,imp.final.rows],["AHF",ahf,ahf.rows]]){let k=id.toLowerCase(),s=source[id];out[k]=auditThermal(d.scalar,rows,BigInt(s.U),s.N0,s.mu,source.Ts,expected[k]);tight[k]=auditThermal(d.scalar,rows,BigInt(s.U),s.N0,s.mu,source.Ts,expected[k],true)}let stability={imp:stabilityAudit(imp.final.rows,BigInt(source.IMP.U),10),ahf:stabilityAudit(ahf.rows,BigInt(source.AHF.U),8)};if(JSON.stringify(stability)!==JSON.stringify(expected.stability))throw Error("stability discrepancy; expected IMP lower 11249939913");console.log(JSON.stringify({ir,ar,out,tight,stability},null,2));
