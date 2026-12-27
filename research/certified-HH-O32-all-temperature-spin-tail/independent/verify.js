function verify(prior, author){
const P=10n**120n,D=10n**12n,C=(n,d)=>(n+d-1n)/d;
function ex(n,d){if(n<0n){const [l,u]=ex(-n,d);if(!l)throw Error("recip underflow");return[P*P/u,C(P*P,l)]}let k=0;while(n*2n>d){d*=2n;k++}let L=P,H=P,pn=1n,pd=1n;for(let j=1n;j<=101n;j++){pn*=n;pd*=d*j;let l=P*pn/pd,u=C(P*pn,pd);if(j%2n){L-=u;H-=l}else{L+=l;H+=u}if(j===100n)var upper=H}let lower=L;if(lower<0n)lower=0n;while(k--){lower=lower*lower/P;upper=C(upper*upper,P)}return[lower,upper]}
function pw(l,u,k){let L=P,U=P;while(k--){L=L*l/P;U=C(U*u,P)}return[L,U]}
let d=[],g=[],tr=[],fac=n=>{let z=1n;while(n>0n)z*=n--;return z};for(let s=0;s<=17;s++)d.push(s>16?0n:(fac(32n)/(fac(BigInt(16-s))*fac(BigInt(16+s))))**2n);for(let s=0;s<17;s++){g.push(d[s]-d[s+1]);tr.push((d[s]*BigInt(256-s*s)-d[s+1]*BigInt(256-(s+1)**2))/32n)}
let bad=[],notes=[],results=[];if(JSON.stringify(g.map(String))!==JSON.stringify(author.gs)||JSON.stringify(tr.map(String))!==JSON.stringify(author.Dtrace))throw Error("census");
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,logis=(n,d)=>[n[0]*P/(n[0]+d[1]),C(n[1]*P,n[1]+d[0])],rat=(n,d)=>[d[1]?min(P,n[0]*P/d[1]):P,d[0]?min(P,C(n[1]*P,d[0])):P];
function cmpDisplay(I,display,where){let top=BigInt(display.replace(".",""))*P/D;if(I[1]>top)bad.push([where,display,(I[1]*D/P).toString()]);}
for(let [i,s] of prior.specs.entries()){let a=author.out[i],floor=s.pauli.map((q,k)=>[q,s.lw[k].best,...s.families.map(f=>f.fixed[k])].map(BigInt).reduce(max)),U=BigInt(s.U),cn=BigInt(s.g)**2n,cd=5n*BigInt(s.den)**2n,eb=g.map((v,j)=>[(tr[j]*cd-32n*cn*v)*D,cd*v]);if(JSON.stringify(floor.map(String))!==JSON.stringify(a.floors))throw Error("floor");
for(let j=a.m0;j<17;j++){if(floor[j]<=U||floor[j]<floor[a.m0])throw Error("gap");for(let l=0;l<j;l++)for(let t=j;t<17;t++)if(eb[l][0]<=floor[t]*eb[l][1])throw Error("monotonic");}if(floor[a.m0-1]>U)throw Error("prior gap");
function calc(t,m){let [v,w]=t.split("/").map(BigInt),N=[0n,0n],H=[0n,0n];for(let j=m;j<17;j++){let z=ex((floor[j]-U)*w,D*v);for(let k=0;k<2;k++)N[k]+=g[j]*z[k]}for(let j=0;j<m;j++){let [num,den]=eb[j],z=ex((num-U*den)*w,D*v*den);for(let k=0;k<2;k++)H[k]+=g[j]*z[k]}let [l,u]=ex(5n*w,v),G=pw(P-u,P-l,31),G32=pw(P-u,P-l,32),first=ex((floor[m]-U)*w,D*v),L=logis(N,G),J=logis(N,H),pl=BigInt(s.pauli[m])-U;return[rat(first.map(x=>x*d[0]),G32),rat(first.map(x=>x*d[m]),G32),L,J,[min(L[0],J[0]),min(L[1],J[1])],pl>0n?rat(ex(pl*w,D*v).map(x=>x*d[m]),G32):[P,P]]}
const row=(r,tag)=>{let v=calc(r.T,r.m);for(let j=0;j<6;j++)cmpDisplay(v[j],r.display[j],tag+"/"+j);results.push({i,tag,T:r.T,m:r.m,intervals:v.map(a=>a.map(String))});return v}
for(let r of a.rows)row(r,"grid");for(let q of a.thresholds){let x=row(q.pass,"low pass")[2],y=row(q.fail,"low fail")[2];if(x[1]*10n>P||y[0]*10n<=P)bad.push(["low",i,q.m])}
for(let q of a.hot){if(q.limitNonwin){if(d[q.m]*10n<d[0])bad.push(["hot limit",i,q.m]);continue}let x=row(q.pass,"hot pass")[3],y=row(q.fail,"hot fail")[3];if(x[1]*10n>P)bad.push(["hot pass",i,q.m]);if(y[0]*10n<=P){if(q.m===16&&y[1]*10n<=P&&q.fail.denHot==="0")notes.push(["fixed precision nonwin only",i,q.m,q.fail.T]);else bad.push(["hot fail",i,q.m]);}}
for(let q of a.whole)for(let r of q.candidates){let z=calc(r.T,q.m),l=z[2],h=z[3];cmpDisplay(l,r.ground,"whole low");cmpDisplay(h,r.hot,"whole high");cmpDisplay([max(l[0],h[0]),max(l[1],h[1])],r.cap,"whole cap");results.push({i,tag:"whole",m:q.m,T:r.T,intervals:z.map(a=>a.map(String))});}
for(let q of a.gates){let z=calc(q.T,q.m);cmpDisplay(z[4],q.cap,"gate");if(z[4][1]*10n>P)bad.push(["gate",i,q.m]);results.push({i,tag:"gate",m:q.m,T:q.T,intervals:z.map(a=>a.map(String))})}}
return{scale:String(P),bad,notes,ds:d.map(String),gs:g.map(String),Dtrace:tr.map(String),results}
}
if(typeof module!=='undefined')module.exports=verify;
